# -*- coding: utf-8 -*-
"""3D 结构可视化纯函数层：打开拓扑/轨迹、导出拓扑 mmCIF、选择表达式。"""

import gzip
import hashlib
import os
import re
import threading
from collections import OrderedDict
from typing import Any, Dict, List, Optional, Sequence, Tuple

import MDAnalysis as mda
import numpy as np

STRUCTURE_CACHE_SIZE = 2
SAMPLE_ATOMS = 5
CIF_BLOCK = "data_dii"
CIF_LOOP = "loop_"
CIF_END = "#"
CIF_INS_CODE = "?"
CIF_ALT_ID = "."
CIF_MODEL_NUM = "1"
CIF_OCCUPANCY = "1.00"
CIF_B_FACTOR = "0.00"
GZIP_LEVEL = 6  # CIF 预压缩级别（一次性成本，平衡体积与 CPU）
CIF_ATOM = "ATOM"
CIF_POLYMER = "polymer"
CIF_NON_POLYMER = "non-polymer"
POLYMER_PREVIEW_ATOMS = frozenset({"N", "CA", "C", "O"})
CIF_WATER = "water"
CIF_SAFE_TOKEN = re.compile(r"[A-Za-z0-9_.+-]+")
CIF_ATOM_SITE_COLUMNS = (
    "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
    "_atom_site.label_atom_id", "_atom_site.label_alt_id",
    "_atom_site.label_comp_id",
    "_atom_site.label_asym_id", "_atom_site.label_entity_id",
    "_atom_site.label_seq_id", "_atom_site.auth_seq_id",
    "_atom_site.auth_comp_id", "_atom_site.auth_asym_id",
    "_atom_site.auth_atom_id", "_atom_site.pdbx_PDB_ins_code",
    "_atom_site.pdbx_PDB_model_num",
    "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
    "_atom_site.occupancy", "_atom_site.B_iso_or_equiv")
CHAIN_POOL = "ABCDEFGHJKLMNOPQRSTUVXYZ"  # 每个 segment 一个字母（不含 W/I）
CHAIN_WATER = "W"
CHAIN_ION = "I"
WATER_RESIDUES = frozenset(
    {"SOL", "HOH", "WAT", "TIP3", "TIP4", "HO4", "HO5", "H2O"})
ION_ELEMENTS = frozenset({
    "NA", "K", "MG", "CA", "ZN", "FE", "MN", "CU", "CL", "BR", "I", "F",
    "LI", "CO", "NI", "CD", "HG"})

_UNIVERSES: "OrderedDict[Tuple[str, str], Any]" = OrderedDict()
_UNIVERSE_LOCK = threading.Lock()


def load_universe(topology: str, trajectory: str,
                  fingerprint: str = "") -> "mda.Universe":
    """打开 Universe；缓存 key 含文件指纹（同路径文件变更不会复用旧对象）。"""
    key = (topology, trajectory, fingerprint)
    with _UNIVERSE_LOCK:
        cached = _UNIVERSES.get(key)
        if cached is not None:
            _UNIVERSES.move_to_end(key)
            return cached
    try:
        universe = mda.Universe(topology, trajectory)
    except Exception as error:
        raise ValueError(f"cannot open structure: {error}") from None
    with _UNIVERSE_LOCK:
        _UNIVERSES[key] = universe
        while len(_UNIVERSES) > STRUCTURE_CACHE_SIZE:
            _UNIVERSES.popitem(last=False)
    return universe


def structure_fingerprint(topology: str, trajectory: str) -> str:
    """(路径|size|mtime_ns) 的 sha1 前 16 位；任一文件缺失返回 ""。"""
    parts = []
    try:
        for path in (topology, trajectory):
            stat = os.stat(path)
            parts.append(f"{path}|{stat.st_size}|{stat.st_mtime_ns}")
    except (OSError, TypeError, ValueError):
        return ""
    return hashlib.sha1("\n".join(parts).encode("utf-8")).hexdigest()[:16]


def topology_cif(universe: "mda.Universe") -> str:
    """第 0 帧全原子拓扑 mmCIF（结构级，B-factor 恒 0.00）。

    auth_seq_id 原样使用残基编号（不再受 PDB 4 列截断），原子 id = 全局索引 + 1。
    """
    universe.trajectory[0]
    chains = cached_chains(universe)
    classes = cached_classes(universe)
    entities = _entity_ids(chains, classes)
    resindices = universe.atoms.resindices
    atom_chains = [chains[int(index)] for index in resindices]
    atom_entities = [entities[(atom_chains[position], classes[int(index)])]
                     for position, index in enumerate(resindices)]
    positions = _wrapped_positions(universe, range(universe.atoms.n_atoms))
    rows = _cif_atom_rows(universe, atom_chains, atom_entities, positions)
    header = [CIF_BLOCK, CIF_END, CIF_LOOP]
    header += list(CIF_ATOM_SITE_COLUMNS)
    return "\n".join(header + rows + [CIF_END]) + "\n"


def preview_cif(universe: "mda.Universe") -> str:
    """轻量拓扑 mmCIF：聚合物每残基一个代表原子 + 配体重原子。

    聚合物保留主链 N/CA/C/O，四者全无时退回第一个重原子；水与离子排除；
    CIF 列、resindex+1 label、auth resid 与全量 topology_cif 保持一致。
    """
    universe.trajectory[0]
    chains = cached_chains(universe)
    classes = cached_classes(universe)
    entities = _entity_ids(chains, classes)
    selected = _preview_atom_indices(universe, classes)
    positions = _wrapped_positions(universe, selected)
    rows = []
    for serial, (global_index, xyz) in enumerate(
            zip(selected, positions), start=1):
        residue_index = int(universe.atoms[global_index].resindex)
        chain = chains[residue_index]
        entity = entities[(chain, classes[residue_index])]
        rows.append(_cif_atom_row(universe, serial, global_index, chain,
                                  entity, xyz))
    header = [CIF_BLOCK, CIF_END, CIF_LOOP]
    header += list(CIF_ATOM_SITE_COLUMNS)
    return "\n".join(header + rows + [CIF_END]) + "\n"


def _preview_atom_indices(universe: "mda.Universe",
                          classes: Dict[int, str]) -> List[int]:
    selected: List[int] = []
    for residue in universe.atoms.residues:
        residue_index = int(residue.resindex)
        category = classes.get(residue_index, CIF_NON_POLYMER)
        if category == CIF_WATER or _is_ion_residue(residue):
            continue
        atoms = list(residue.atoms)
        if category == CIF_POLYMER:
            selected.extend(int(atom.index)
                            for atom in _polymer_preview_atoms(atoms))
        else:
            selected.extend(int(atom.index) for atom in atoms
                            if _is_heavy_atom(atom))
    return selected


def _polymer_preview_atoms(atoms: Sequence[Any]) -> List[Any]:
    heavy = [atom for atom in atoms if _is_heavy_atom(atom)]
    backbone = [atom for atom in heavy if str(atom.name).strip().upper()
                in POLYMER_PREVIEW_ATOMS]
    return backbone or heavy[:1]


def _is_heavy_atom(atom: Any) -> bool:
    element = str(getattr(atom, "element", "") or "").strip().upper()
    if element:
        return element != "H"
    return not str(atom.name).strip().upper().startswith("H")


def _is_ion_residue(residue: Any) -> bool:
    atoms = list(residue.atoms)
    if len(atoms) != 1:
        return False
    element = str(getattr(atoms[0], "element", "") or "").strip().upper()
    return element in ION_ELEMENTS


def _cif_atom_rows(universe: "mda.Universe", atom_chains: List[str],
                   atom_entities: List[int],
                   positions: "np.ndarray") -> List[str]:
    """全部原子的 _atom_site 行（serial = 全局索引 + 1，不截断）。"""
    rows = []
    for index, serial in enumerate(range(1, universe.atoms.n_atoms + 1)):
        rows.append(_cif_atom_row(
            universe, serial, index, atom_chains[index],
            atom_entities[index], positions[index]))
    return rows


def _cif_atom_row(universe: "mda.Universe", serial: int, global_index: int,
                  chain: str, entity: int, xyz: Any) -> str:
    """单行 _atom_site 记录（auth_seq_id 用完整残基编号）。"""
    atom = universe.atoms[global_index]
    name = _cif_token(str(atom.name))
    resname = _cif_token(str(atom.resname))
    return " ".join([
        CIF_ATOM, str(serial), _cif_element(atom), name, CIF_ALT_ID,
        resname, chain,
        str(entity), str(int(atom.resindex) + 1), str(_residue_number(atom)),
        resname, chain, name, CIF_INS_CODE, CIF_MODEL_NUM,
        f"{float(xyz[0]):.3f}", f"{float(xyz[1]):.3f}",
        f"{float(xyz[2]):.3f}", CIF_OCCUPANCY, CIF_B_FACTOR])


def _residue_classes(universe: "mda.Universe") -> Dict[int, str]:
    """残基索引 → 实体类别：water / polymer（蛋白核酸）/ non-polymer。"""
    residues = universe.atoms.residues
    classes = {index: (CIF_WATER if str(name).strip().upper()
                       in WATER_RESIDUES else CIF_NON_POLYMER)
               for index, name in enumerate(residues.resnames)}
    for index in _polymer_resindices(universe):
        classes[index] = CIF_POLYMER
    return classes


def _polymer_resindices(universe: "mda.Universe") -> List[int]:
    """MDAnalysis 判定为蛋白/核酸的残基索引（用于 mmCIF 实体分类）。"""
    atoms = universe.select_atoms("protein or nucleic")
    return sorted({int(index) for index in atoms.resindices})


def _entity_ids(chains: Dict[int, str],
                classes: Dict[int, str]) -> Dict[Tuple[str, str], int]:
    """(chain, 类别) → 实体编号（同链同类共享一个实体，编号从 1 递增）。"""
    entities: Dict[Tuple[str, str], int] = {}
    for index in range(len(chains)):
        key = (chains[index], classes[index])
        if key not in entities:
            entities[key] = len(entities) + 1
    return entities


def _residue_number(item: Any) -> int:
    """残基 auth 编号原值（mmCIF 不截断）：水 resid 15689 保持 15689。"""
    return int(item.resid)


def _cif_element(atom: Any) -> str:
    """元素符号规范大小写（C / N / O / Cl / Na）；缺失时取原子名首字母。"""
    raw = str(getattr(atom, "element", "") or "").strip()
    if not raw:
        raw = str(atom.name).strip()[:1]
    return raw[:1].upper() + raw[1:].lower() if raw else CIF_INS_CODE


def _cif_token(text: str) -> str:
    """CIF 值：普通 token 原样输出，含空格/特殊字符时加引号。"""
    value = str(text)
    if value.startswith("_"):
        return "'" + value + "'"
    if CIF_SAFE_TOKEN.fullmatch(value):
        return value
    if "'" not in value:
        return "'" + value + "'"
    if '"' not in value:
        return '"' + value + '"'
    return "'" + value.replace("'", "") + "'"


def residue_chains(universe: "mda.Universe") -> Dict[int, str]:
    """残基索引 → chainID：每个 segment 一个唯一字母；水 W、单原子离子 I。"""
    residues = universe.atoms.residues
    resnames = [str(name).strip().upper() for name in residues.resnames]
    counts = np.bincount(universe.atoms.resindices,
                         minlength=len(resnames)).tolist()
    letters = _segment_letters(residues)
    elements = _first_atom_elements(universe, len(resnames))
    return {index: _chain_letter(resnames[index], int(counts[index]),
                                elements[index],
                                letters[int(residues.segindices[index])])
            for index in range(len(resnames))}


def _segment_letters(residues: Any) -> List[str]:
    """segment 索引 → chain 字母（按 segment 顺序从 CHAIN_POOL 取）。"""
    n_segments = len(residues.segments)
    if n_segments > len(CHAIN_POOL):
        raise ValueError("too many segments for chain letters")
    return list(CHAIN_POOL[:n_segments])


def interaction_expressions(interaction: Any, idx: int,
                            universe: Optional["mda.Universe"] = None
                            ) -> Dict[str, List[Dict[str, Any]]]:
    """该对每组残基的选择器与原子全局索引（与 CIF 打标无关）。

    universe 为 None（未选结构）时仍给出 indices，residue_indices 为 None。
    """
    tagged = _atom_rows(interaction, idx)
    chains = cached_chains(universe) if universe is not None else {}
    residues: List[Dict[str, Any]] = []
    position = 0
    for group in interaction.groups[idx]:
        rows = tagged[position:position + len(group.atoms)]
        position += len(group.atoms)
        residues.append(_group_expression(interaction, group, rows, universe,
                                          chains))
    return {"residues": residues}


def cached_chains(universe: "mda.Universe") -> Dict[int, str]:
    """残基索引 → chain 字母；按 Universe 惰性缓存（结构级不变量）。"""
    cached = getattr(universe, "_dii_chains", None)
    if cached is None:
        cached = residue_chains(universe)
        universe._dii_chains = cached
    return cached


def cached_classes(universe: "mda.Universe") -> Dict[int, str]:
    """残基索引 → 实体类别；按 Universe 惰性缓存（结构级不变量）。"""
    cached = getattr(universe, "_dii_classes", None)
    if cached is None:
        cached = _residue_classes(universe)
        universe._dii_classes = cached
    return cached


def cached_cif(universe: "mda.Universe") -> str:
    """结构级 mmCIF 文本（按 Universe 缓存；与 pair 无关）。"""
    cached = getattr(universe, "_dii_cif", None)
    if cached is None:
        cached = topology_cif(universe)
        universe._dii_cif = cached
    return cached


def cached_cif_gzip(universe: "mda.Universe") -> bytes:
    """结构级 mmCIF 的 gzip 字节（只缓存 gzip，不写文本缓存）。"""
    cached = getattr(universe, "_dii_cif_gzip", None)
    if cached is None:
        text = getattr(universe, "_dii_cif", None)
        if text is None:
            text = topology_cif(universe)
        cached = gzip.compress(text.encode("utf-8"),
                               compresslevel=GZIP_LEVEL)
        universe._dii_cif_gzip = cached
    return cached


def _first_atom_elements(universe: "mda.Universe",
                         n_residues: int) -> List[str]:
    """每个残基首原子的元素（拓扑未提供元素列时全部为空串）。"""
    try:
        elements = [str(element).strip().upper()
                    for element in universe.atoms.elements]
    except (AttributeError, ValueError):
        return [""] * n_residues
    starts = np.searchsorted(universe.atoms.resindices,
                             np.arange(n_residues))
    return [elements[int(start)] for start in starts]


def _chain_letter(resname: str, atom_count: int, element: str,
                  segment_letter: str) -> str:
    """残基 chainID：水 W / 单原子金属或卤素 I / 其余取所属 segment 字母。"""
    if resname in WATER_RESIDUES:
        return CHAIN_WATER
    if atom_count == 1 and element in ION_ELEMENTS:
        return CHAIN_ION
    return segment_letter


def _pair_atoms(interaction: Any, idx: int) -> List[Any]:
    """该对全部 group 原子（组序 + 组内序摊平，B-factor 打标序号即下标）。"""
    return [atom for group in interaction.groups[idx] for atom in group.atoms]


def _atom_rows(interaction: Any, idx: int) -> List[Dict[str, Any]]:
    """该对全部原子的名称与全局索引（原子顺序即下标，不依赖 CIF 打标）。"""
    return [{"name": str(atom.atom_name),
             "global_idx": int(atom.atom_global_idx)}
            for atom in _pair_atoms(interaction, idx)]


def _group_expression(interaction: Any, group: Any,
                      rows: List[Dict[str, Any]],
                      universe: Optional["mda.Universe"],
                      chains: Dict[int, str]) -> Dict[str, Any]:
    """单组：标签 + 残基选择器 + 是否水 + 全局索引 + 组/残基级表达式。"""
    residue = _group_residue(universe, group) if universe is not None else None
    selector = (_residue_selector(residue, chains)
                if residue is not None else None)
    return {"label": group_label(interaction, group, universe),
            "residue_selector": selector,
            "is_water": (_is_water_residue(residue) if residue is not None
                         else group.group_type == "water"),
            "group_expression": _group_expression_by_name(
                selector, rows, universe, group),
            "indices": _group_indices(group),
            "residue_indices": _residue_indices(universe, group),
            "atoms": rows}


def _group_expression_by_name(residue_selector: Optional[str],
                              rows: List[Dict[str, Any]],
                              universe: Optional["mda.Universe"],
                              group: Any) -> Optional[str]:
    """链/残基/原子名的精确组表达式；同名原子退化时用整残基选择器。"""
    if universe is None or residue_selector is None:
        return None
    if _covers_whole_residue(universe, group):
        return residue_selector
    names = _residue_atom_names(universe, group)
    if len(set(names)) != len(names):
        # 同名原子无法用 name 精确区分；结构级 CIF 已移除 b 区间打标，
        # 只退化为整残基选择器（有意的视觉取舍）。
        return residue_selector
    clause = " or ".join("name " + str(row["name"]) for row in rows)
    return residue_selector + " and (" + clause + ")"


def _covers_whole_residue(universe: "mda.Universe", group: Any) -> bool:
    """组原子集合是否等于该残基全部原子（按全局索引集合比较）。"""
    return (set(_group_indices(group))
            == set(_residue_indices(universe, group) or []))


def _residue_atom_names(universe: "mda.Universe", group: Any) -> List[str]:
    """组首原子所在残基的全部原子名（残基内顺序）。"""
    return [str(atom.name) for atom in _group_residue(universe, group).atoms]


def _group_indices(group: Any) -> List[int]:
    """组内全部原子的全局索引（顺序 = h5 group.atoms 顺序）。"""
    return [int(atom.atom_global_idx) for atom in group.atoms]


def _residue_indices(universe: Optional["mda.Universe"],
                     group: Any) -> Optional[List[int]]:
    """该组首原子所在残基的全部原子全局索引（升序）；无 universe → None。"""
    if universe is None:
        return None
    residue = _group_residue(universe, group)
    return sorted(int(index) for index in residue.atoms.indices)


def _group_residue(universe: "mda.Universe", group: Any) -> Any:
    """组首原子所在残基（组内原子视为同属一个残基）。"""
    return universe.atoms[int(group.atoms[0].atom_global_idx)].residue


def _residue_selector(residue: Any, chains: Dict[int, str]) -> str:
    """残基级选择器：chain 取 residue_chains + 完整 auth resi（mmCIF 不截断）。"""
    return (f"chain {chains[int(residue.resindex)]} and "
            f"resi {_residue_number(residue)}")


def _is_water_residue(residue: Any) -> bool:
    """残基是否为水（resname 在 WATER_RESIDUES 内）。"""
    return str(residue.resname).strip().upper() in WATER_RESIDUES


def group_label(interaction: Any, group: Any,
                universe: Optional[Any] = None) -> str:
    """基团标签：h5 残基编号 + 基团类型，3D 编号不同时补 (PDB N)。"""
    if universe is None:
        return f"{group.residue_name}{group.residue_id} · {group.group_type}"
    atom = universe.atoms[int(group.atoms[0].atom_global_idx)]
    auth_id = _residue_number(atom)
    prefix = f"{group.residue_name}{group.residue_id}"
    if auth_id != group.residue_id:
        prefix += f" (PDB {auth_id})"
    return f"{prefix} · {group.group_type}"


def _wrapped_positions(universe: Any,
                       indices: Sequence[int]) -> "np.ndarray":
    """当前帧所选原子的坐标（有盒时按最小镜像回绕，与拓扑写出同规则）。"""
    if not indices:
        return np.zeros((0, 3))
    atoms = universe.atoms[list(indices)]
    if universe.dimensions is None:
        return atoms.positions.copy()
    return atoms.wrap(inplace=False)


def alignment_errors(universe: "mda.Universe", interaction: Any,
                     idx: Optional[int] = None) -> List[str]:
    """h5 与结构不一致的错误列表；idx 给定时只校验该 pair 的基团原子。"""
    atoms = (_pair_atoms(interaction, idx) if idx is not None
             else _interaction_atoms(interaction))
    errors: List[str] = []
    if atoms:
        required = max(atom.atom_global_idx for atom in atoms) + 1
        if universe.atoms.n_atoms < required:
            errors.append(
                f"structure has {universe.atoms.n_atoms} atoms; h5 needs {required}")
    sampled = _sample_atoms(atoms) if idx is not None else atoms[:SAMPLE_ATOMS]
    for atom in sampled:
        message = _atom_error(universe, atom)
        if message:
            errors.append(message)
    return errors


def _sample_atoms(atoms: List[Any]) -> List[Any]:
    """抽样：≤5 全查；>5 取前 5 + 等距 5（最多 10 个）。"""
    if len(atoms) <= SAMPLE_ATOMS:
        return atoms
    step = max(1, len(atoms) // SAMPLE_ATOMS)
    rest = atoms[SAMPLE_ATOMS:]
    spread = [rest[index] for index in range(0, len(rest), step)]
    return atoms[:SAMPLE_ATOMS] + spread[:SAMPLE_ATOMS]


def _interaction_atoms(interaction: Any) -> List[Any]:
    """interaction.groups 中按出现顺序摊平的全部原子。"""
    return [atom for pair in interaction.groups
            for group in pair for atom in group.atoms]


def _atom_error(universe: "mda.Universe", atom: Any) -> str:
    """单个抽样原子的名称/类型差异描述（一致时为空串）。"""
    index = atom.atom_global_idx
    if not 0 <= index < universe.atoms.n_atoms:
        return ""
    actual = universe.atoms[index]
    if actual.name != atom.atom_name:
        return (f"atom {index}: name {actual.name!r} != h5 "
                f"{atom.atom_name!r}")
    actual_type = _atom_type(actual)
    if atom.atom_type and actual_type and actual_type != atom.atom_type:
        return (f"atom {index}: type {actual_type!r} != h5 "
                f"{atom.atom_type!r}")
    return ""


def _atom_type(atom: Any) -> str:
    """原子的力场类型（拓扑未提供时为空串）。"""
    try:
        return str(atom.type)
    except (AttributeError, ValueError):
        return ""
