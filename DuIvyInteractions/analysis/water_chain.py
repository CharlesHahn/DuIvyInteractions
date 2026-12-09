# -*- coding: utf-8 -*-
"""逐帧最短水链的核心算法（纯 MDAnalysis + numpy，不读写 h5）。"""

from collections import deque
from dataclasses import dataclass, field
from typing import (
    Any, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple)

import numpy as np
from MDAnalysis.lib.distances import (
    calc_angles as _calc_angles, calc_bonds, capped_distance)

CONTACT_DISTANCE = 4.0
DEFAULT_MAX_WATERS = 8
DEFAULT_HBOND_DISTANCE = 2.5
DEFAULT_HBOND_ANGLE = 120.0
TIE_BREAK = "lexicographic_residue_id"
ALGORITHM_VERSION = "1.0"
MAX_PATH_COUNT = 1_000_000
MAX_WATERS_ALLOWED = 1000
WATER_RESNAMES = frozenset({
    "SOL", "HOH", "WAT", "TIP3", "TIP3P", "TIP4", "TIP5", "SPC", "SPCE",
    "OPC", "H2O", "OH2", "HO4", "HO5"})
WATER_OXYGEN_NAMES = ("OW", "OH2", "OT1", "OT", "O1", "O")
WATER_HYDROGEN_NAMES = ("HW1", "HW2", "HW3", "HW", "H1", "H2", "HT1", "HT2", "H")
ACCEPTOR_ELEMENTS = frozenset({"N", "O", "S"})
DONOR_ELEMENTS = frozenset({"N", "O", "S", "F"})


class WaterChainError(ValueError):
    """水链输入/选择不满足前提时抛出的错误。"""


@dataclass(frozen=True)
class WaterChainQuery:
    """一次水链计算的输入参数与端点残基编号。"""
    from_selection: str
    to_selection: str
    endpoint_mode: str
    hbond_distance: float
    hbond_angle: float
    max_waters: int
    start: int
    stop: int
    stride: int
    tie_break: str
    algorithm_version: str
    from_residue_ids: Tuple[int, ...]
    to_residue_ids: Tuple[int, ...]


@dataclass(frozen=True)
class WaterChainFrame:
    """一帧的最短水链结果（path 仅含 0-based 全局残基编号）。"""
    frame: int
    time: float
    n_waters: int
    connected: bool
    n_shortest_paths: int
    path: Tuple[int, ...]
    min_hbond_distance: float
    mean_hbond_angle: float
    path_count_capped: bool = False
    max_waters_exceeded: bool = False
    path_union: Tuple[int, ...] = ()


@dataclass(frozen=True)
class WaterChainSummary:
    """全部采样帧的汇总。"""
    n_frames: int
    occupancy: float
    disconnected_fraction: float
    mean_n_waters: float
    n_waters_histogram: Tuple[int, ...]
    any_path_count_capped: bool = False
    truncated_fraction: float = 0.0
    n_truncated: int = 0


@dataclass(frozen=True)
class WaterChainParticipation:
    """canonical path 上的水残基参与统计。"""
    residue_id: int
    frames: int
    fraction: float
    max_run: int


@dataclass(frozen=True)
class WaterChainResult:
    """一次水链计算的完整结果。"""
    query: WaterChainQuery
    frames: Tuple[WaterChainFrame, ...]
    summary: WaterChainSummary
    created_at: str = ""
    dii_version: str = ""
    run: Optional[Any] = None
    participation: Tuple[WaterChainParticipation, ...] = ()


@dataclass(frozen=True)
class _WaterNode:
    residue_id: int
    oxygen_index: int
    hydrogen_indices: Tuple[int, ...] = field(default_factory=tuple)


@dataclass(frozen=True)
class _WaterTopology:
    """水分子拓扑索引（帧无关），避免逐帧 Python 遍历。"""
    oxygen_indices: np.ndarray
    hydrogen_indices: np.ndarray
    parent_indices: np.ndarray
    hydrogen_owners: np.ndarray
    residue_ids: np.ndarray
    hydrogen_offsets: np.ndarray
    index_by_id: Dict[int, int]


@dataclass(frozen=True)
class _Adjacency:
    """紧凑 CSR 邻接；节点用 0-based 水局部索引。"""
    indptr: np.ndarray
    indices: np.ndarray
    residue_ids: np.ndarray
    index_by_id: Dict[int, int]

    def neighbors(self, node: int) -> np.ndarray:
        index = self.index_by_id.get(node)
        if index is None:
            return _EMPTY_INT
        start, end = self.indptr[index], self.indptr[index + 1]
        return self.residue_ids[self.indices[start:end]]


_EMPTY_INT = np.zeros(0, dtype=int)


@dataclass(frozen=True)
class _EndpointMeta:
    """端点选择中不变的原子索引（每帧只按坐标刷新）。"""
    atom_indices: np.ndarray
    acceptor_indices: np.ndarray
    hydrogen_indices: np.ndarray
    parent_indices: np.ndarray


@dataclass(frozen=True)
class _EndpointInfo:
    """某帧端点坐标（从 _EndpointMeta 轻量切片）。"""
    coords: np.ndarray
    acceptors: np.ndarray
    hydrogens: np.ndarray
    parents: np.ndarray


def analyze_water_chain(universe: Any, from_selection: str, to_selection: str,
                        *, max_waters: int = DEFAULT_MAX_WATERS,
                        hbond_distance: float = DEFAULT_HBOND_DISTANCE,
                        hbond_angle: float = DEFAULT_HBOND_ANGLE,
                        endpoint_mode: str = "contact",
                        start: int = 0, stop: Optional[int] = None,
                        stride: int = 1,
                        contact_distance: float = CONTACT_DISTANCE,
                        progress: Optional[Callable[[int, int], None]] = None
                        ) -> WaterChainResult:
    """逐帧分析两端点之间的最短水链。"""
    _validate_params(max_waters, hbond_distance, hbond_angle, endpoint_mode,
                     start, stop, stride, contact_distance)
    from_atoms = _select_atoms(universe, from_selection, "from")
    to_atoms = _select_atoms(universe, to_selection, "to")
    topology = _universe_water_topology(universe)
    from_meta = _endpoint_meta(from_atoms, endpoint_mode)
    to_meta = _endpoint_meta(to_atoms, endpoint_mode)
    frames = _frame_range(universe, start, stop, stride)
    requested_stop = (int(stop) if stop is not None
                      else int(universe.trajectory.n_frames))
    query = _query(from_selection, to_selection, endpoint_mode,
                   hbond_distance, hbond_angle, max_waters, frames,
                   requested_stop, stride, from_atoms, to_atoms)
    results = []
    total = len(frames)
    for done, frame in enumerate(frames, start=1):
        results.append(_analyze_frame(
            universe, frame, topology, from_meta, to_meta, max_waters,
            hbond_distance, hbond_angle, endpoint_mode, contact_distance))
        if progress is not None:
            progress(done, total)
    return WaterChainResult(
        query=query, frames=tuple(results),
        summary=_summarize(results, max_waters),
        participation=participation_from_frames(results))


def participation_from_frames(
        frames: Sequence[WaterChainFrame]
        ) -> Tuple[WaterChainParticipation, ...]:
    """从结果帧 canonical path 统计参与帧数、频率与最大连续帧数。"""
    total = len(frames)
    positions: Dict[int, List[int]] = {}
    for frame_index, frame in enumerate(frames):
        for residue_id in {int(value) for value in frame.path}:
            positions.setdefault(residue_id, []).append(frame_index)
    rows = [
        WaterChainParticipation(
            residue_id=residue_id, frames=len(indices),
            fraction=len(indices) / total if total else 0.0,
            max_run=_max_consecutive(indices))
        for residue_id, indices in positions.items()]
    rows.sort(key=lambda row: (-row.frames, row.residue_id))
    return tuple(rows)


def _max_consecutive(indices: Sequence[int]) -> int:
    if not indices:
        return 0
    best = current = 1
    for previous, current_index in zip(indices, indices[1:]):
        current = current + 1 if current_index == previous + 1 else 1
        best = max(best, current)
    return best


def _validate_params(max_waters: int, hbond_distance: float,
                     hbond_angle: float, endpoint_mode: str, start: int,
                     stop: Optional[int], stride: int,
                     contact_distance: float) -> None:
    if endpoint_mode not in ("contact", "hbond"):
        raise WaterChainError(f"unsupported endpoint mode: {endpoint_mode}")
    if isinstance(max_waters, bool) or not isinstance(max_waters, int):
        raise WaterChainError("max_waters must be an integer")
    if max_waters < 0:
        raise WaterChainError("max_waters must be >= 0")
    if max_waters > MAX_WATERS_ALLOWED:
        raise WaterChainError(
            f"max_waters must be <= {MAX_WATERS_ALLOWED}")
    if hbond_distance <= 0 or not 0 < hbond_angle <= 180:
        raise WaterChainError("invalid hydrogen-bond thresholds")
    if contact_distance <= 0:
        raise WaterChainError("contact distance must be positive")
    if start < 0 or stride < 1:
        raise WaterChainError("invalid frame range/stride")
    if stop is not None and stop < start:
        raise WaterChainError("stop must be >= start")


def _select_atoms(universe: Any, selection: str, label: str) -> Any:
    if not str(selection or "").strip():
        raise WaterChainError(f"empty {label} selection")
    try:
        atoms = universe.select_atoms(selection)
    except (ValueError, TypeError) as error:
        raise WaterChainError(f"bad {label} selection: {error}") from None
    if len(atoms) == 0:
        raise WaterChainError(f"{label} selection matched no atoms")
    return atoms


def _frame_range(universe: Any, start: int,
                 stop: Optional[int], stride: int) -> List[int]:
    total = int(universe.trajectory.n_frames)
    end = total if stop is None else int(stop)
    if start >= total or end > total or end <= start:
        raise WaterChainError(
            f"frame range [{start}, {end}) invalid for {total} frames")
    return list(range(start, end, stride))


def _query(from_sel: str, to_sel: str, endpoint_mode: str, distance: float,
           angle: float, max_waters: int, frames: Sequence[int],
           requested_stop: int, stride: int, from_atoms: Any,
           to_atoms: Any) -> WaterChainQuery:
    return WaterChainQuery(
        from_selection=str(from_sel), to_selection=str(to_sel),
        endpoint_mode=endpoint_mode, hbond_distance=float(distance),
        hbond_angle=float(angle), max_waters=int(max_waters),
        start=int(frames[0]), stop=int(requested_stop),
        stride=int(stride), tie_break=TIE_BREAK,
        algorithm_version=ALGORITHM_VERSION,
        from_residue_ids=_residue_ids(from_atoms),
        to_residue_ids=_residue_ids(to_atoms))


def _residue_ids(atoms: Any) -> Tuple[int, ...]:
    return tuple(sorted({int(residue.resindex)
                         for residue in atoms.residues}))


def _universe_water_topology(universe: Any) -> _WaterTopology:
    """直接从拓扑数组构建水索引；不创建逐残基 Python 对象。"""
    resnames = np.char.strip(np.char.upper(
        np.asarray(universe.residues.resnames, dtype=str)))
    mask = np.isin(resnames, list(WATER_RESNAMES))
    if not mask.any():
        raise WaterChainError(
            "no water residues with explicit oxygen/hydrogen found")
    atoms = universe.residues[mask].atoms
    global_indices = np.asarray(atoms.indices, dtype=int)
    resindices = np.asarray(atoms.resindices, dtype=int)
    names = np.char.upper(np.asarray(atoms.names, dtype=str))
    try:
        elements = np.char.upper(np.asarray(atoms.elements, dtype=str))
    except Exception:
        elements = np.full(len(names), "", dtype=str)
    ranks = _oxygen_ranks(names, elements)
    order = np.lexsort((np.arange(len(resindices)), ranks, resindices))
    sorted_res = resindices[order]
    starts = np.r_[0, np.flatnonzero(np.diff(sorted_res)) + 1, len(sorted_res)]
    groups = len(starts) - 1
    oxygen_local = order[starts[:-1]]
    hydrogen = (elements == "H") | np.isin(names, WATER_HYDROGEN_NAMES)
    group_of = np.repeat(np.arange(groups), np.diff(starts))
    hydrogen_positions = order[hydrogen[order]]
    hydrogen_group = group_of[hydrogen[order]]
    counts = np.bincount(hydrogen_group, minlength=groups)
    valid = (ranks[oxygen_local] < len(WATER_OXYGEN_NAMES) + 2) & (counts > 0)
    if not valid.any():
        raise WaterChainError(
            "no water residues with explicit oxygen/hydrogen found")
    valid_ids = np.flatnonzero(valid)
    group_to_node = np.full(groups, -1, dtype=int)
    group_to_node[valid_ids] = np.arange(len(valid_ids))
    keep_h = valid[hydrogen_group]
    owners = group_to_node[hydrogen_group[keep_h]]
    hydrogens = global_indices[hydrogen_positions[keep_h]]
    oxygen = global_indices[oxygen_local[valid]]
    residues = resindices[oxygen_local[valid]]
    offsets = np.r_[0, np.cumsum(np.bincount(
        owners, minlength=len(valid_ids)))]
    return _WaterTopology(
        oxygen_indices=oxygen, hydrogen_indices=hydrogens,
        parent_indices=np.repeat(oxygen, np.diff(offsets)),
        hydrogen_owners=owners, residue_ids=residues,
        hydrogen_offsets=offsets,
        index_by_id={int(value): index
                     for index, value in enumerate(residues)})


def _water_nodes(universe: Any) -> List[_WaterNode]:
    """一次向量化提取全部水残基的 O/H 原子索引。"""
    resnames = np.char.strip(np.char.upper(
        np.asarray(universe.residues.resnames, dtype=str)))
    mask = np.isin(resnames, list(WATER_RESNAMES))
    if not mask.any():
        raise WaterChainError(
            "no water residues with explicit oxygen/hydrogen found")
    atoms = universe.residues[mask].atoms
    global_indices = np.asarray(atoms.indices, dtype=int)
    resindices = np.asarray(atoms.resindices, dtype=int)
    names = np.char.upper(np.asarray(atoms.names, dtype=str))
    try:
        elements = np.char.upper(np.asarray(atoms.elements, dtype=str))
    except Exception:
        elements = np.full(len(names), "", dtype=str)
    ranks = _oxygen_ranks(names, elements)
    order = np.lexsort((np.arange(len(resindices)), ranks, resindices))
    sorted_res = resindices[order]
    starts = np.r_[0, np.flatnonzero(np.diff(sorted_res)) + 1, len(sorted_res)]
    hydrogen = (elements == "H") | np.isin(names, WATER_HYDROGEN_NAMES)
    nodes: List[_WaterNode] = []
    for start, end in zip(starts[:-1], starts[1:]):
        indices = order[start:end]
        oxygen = int(indices[0])
        if ranks[oxygen] >= len(WATER_OXYGEN_NAMES) + 2:
            continue
        hydrogens = tuple(int(global_indices[index]) for index in indices[1:]
                          if hydrogen[index])
        if not hydrogens:
            continue
        nodes.append(_WaterNode(int(resindices[oxygen]),
                                int(global_indices[oxygen]), hydrogens))
    if not nodes:
        raise WaterChainError(
            "no water residues with explicit oxygen/hydrogen found")
    return nodes


def _oxygen_ranks(names: np.ndarray, elements: np.ndarray) -> np.ndarray:
    ranks = np.full(len(names), 99, dtype=int)
    for rank, name in enumerate(WATER_OXYGEN_NAMES):
        ranks[(names == name) & (ranks == 99)] = rank
    ranks[(ranks == 99) & (elements == "O")] = len(WATER_OXYGEN_NAMES)
    ranks[(ranks == 99) & np.char.startswith(names, "O")] = len(
        WATER_OXYGEN_NAMES) + 1
    return ranks


def _analyze_frame(universe: Any, frame: int, topology: _WaterTopology,
                   from_meta: _EndpointMeta, to_meta: _EndpointMeta,
                   max_waters: int, hbond_distance: float,
                   hbond_angle: float, endpoint_mode: str,
                   contact_distance: float) -> WaterChainFrame:
    universe.trajectory[frame]
    time = float(universe.trajectory.time)
    box = _box(universe)
    positions = universe.atoms.positions
    from_info = _endpoint_info(from_meta, positions)
    to_info = _endpoint_info(to_meta, positions)
    oxygen = positions[topology.oxygen_indices]
    hydrogens = positions[topology.hydrogen_indices]
    parents = positions[topology.parent_indices]
    if _direct_interaction(from_info, to_info, box, contact_distance,
                           endpoint_mode, hbond_distance, hbond_angle):
        return _frame(frame, time, 0, 1, (), float("nan"), float("nan"))
    sources = _endpoint_waters(topology, oxygen, hydrogens, parents,
                               from_info, endpoint_mode, hbond_distance,
                               hbond_angle, contact_distance, box)
    sinks = _endpoint_waters(topology, oxygen, hydrogens, parents, to_info,
                             endpoint_mode, hbond_distance, hbond_angle,
                             contact_distance, box)
    adjacency = _water_graph(topology, oxygen, hydrogens, parents,
                             hbond_distance, hbond_angle, box)
    path, count, capped, exceeded = _shortest_path(
        sources, sinks, adjacency, max_waters)
    if path is None:
        return _frame(frame, time, -1, 0, (), float("nan"), float("nan"),
                      capped=False, exceeded=exceeded)
    distance, angle = _path_metrics(path, topology, oxygen, hydrogens,
                                    parents, hbond_distance, hbond_angle, box)
    union = _shortest_path_union(sources, sinks, adjacency, max_waters)
    return _frame(frame, time, len(path), count, tuple(path), distance, angle,
                  capped, exceeded, union)


def _frame(frame: int, time: float, n_waters: int, count: int,
           path: Sequence[int], distance: float, angle: float,
           capped: bool = False, exceeded: bool = False,
           path_union: Sequence[int] = ()) -> WaterChainFrame:
    return WaterChainFrame(frame=frame, time=time, n_waters=n_waters,
                           connected=n_waters >= 0,
                           n_shortest_paths=count, path=tuple(path),
                           min_hbond_distance=distance,
                           mean_hbond_angle=angle,
                           path_count_capped=capped,
                           max_waters_exceeded=exceeded,
                           path_union=tuple(path_union))


def _box(universe: Any) -> Optional[np.ndarray]:
    dimensions = universe.dimensions
    if dimensions is None:
        return None
    box = np.asarray(dimensions, dtype=float)
    if box.shape != (6,) or np.allclose(box[:3], 0):
        return None
    return box


def _capped(first: np.ndarray, second: np.ndarray, cutoff: float,
            box: Optional[np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
    if len(first) == 0 or len(second) == 0:
        return np.zeros((0, 2), dtype=int), np.zeros(0)
    kwargs: Dict[str, Any] = {"max_cutoff": cutoff,
                              "return_distances": True}
    if box is not None:
        kwargs["box"] = box
    return capped_distance(first, second, **kwargs)


def _angles_deg(first: np.ndarray, second: np.ndarray, third: np.ndarray,
                box: Optional[np.ndarray]) -> np.ndarray:
    """向量化 D–H···A 角度（度）。"""
    if len(first) == 0:
        return np.zeros(0)
    kwargs: Dict[str, Any] = {"box": box} if box is not None else {}
    return np.degrees(_calc_angles(first, second, third, **kwargs))


def _water_topology(nodes: Sequence[_WaterNode]) -> _WaterTopology:
    oxygen = np.array([node.oxygen_index for node in nodes], dtype=int)
    counts = np.array([len(node.hydrogen_indices) for node in nodes], dtype=int)
    offsets = np.r_[0, np.cumsum(counts)]
    hydrogens = np.array([index for node in nodes
                          for index in node.hydrogen_indices], dtype=int)
    parents = np.repeat(oxygen, counts)
    owners = np.repeat(np.arange(len(nodes), dtype=int), counts)
    residues = np.array([node.residue_id for node in nodes], dtype=int)
    return _WaterTopology(
        oxygen_indices=oxygen, hydrogen_indices=hydrogens,
        parent_indices=parents, hydrogen_owners=owners, residue_ids=residues,
        hydrogen_offsets=offsets,
        index_by_id={int(node.residue_id): index
                     for index, node in enumerate(nodes)})


def _endpoint_meta(atoms: Any, mode: str = "hbond") -> _EndpointMeta:
    if mode == "contact":
        return _EndpointMeta(
            atom_indices=np.asarray(atoms.indices, dtype=int),
            acceptor_indices=np.zeros(0, dtype=int),
            hydrogen_indices=np.zeros(0, dtype=int),
            parent_indices=np.zeros(0, dtype=int))
    acceptors, hydrogens, parents = [], [], []
    for atom in atoms:
        if _acceptor_atom(atom):
            acceptors.append(int(atom.index))
        if _is_hydrogen(atom):
            parent = _bonded_parent(atom)
            if parent is not None:
                hydrogens.append(int(atom.index))
                parents.append(int(parent.index))
    return _EndpointMeta(
        atom_indices=np.asarray(atoms.indices, dtype=int),
        acceptor_indices=np.asarray(acceptors, dtype=int),
        hydrogen_indices=np.asarray(hydrogens, dtype=int),
        parent_indices=np.asarray(parents, dtype=int))


def _endpoint_info(meta: _EndpointMeta,
                   positions: np.ndarray) -> _EndpointInfo:
    return _EndpointInfo(
        coords=positions[meta.atom_indices],
        acceptors=positions[meta.acceptor_indices],
        hydrogens=positions[meta.hydrogen_indices],
        parents=positions[meta.parent_indices])


def _direct_interaction(first: _EndpointInfo, second: _EndpointInfo,
                        box: Optional[np.ndarray], contact_distance: float,
                        endpoint_mode: str, hbond_distance: float,
                        hbond_angle: float) -> bool:
    if endpoint_mode == "contact":
        pairs, _ = _capped(first.coords, second.coords, contact_distance, box)
        return len(pairs) > 0
    return (_hbond_info(first, second, box, hbond_distance, hbond_angle) or
            _hbond_info(second, first, box, hbond_distance, hbond_angle))


def _hbond_info(donor: _EndpointInfo, acceptor: _EndpointInfo,
                box: Optional[np.ndarray], distance: float,
                angle: float) -> bool:
    if len(donor.hydrogens) == 0 or len(acceptor.acceptors) == 0:
        return False
    pairs, dist = _capped(donor.hydrogens, acceptor.acceptors, distance, box)
    if len(pairs) == 0:
        return False
    values = _angles_deg(donor.parents[pairs[:, 0]],
                         donor.hydrogens[pairs[:, 0]],
                         acceptor.acceptors[pairs[:, 1]], box)
    return bool(np.any((dist <= distance) & (values >= angle)))


def _acceptor_atom(atom: Any) -> bool:
    element = str(getattr(atom, "element", "") or "").upper()
    if element in {"O", "S"}:
        return True
    if element != "N":
        return False
    try:
        return not any(_is_hydrogen(other) for other in atom.bonded_atoms)
    except Exception:
        return False


def _bonded_parent(atom: Any) -> Optional[Any]:
    try:
        bonded = atom.bonded_atoms
    except Exception:
        return None
    for other in bonded:
        element = str(getattr(other, "element", "") or "").upper()
        if not _is_hydrogen(other) and element in DONOR_ELEMENTS:
            return other
    return None


def _is_hydrogen(atom: Any) -> bool:
    element = str(getattr(atom, "element", "") or "").upper()
    return element == "H" or str(atom.name).upper() in WATER_HYDROGEN_NAMES


def _endpoint_waters(topology: _WaterTopology, oxygen: np.ndarray,
                     hydrogens: np.ndarray, parents: np.ndarray,
                     info: _EndpointInfo, mode: str,
                     hbond_distance: float, hbond_angle: float,
                     contact_distance: float,
                     box: Optional[np.ndarray]) -> Set[int]:
    if mode == "contact":
        if len(info.coords) == 0:
            return set()
        if len(oxygen) * len(info.coords) <= 2_000_000:
            first = np.repeat(oxygen, len(info.coords), axis=0)
            second = np.tile(info.coords, (len(oxygen), 1))
            distances = calc_bonds(first, second, box=box)
            hits = np.flatnonzero(distances <= contact_distance)
            return {int(topology.residue_ids[index])
                    for index in np.unique(hits // len(info.coords))}
        pairs, _ = _capped(oxygen, info.coords, contact_distance, box)
        return {int(topology.residue_ids[index]) for index, _ in pairs}
    return (_water_donor_waters(topology, hydrogens, parents, info,
                                hbond_distance, hbond_angle, box) |
            _water_acceptor_waters(topology, oxygen, info, hbond_distance,
                                   hbond_angle, box))


def _water_donor_waters(topology: _WaterTopology, hydrogens: np.ndarray,
                        parents: np.ndarray, endpoint: _EndpointInfo,
                        distance: float, angle: float,
                        box: Optional[np.ndarray]) -> Set[int]:
    if len(endpoint.acceptors) == 0:
        return set()
    pairs, dist = _capped(hydrogens, endpoint.acceptors, distance, box)
    if len(pairs) == 0:
        return set()
    values = _angles_deg(parents[pairs[:, 0]], hydrogens[pairs[:, 0]],
                         endpoint.acceptors[pairs[:, 1]], box)
    keep = (dist <= distance) & (values >= angle)
    owners = topology.hydrogen_owners[pairs[keep, 0]]
    return {int(topology.residue_ids[owner]) for owner in owners}


def _water_acceptor_waters(topology: _WaterTopology, oxygen: np.ndarray,
                           endpoint: _EndpointInfo, distance: float,
                           angle: float, box: Optional[np.ndarray]) -> Set[int]:
    if len(oxygen) == 0 or len(endpoint.hydrogens) == 0:
        return set()
    pairs, dist = _capped(endpoint.hydrogens, oxygen, distance, box)
    if len(pairs) == 0:
        return set()
    values = _angles_deg(endpoint.parents[pairs[:, 0]],
                         endpoint.hydrogens[pairs[:, 0]],
                         oxygen[pairs[:, 1]], box)
    keep = (dist <= distance) & (values >= angle)
    return {int(topology.residue_ids[index]) for index in pairs[keep, 1]}


def _water_graph(topology: _WaterTopology, oxygen: np.ndarray,
                 hydrogens: np.ndarray, parents: np.ndarray,
                 distance: float, angle: float,
                 box: Optional[np.ndarray]) -> _Adjacency:
    """向量化水–水 H-bond 图；不在此阶段计算边 metrics。"""
    width = len(topology.residue_ids)
    empty = _Adjacency(np.zeros(width + 1, dtype=int), _EMPTY_INT,
                       topology.residue_ids, topology.index_by_id)
    pairs, dist = _capped(hydrogens, oxygen, distance, box)
    if len(pairs) == 0:
        return empty
    hydrogen_index, oxygen_index = pairs[:, 0], pairs[:, 1]
    keep = dist <= distance
    keep &= topology.hydrogen_owners[hydrogen_index] != oxygen_index
    if not keep.any():
        return empty
    hydrogen_index, oxygen_index = hydrogen_index[keep], oxygen_index[keep]
    values = _angles_deg(parents[hydrogen_index],
                         hydrogens[hydrogen_index],
                         oxygen[oxygen_index], box)
    keep = values >= angle
    if not keep.any():
        return empty
    donor = topology.hydrogen_owners[hydrogen_index[keep]]
    acceptor = oxygen_index[keep]
    low = np.minimum(donor, acceptor).astype(np.int64)
    high = np.maximum(donor, acceptor).astype(np.int64)
    codes = np.unique(low * width + high)
    low, high = np.divmod(codes, width)
    symmetric = np.concatenate([np.stack([low, high], axis=1),
                                np.stack([high, low], axis=1)])
    order = np.lexsort((symmetric[:, 1], symmetric[:, 0]))
    symmetric = symmetric[order]
    indptr = np.zeros(width + 1, dtype=int)
    np.cumsum(np.bincount(symmetric[:, 0], minlength=width), out=indptr[1:])
    return _Adjacency(indptr, symmetric[:, 1], topology.residue_ids,
                      topology.index_by_id)


def _edge_stats(donor: int, acceptor: int, topology: _WaterTopology,
                oxygen: np.ndarray, hydrogens: np.ndarray,
                parents: np.ndarray, distance: float, angle: float,
                box: Optional[np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
    start, end = topology.hydrogen_offsets[donor:donor + 2]
    donor_h = hydrogens[start:end]
    donor_parent = parents[start:end]
    acceptor_oxygen = oxygen[acceptor]
    pairs, dist = _capped(donor_h, acceptor_oxygen[None, :], distance, box)
    if len(pairs) == 0:
        return np.zeros(0), np.zeros(0)
    values = _angles_deg(donor_parent[pairs[:, 0]], donor_h[pairs[:, 0]],
                         acceptor_oxygen[None, :][pairs[:, 1]], box)
    keep = (dist <= distance) & (values >= angle)
    return dist[keep], values[keep]


def _path_metrics(path: Sequence[int], topology: _WaterTopology,
                  oxygen: np.ndarray, hydrogens: np.ndarray,
                  parents: np.ndarray, distance: float, angle: float,
                  box: Optional[np.ndarray]) -> Tuple[float, float]:
    if len(path) < 2:
        return float("nan"), float("nan")
    distances, angles = [], []
    for first, second in zip(path, path[1:]):
        first_index = topology.index_by_id.get(first)
        second_index = topology.index_by_id.get(second)
        if first_index is None or second_index is None:
            continue
        for donor, acceptor in ((first_index, second_index),
                                (second_index, first_index)):
            edge_dist, edge_angle = _edge_stats(
                donor, acceptor, topology, oxygen, hydrogens, parents,
                distance, angle, box)
            distances.extend(edge_dist.tolist())
            angles.extend(edge_angle.tolist())
    if not distances:
        return float("nan"), float("nan")
    return float(min(distances)), float(np.mean(angles))


def _neighbors(adjacency: Any, node: int) -> Iterable[int]:
    if isinstance(adjacency, dict):
        return adjacency.get(node, ())
    return adjacency.neighbors(node)


def _shortest_path_union(sources: Set[int], sinks: Set[int],
                         adjacency: Any, max_waters: int) -> Tuple[int, ...]:
    """所有 ≤max_waters 最短路径上的水节点并集（不含端点）。"""
    if not sources or not sinks or max_waters < 1:
        return ()
    common = sources & sinks
    if common:
        return tuple(sorted(int(node) for node in common))
    dist_to = _bfs_to(sinks, adjacency, max_waters)
    dist_from, _, _ = _bfs_from(sources, adjacency, max_waters)
    lengths = [dist_from[node] for node in sinks if node in dist_from]
    if not lengths:
        return ()
    length = min(lengths)
    if length > max_waters:
        return ()
    infinity = float("inf")
    union = [node for node in dist_from
             if dist_from[node] + dist_to.get(node, infinity) == length + 1]
    return tuple(sorted(int(node) for node in union))


def _shortest_path(sources: Set[int], sinks: Set[int],
                   adjacency: Any, max_waters: int
                   ) -> Tuple[Optional[List[int]], int, bool, bool]:
    common = sorted(sources & sinks)
    if common and max_waters >= 1:
        count = min(len(common), MAX_PATH_COUNT)
        return [common[0]], count, len(common) > MAX_PATH_COUNT, False
    if not sources or not sinks:
        return None, 0, False, False
    if max_waters < 1:
        return None, 0, False, _source_reachable(sinks, adjacency, sources)
    dist_to = _bfs_to(sinks, adjacency, max_waters)
    candidates = [node for node in sources
                  if node in dist_to and dist_to[node] <= max_waters]
    if not candidates:
        return (None, 0, False,
                _source_reachable(sinks, adjacency, sources))
    dist_from, counts, capped_nodes = _bfs_from(
        sources, adjacency, max_waters)
    length = min(dist_to[node] for node in candidates)
    path = _canonical_path(candidates, sinks, adjacency, dist_from, dist_to,
                           length)
    if path is None:
        return None, 0, False, False
    selected = [node for node in sinks if dist_from.get(node) == length]
    total = sum(counts.get(node, 0) for node in selected)
    capped = total > MAX_PATH_COUNT or any(
        node in capped_nodes for node in selected)
    return path, min(total, MAX_PATH_COUNT), capped, False


def _bfs_from(sources: Set[int], adjacency: Any,
              max_waters: int
              ) -> Tuple[Dict[int, int], Dict[int, int], Set[int]]:
    dist = {node: 1 for node in sources}
    counts = {node: 1 for node in sources}
    capped_nodes: Set[int] = set()
    queue = deque(sorted(sources))
    while queue:
        node = queue.popleft()
        if dist[node] >= max_waters:
            continue
        for neighbor in _neighbors(adjacency, node):
            next_distance = dist[node] + 1
            if neighbor not in dist:
                dist[neighbor] = next_distance
                counts[neighbor] = counts[node]
                if node in capped_nodes:
                    capped_nodes.add(neighbor)
                queue.append(neighbor)
            elif dist[neighbor] == next_distance:
                total = counts[neighbor] + counts[node]
                if total > MAX_PATH_COUNT:
                    total = MAX_PATH_COUNT
                    capped_nodes.add(neighbor)
                if node in capped_nodes or neighbor in capped_nodes:
                    capped_nodes.add(neighbor)
                counts[neighbor] = total
    return dist, counts, capped_nodes


def _bfs_to(sinks: Set[int], adjacency: Any,
            max_depth: Optional[int] = None) -> Dict[int, int]:
    dist = {node: 1 for node in sinks}
    queue = deque(sorted(sinks))
    while queue:
        node = queue.popleft()
        if max_depth is not None and dist[node] >= max_depth:
            continue
        for neighbor in _neighbors(adjacency, node):
            if neighbor not in dist:
                dist[neighbor] = dist[node] + 1
                queue.append(neighbor)
    return dist


def _source_reachable(sinks: Set[int], adjacency: Any,
                      sources: Set[int]) -> bool:
    """任一端点在无深度限制下可被 sink 触及（用于判定截断 vs 真断链）。"""
    seen = set(sinks)
    queue = deque(sorted(sinks))
    while queue:
        node = queue.popleft()
        if node in sources:
            return True
        for neighbor in _neighbors(adjacency, node):
            if neighbor not in seen:
                seen.add(neighbor)
                queue.append(neighbor)
    return False


def _canonical_path(candidates: Sequence[int], sinks: Set[int],
                    adjacency: Any,
                    dist_from: Dict[int, int], dist_to: Dict[int, int],
                    length: int) -> Optional[List[int]]:
    starts = [node for node in candidates if dist_to[node] == length]
    if not starts:
        return None
    current = min(starts)
    path = [current]
    while current not in sinks:
        options = [neighbor for neighbor in _neighbors(adjacency, current)
                   if dist_to.get(neighbor) == dist_to.get(current, 0) - 1
                   and dist_from.get(neighbor) == dist_from.get(current, 0) + 1]
        if not options:
            return None
        current = min(options)
        path.append(current)
    return path


def _summarize(frames: Sequence[WaterChainFrame],
               max_waters: int) -> WaterChainSummary:
    total = len(frames)
    connected = [frame for frame in frames if frame.connected]
    histogram = [0] * (max_waters + 1)
    for frame in connected:
        if 0 <= frame.n_waters <= max_waters:
            histogram[frame.n_waters] += 1
    mean = (sum(frame.n_waters for frame in connected) / len(connected)
            if connected else 0.0)
    truncated = [frame for frame in frames if frame.max_waters_exceeded]
    disconnected = [frame for frame in frames
                    if not frame.connected and not frame.max_waters_exceeded]
    return WaterChainSummary(
        n_frames=total, occupancy=len(connected) / total if total else 0.0,
        disconnected_fraction=(len(disconnected) / total if total else 0.0),
        mean_n_waters=mean, n_waters_histogram=tuple(histogram),
        any_path_count_capped=any(frame.path_count_capped
                                  for frame in frames),
        truncated_fraction=(len(truncated) / total if total else 0.0),
        n_truncated=len(truncated))
