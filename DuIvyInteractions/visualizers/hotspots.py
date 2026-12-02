# -*- coding: utf-8 -*-
"""残基热点聚合与图表分段（从 data.py 拆出的纯函数模块）。"""

from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from ..core.datas import Group, Interaction
from .data import (
    DISTANCE_METRIC, DISTANCE_METRIC_BY_TYPE, METAL_COORDINATION_TYPE,
    METAL_GROUP_TYPE, WATER_GROUP_TYPE,
)


def residue_hotspots(items: Sequence[Tuple[str, str, Interaction]],
                     type_filter: Optional[str] = None,
                     include_water: bool = False) -> List[Dict[str, Any]]:
    """残基热点表：把相互作用对聚合到残基维度的数据行列表。

    残基身份严格取自 h5 的 residue_id/residue_name（不做 PDB 映射，label 为名字+编号）。
    occupancy 分母为被选中 Interaction 的最大帧数；frames_active 为跨对、跨
    interaction_type 的帧并集；types 明细以 interaction_type 为键。
    avg_distance 的指标按类型映射（水桥 dist_d_ow，其余 distance）。
    molecule 取该残基自身基团的 h5 molecule（多个值取字典序最小）；group_types
    为该残基自身基团的 group_type 去重排序；dominant_type 为 types 按
    (frames, pairs, type) 升序排序后的最后一个类型名。
    """
    selected = _hotspot_items(items, type_filter)
    n_frames = max((it.n_frames for _, _, it in selected), default=0)
    accumulator: Dict[Tuple[int, str], Dict[str, Any]] = {}
    for _, _, interaction in selected:
        for pair_idx in range(interaction.n_pairs):
            _add_pair_votes(accumulator, interaction, pair_idx,
                            include_water, n_frames)
    return _finalize_hotspots(accumulator, n_frames)


def _hotspot_items(items: Sequence[Tuple[str, str, Interaction]],
                   type_filter: Optional[str]
                   ) -> List[Tuple[str, str, Interaction]]:
    """按显示名过滤后的 items（type_filter 为 None 时全部保留）。"""
    if type_filter is None:
        return list(items)
    return [item for item in items if item[0] == type_filter]


def _group_key(group: Group) -> Tuple[int, str]:
    """残基身份键 (residue_id, residue_name)（严格取自 h5 原值）。"""
    return int(group.residue_id), str(group.residue_name)


def _pair_groups(pair: Sequence[Group], include_water: bool) -> List[Group]:
    """一对基团中参与聚合的基团（可排除桥接水）。"""
    return [group for group in pair
            if include_water or group.group_type != WATER_GROUP_TYPE]


def _residue_accumulator() -> Dict[str, Any]:
    """单个残基的累计容器。"""
    return {"frames": np.zeros(0, dtype=bool), "n_pairs": 0,
            "partners": set(), "types": {}, "dist_sum": 0.0, "dist_count": 0,
            "molecules": set(), "group_types": set()}


def _pad_frames(frames: Optional[np.ndarray], n_frames: int) -> np.ndarray:
    """布尔帧数组对齐到 n_frames（None 或偏短补 False，偏长截断）。"""
    padded = np.zeros(n_frames, dtype=bool)
    if frames is not None:
        size = min(frames.size, n_frames)
        padded[:size] = np.asarray(frames, dtype=bool)[:size]
    return padded


def _pair_distances(interaction: Interaction, pair_idx: int,
                    n_frames: int) -> np.ndarray:
    """一个基团对的逐帧距离（指标缺失或与 existence 形状不符时全 NaN）。"""
    values = np.full(n_frames, np.nan, dtype=float)
    array = _distance_array(interaction)
    if array is None:
        return values
    array = np.asarray(array, dtype=float)
    if array.shape != np.shape(interaction.existence):
        return values
    row = array[pair_idx]
    size = min(row.size, n_frames)
    values[:size] = row[:size]
    return values


def _distance_metric(interaction_type: str) -> str:
    """该类型用于热点平均距离的指标名（无类型映射时用 distance）。"""
    return DISTANCE_METRIC_BY_TYPE.get(interaction_type, DISTANCE_METRIC)


def _distance_array(interaction: Interaction) -> Optional[np.ndarray]:
    """该相互作用的距离指标数组（映射指标缺失时回落 distance）。"""
    name = _distance_metric(interaction.interaction_type)
    if name in interaction.metrics:
        return interaction.metrics[name]
    return interaction.metrics.get(DISTANCE_METRIC)


def _add_pair_votes(accumulator: Dict[Tuple[int, str], Dict[str, Any]],
                    interaction: Interaction, pair_idx: int,
                    include_water: bool, n_frames: int) -> None:
    """把一对基团的活跃帧、伙伴、类型与距离投票累加进它涉及的每个残基。"""
    groups = _pair_groups(interaction.groups[pair_idx], include_water)
    existence = _pad_frames(np.asarray(interaction.existence[pair_idx]), n_frames)
    distances = _pair_distances(interaction, pair_idx, n_frames)
    for key in dict.fromkeys(_group_key(group) for group in groups):
        record = accumulator.setdefault(key, _residue_accumulator())
        _vote_residue(record, key, groups, interaction.interaction_type,
                      existence, distances)


def _vote_residue(record: Dict[str, Any], key: Tuple[int, str],
                  groups: Sequence[Group], type_name: str,
                  existence: np.ndarray, distances: np.ndarray) -> None:
    """把一次基团对命中并入单残基累计容器（帧取并集，不求和）。"""
    record["frames"] = _pad_frames(record["frames"], existence.size) | existence
    record["n_pairs"] += 1
    record["partners"].update(_group_key(group) for group in groups
                              if _group_key(group) != key)
    _vote_group_meta(record, key, groups)
    _vote_type(record, type_name, existence)
    _vote_distance(record, existence, distances)


def _vote_group_meta(record: Dict[str, Any], key: Tuple[int, str],
                     groups: Sequence[Group]) -> None:
    """记录该残基自身基团的 molecule 与 group_type。"""
    for group in groups:
        if _group_key(group) == key:
            record["molecules"].add(str(group.molecule))
            record["group_types"].add(str(group.group_type))


def _vote_type(record: Dict[str, Any], type_name: str,
               existence: np.ndarray) -> None:
    """记录一次 interaction_type 命中（帧并集与对数）。"""
    entry = record["types"].get(type_name, {"frames": None, "pairs": 0})
    record["types"][type_name] = {
        "frames": _pad_frames(entry["frames"], existence.size) | existence,
        "pairs": entry["pairs"] + 1}


def _vote_distance(record: Dict[str, Any], existence: np.ndarray,
                   distances: np.ndarray) -> None:
    """累加活跃帧上的距离取值与有效值个数。"""
    active = distances[existence]
    record["dist_sum"] += float(np.nansum(active))
    record["dist_count"] += int(np.isfinite(active).sum())


def _finalize_hotspot(key: Tuple[int, str], record: Dict[str, Any],
                      n_frames: int) -> Dict[str, Any]:
    """单个残基的对外输出行。"""
    residue_id, residue_name = key
    frames_active = int(record["frames"].sum())
    types = [_hotspot_type_entry(name, entry, n_frames)
             for name, entry in sorted(record["types"].items())]
    return {"residue_id": residue_id, "residue_name": residue_name,
            "label": f"{residue_name}{residue_id}",
            "molecule": min(record["molecules"]) if record["molecules"] else "",
            "group_types": sorted(record["group_types"]),
            "occupancy": _hotspot_ratio(frames_active, n_frames),
            "frames_active": frames_active, "n_pairs": record["n_pairs"],
            "n_partners": len(record["partners"]), "n_types": len(types),
            "types": types, "dominant_type": _dominant_type(types),
            "avg_distance": _hotspot_distance(record)}


def _hotspot_type_entry(type_name: str, entry: Dict[str, Any],
                        n_frames: int) -> Dict[str, Any]:
    """单个 interaction_type 的明细行。"""
    frames = int(entry["frames"].sum())
    return {"type": type_name, "frames": frames,
            "occupancy": _hotspot_ratio(frames, n_frames),
            "pairs": entry["pairs"]}


def _dominant_type(types: Sequence[Dict[str, Any]]) -> Optional[str]:
    """主导类型：按 (frames, pairs, type) 升序排序后的最后一条（无类型返回 None）。"""
    if not types:
        return None
    return sorted(types, key=_dominant_key)[-1]["type"]


def _dominant_key(entry: Dict[str, Any]) -> Tuple[int, int, str]:
    """主导类型排序键：帧并集、对数、类型名。"""
    return entry["frames"], entry["pairs"], entry["type"]


def _hotspot_ratio(count: int, n_frames: int) -> float:
    """占比（帧数为 0 时返回 0.0）。"""
    return float(count) / float(n_frames) if n_frames else 0.0


def _hotspot_distance(record: Dict[str, Any]) -> Optional[float]:
    """活跃帧 distance 均值（无有效值返回 None）。"""
    if not record["dist_count"]:
        return None
    return record["dist_sum"] / record["dist_count"]


def _finalize_hotspots(accumulator: Dict[Tuple[int, str], Dict[str, Any]],
                       n_frames: int) -> List[Dict[str, Any]]:
    """全部残基输出行（按 occupancy 降序、n_pairs 降序、residue_id 升序）。"""
    rows = [_finalize_hotspot(key, record, n_frames)
            for key, record in accumulator.items()]
    return sorted(rows, key=_hotspot_sort_key)


def _hotspot_sort_key(row: Dict[str, Any]) -> Tuple[float, int, int, str]:
    """排序键：occupancy 降序、n_pairs 降序、residue_id 升序、residue_name 升序。"""
    return (-row["occupancy"], -row["n_pairs"], row["residue_id"],
            row["residue_name"])


def hotspot_segments(rows: Sequence[Dict[str, Any]],
                     exclude_unused: bool = True) -> List[Dict[str, Any]]:
    """把热点行按 h5 molecule 分组为图表分段（残基分布柱状图的数据）。

    exclude_unused=True 时丢弃 occupancy <= 0 的行；group_type 含 metal 但
    types 里没有 metal_coordination 的离子行始终丢弃。
    段内按 residue_id 升序；段间按段内最小 residue_id 升序（并列按 molecule 升序）。
    """
    kept = [row for row in rows if _segment_keep(row, exclude_unused)]
    segments = [_segment(molecule, group)
                for molecule, group in _molecule_groups(kept)]
    return sorted(segments, key=_segment_sort_key)


def _molecule_groups(rows: Sequence[Dict[str, Any]]
                     ) -> List[Tuple[str, List[Dict[str, Any]]]]:
    """按 molecule 聚合残基行（保持首次出现顺序）。"""
    grouped: Dict[str, List[Dict[str, Any]]] = {}
    for row in rows:
        grouped.setdefault(row["molecule"], []).append(row)
    return list(grouped.items())


def _segment_keep(row: Dict[str, Any], exclude_unused: bool) -> bool:
    """该残基行是否进入分段（零占用与未参与金属配位的离子被丢弃）。"""
    if exclude_unused and row["occupancy"] <= 0:
        return False
    return not _unused_ion(row)


def _unused_ion(row: Dict[str, Any]) -> bool:
    """金属基团但未参与 metal_coordination 的残基行。"""
    if METAL_GROUP_TYPE not in row["group_types"]:
        return False
    return METAL_COORDINATION_TYPE not in {entry["type"] for entry in row["types"]}


def _segment(molecule: str, rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """一个 molecule 段：段内按 residue_id 升序，附残基数与最大占有率。"""
    residues = sorted(rows, key=lambda row: row["residue_id"])
    return {"molecule": molecule, "n_residues": len(residues),
            "max_occupancy": max(row["occupancy"] for row in residues),
            "residues": residues}


def _segment_sort_key(segment: Dict[str, Any]) -> Tuple[int, str]:
    """段排序键：段内最小 residue_id 升序、molecule 升序。"""
    return segment["residues"][0]["residue_id"], segment["molecule"]
