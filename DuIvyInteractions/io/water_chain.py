# -*- coding: utf-8 -*-
"""water_chain.h5 的独立 HDF5 读写（不复用 Interaction 格式）。"""

import os
import stat
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any, List, Optional, Tuple

import h5py
import numpy as np

from .. import __version__
from ..analysis.water_chain import (
    WaterChainFrame, WaterChainParticipation, WaterChainQuery,
    WaterChainResult, WaterChainSummary, participation_from_frames)
from .h5 import RunMeta, load_run_meta, save_run_group

FORMAT_VERSION = "1.0"
KIND = "water_chain"


def save_water_chain(result: WaterChainResult, path: str,
                     run: Optional[RunMeta] = None) -> None:
    """原子写出独立 water_chain.h5（不写坐标/atom index）。"""
    target = os.path.abspath(os.fspath(path))
    directory = os.path.dirname(target)
    os.makedirs(directory, exist_ok=True)
    mode = stat.S_IMODE(os.stat(target).st_mode) if os.path.exists(target) else 0o644
    fd, tmp = tempfile.mkstemp(prefix=f".{os.path.basename(target)}.",
                               suffix=".tmp", dir=directory)
    os.close(fd)
    try:
        with h5py.File(tmp, "w") as handle:
            _write_file(handle, result, run or result.run)
        os.chmod(tmp, mode)
        os.replace(tmp, target)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def _write_file(handle: h5py.File, result: WaterChainResult,
                run: Optional[RunMeta]) -> None:
    handle.attrs["format_version"] = FORMAT_VERSION
    handle.attrs["kind"] = KIND
    handle.attrs["created_at"] = result.created_at or _now()
    handle.attrs["dii_version"] = result.dii_version or __version__
    if run is not None:
        save_run_group(handle, run)
    _write_query(handle, result.query)
    _write_frames(handle, result.frames)
    _write_summary(handle, result.summary)
    rows = result.participation or participation_from_frames(result.frames)
    _write_participation(handle, rows)


def _write_query(handle: h5py.File, query: WaterChainQuery) -> None:
    group = handle.create_group("query")
    for name in ("from_selection", "to_selection", "endpoint_mode",
                 "tie_break", "algorithm_version"):
        group.attrs[name] = str(getattr(query, name))
    for name in ("hbond_distance", "hbond_angle"):
        group.attrs[name] = float(getattr(query, name))
    for name in ("max_waters", "start", "stop", "stride"):
        group.attrs[name] = int(getattr(query, name))
    _dataset(group, "from_residue_ids",
             np.asarray(query.from_residue_ids, dtype=np.int32))
    _dataset(group, "to_residue_ids",
             np.asarray(query.to_residue_ids, dtype=np.int32))


def _write_frames(handle: h5py.File, frames: List[WaterChainFrame]) -> None:
    group = handle.create_group("frames")
    offsets = [0]
    union_offsets = [0]
    flat: List[int] = []
    union_flat: List[int] = []
    for frame in frames:
        flat.extend(int(value) for value in frame.path)
        offsets.append(len(flat))
        union_flat.extend(int(value) for value in frame.path_union)
        union_offsets.append(len(union_flat))
    _dataset(group, "frame", np.array([f.frame for f in frames], dtype=np.int32))
    _dataset(group, "time", np.array([f.time for f in frames], dtype=np.float64))
    _dataset(group, "n_waters",
             np.array([f.n_waters for f in frames], dtype=np.int32))
    _dataset(group, "connected",
             np.array([f.connected for f in frames], dtype=bool))
    _dataset(group, "n_shortest_paths",
             np.array([f.n_shortest_paths for f in frames], dtype=np.int32))
    _dataset(group, "n_shortest_paths_capped",
             np.array([f.path_count_capped for f in frames], dtype=bool))
    _dataset(group, "max_waters_exceeded",
             np.array([f.max_waters_exceeded for f in frames], dtype=bool))
    _dataset(group, "path_offsets", np.array(offsets, dtype=np.int64))
    _dataset(group, "path_water_residue_ids",
             np.array(flat, dtype=np.int32))
    _dataset(group, "path_union_offsets",
             np.array(union_offsets, dtype=np.int64))
    _dataset(group, "path_union_water_residue_ids",
             np.array(union_flat, dtype=np.int32))
    _dataset(group, "path_min_hbond_distance",
             np.array([f.min_hbond_distance for f in frames], dtype=np.float32))
    _dataset(group, "path_mean_hbond_angle",
             np.array([f.mean_hbond_angle for f in frames], dtype=np.float32))


def _write_summary(handle: h5py.File, summary: WaterChainSummary) -> None:
    group = handle.create_group("summary")
    group.attrs["n_frames"] = int(summary.n_frames)
    group.attrs["occupancy"] = float(summary.occupancy)
    group.attrs["disconnected_fraction"] = float(summary.disconnected_fraction)
    group.attrs["mean_n_waters"] = float(summary.mean_n_waters)
    group.attrs["any_path_count_capped"] = bool(
        summary.any_path_count_capped)
    group.attrs["truncated_fraction"] = float(summary.truncated_fraction)
    group.attrs["n_truncated"] = int(summary.n_truncated)
    _dataset(group, "n_waters_histogram",
             np.asarray(summary.n_waters_histogram, dtype=np.int64))


def _write_participation(
        handle: h5py.File,
        rows: Tuple[WaterChainParticipation, ...]) -> None:
    group = handle.create_group("participation")
    _dataset(group, "residue_id",
             np.array([row.residue_id for row in rows], dtype=np.int32))
    _dataset(group, "frames",
             np.array([row.frames for row in rows], dtype=np.int32))
    _dataset(group, "fraction",
             np.array([row.fraction for row in rows], dtype=np.float64))
    _dataset(group, "max_run",
             np.array([row.max_run for row in rows], dtype=np.int32))


def _dataset(group: h5py.Group, name: str, values: np.ndarray) -> None:
    group.create_dataset(name, data=values, compression="gzip")


def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def load_water_chain(path: str) -> WaterChainResult:
    """读回 water_chain.h5；校验 kind/format。"""
    with h5py.File(os.fspath(path), "r") as handle:
        kind, version = handle.attrs.get("kind"), handle.attrs.get("format_version")
        if kind != KIND or version != FORMAT_VERSION:
            raise ValueError(f"not a water_chain v{FORMAT_VERSION} file: {path}")
        frames = _read_frames(handle["frames"])
        participation = _read_participation(handle, frames)
        result = WaterChainResult(
            query=_read_query(handle["query"]),
            frames=frames,
            summary=_read_summary(handle["summary"]),
            created_at=str(handle.attrs.get("created_at", "")),
            dii_version=str(handle.attrs.get("dii_version", "")),
            participation=participation)
    return WaterChainResult(
        query=result.query, frames=result.frames, summary=result.summary,
        created_at=result.created_at, dii_version=result.dii_version,
        run=load_run_meta(os.fspath(path)),
        participation=result.participation)


def _read_query(group: h5py.Group) -> WaterChainQuery:
    return WaterChainQuery(
        from_selection=str(group.attrs.get("from_selection", "")),
        to_selection=str(group.attrs.get("to_selection", "")),
        endpoint_mode=str(group.attrs.get("endpoint_mode", "contact")),
        hbond_distance=float(group.attrs.get("hbond_distance", 2.5)),
        hbond_angle=float(group.attrs.get("hbond_angle", 120.0)),
        max_waters=int(group.attrs.get("max_waters", 8)),
        start=int(group.attrs.get("start", 0)),
        stop=int(group.attrs.get("stop", 0)),
        stride=int(group.attrs.get("stride", 1)),
        tie_break=str(group.attrs.get("tie_break", "lexicographic_residue_id")),
        algorithm_version=str(group.attrs.get("algorithm_version", "1.0")),
        from_residue_ids=tuple(int(value) for value in
                               group["from_residue_ids"][:]),
        to_residue_ids=tuple(int(value) for value in
                             group["to_residue_ids"][:]))


def _read_frames(group: h5py.Group) -> tuple:
    offsets = group["path_offsets"][:]
    flat = group["path_water_residue_ids"][:]
    has_union = ("path_union_offsets" in group
                 and "path_union_water_residue_ids" in group)
    if has_union:
        union_offsets = group["path_union_offsets"][:]
        union_flat = group["path_union_water_residue_ids"][:]
    frames = []
    for index in range(len(group["frame"])):
        start, end = int(offsets[index]), int(offsets[index + 1])
        path = tuple(int(value) for value in flat[start:end])
        if has_union:
            union_start = int(union_offsets[index])
            union_end = int(union_offsets[index + 1])
            path_union = tuple(int(value)
                               for value in union_flat[union_start:union_end])
        else:
            path_union = path
        frames.append(WaterChainFrame(
            frame=int(group["frame"][index]),
            time=float(group["time"][index]),
            n_waters=int(group["n_waters"][index]),
            connected=bool(group["connected"][index]),
            n_shortest_paths=int(group["n_shortest_paths"][index]),
            path=path,
            min_hbond_distance=float(group["path_min_hbond_distance"][index]),
            mean_hbond_angle=float(group["path_mean_hbond_angle"][index]),
            path_count_capped=bool(
                group["n_shortest_paths_capped"][index]),
            max_waters_exceeded=bool(
                group["max_waters_exceeded"][index]),
            path_union=path_union))
    return tuple(frames)


def _read_participation(handle: h5py.File, frames: tuple
                       ) -> Tuple[WaterChainParticipation, ...]:
    if "participation" not in handle:
        return participation_from_frames(frames)
    group = handle["participation"]
    return tuple(
        WaterChainParticipation(
            residue_id=int(group["residue_id"][index]),
            frames=int(group["frames"][index]),
            fraction=float(group["fraction"][index]),
            max_run=int(group["max_run"][index]))
        for index in range(len(group["residue_id"])))


def _read_summary(group: h5py.Group) -> WaterChainSummary:
    return WaterChainSummary(
        n_frames=int(group.attrs.get("n_frames", 0)),
        occupancy=float(group.attrs.get("occupancy", 0.0)),
        disconnected_fraction=float(group.attrs.get("disconnected_fraction", 0.0)),
        mean_n_waters=float(group.attrs.get("mean_n_waters", 0.0)),
        n_waters_histogram=tuple(int(value)
                                 for value in group["n_waters_histogram"][:]),
        any_path_count_capped=bool(
            group.attrs.get("any_path_count_capped", False)),
        truncated_fraction=float(group.attrs.get("truncated_fraction", 0.0)),
        n_truncated=int(group.attrs.get("n_truncated", 0)))
