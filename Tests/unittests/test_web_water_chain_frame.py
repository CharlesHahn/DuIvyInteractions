# -*- coding: utf-8 -*-
"""water-chain 逐帧 PBC overlay CIF 与结果帧端点。"""

from collections import OrderedDict

import MDAnalysis as mda
import numpy as np
from fastapi.testclient import TestClient

from DuIvyInteractions.analysis.water_chain import (
    WaterChainFrame, WaterChainQuery, WaterChainResult, WaterChainSummary)
from DuIvyInteractions.io.h5 import RunMeta
from DuIvyInteractions.io.water_chain import save_water_chain
from DuIvyInteractions.web import app as web_app


def _universe():
    positions = np.array([
        [0.0, 0.0, 0.0],          # from C
        [5.0, 0.0, 0.0],          # to C
        [9.8, 0.0, 0.0], [9.9, 0.0, 0.0], [9.8, 1.0, 0.0],
        [1.0, 0.0, 0.0], [1.1, 0.0, 0.0], [1.0, 1.0, 0.0]])
    universe = mda.Universe.empty(
        8, n_residues=4,
        atom_resindex=[0, 1, 2, 2, 2, 3, 3, 3], trajectory=True)
    universe.add_TopologyAttr("name",
                              ["C", "C", "OW", "HW1", "HW2",
                               "OW", "HW1", "HW2"])
    universe.add_TopologyAttr("element",
                              ["C", "C", "O", "H", "H", "O", "H", "H"])
    universe.add_TopologyAttr("resname", ["LIG", "LIG", "SOL", "SOL"])
    universe.add_TopologyAttr("resid", [1, 2, 3, 4])
    universe.atoms.positions = positions
    universe.dimensions = [10.0, 10.0, 10.0, 90.0, 90.0, 90.0]
    return universe


def _frame(path=(2, 3), union=(2, 3)):
    return WaterChainFrame(
        frame=0, time=0.0, n_waters=len(path), connected=True,
        n_shortest_paths=1, path=path, min_hbond_distance=1.9,
        mean_hbond_angle=150.0, path_union=union)


def _h5(tmp_path, path=(2, 3), union=(2, 3)):
    root = tmp_path / "root"
    root.mkdir(exist_ok=True)
    (root / "md.tpr").write_text("tpr", encoding="utf-8")
    (root / "md.xtc").write_text("xtc", encoding="utf-8")
    h5 = root / "water_chain.h5"
    query = WaterChainQuery(
        from_selection="resid 1", to_selection="resid 2",
        endpoint_mode="hbond", hbond_distance=2.5, hbond_angle=120.0,
        max_waters=8, start=0, stop=1, stride=1,
        tie_break="lexicographic_residue_id", algorithm_version="1.0",
        from_residue_ids=(0,), to_residue_ids=(1,))
    summary = WaterChainSummary(
        n_frames=1, occupancy=1.0, disconnected_fraction=0.0,
        mean_n_waters=2.0, n_waters_histogram=(0, 0, 1, 0, 0, 0, 0, 0, 0),
        any_path_count_capped=False, truncated_fraction=0.0, n_truncated=0)
    run = RunMeta(
        topology=str(root / "md.tpr"), trajectory=str(root / "md.xtc"),
        output=str(h5), ff="", strategy="water_chain",
        select=("resid 1", "resid 2"), argv=("dii", "water-chain"),
        cwd=str(root), created_at="2026-01-01T00:00:00+00:00",
        dii_version="0.2.0")
    save_water_chain(
        WaterChainResult(query=query, frames=(_frame(path, union),),
                         summary=summary), str(h5), run=run)
    return root, h5


def _patch_universe(monkeypatch, universe):
    monkeypatch.setattr(web_app, "_open_water_chain_result_universe",
                        lambda top, traj: universe)
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda value: {0: "A", 1: "A", 2: "W", 3: "W"})
    monkeypatch.setattr(web_app, "cached_classes",
                        lambda value: {0: "non-polymer", 1: "non-polymer",
                                       2: "water", 3: "water"})


def _rows(text):
    columns = [line.split()[0] for line in text.splitlines()
               if line.startswith("_atom_site.")]
    rows = [line.split() for line in text.splitlines()
            if line.startswith("ATOM ")]
    return columns, rows


def _value(row, columns, name):
    return row[columns.index(name)]


def test_frame_cif_contains_endpoint_and_water_only(tmp_path, monkeypatch):
    root, h5 = _h5(tmp_path)
    client = TestClient(web_app.create_app(root=str(root)))
    universe = _universe()
    _patch_universe(monkeypatch, universe)
    loaded = client.post("/api/water-chain/load", json={"h5": str(h5)})
    assert loaded.status_code == 200
    task = loaded.json()["task"]
    response = client.get(
        f"/api/water-chain/frame/{task}/0?mode=canonical")
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("chemical/x-mmcif")
    text = response.text
    assert "ATOM " in text
    columns, rows = _rows(text)
    comps = {_value(row, columns, "_atom_site.label_comp_id")
             for row in rows}
    assert comps == {"LIG", "SOL"}
    assert len(rows) == 8  # 2 endpoint C + 2 waters x 3 atoms
    water_o = [row for row in rows
               if _value(row, columns, "_atom_site.label_comp_id") == "SOL"
               and _value(row, columns, "_atom_site.label_atom_id") == "OW"]
    assert len(water_o) == 2
    coords = [np.array([float(_value(row, columns, col))
                        for col in ("_atom_site.Cartn_x",
                                    "_atom_site.Cartn_y",
                                    "_atom_site.Cartn_z")])
              for row in water_o]
    assert np.linalg.norm(coords[1] - coords[0]) < 2.0
    assert _value(water_o[0], columns, "_atom_site.label_seq_id") == "3"


def test_frame_cif_mode_union_differs_from_canonical(tmp_path, monkeypatch):
    universe = _universe()
    query = {"from_residue_ids": [0], "to_residue_ids": [1]}
    frame = {"frame": 0, "path": [2], "path_union": [2, 3]}
    canonical = web_app._build_water_chain_frame_cif(
        universe, query, frame, "canonical")
    union = web_app._build_water_chain_frame_cif(
        universe, query, frame, "union")
    assert canonical.count("ATOM ") == 5   # endpoints + water 2
    assert union.count("ATOM ") == 8       # endpoints + waters 2/3


def test_frame_cif_bad_task_index_and_mode(tmp_path, monkeypatch):
    root, h5 = _h5(tmp_path)
    client = TestClient(web_app.create_app(root=str(root)))
    _patch_universe(monkeypatch, _universe())
    assert client.get(
        "/api/water-chain/frame/missing/0").status_code == 404
    task = client.post("/api/water-chain/load",
                       json={"h5": str(h5)}).json()["task"]
    assert client.get(
        f"/api/water-chain/frame/{task}/5").status_code == 404
    assert client.get(
        f"/api/water-chain/frame/{task}/0?mode=nope").status_code == 400


def test_frame_cif_cache_is_lru_eight(monkeypatch):
    universe = _universe()
    task = {"id": "task", "topology": "t", "trajectory": "x",
            "payload": {"query": {"from_residue_ids": [0],
                                  "to_residue_ids": [1]},
                        "frames": [{"frame": 0, "path": [2],
                                    "path_union": [2, 3]}
                                   for _ in range(9)]}}
    state = {}
    monkeypatch.setattr(web_app, "_open_water_chain_result_universe",
                        lambda top, traj: universe)
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda value: {0: "A", 1: "A", 2: "W", 3: "W"})
    monkeypatch.setattr(web_app, "cached_classes",
                        lambda value: {0: "non-polymer", 1: "non-polymer",
                                       2: "water", 3: "water"})
    for index in range(9):
        web_app._water_chain_frame_cif(state, task, index, "canonical")
    assert len(state["water_chain_frame_cifs"]) == 8
    assert ("task", 0, "canonical") not in state["water_chain_frame_cifs"]


def test_frame_cif_unfinished_task_is_409():
    state = {"water_chain_tasks": OrderedDict({
        "t": {"state": "running"}}),
        "water_chain_tasks_lock": web_app.threading.RLock()}
    response = web_app._water_chain_done_task(state, "t")
    assert response.status_code == 409
