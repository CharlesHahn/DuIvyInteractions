# -*- coding: utf-8 -*-
"""水链 Web 后端：页面 context、参数校验、JSON API、h5 下载。"""

import dataclasses
import re
import tempfile

import h5py
import threading
import time
from collections import OrderedDict
from pathlib import Path
from types import SimpleNamespace

import pytest
from fastapi.testclient import TestClient

from DuIvyInteractions.analysis.water_chain import (
    WaterChainFrame, WaterChainParticipation, WaterChainQuery,
    WaterChainResult, WaterChainSummary, participation_from_frames)
from DuIvyInteractions.web import app as web_app
from DuIvyInteractions.web import picker
from DuIvyInteractions.io.h5 import RunMeta, load_run_meta
from DuIvyInteractions.io.water_chain import save_water_chain


def _result():
    query = WaterChainQuery(
        from_selection="resid 1", to_selection="resid 2",
        endpoint_mode="hbond", hbond_distance=2.5, hbond_angle=120.0,
        max_waters=8, start=0, stop=2, stride=1,
        tie_break="lexicographic_residue_id", algorithm_version="1.0",
        from_residue_ids=(0,), to_residue_ids=(1,))
    frame = WaterChainFrame(
        frame=0, time=0.0, n_waters=2, connected=True,
        n_shortest_paths=1, path=(10, 11), min_hbond_distance=1.9,
        mean_hbond_angle=150.0, path_union=(10, 11))
    summary = WaterChainSummary(
        n_frames=1, occupancy=1.0, disconnected_fraction=0.0,
        mean_n_waters=2.0, n_waters_histogram=(0, 0, 1, 0, 0, 0, 0, 0, 0),
        any_path_count_capped=False, truncated_fraction=0.0, n_truncated=0)
    return WaterChainResult(query=query, frames=(frame,), summary=summary)


def _client(tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    (root / "md.tpr").write_text("fake tpr", encoding="utf-8")
    (root / "md.xtc").write_text("fake xtc", encoding="utf-8")
    return TestClient(web_app.create_app(root=str(root))), root


def _payload(root, **overrides):
    payload = {
        "topology": str(root / "md.tpr"),
        "trajectory": str(root / "md.xtc"),
        "from_selection": "resid 1", "to_selection": "resid 2",
        "max_waters": 8, "start": 0, "stop": 2, "stride": 1}
    payload.update(overrides)
    return payload


class _FakeUniverse:
    def __init__(self):
        self.trajectory = [None, None]
        self.residues = [SimpleNamespace(resname="SOL", resid=index + 1)
                         for index in range(12)]
        self.atoms = SimpleNamespace(residues=self.residues)


def _wait_task(client, task_id, timeout=3.0):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        data = client.get(f"/api/water-chain/status/{task_id}").json()
        if data["state"] != "running":
            return data
        time.sleep(0.005)
    raise AssertionError("water-chain task did not finish")


def test_water_chain_page_context_and_navigation(tmp_path):
    client, root = _client(tmp_path)
    response = client.get("/water-chain")
    assert response.status_code == 200
    state = {"sources": [], "batch_items": {}, "items": [],
             "structure": None, "structures": OrderedDict(),
             "browse_mode": "picker", "root": str(root)}
    context = web_app._water_chain_context(state)
    assert context["title"] == "water chain"
    assert context["max_frames"] == 0
    assert context["current_topology"] == ""
    assert context["current_trajectory"] == ""
    assert context["browse_mode"] == "picker"
    assert context["root"] == str(root)
    for key in ("types", "batches", "recent"):
        assert key in context
    state["structure"] = {"topology": "t.tpr", "trajectory": "t.xtc"}
    context = web_app._water_chain_context(state)
    assert context["current_topology"] == "t.tpr"
    assert context["current_trajectory"] == "t.xtc"
    state["structure"] = None
    state["structures"] = OrderedDict(
        [("s", {"topology": "r.tpr", "trajectory": "r.xtc"})])
    context = web_app._water_chain_context(state)
    assert context["current_topology"] == "r.tpr"
    assert context["current_trajectory"] == "r.xtc"


def test_post_water_chain_success_and_download(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    seen = {}

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        seen.update({"from": from_selection, "to": to_selection, **kwargs})
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    response = client.post("/api/water-chain", json=_payload(root))
    assert response.status_code == 200
    submitted = response.json()
    assert submitted["ok"] is True and submitted["state"] == "running"
    assert submitted["task"]
    data = _wait_task(client, submitted["task"])
    assert data["state"] == "done"
    assert data["query"]["from_selection"] == "resid 1"
    assert data["summary"]["n_frames"] == 1
    assert data["summary"]["n_waters_histogram"][2] == 1
    assert data["frames"][0]["path"] == [10, 11]
    assert data["frames"][0]["max_waters_exceeded"] is False
    assert data["frames"][0]["path_union"] == [10, 11]
    assert data["frame_paths_union"] == {
        "0": ["chain A and resi 11", "chain A and resi 12"]}
    assert data["from_selectors"] == ["chain A and resi 1"]
    assert data["to_selectors"] == ["chain A and resi 2"]
    assert data["frame_paths"] == {
        "0": ["chain A and resi 11", "chain A and resi 12"]}
    assert data["water_participation"] == [
        {"residue_id": 10, "selector": "chain A and resi 11",
         "label": "SOL11", "frames": 1, "fraction": 1.0, "max_run": 1},
        {"residue_id": 11, "selector": "chain A and resi 12",
         "label": "SOL12", "frames": 1, "fraction": 1.0, "max_run": 1}]
    assert data["download"].startswith("/download/water-chain/")
    assert data["error"] is None
    output = Path(data["output_path"])
    assert output.exists()
    assert output.name == "water_chain.h5"
    assert output.parent.parent == Path(tempfile.gettempdir())
    assert output.parent.name.startswith("dii-water-chain-")
    assert seen["max_waters"] == 8 and seen["start"] == 0
    assert seen["endpoint_mode"] == "hbond"
    assert data["query"]["endpoint_mode"] == "hbond"
    download = client.get(data["download"])
    assert download.status_code == 200
    assert download.content.startswith(b"\x89HDF\r\n\x1a\n")
    assert "attachment" in download.headers["content-disposition"]
    assert "water_chain.h5" in download.headers["content-disposition"]


def test_post_missing_field_is_friendly_400(tmp_path):
    client, root = _client(tmp_path)
    payload = _payload(root)
    payload.pop("from_selection")
    response = client.post("/api/water-chain", json=payload)
    assert response.status_code == 400
    assert "from_selection" in response.json()["error"]


def test_large_frame_window_is_not_rejected(tmp_path):
    client, root = _client(tmp_path)
    payload = _payload(root, start=0, stop=201, stride=200)
    params = web_app._water_chain_params(payload)
    assert params["stop"] == 201 and params["stride"] == 200
    huge = _payload(root, start=0, stop=100000, stride=50000)
    web_app._water_chain_params(huge)


def test_post_invalid_integer_and_range(tmp_path):
    client, root = _client(tmp_path)
    response = client.post("/api/water-chain",
                           json=_payload(root, max_waters=1.5))
    assert response.status_code == 422
    response = client.post("/api/water-chain",
                           json=_payload(root, start=5, stop=5))
    assert response.status_code == 422


def test_post_path_outside_root_is_400(tmp_path):
    client, root = _client(tmp_path)
    response = client.post("/api/water-chain",
                           json=_payload(root, topology="/etc/passwd"))
    assert response.status_code == 400
    assert response.json()["error"]


def test_post_invalid_json_is_400(tmp_path):
    client, _ = _client(tmp_path)
    response = client.post("/api/water-chain", content=b"{not json",
                           headers={"content-type": "application/json"})
    assert response.status_code == 400
    assert response.json()["error"] == "invalid JSON body"


def test_download_unknown_token_is_404(tmp_path):
    client, _ = _client(tmp_path)
    response = client.get("/download/water-chain/not-a-token")
    assert response.status_code == 404
    assert response.json()["error"] == "download not found"


def test_download_token_lru_is_bounded(tmp_path):
    state = {}
    for index in range(10):
        web_app._water_chain_remember(state, f"/tmp/wc-{index}.h5")
    assert len(state["water_chain_downloads"]) == 8


def test_page_passes_required_context_to_template(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    captured = {}

    def fake_template(request, name, context, **kwargs):
        captured.update({"name": name, "context": context})
        return web_app.HTMLResponse("ok")

    monkeypatch.setattr(web_app.TEMPLATES, "TemplateResponse", fake_template)
    response = client.get("/water-chain")
    assert response.status_code == 200
    assert captured["name"] == "water_chain.html"
    context = captured["context"]
    assert context["title"] == "water chain"
    assert context["max_frames"] == 0
    assert context["current_topology"] == ""
    assert "types" in context and "root" in context


def test_frame_limit_counts_sampled_frames_not_span(tmp_path):
    client, root = _client(tmp_path)
    payload = _payload(root, start=0, stop=201, stride=200)
    params = web_app._water_chain_params(payload)
    assert params["stop"] == 201 and params["stride"] == 200
    assert len(range(params["start"], params["stop"], params["stride"])) == 2


@pytest.mark.parametrize(("start", "stop", "stride"), [
    (0, 0, 1), (0, -1, 1), (5, 5, 1), (0, 10, 0)])
def test_invalid_frame_ranges_are_422(tmp_path, start, stop, stride):
    client, root = _client(tmp_path)
    response = client.post("/api/water-chain",
                           json=_payload(root, start=start, stop=stop,
                                         stride=stride))
    assert response.status_code == 422
    assert "invalid frame range" in response.json()["error"]


def test_task_progress_callback_receives_done_total(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    calls = []

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        progress = kwargs["progress"]
        calls.append((1, 2))
        progress(1, 2)
        calls.append((2, 2))
        progress(2, 2)
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    data = _wait_task(client, task)
    assert calls == [(1, 2), (2, 2)]
    assert data["state"] == "done"


def test_task_failure_is_reported(tmp_path, monkeypatch):
    client, root = _client(tmp_path)

    def fake_analyze(*args, **kwargs):
        raise ValueError("boom")

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: object())
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "failed"
    assert "boom" in data["error"]
    assert data["download"] is None
    assert "summary" not in data and "frames" not in data


def test_task_status_unknown_is_404(tmp_path):
    client, _ = _client(tmp_path)
    response = client.get("/api/water-chain/status/missing")
    assert response.status_code == 404
    assert response.json()["error"] == "task not found"


def test_task_lru_evicts_completed_but_not_running(tmp_path):
    state = {"water_chain_tasks": OrderedDict(),
             "water_chain_tasks_lock": web_app.threading.RLock()}
    ids = [web_app._water_chain_create_task(state) for _ in range(9)]
    for task_id in ids:
        web_app._water_chain_update_task(state, task_id, state="done")
    running = web_app._water_chain_create_task(state)
    assert len(state["water_chain_tasks"]) == 8
    assert running in state["water_chain_tasks"]
    assert state["water_chain_tasks"][running]["state"] == "running"


def test_analysis_progress_callback_reports_each_frame():
    import numpy as np
    import MDAnalysis as mda
    from DuIvyInteractions.analysis.water_chain import analyze_water_chain

    positions = np.array([[-3.0, 0.0, 0.0], [3.0, 0.0, 0.0],
                          [0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                          [0.0, 1.0, 0.0]])
    universe = mda.Universe.empty(5, n_residues=3,
                                  atom_resindex=[0, 1, 2, 2, 2],
                                  trajectory=True)
    universe.add_TopologyAttr("name", ["C", "C", "OW", "HW1", "HW2"])
    universe.add_TopologyAttr("element", ["C", "C", "O", "H", "H"])
    universe.add_TopologyAttr("resname", ["LIG", "LIG", "SOL"])
    universe.add_TopologyAttr("resid", [1, 2, 3])
    universe.atoms.positions = positions
    calls = []
    result = analyze_water_chain(
        universe, "resid 1", "resid 2", start=0, stop=1, stride=1,
        max_waters=8, progress=lambda done, total: calls.append((done, total)))
    assert result.frames[0].n_waters == 1
    assert calls == [(1, 1)]


def test_result_3d_topology_and_trajectory_endpoints(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    calls = {"open": 0, "cif": 0}

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})

    def fake_open(top, traj):
        calls["open"] += 1
        return _FakeUniverse()

    def fake_cif(universe):
        calls["cif"] += 1
        return "data_full\n"

    monkeypatch.setattr(web_app, "_open_water_chain_result_universe", fake_open)
    monkeypatch.setattr(web_app, "cached_cif", fake_cif)
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    _wait_task(client, task)
    topology = client.get(
        f"/api/water-chain/result/{task}/topology",
        headers={"Accept-Encoding": "identity"})
    assert topology.status_code == 200
    assert topology.text == "data_full\n"
    assert topology.headers["content-type"].startswith(
        "chemical/x-mmcif")
    assert topology.headers["cache-control"] == (
        "private, max-age=31536000, immutable")
    assert calls == {"open": 1, "cif": 1}
    client.get(f"/api/water-chain/result/{task}/topology",
               headers={"Accept-Encoding": "identity"})
    assert calls == {"open": 1, "cif": 1}
    trajectory = client.get(
        f"/api/water-chain/result/{task}/trajectory")
    assert trajectory.status_code == 200
    assert trajectory.content == b"fake xtc"
    assert trajectory.headers["content-type"].startswith(
        "application/octet-stream")


def test_result_3d_rejects_unknown_and_unfinished_tasks():
    state = {"water_chain_tasks": OrderedDict(),
             "water_chain_tasks_lock": web_app.threading.RLock()}
    missing = web_app._water_chain_done_task(state, "nope")
    assert isinstance(missing, web_app.JSONResponse)
    assert missing.status_code == 404
    state["water_chain_tasks"]["running"] = {
        "state": "running", "topology": "/tmp/t", "trajectory": "/tmp/x"}
    unfinished = web_app._water_chain_done_task(state, "running")
    assert unfinished.status_code == 409


def test_water_participation_frames_fraction_and_max_run(monkeypatch):
    frames = (
        WaterChainFrame(0, 0.0, 2, True, 1, (10, 11), 1.9, 150.0),
        WaterChainFrame(1, 1.0, 2, True, 1, (10, 12), 1.9, 150.0),
        WaterChainFrame(2, 2.0, 2, True, 1, (10, 11), 1.9, 150.0))
    universe = _FakeUniverse()
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda value: {index: "A" for index in range(12)})
    rows = web_app._water_chain_participation_payload(
        universe, participation_from_frames(frames))
    assert [row["residue_id"] for row in rows] == [10, 11, 12]
    assert rows[0] == {
        "residue_id": 10, "selector": "chain A and resi 11",
        "label": "SOL11", "frames": 3, "fraction": 1.0, "max_run": 3}
    assert rows[1]["frames"] == 2 and rows[1]["max_run"] == 1
    assert rows[1]["fraction"] == 2 / 3
    assert rows[2]["frames"] == 1


def test_cancel_running_task_and_completed_task(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    started = threading.Event()
    release = threading.Event()

    def slow_analyze(universe, from_selection, to_selection, **kwargs):
        started.set()
        release.wait(2.0)
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", slow_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    assert started.wait(2.0)
    cancelled = client.post(f"/api/water-chain/cancel/{task}")
    assert cancelled.status_code == 200
    assert cancelled.json() == {"ok": True, "state": "cancelled"}
    release.set()
    data = _wait_task(client, task)
    assert data["state"] == "cancelled"
    assert data["error"] == "cancelled"
    assert data["download"] is None

    def fast_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fast_analyze)
    done_task = client.post("/api/water-chain",
                            json=_payload(root)).json()["task"]
    done = _wait_task(client, done_task)
    assert done["state"] == "done"
    completed_cancel = client.post(
        f"/api/water-chain/cancel/{done_task}")
    assert completed_cancel.status_code == 200
    assert completed_cancel.json() == {"ok": True, "state": "done"}


def test_cancel_unknown_task_is_404(tmp_path):
    client, _ = _client(tmp_path)
    response = client.post("/api/water-chain/cancel/nope")
    assert response.status_code == 404
    assert response.json()["error"] == "task not found"


def test_water_participation_label_uses_actual_resname(monkeypatch):
    universe = _FakeUniverse()
    universe.residues[10].resname = "HOH"
    universe.residues[10].resid = 31195
    frames = (WaterChainFrame(0, 0.0, 1, True, 1, (10,), 1.9, 150.0),)
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda value: {index: "W" for index in range(12)})
    rows = web_app._water_chain_participation_payload(
        universe, participation_from_frames(frames))
    assert rows == [{
        "residue_id": 10, "selector": "chain W and resi 31195",
        "label": "HOH31195", "frames": 1, "fraction": 1.0,
        "max_run": 1}]


def test_hbond_endpoint_mode_differs_from_contact():
    import numpy as np
    import MDAnalysis as mda
    from DuIvyInteractions.analysis.water_chain import analyze_water_chain

    universe = mda.Universe.empty(
        5, n_residues=3, atom_resindex=[0, 1, 2, 2, 2],
        trajectory=True)
    universe.add_TopologyAttr("name", ["C", "C", "OW", "HW1", "HW2"])
    universe.add_TopologyAttr("element", ["C", "C", "O", "H", "H"])
    universe.add_TopologyAttr("resname", ["LIG", "LIG", "SOL"])
    universe.add_TopologyAttr("resid", [1, 2, 3])
    universe.atoms.positions = np.array([
        [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0],
        [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    contact = analyze_water_chain(
        universe, "resid 1", "resid 2", endpoint_mode="contact")
    hbond = analyze_water_chain(
        universe, "resid 1", "resid 2", endpoint_mode="hbond")
    assert contact.frames[0].n_waters == 1
    assert hbond.frames[0].n_waters == -1


def test_worker_payload_uses_loaded_h5_result(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    loaded = dataclasses.replace(
        _result(),
        participation=(WaterChainParticipation(99, 1, 1.0, 1),))

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    monkeypatch.setattr(web_app, "load_water_chain", lambda path: loaded)
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "done"
    assert data["water_participation"][0]["residue_id"] == 99


def test_output_dir_creates_file_named_from_topology(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    output_dir = root / "results" / "nested"
    assert not output_dir.exists()

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(output_dir))).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "done"
    path = Path(data["output_path"])
    assert path.parent == output_dir
    assert path.exists()
    assert path.name == "water_chain.h5"
    saved = web_app.load_water_chain(str(path))
    assert saved.summary.n_frames == 1


def test_output_dir_must_be_inside_root_and_directory(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    outside = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(tmp_path / "outside")))
    assert outside.status_code == 400
    blocker = root / "blocked"
    blocker.write_text("not a directory", encoding="utf-8")
    not_dir = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(blocker)))
    assert not_dir.status_code == 400


def test_output_file_name_is_fixed_and_overwrites(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    output_dir = root / "results"
    output_dir.mkdir()
    existing = output_dir / "water_chain.h5"
    existing.write_text("old content", encoding="utf-8")

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(output_dir))).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "done"
    assert Path(data["output_path"]) == existing
    assert web_app.load_water_chain(str(existing)).summary.n_frames == 1
    assert existing.read_bytes()[:8] == b"\x89HDF\r\n\x1a\n"

    assert web_app._water_chain_output_path(
        str(root), str(output_dir), root / "md.tpr") == existing


def test_worker_payload_uses_loaded_h5_result(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    loaded = dataclasses.replace(
        _result(),
        participation=(WaterChainParticipation(99, 1, 1.0, 1),))

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    monkeypatch.setattr(web_app, "load_water_chain", lambda path: loaded)
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "done"
    assert data["water_participation"][0]["residue_id"] == 99


def test_output_dir_creates_file_named_from_topology(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    output_dir = root / "results" / "nested"
    assert not output_dir.exists()

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(output_dir))).json()["task"]
    data = _wait_task(client, task)
    assert data["state"] == "done"
    path = Path(data["output_path"])
    assert path.parent == output_dir
    assert path.exists()
    assert path.name == "water_chain.h5"
    saved = web_app.load_water_chain(str(path))
    assert saved.summary.n_frames == 1


def test_output_dir_must_be_inside_root_and_directory(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    outside = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(tmp_path / "outside")))
    assert outside.status_code == 400
    blocker = root / "blocked"
    blocker.write_text("not a directory", encoding="utf-8")
    not_dir = client.post("/api/water-chain", json=_payload(
        root, output_dir=str(blocker)))
    assert not_dir.status_code == 400


def test_h5_has_run_meta_after_compute(tmp_path, monkeypatch):
    client, root = _client(tmp_path)

    def fake_analyze(universe, from_selection, to_selection, **kwargs):
        return _result()

    monkeypatch.setattr(web_app, "analyze_water_chain", fake_analyze)
    monkeypatch.setattr(web_app, "_open_water_chain_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    task = client.post("/api/water-chain", json=_payload(root)).json()["task"]
    data = _wait_task(client, task)
    record = load_run_meta(data["output_path"])
    assert record is not None
    meta = record.meta
    assert meta.topology == str(root / "md.tpr")
    assert meta.trajectory == str(root / "md.xtc")
    assert meta.output == data["output_path"]
    assert meta.created_at and meta.dii_version
    assert meta.cwd and meta.argv
    assert meta.select == ("resid 1", "resid 2")


def _written_h5(root, path, with_run=True):
    run = None
    if with_run:
        run = RunMeta(
            topology=str(root / "md.tpr"), trajectory=str(root / "md.xtc"),
            output=str(path), ff="", strategy="water_chain",
            select=("resid 1", "resid 2"), argv=("dii", "water-chain"),
            cwd=str(root), created_at="2026-01-01T00:00:00+00:00",
            dii_version="0.2.0")
    save_water_chain(_result(), str(path), run=run)


def test_load_h5_creates_done_task_without_recompute(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    h5_path = root / "water_chain.h5"
    _written_h5(root, h5_path)
    monkeypatch.setattr(web_app, "_open_water_chain_result_universe",
                        lambda top, traj: _FakeUniverse())
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda universe: {index: "A" for index in range(12)})
    response = client.post("/api/water-chain/load",
                           json={"h5": str(h5_path)})
    assert response.status_code == 200
    body = response.json()
    assert body["ok"] is True and body["state"] == "done"
    status = client.get(
        f"/api/water-chain/status/{body['task']}").json()
    assert status["state"] == "done"
    assert status["output_path"] == str(h5_path)
    assert status["summary"]["n_frames"] == 1
    assert status["download"].startswith("/download/water-chain/")
    assert client.get(status["download"]).status_code == 200
    assert client.get(
        f"/api/water-chain/result/{body['task']}/trajectory").status_code == 200


def test_load_h5_errors_are_400(tmp_path):
    client, root = _client(tmp_path)
    outside = client.post("/api/water-chain/load",
                          json={"h5": "/etc/passwd"})
    assert outside.status_code == 400
    no_run = root / "no_run.h5"
    _written_h5(root, no_run, with_run=False)
    missing_run = client.post("/api/water-chain/load",
                              json={"h5": str(no_run)})
    assert missing_run.status_code == 400
    assert "run metadata" in missing_run.json()["error"]
    bad_kind = root / "bad.h5"
    with h5py.File(bad_kind, "w") as handle:
        handle.attrs["format_version"] = "1.0"
        handle.attrs["kind"] = "interactions"
    bad = client.post("/api/water-chain/load",
                      json={"h5": str(bad_kind)})
    assert bad.status_code == 400


def test_load_h5_missing_run_files_is_400(tmp_path):
    client, root = _client(tmp_path)
    h5_path = root / "water_chain.h5"
    missing_top = root / "missing.tpr"
    run = RunMeta(
        topology=str(missing_top), trajectory=str(root / "md.xtc"),
        output=str(h5_path), ff="", strategy="water_chain",
        select=("resid 1", "resid 2"), argv=("dii", "water-chain"),
        cwd=str(root), created_at="2026-01-01T00:00:00+00:00",
        dii_version="0.2.0")
    save_water_chain(_result(), str(h5_path), run=run)
    response = client.post("/api/water-chain/load",
                           json={"h5": str(h5_path)})
    assert response.status_code == 400
    assert "topology" in response.json()["error"]


def test_picker_supports_h5_file_kind():
    assert picker.FILE_TYPES["h5"] == [
        ("HDF5", "*.h5"), ("All files", "*")]
    script = picker._file_script("h5")
    assert "HDF5" in script and "*.h5" in script


def test_frame_paths_union_uses_union_not_canonical(monkeypatch):
    universe = _FakeUniverse()
    frame = WaterChainFrame(
        0, 0.0, 1, True, 1, (10,), 1.9, 150.0, path_union=(10, 11))
    saved = WaterChainResult(
        query=_result().query, frames=(frame,), summary=_result().summary)
    monkeypatch.setattr(web_app, "cached_chains",
                        lambda value: {index: "A" for index in range(12)})
    payload = web_app._water_chain_payload(
        universe, saved, "/tmp/water_chain.h5",
        "/download/water-chain/token")
    assert payload["frame_paths"]["0"] == ["chain A and resi 11"]
    assert payload["frame_paths_union"]["0"] == [
        "chain A and resi 11", "chain A and resi 12"]
    assert payload["frames"][0]["path_union"] == [10, 11]
