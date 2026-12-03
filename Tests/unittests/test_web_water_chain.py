# -*- coding: utf-8 -*-
"""水链 Web 后端：页面 context、参数校验、JSON API、h5 下载。"""

import time
from collections import OrderedDict

import pytest
from fastapi.testclient import TestClient

from DuIvyInteractions.analysis.water_chain import (
    WaterChainFrame, WaterChainQuery, WaterChainResult, WaterChainSummary)
from DuIvyInteractions.web import app as web_app


def _result():
    query = WaterChainQuery(
        from_selection="resid 1", to_selection="resid 2",
        endpoint_mode="contact", hbond_distance=2.5, hbond_angle=120.0,
        max_waters=8, start=0, stop=2, stride=1,
        tie_break="lexicographic_residue_id", algorithm_version="1.0",
        from_residue_ids=(0,), to_residue_ids=(1,))
    frame = WaterChainFrame(
        frame=0, time=0.0, n_waters=2, connected=True,
        n_shortest_paths=1, path=(10, 11), min_hbond_distance=1.9,
        mean_hbond_angle=150.0)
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
                        lambda top, traj: object())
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
    assert data["download"].startswith("/download/water-chain/")
    assert data["error"] is None
    assert seen["max_waters"] == 8 and seen["start"] == 0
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
                        lambda top, traj: object())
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
