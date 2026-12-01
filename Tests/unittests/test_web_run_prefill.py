# -*- coding: utf-8 -*-
"""计算发起页预填：h5 run/ 记录、历史 job、type/job 页回填链接。"""

from pathlib import Path
from urllib.parse import quote

import pytest
from fastapi.responses import HTMLResponse

from DuIvyInteractions.io.h5 import load_run_meta
from DuIvyInteractions.web import jobs
from DuIvyInteractions.web import app as web_app

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
H5_FILE = A_H5 / "hydrogen_bond.h5"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")
    monkeypatch.setattr(web_app, "add_recent", lambda path: None)


class _Capture:
    def __init__(self):
        self.context = None

    def TemplateResponse(self, request, name, context, **kwargs):
        self.context = context
        return HTMLResponse("ok")


@pytest.fixture
def capture(monkeypatch):
    cap = _Capture()
    monkeypatch.setattr(web_app, "TEMPLATES", cap)
    return cap


def _client(data_dir=A_H5):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(data_dir)})
    return client


def _job(client, job_id="job-1"):
    params = jobs.RunParams(
        topology="/tmp/md.tpr", trajectory="/tmp/md.xtc", output="/tmp/out",
        ff="charmm", strategy="per_frame",
        interactions=("hydrogen_bond", "salt_bridge"),
        select=("segid A", "segid B"), pairing="between",
        mark_redundant=True)
    job = jobs.Job(job_id, params)
    client.app.state.jobs._jobs[job_id] = job
    return job


def test_h5_prefill_every_field(capture):
    client = _client()
    response = client.get("/run", params={"h5": str(H5_FILE)})
    assert response.status_code == 200
    form = capture.context["form"]
    meta = load_run_meta(str(H5_FILE)).meta
    assert form["topology"] == meta.topology
    assert form["trajectory"] == meta.trajectory
    assert form["output"] == meta.output
    assert form["ff"] == meta.ff
    assert form["strategy"] == meta.strategy
    assert form["interactions"] == list(meta.interactions)
    assert form["select"] == "\n".join(meta.select)
    assert form["pairing"] == meta.pairing
    assert form["mark_redundant"] is bool(meta.mark_redundant)
    assert capture.context["prefill_note"].startswith("prefilled from ")


def test_h5_prefill_page_shows_note_and_values():
    client = _client()
    response = client.get("/run", params={"h5": str(H5_FILE)})
    assert response.status_code == 200
    assert "prefilled from " in response.text
    meta = load_run_meta(str(H5_FILE)).meta
    assert f'value="{meta.topology}"' in response.text
    assert f'value="{meta.output}"' in response.text


def test_job_prefill(capture):
    client = _client()
    _job(client)
    response = client.get("/run", params={"job": "job-1"})
    assert response.status_code == 200
    form = capture.context["form"]
    assert form["topology"] == "/tmp/md.tpr"
    assert form["trajectory"] == "/tmp/md.xtc"
    assert form["output"] == "/tmp/out"
    assert form["ff"] == "charmm"
    assert form["strategy"] == "per_frame"
    assert form["interactions"] == ["hydrogen_bond", "salt_bridge"]
    assert form["select"] == "segid A\nsegid B"
    assert form["pairing"] == "between"
    assert form["mark_redundant"] is True
    assert "prefilled from job job-1" in capture.context["prefill_note"]


def test_unknown_job_and_missing_metadata_notes(capture):
    client = _client()
    assert client.get("/run", params={"job": "nope"}).status_code == 200
    assert "job not found" in capture.context["prefill_note"]
    assert capture.context["form"]["topology"] == ""

    original = web_app.load_run_meta
    web_app.load_run_meta = lambda path: None
    try:
        assert client.get("/run", params={"h5": str(H5_FILE)}).status_code == 200
    finally:
        web_app.load_run_meta = original
    assert "no run metadata" in capture.context["prefill_note"]


def test_invalid_h5_outside_root_is_not_500(monkeypatch):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    captured = _Capture()
    monkeypatch.setattr(web_app, "TEMPLATES", captured)
    client = TestClient(create_app(root="/tmp"))
    response = client.get("/run", params={"h5": "/etc/hosts"})
    assert response.status_code == 200
    assert "cannot prefill" in captured.context["prefill_note"]
    assert captured.context["form"]["topology"] == ""


def test_type_page_has_run_again_link():
    client = _client()
    response = client.get("/type/hydrogen_bond")
    assert response.status_code == 200
    assert ">run again</a>" in response.text
    assert "/run?h5=" in response.text
    assert quote(str(H5_FILE)) in response.text


def test_job_page_has_run_again_link():
    client = _client()
    _job(client, "job-link")
    response = client.get("/run/job-link")
    assert response.status_code == 200
    assert 'href="/run?job=job-link">reuse parameters</a>' in response.text


def test_corrupt_run_stat_is_note_not_500(tmp_path):
    import shutil

    import h5py

    corrupt = tmp_path / "corrupt.h5"
    shutil.copyfile(H5_FILE, corrupt)
    with h5py.File(corrupt, "a") as handle:
        handle["run/inputs"].attrs["topology_size"] = "abc"
    client = _client()
    response = client.get("/run", params={"h5": str(corrupt)})
    assert response.status_code == 200
    assert "cannot prefill" in response.text
    assert 'name="topology" value=""' in response.text
