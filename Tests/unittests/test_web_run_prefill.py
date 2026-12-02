# -*- coding: utf-8 -*-
"""计算发起页 job 预填：历史 job 参数、未知 job 提示、job 页 reuse 链接。"""

from pathlib import Path

import pytest
from fastapi.responses import HTMLResponse

from DuIvyInteractions.web import jobs
from DuIvyInteractions.web import app as web_app

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"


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


def test_unknown_job_note(capture):
    client = _client()
    assert client.get("/run", params={"job": "nope"}).status_code == 200
    assert "job not found" in capture.context["prefill_note"]
    assert capture.context["form"]["topology"] == ""


def test_job_page_has_reuse_link():
    client = _client()
    _job(client, "job-link")
    response = client.get("/run/job-link")
    assert response.status_code == 200
    assert 'href="/run?job=job-link">reuse parameters</a>' in response.text
