# -*- coding: utf-8 -*-
"""Web 端 run log 下载：按 output 路径、job 文件优先、类型页链接。"""

import json
import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from DuIvyInteractions.core.constants import RUN_LOG_FILENAME
from DuIvyInteractions.web import app as web_app
from DuIvyInteractions.web import jobs

REPO_ROOT = Path(__file__).resolve().parents[2]
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client(tmp_path):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    return TestClient(create_app(root=str(tmp_path)))


def test_download_log_by_output_path(tmp_path):
    client = _client(tmp_path)
    output = tmp_path / "out"
    output.mkdir()
    (output / RUN_LOG_FILENAME).write_text("file-log\n", encoding="utf-8")
    response = client.get("/download/run-log", params={"path": str(output)})
    assert response.status_code == 200
    assert response.text == "file-log\n"
    assert response.headers["content-type"].startswith("text/plain")
    assert 'filename="dii-run.log"' in response.headers["content-disposition"]


def test_download_log_missing_file_returns_404(tmp_path):
    client = _client(tmp_path)
    (tmp_path / "empty").mkdir()
    response = client.get("/download/run-log",
                          params={"path": str(tmp_path / "empty")})
    assert response.status_code == 404
    assert response.json()["detail"] == "run log not found"


def test_download_log_outside_root_returns_400(tmp_path):
    client = _client(tmp_path)
    for path in ("/etc", str(tmp_path / "..")):
        response = client.get("/download/run-log", params={"path": path})
        assert response.status_code == 400, path
    empty = client.get("/download/run-log", params={"path": ""})
    assert empty.status_code == 404


def _inject_job(client, output):
    params = jobs.RunParams(topology="md.tpr", trajectory="md.xtc",
                            output=str(output), ff="amber",
                            strategy="two_pass", interactions=("pi_stacking",))
    job = jobs.Job("job-log", params)
    job.append_line("[INFO] memory")
    client.app.state.jobs._jobs["job-log"] = job
    return job


def test_job_download_prefers_file_then_falls_back_to_memory(tmp_path):
    client = _client(tmp_path)
    output = tmp_path / "runout"
    output.mkdir()
    log_path = output / RUN_LOG_FILENAME
    log_path.write_text("file-log\n", encoding="utf-8")
    _inject_job(client, output)
    preferred = client.get("/download/run-log/job-log")
    assert preferred.status_code == 200
    assert preferred.text == "file-log\n"
    assert 'filename="dii-run.log"' in preferred.headers[
        "content-disposition"]

    log_path.unlink()
    fallback = client.get("/download/run-log/job-log")
    assert fallback.status_code == 200
    assert fallback.text == "[INFO] memory\n"
    assert 'filename="dii-run-job-log.log"' in fallback.headers[
        "content-disposition"]


def test_has_run_log_helper(tmp_path):
    output = tmp_path / "out"
    output.mkdir()
    state = {"jobs": SimpleNamespace(root=str(tmp_path))}
    run_info = {"output": str(output)}
    assert web_app._has_run_log(state, run_info) is False
    (output / RUN_LOG_FILENAME).write_text("x", encoding="utf-8")
    assert web_app._has_run_log(state, run_info) is True
    assert web_app._has_run_log(state, {"output": ""}) is False
    assert web_app._has_run_log(
        state, {"output": str(tmp_path / "..")}) is False


def _h5_client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    return client


def test_type_page_hides_link_when_no_log(monkeypatch):
    client = _h5_client()
    monkeypatch.setattr(web_app, "_has_run_log", lambda *args: False)
    html = client.get("/type/hydrogen_bond").text
    assert "/download/run-log?path=" not in html
    assert "download run log" not in html


def test_type_page_shows_link_with_log(monkeypatch):
    client = _h5_client()
    monkeypatch.setattr(web_app, "_has_run_log",
                        lambda state, run_info: True)
    html = client.get("/type/hydrogen_bond").text
    assert "/download/run-log?path=" in html
    assert "download run log" in html
    assert 'class="run-log-link"' in html
