# -*- coding: utf-8 -*-
"""Web 端 run log 下载：job 文件优先/内存回退；类型页不再提供下载链接。"""

from pathlib import Path

import pytest

from DuIvyInteractions.core.constants import RUN_LOG_FILENAME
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


def test_type_page_has_no_run_log_link():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    html = client.get("/type/hydrogen_bond").text
    assert "/download/run-log" not in html
    assert "download run log" not in html
    assert ">run again</a>" not in html
