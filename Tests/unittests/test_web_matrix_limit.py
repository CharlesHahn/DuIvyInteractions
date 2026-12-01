# -*- coding: utf-8 -*-
"""矩阵行窗口与类型页 rows 参数。"""

from pathlib import Path

import pytest
from fastapi.responses import HTMLResponse

from DuIvyInteractions.web import app as web_app

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
TYPE = "pi_stacking"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(A_H5)})
    return client


def _matrix(client, **params):
    response = client.get(f"/api/matrix/{TYPE}", params=params)
    assert response.status_code == 200, response.text
    return response.json()


def test_default_returns_all_rows_with_window_fields():
    client = _client()
    data = _matrix(client)
    assert data["matched"] == 10
    assert data["offset"] == 0
    assert data["limit"] == 0
    assert data["returned"] == len(data["rows"]) == 10
    assert data["total_pairs"] == 10 and data["n_frames"] == 101


def test_limit_and_offset_slice_sorted_rows():
    client = _client()
    full = _matrix(client)["rows"]
    data = _matrix(client, limit=3, offset=2)
    assert data["matched"] == 10
    assert data["returned"] == 3
    assert data["offset"] == 2 and data["limit"] == 3
    assert data["rows"] == full[2:5]


def test_limit_zero_means_all_after_offset():
    client = _client()
    full = _matrix(client)["rows"]
    data = _matrix(client, limit=0, offset=4)
    assert data["limit"] == 0
    assert data["returned"] == 6
    assert data["rows"] == full[4:]


def test_limit_over_matched_returns_remaining():
    client = _client()
    data = _matrix(client, limit=1000)
    assert data["returned"] == 10
    assert len(data["rows"]) == 10


def test_offset_over_matched_returns_empty():
    client = _client()
    data = _matrix(client, offset=999)
    assert data["rows"] == []
    assert data["returned"] == 0
    assert data["matched"] == 10


def test_rows_limit_clamping():
    for raw, expected in (("0", 0), ("100", 100), ("200", 200),
                          ("500", 500), ("1000", 1000), ("50", 200),
                          ("300", 200), ("5000", 200), ("-1", 200),
                          ("abc", 200), ("", 200)):
        assert web_app._matrix_rows_limit(raw) == expected, raw


def test_type_page_context_uses_rows_limit(monkeypatch):
    client = _client()
    captured = {}

    class CapturingTemplates:
        def TemplateResponse(self, request, name, context):
            captured.update(context)
            return HTMLResponse("ok")

    monkeypatch.setattr(web_app, "TEMPLATES", CapturingTemplates())
    assert client.get(f"/type/{TYPE}?rows=500").status_code == 200
    assert captured["rows_limit"] == 500
    assert client.get(f"/type/{TYPE}?rows=50").status_code == 200
    assert captured["rows_limit"] == 200
    assert client.get(f"/type/{TYPE}?rows=0").status_code == 200
    assert captured["rows_limit"] == 0
    assert client.get(f"/type/{TYPE}?rows=49").status_code == 200
    assert captured["rows_limit"] == 200
    assert client.get(f"/type/{TYPE}").status_code == 200
    assert captured["rows_limit"] == 200


def test_negative_limit_returns_422():
    response = _client().get(f"/api/matrix/{TYPE}", params={"limit": -1})
    assert response.status_code == 422
    assert response.json()["detail"] == "limit/offset must be non-negative"


def test_negative_offset_returns_422():
    response = _client().get(f"/api/matrix/{TYPE}", params={"offset": -1})
    assert response.status_code == 422
    assert response.json()["detail"] == "limit/offset must be non-negative"
