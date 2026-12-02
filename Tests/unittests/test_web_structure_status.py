# -*- coding: utf-8 -*-
"""服务端权威结构状态、页面 no-store 与旧 key 409 防护（FIX-R2）。

真实数据：A = interaction_h5data（amber），B = web_run_test（charmm36）。
"""

import json
import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
CHARMM_DIR = REPO_ROOT / "Tests" / "test_MD_case_charmm36"
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
B_H5 = REPO_ROOT / "Tests" / "web_run_test"
AMBER_TPR = AMBER_DIR / "md.tpr"
AMBER_XTC = AMBER_DIR / "md1ns.xtc"
CHARMM_TPR = CHARMM_DIR / "SMO-BST_md_fullatom.tpr"
CHARMM_XTC = CHARMM_DIR / "SMO-BST_md_fullatom_100ps.xtc"
STRUCTURE_JS = (REPO_ROOT / "DuIvyInteractions" / "web" / "static"
                / "structure.js")
ROUTER_JS = (REPO_ROOT / "DuIvyInteractions" / "web" / "static"
             / "router.js")
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)
STATUS_URL = "/api/structure/status"
PAIR_URL = "/api/pair/hydrogen_bond/0"
STALE_DETAIL = "structure changed; reload the page"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client(h5_dir=None, topology=None, trajectory=None):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    if h5_dir is not None:
        client.post("/select", data={"path": str(h5_dir)})
    if topology is not None:
        opened = client.post("/api/structure/select", data={
            "topology": str(topology), "trajectory": str(trajectory)})
        assert opened.status_code == 200
    return client


def _status(client, type_name="hydrogen_bond"):
    response = client.get(STATUS_URL, params={"type": type_name})
    assert response.status_code == 200
    return response


def _structure_key(client) -> str:
    html = client.get("/pair/hydrogen_bond/0").text
    return json.loads(CONFIG_RE.search(html).group(1))["structure_key"]


# ============================================================
# 状态端点
# ============================================================


class TestStatusEndpoint:
    def test_no_structure_defaults(self):
        client = _client()
        response = _status(client)
        data = response.json()
        assert data == {
            "has_structure": False, "version": 0, "key": "",
            "topology": "", "trajectory": "", "n_frames": 0,
            "auto_attempt": False, "record_topology": "",
            "record_trajectory": "",
        }
        assert response.headers["cache-control"] == "no-store"

    def test_structure_matches_page_config(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        data = _status(client).json()
        html = client.get("/pair/hydrogen_bond/0").text
        config = json.loads(CONFIG_RE.search(html).group(1))
        assert data["has_structure"] is True
        assert data["key"] == config["structure_key"]
        assert data["version"] == config["structure_version"]
        assert data["topology"].endswith("md.tpr")
        assert data["trajectory"].endswith("md1ns.xtc")
        assert data["auto_attempt"] is False

    def test_dataset_a_with_structure_b_needs_auto(self):
        client = _client(A_H5, CHARMM_TPR, CHARMM_XTC)
        assert _status(client).json()["auto_attempt"] is True

    def test_dataset_b_with_structure_b_does_not_need_auto(self):
        client = _client(B_H5, CHARMM_TPR, CHARMM_XTC)
        assert _status(client).json()["auto_attempt"] is False

    def test_status_includes_run_record_paths(self):
        client = _client(A_H5)
        data = _status(client).json()
        assert data["record_topology"].endswith("md.tpr")
        assert data["record_trajectory"].endswith("md1ns.xtc")
        assert data["auto_attempt"] is True

    def test_unknown_type_has_no_run_record(self):
        client = _client(A_H5)
        data = _status(client, "no_such_type").json()
        assert data["record_topology"] == ""
        assert data["record_trajectory"] == ""

    def test_unknown_type_is_not_404(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        response = _status(client, "no_such_type")
        assert response.json()["auto_attempt"] is False


# ============================================================
# 缓存头矩阵
# ============================================================


class TestResponseCache:
    def test_html_pages_are_no_store(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        for url in ("/", "/type/hydrogen_bond", "/pair/hydrogen_bond/0",
                    "/residues"):
            response = client.get(url)
            assert response.status_code == 200, url
            assert response.headers["cache-control"] == "no-store", url

    def test_static_assets_stay_no_cache(self):
        client = _client()
        response = client.get("/static/app.css")
        assert response.headers["cache-control"] == "no-cache"

    def test_matched_topology_stays_immutable(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        key = _structure_key(client)
        response = client.get("/api/structure/topology", params={"k": key})
        assert response.status_code == 200
        assert response.headers["cache-control"] == (
            "private, max-age=31536000, immutable")

    def test_stale_topology_key_returns_409(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        response = client.get("/api/structure/topology",
                              params={"k": "0" * 16})
        assert response.status_code == 409
        assert response.json()["detail"] == STALE_DETAIL

    def test_no_key_topology_returns_200_no_store(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        response = client.get("/api/structure/topology")
        assert response.status_code == 200
        assert response.headers["cache-control"] == "no-store"

    def test_trajectory_key_matrix(self):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        key = _structure_key(client)
        with client.stream("GET", "/api/structure/trajectory",
                           params={"k": key}) as response:
            assert response.status_code == 200
            assert response.headers["cache-control"] == (
                "private, max-age=31536000, immutable")
        with client.stream("GET", "/api/structure/trajectory",
                           params={"k": "0" * 16}) as response:
            assert response.status_code == 409
        with client.stream("GET", "/api/structure/trajectory") as response:
            assert response.status_code == 200
            assert response.headers["cache-control"] == "no-store"


# ============================================================
# 前端：attach 先问服务端；bfcache 恢复重新导航
# ============================================================


def _source() -> str:
    return STRUCTURE_JS.read_text(encoding="utf-8")


def _function_body(name: str) -> str:
    text = _source()
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name), text,
                      re.S)
    assert match, f"missing function {name}"
    return match.group(0)


class TestFrontendStatus:
    def test_attach_asks_server_first(self):
        body = _function_body("attach")
        assert "fetchStructureStatus(pageConfig.type)" in body
        assert "mergeStatus(pageConfig, status)" in body
        assert "decideAttach(merged)" in body
        assert 'console.warn("[dii] attach", {' in body
        for field in ("page_key:", "current_key:", "same:", "auto:"):
            assert field in body, field

    def test_status_helpers_exist(self):
        text = _source()
        assert "function fetchStructureStatus(type)" in text
        assert '"/api/structure/status?type="' in text
        merge = _function_body("mergeStatus")
        for field in ("merged.has_structure", "merged.structure_version",
                      "merged.structure_key", "merged.auto_attempt"):
            assert field in merge, field
        decide = _function_body("decideAttach")
        assert "sameStructure(config)" in decide
        assert "requestAutoStructure(" in decide

    def test_router_resyncs_after_bfcache(self):
        text = ROUTER_JS.read_text(encoding="utf-8")
        assert 'addEventListener("pageshow"' in text
        assert "event.persisted" in text
        assert "navigate(currentUrl(), { push: false })" in text
