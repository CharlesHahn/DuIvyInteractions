# -*- coding: utf-8 -*-
"""按数据集（批次）分别持有结构：registry、按 key 服务、语义回归。

A = interaction_h5data（amber），B = web_run_test（charmm36）。
"""

import json
import os
import re
from pathlib import Path

import pytest

from DuIvyInteractions.web import app as webapp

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
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)
A_TYPE = "pi_stacking"
B_TYPE = "pi_stacking@pi_stacking.h5"
A_PAIR = "/pair/" + A_TYPE + "/0"
B_PAIR = "/pair/" + B_TYPE + "/0"
A_API = "/api/pair/" + A_TYPE + "/0"
B_API = "/api/pair/" + B_TYPE + "/0"
STALE_DETAIL = "structure changed; reload the page"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    return TestClient(create_app())


def _multi_client():
    client = _client()
    assert client.post("/select", data={"path": str(A_H5)}).status_code in (200, 303)
    assert client.post("/select", data={"path": str(B_H5)}).status_code in (200, 303)
    return client


def _install(client, type_name, topology, trajectory):
    response = client.post("/api/structure/select", data={
        "topology": str(topology), "trajectory": str(trajectory),
        "type": type_name})
    assert response.status_code == 200, response.text
    return response.json()


def _config(client, url):
    html = client.get(url).text
    return json.loads(CONFIG_RE.search(html).group(1))


# ============================================================
# 多批次：结构互相隔离
# ============================================================


class TestPerSourceRegistry:
    def test_structures_are_isolated_per_batch(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        a_cfg = _config(client, A_PAIR)
        assert a_cfg["structure_key"] == a["structure_key"]
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        b_cfg = _config(client, B_PAIR)
        assert b_cfg["structure_key"] == b["structure_key"]
        # 关键：装 B 之后 A 的页面仍是 A 的结构
        a_after = _config(client, A_PAIR)
        assert a_after["structure_key"] == a["structure_key"]
        assert a_after["structure_version"] == a_cfg["structure_version"]
        assert a_after["topology"].endswith("md.tpr")
        assert b_cfg["topology"].endswith("SMO-BST_md_fullatom.tpr")
        assert a["structure_key"] != b["structure_key"]

    def test_pair_payload_uses_own_batch_universe(self):
        client = _multi_client()
        _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        for url in (A_API, B_API):
            data = client.get(url).json()
            assert data["structure_mismatch"] is False
            assert all(group["group_expression"] for group in data["groups"])

    def test_status_per_type(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        status_a = client.get("/api/structure/status",
                              params={"type": A_TYPE}).json()
        status_b = client.get("/api/structure/status",
                              params={"type": B_TYPE}).json()
        assert status_a["key"] == a["structure_key"]
        assert status_b["key"] == b["structure_key"]
        assert status_a["auto_attempt"] is False
        assert status_b["auto_attempt"] is False

    def test_auto_installs_only_its_batch(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        assert client.get("/api/structure/status",
                          params={"type": B_TYPE}).json()["auto_attempt"] is True
        response = client.post("/api/structure/auto", data={"type": B_TYPE})
        assert response.status_code == 200
        b = response.json()
        assert b["structure_key"] != a["structure_key"]
        assert _config(client, A_PAIR)["structure_key"] == a["structure_key"]
        assert _config(client, B_PAIR)["structure_key"] == b["structure_key"]
        assert client.get("/api/structure/status",
                          params={"type": B_TYPE}).json()["auto_attempt"] is False

    def test_versions_are_stable_per_structure(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        assert a["structure_version"] != b["structure_version"]
        assert _config(client, A_PAIR)["structure_version"] == a["structure_version"]
        assert _config(client, B_PAIR)["structure_version"] == b["structure_version"]


# ============================================================
# 拓扑/轨迹按 key
# ============================================================


class TestTopologyByKey:
    def test_each_batch_key_serves_its_own_cif(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        cif_a = client.get("/api/structure/topology",
                           params={"k": a["structure_key"]})
        cif_b = client.get("/api/structure/topology",
                           params={"k": b["structure_key"]})
        assert cif_a.status_code == 200 and cif_b.status_code == 200
        assert cif_a.content != cif_b.content
        assert cif_a.headers["cache-control"].endswith("immutable")
        assert cif_b.headers["cache-control"].endswith("immutable")

    def test_unknown_key_returns_409(self):
        client = _multi_client()
        _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        response = client.get("/api/structure/topology",
                              params={"k": "0" * 16})
        assert response.status_code == 409
        assert response.json()["detail"] == STALE_DETAIL

    def test_no_key_uses_recent_structure(self):
        client = _multi_client()
        _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        by_key = client.get("/api/structure/topology",
                            params={"k": b["structure_key"]})
        recent = client.get("/api/structure/topology")
        assert recent.status_code == 200
        assert recent.headers["cache-control"] == "no-store"
        assert recent.content == by_key.content

    def test_trajectory_by_key(self):
        import struct

        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        b = _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        natoms = {}
        for label, key in (("a", a["structure_key"]),
                           ("b", b["structure_key"])):
            response = client.get(
                "/api/structure/trajectory", params={"k": key},
                headers={"Range": "bytes=0-7", "Accept-Encoding": "identity"})
            assert response.status_code == 206, response.status_code
            assert response.headers["cache-control"].endswith("immutable")
            magic, count = struct.unpack(">ii", response.content[:8])
            assert magic == 1995
            natoms[label] = count
        assert natoms["a"] == a["n_atoms"] == 116383
        assert natoms["b"] == b["n_atoms"] == 196991
        with client.stream("GET", "/api/structure/trajectory",
                           params={"k": "0" * 16}) as response:
            assert response.status_code == 409


# ============================================================
# 清理与淘汰
# ============================================================


class TestCleanup:
    def test_removing_batch_drops_its_structure(self):
        client = _multi_client()
        a = _install(client, A_TYPE, AMBER_TPR, AMBER_XTC)
        _install(client, B_TYPE, CHARMM_TPR, CHARMM_XTC)
        removed = client.post("/select/remove", data={"path": str(A_H5)})
        assert removed.status_code in (200, 303)
        stale = client.get("/api/structure/topology",
                           params={"k": a["structure_key"]})
        assert stale.status_code == 409

    def test_registry_evicts_oldest_batch(self, tmp_path):
        state = {"sources": [], "batch_items": {}, "items": [],
                 "structure": None, "structures": {},
                 "structure_version": 0}
        keys = []
        pdb = "ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n"
        for index in range(5):
            path = tmp_path / f"structure{index}.pdb"
            path.write_text(pdb)
            payload = webapp._install_structure(state, path, path,
                                                f"batch-{index}")
            keys.append(payload["structure_key"])
        assert len(state["structures"]) == webapp.STRUCTURE_REGISTRY_LIMIT
        assert "batch-0" not in state["structures"]
        assert webapp._structure_by_key(state, keys[0]) is None
        assert webapp._structure_by_key(state, keys[4]) is not None


# ============================================================
# 辅助函数与单批次兼容
# ============================================================


class TestHelpers:
    def test_h5_source_is_stable_and_falls_back(self, tmp_path):
        h5_a = str(tmp_path / "a.h5")
        h5_b = str(tmp_path / "b.h5")
        state = {"sources": [{"path": "batch-a", "name": "a"},
                             {"path": "batch-b", "name": "b"}],
                 "batch_items": {"batch-a": [("t", h5_a, None)],
                                 "batch-b": [("u", h5_b, None)]}}
        assert webapp._h5_source(state, h5_a) == "batch-a"
        assert webapp._h5_source(state, h5_a) == "batch-a"
        assert webapp._h5_source(state, h5_b) == "batch-b"
        unknown = str(tmp_path / "dir" / "x.h5")
        assert webapp._h5_source(state, unknown) == str(
            Path(unknown).parent.resolve())

    def test_structure_for_single_source_falls_back_to_global(self):
        structure = {"key": "k", "universe": None}
        state = {"sources": [{"path": "one"}],
                 "batch_items": {"one": [("t", "/x/y.h5", None)]},
                 "structures": {}, "structure": structure}
        assert webapp._structure_for(state, "/x/y.h5") is structure

    def test_structure_for_multi_source_does_not_use_global(self):
        structure = {"key": "k", "universe": None}
        state = {"sources": [{"path": "one"}, {"path": "two"}],
                 "batch_items": {"one": [("t", "/x/y.h5", None)],
                                 "two": []},
                 "structures": {}, "structure": structure}
        assert webapp._structure_for(state, "/x/y.h5") is None

    def test_remove_batch_cleans_registry(self, tmp_path):
        structure = {"key": "k", "universe": None}
        key = webapp._batch_key(str(tmp_path))
        state = {"sources": [{"path": key}],
                 "batch_items": {key: []}, "items": [],
                 "structures": {key: structure}, "structure": structure}
        webapp._remove_batch(state, str(tmp_path))
        assert key not in state["structures"]


# ============================================================
# 前端最小适配
# ============================================================


def _js_function(name):
    text = STRUCTURE_JS.read_text(encoding="utf-8")
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      text, re.S)
    assert match, f"missing function {name}"
    return match.group(0)


def test_manual_select_targets_current_batch():
    body = _js_function("selectStructure")
    assert '"&type=" + encodeURIComponent(cfg.type || "")' in body


def test_attach_skips_reload_without_batch_structure():
    body = _js_function("decideAttach")
    assert "!config.has_structure || !config.structure_key" in body
    assert "detach();" in body
    assert body.index("!config.has_structure") < body.index("if (same)")


class TestMismatchCanonicalPaths:
    def test_relative_and_absolute_recorded_paths_match(self, tmp_path):
        from DuIvyInteractions.visualizers import structure
        from DuIvyInteractions.web import app as webapp

        top = tmp_path / "top.pdb"
        traj = tmp_path / "traj.pdb"
        top.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\n")
        traj.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\n")
        key = structure.structure_fingerprint(str(top), str(traj))
        installed = {"topology": str(top), "trajectory": str(traj),
                     "key": key}
        relative = {"topology": os.path.relpath(top),
                    "trajectory": os.path.relpath(traj)}
        assert webapp._structure_mismatch(installed, relative) is False
        other = tmp_path / "other.pdb"
        other.write_text("ATOM      1  N   ALA A   1       0.100   0.000   0.000\n")
        different = {"topology": os.path.relpath(other),
                     "trajectory": os.path.relpath(traj)}
        assert webapp._structure_mismatch(installed, different) is True


class TestH5Ownership:
    def _item(self, name="pi_stacking"):
        return (name, "/shared/x.h5",
                __import__("types").SimpleNamespace(
                    interaction_type="pi_stacking"))

    def _state(self, batch_a, batch_b):
        state = {"sources": [{"path": "a"}, {"path": "b"}],
                 "batch_items": {"a": [self._item()],
                                 "b": [self._item()]},
                 "items": [], "structure": None,
                 "structures": __import__("collections").OrderedDict(),
                 "structure_lock": __import__("threading").RLock(),
                 "batch_lock": __import__("threading").RLock()}
        state["items"] = list(batch_a) + list(batch_b)
        return state

    def test_prefers_batch_with_structure(self):
        from DuIvyInteractions.web import app as webapp
        state = self._state([], [])
        state["structures"]["b"] = {"key": "kb", "source": "b"}
        assert webapp._h5_source(state, "/shared/x.h5") == "b"
        assert webapp._structure_for(state, "/shared/x.h5")["key"] == "kb"

    def test_most_recent_structure_wins_when_both_have_one(self):
        from DuIvyInteractions.web import app as webapp
        state = self._state([], [])
        state["structures"]["a"] = {"key": "ka", "source": "a"}
        state["structures"]["b"] = {"key": "kb", "source": "b"}
        assert webapp._h5_source(state, "/shared/x.h5") == "b"

    def test_without_structures_uses_first_match(self):
        from DuIvyInteractions.web import app as webapp
        state = self._state([], [])
        assert webapp._h5_source(state, "/shared/x.h5") == "a"
