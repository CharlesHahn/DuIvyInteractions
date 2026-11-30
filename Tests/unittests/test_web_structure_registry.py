# -*- coding: utf-8 -*-
"""结构 registry 的服务端安全/一致性回归（FIX-ALL-A：S1/S2/S7/S8/S9/S10）。

覆盖：clear/remove 释放 legacy、panels figure、并发锁、指纹缓存、
按 pair 对齐抽样、gzip 不写文本缓存、LRU、status 无 type、身份校验、安装失败原子性。
"""

import gzip
import json
import os
import re
import threading
from collections import OrderedDict
from pathlib import Path

import pytest

from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.visualizers import structure
from DuIvyInteractions.web import app as webapp

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
B_H5 = REPO_ROOT / "Tests" / "web_run_test"
AMBER_TPR = AMBER_DIR / "md.tpr"
AMBER_XTC = AMBER_DIR / "md1ns.xtc"
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)
PDB = "ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n"
PDB_MOVED = PDB.replace("0.000   0.000   0.000", "0.100   0.000   0.000")


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client(data_dir=A_H5):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(data_dir)})
    return client


def _install(client, type_name, topology=AMBER_TPR, trajectory=AMBER_XTC):
    response = client.post("/api/structure/select", data={
        "topology": str(topology), "trajectory": str(trajectory),
        "type": type_name})
    assert response.status_code == 200, response.text
    return response.json()


def _config(client, url):
    html = client.get(url).text
    return json.loads(CONFIG_RE.search(html).group(1))


def _empty_state():
    return {"sources": [], "batch_items": {}, "items": [],
            "structure": None, "structures": OrderedDict(),
            "structure_lock": threading.RLock(), "structure_version": 0}


# ============================================================
# S1：clear / remove 释放 legacy
# ============================================================


class TestLegacyRelease:
    def test_clear_then_new_dataset_has_no_structure(self):
        client = _client()
        installed = _install(client, "pi_stacking")
        old_key = installed["structure_key"]
        assert client.post("/select/clear", follow_redirects=False).status_code in (200, 303)
        client.post("/select", data={"path": str(B_H5)})

        status = client.get("/api/structure/status",
                            params={"type": "pi_stacking"}).json()
        assert status["has_structure"] is False
        assert status["key"] == ""
        config = _config(client, "/pair/pi_stacking/0")
        assert config["structure_key"] == ""
        assert config["has_structure"] is False
        stale = client.get("/api/structure/topology", params={"k": old_key})
        assert stale.status_code == 409
        assert client.get("/api/structure/topology").status_code == 400

    def test_remove_last_installed_batch_clears_legacy(self):
        client = _client()
        installed = _install(client, "pi_stacking")
        old_key = installed["structure_key"]
        removed = client.post("/select/remove", data={"path": str(A_H5)})
        assert removed.status_code in (200, 303)
        status = client.get("/api/structure/status",
                            params={"type": "pi_stacking"}).json()
        assert status["has_structure"] is False
        assert status["key"] == ""
        assert client.get("/api/structure/topology",
                          params={"k": old_key}).status_code == 409
        assert client.get("/api/structure/topology").status_code == 400

    def test_legacy_fallback_requires_advisory_source(self):
        state = _empty_state()
        state["sources"] = [{"path": "a"}, {"path": "b"}]
        state["batch_items"] = {"a": [("t", "/x/a.h5", None)],
                                "b": [("u", "/x/b.h5", None)]}
        legacy = {"key": "legacy", "source": "b", "topology": "t",
                  "trajectory": "t2"}
        state["structure"] = legacy
        assert webapp._structure_for(state, "/x/a.h5") is None
        assert webapp._structure_for(state, "/x/b.h5") is legacy

    def test_remove_batch_falls_back_to_latest_registry(self):
        state = _empty_state()
        key = webapp._batch_key("/tmp/ds")
        state["sources"] = [{"path": key}]
        state["batch_items"] = {key: []}
        older = {"key": "o", "source": "other"}
        state["structures"] = OrderedDict([("other", older)])
        state["structure"] = {"key": "legacy", "source": key}
        webapp._remove_batch(state, "/tmp/ds")
        assert state["structure"] is older


# ============================================================
# S2：panels 带 figure
# ============================================================


def test_panels_data_includes_figure():
    client = _client()
    panels = client.get("/api/pair/pi_stacking/0/panels").json()
    pair = client.get("/api/pair/pi_stacking/0").json()
    assert "figure" in panels["data"]
    assert panels["data"]["figure"] == pair["figure"]


# ============================================================
# S7：并发安装/读取
# ============================================================


def test_concurrent_install_and_lookup(tmp_path):
    first = tmp_path / "a.pdb"
    second = tmp_path / "b.pdb"
    first.write_text(PDB)
    second.write_text(PDB_MOVED)
    state = _empty_state()
    state["sources"] = [{"path": "src"}]
    errors = []

    def writer():
        try:
            for index in range(8):
                path = first if index % 2 == 0 else second
                webapp._install_structure(state, path, path, "src")
        except Exception as error:  # pragma: no cover - 失败时用于断言
            errors.append(error)

    def reader():
        try:
            for _ in range(200):
                for path in (first, second):
                    webapp._structure_by_key(
                        state, structure.structure_fingerprint(
                            str(path), str(path)))
        except Exception as error:  # pragma: no cover
            errors.append(error)

    threads = [threading.Thread(target=writer),
               threading.Thread(target=reader),
               threading.Thread(target=reader)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert not errors
    assert len(state["structures"]) <= webapp.STRUCTURE_REGISTRY_LIMIT


# ============================================================
# S8：同路径文件变更不复用旧 Universe
# ============================================================


def test_same_path_change_gets_new_key_and_universe(tmp_path):
    path = tmp_path / "same.pdb"
    path.write_text(PDB)
    state = _empty_state()
    state["sources"] = [{"path": "src"}]
    first = webapp._install_structure(state, path, path, "src")
    first_universe = state["structure"]["universe"]
    path.write_text(PDB_MOVED)
    stamp = path.stat().st_mtime_ns + 1_000_000
    os.utime(path, ns=(stamp, stamp))
    second = webapp._install_structure(state, path, path, "src")
    assert first["structure_key"] != second["structure_key"]
    assert state["structure"]["universe"] is not first_universe


def test_load_universe_cache_uses_fingerprint(monkeypatch):
    created = []

    class FakeUniverse:
        class atoms:
            n_atoms = 1

        trajectory = [0]
        dimensions = None

    def fake(topology, trajectory):
        universe = FakeUniverse()
        created.append(universe)
        return universe

    monkeypatch.setattr(structure.mda, "Universe", fake)
    first = structure.load_universe("/x/a.tpr", "/x/a.xtc", "fp-1")
    second = structure.load_universe("/x/a.tpr", "/x/a.xtc", "fp-2")
    again = structure.load_universe("/x/a.tpr", "/x/a.xtc", "fp-1")
    assert first is not second
    assert again is first


# ============================================================
# S9：只校验指定 pair 的原子
# ============================================================


def test_alignment_checks_requested_pair_only():
    universe = structure.load_universe(str(AMBER_TPR), str(AMBER_XTC))
    interaction = load_interactions(str(A_H5 / "pi_stacking.h5"))[0]
    assert interaction.n_pairs > 4
    atom = interaction.groups[4][0].atoms[0]
    atom.atom_name = "ZZZ"
    assert structure.alignment_errors(universe, interaction, 4)
    assert structure.alignment_errors(universe, interaction, 0) == []


# ============================================================
# S10：gzip 不写文本缓存；registry LRU
# ============================================================


def test_gzip_cache_does_not_create_text_cache(tmp_path):
    path = tmp_path / "small.pdb"
    path.write_text(PDB)
    universe = structure.load_universe(str(path), str(path))
    universe.__dict__.pop("_dii_cif", None)
    universe.__dict__.pop("_dii_cif_gzip", None)
    compressed = structure.cached_cif_gzip(universe)
    assert "_dii_cif" not in universe.__dict__
    assert gzip.decompress(compressed).decode("utf-8") == structure.topology_cif(universe)
    assert "_dii_cif" not in universe.__dict__
    assert structure.cached_cif(universe).startswith("data_dii")
    assert "_dii_cif" in universe.__dict__


def test_registry_lru_moves_hit_to_end():
    first = {"key": "k1"}
    second = {"key": "k2"}
    registry = OrderedDict([("a", first), ("b", second)])
    state = _empty_state()
    state["structures"] = registry
    assert webapp._structure_by_key(state, "k1") is first
    assert list(registry) == ["b", "a"]


# ============================================================
# P2-6：status 无 type 回退 legacy
# ============================================================


def test_status_without_type_uses_legacy():
    client = _client()
    installed = _install(client, "pi_stacking")
    data = client.get("/api/structure/status").json()
    assert data["has_structure"] is True
    assert data["key"] == installed["structure_key"]
    client.post("/select/clear", follow_redirects=False)
    data = client.get("/api/structure/status").json()
    assert data["has_structure"] is False
    assert data["key"] == ""


# ============================================================
# 身份统一与安装原子性
# ============================================================


def test_mismatch_same_path_changed_fingerprint(tmp_path):
    top = tmp_path / "top.pdb"
    traj = tmp_path / "traj.pdb"
    top.write_text(PDB)
    traj.write_text(PDB)
    key = structure.structure_fingerprint(str(top), str(traj))
    structure_info = {"topology": str(top), "trajectory": str(traj),
                      "key": key}
    recorded = {"topology": str(top), "trajectory": str(traj)}
    assert webapp._structure_mismatch(structure_info, recorded) is False
    top.write_text(PDB + "ATOM      2  CA  ALA A   1       0.100   0.000   0.000\nEND\n")
    assert webapp._structure_mismatch(structure_info, recorded) is True


def test_mismatch_missing_recorded_file_is_mismatch(tmp_path):
    top = tmp_path / "top.pdb"
    top.write_text(PDB)
    structure_info = {"topology": str(top),
                      "trajectory": str(tmp_path / "missing.pdb"),
                      "key": "whatever"}
    recorded = {"topology": str(top),
                "trajectory": str(tmp_path / "missing.pdb")}
    assert webapp._structure_mismatch(structure_info, recorded) is True


def test_install_failure_leaves_state_clean(monkeypatch):
    sentinel = {"key": "old"}
    state = _empty_state()
    state["structure"] = sentinel
    monkeypatch.setattr(webapp, "load_universe",
                        lambda *args, **kwargs: (_ for _ in ()).throw(
                            ValueError("boom")))
    with pytest.raises(ValueError):
        webapp._install_structure(state, Path("/x/a.tpr"),
                                  Path("/x/a.xtc"), "src")
    assert state["structure"] is sentinel
    assert state["structures"] == OrderedDict()
    assert state["structure_version"] == 0


# ============================================================
# FIX-ALL-A2：load_universe 必须在结构锁之外
# ============================================================


def test_install_loads_universe_outside_structure_lock():
    source = __import__("inspect").getsource(webapp._install_structure)
    assert source.index("load_universe(") < source.index(
        "with _structure_lock(state)")


def test_lookup_is_not_blocked_by_slow_install(monkeypatch, tmp_path):
    import time

    started = threading.Event()

    class FakeUniverse:
        atoms = type("Atoms", (), {"n_atoms": 1})()
        trajectory = [0]
        dimensions = None

    def slow_load(*args, **kwargs):
        started.set()
        time.sleep(0.4)
        return FakeUniverse()

    monkeypatch.setattr(webapp, "load_universe", slow_load)
    state = _empty_state()
    state["sources"] = [{"path": "src"}, {"path": "src2"}]
    state["batch_items"] = {"src": [("t", "/x/a.h5", None)],
                            "src2": [("u", "/x/b.h5", None)]}
    state["structures"] = OrderedDict(
        [("src", {"key": "k1", "source": "src"})])
    thread = threading.Thread(
        target=webapp._install_structure,
        args=(state, tmp_path / "t.tpr", tmp_path / "t.xtc", "src2"))
    thread.start()
    assert started.wait(1.0)
    begin = time.perf_counter()
    assert webapp._structure_by_key(state, "k1") is not None
    webapp._structure_for(state, "/x/b.h5")
    elapsed = time.perf_counter() - begin
    assert elapsed < 0.2, elapsed
    thread.join()
