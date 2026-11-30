# -*- coding: utf-8 -*-
"""结构级 CIF / 文件指纹 / HTTP 缓存契约（P1）。

覆盖：指纹稳定性与失效、拓扑/轨迹的 immutable 与 no-store 头、
pair 无关字节一致、CIF 无 B-factor 打标、panels/groups 字段收敛、
前端 URL 使用结构 key。
"""

import json
import re
from pathlib import Path

import pytest

from DuIvyInteractions.visualizers import structure

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
STATIC_DIR = REPO_ROOT / "DuIvyInteractions" / "web" / "static"
STRUCTURE_JS = STATIC_DIR / "structure.js"
TPR = AMBER_DIR / "md.tpr"
XTC = AMBER_DIR / "md1ns.xtc"
IMMUTABLE = "private, max-age=31536000, immutable"
NO_STORE = "no-store"
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)
ATOM_KEYS = {"name", "global_idx"}
GROUP_KEYS = {"label", "residue_selector", "is_water", "group_expression",
              "indices", "residue_indices", "atoms"}


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


@pytest.fixture
def client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    opened = client.post("/api/structure/select", data={
        "topology": str(TPR), "trajectory": str(XTC)})
    assert opened.status_code == 200
    return client


def _structure_key(client) -> str:
    html = client.get("/pair/hydrogen_bond/0").text
    config = json.loads(CONFIG_RE.search(html).group(1))
    return config["structure_key"]


# ============================================================
# 文件指纹
# ============================================================


def test_fingerprint_is_stable_and_16_hex(tmp_path):
    top = tmp_path / "top.pdb"
    traj = tmp_path / "traj.pdb"
    top.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\n")
    traj.write_text("same bytes")
    first = structure.structure_fingerprint(str(top), str(traj))
    second = structure.structure_fingerprint(str(top), str(traj))
    assert first == second
    assert re.fullmatch(r"[0-9a-f]{16}", first)


def test_fingerprint_changes_when_mtime_changes(tmp_path):
    top = tmp_path / "top.pdb"
    traj = tmp_path / "traj.pdb"
    top.write_text("top")
    traj.write_text("traj")
    before = structure.structure_fingerprint(str(top), str(traj))
    stamp = traj.stat().st_mtime_ns + 10_000_000
    os_utime = __import__("os").utime
    os_utime(traj, ns=(stamp, stamp))
    after = structure.structure_fingerprint(str(top), str(traj))
    assert before != after


def test_fingerprint_missing_file_is_empty(tmp_path):
    top = tmp_path / "top.pdb"
    top.write_text("top")
    assert structure.structure_fingerprint(str(top),
                                           str(tmp_path / "missing")) == ""


# ============================================================
# 结构级 CIF 缓存
# ============================================================


def test_cached_cif_computes_once(monkeypatch):
    universe = structure.load_universe(str(TPR), str(XTC))
    universe.__dict__.pop("_dii_cif", None)
    calls = []
    original = structure.topology_cif

    def counted(u):
        calls.append(u)
        return original(u)

    monkeypatch.setattr(structure, "topology_cif", counted)
    first = structure.cached_cif(universe)
    second = structure.cached_cif(universe)
    assert first is second
    assert len(calls) == 1
    assert first.startswith("data_dii")


# ============================================================
# HTTP 缓存头矩阵
# ============================================================


class TestCacheHeaders:
    def test_topology_immutable_with_matching_key(self, client):
        key = _structure_key(client)
        response = client.get("/api/structure/topology", params={"k": key})
        assert response.status_code == 200
        assert response.headers["cache-control"] == IMMUTABLE

    def test_topology_no_store_with_wrong_key(self, client):
        response = client.get("/api/structure/topology",
                              params={"k": "deadbeefdeadbeef"})
        assert response.status_code == 200
        assert response.headers["cache-control"] == NO_STORE

    def test_topology_no_store_without_key(self, client):
        response = client.get("/api/structure/topology")
        assert response.status_code == 200
        assert response.headers["cache-control"] == NO_STORE

    def test_topology_legacy_pair_params_are_ignored(self, client):
        key = _structure_key(client)
        modern = client.get("/api/structure/topology", params={"k": key})
        legacy = client.get("/api/structure/topology",
                            params={"type": "hydrogen_bond", "idx": 0,
                                    "v": 3, "k": key})
        assert legacy.status_code == 200
        assert legacy.content == modern.content
        assert legacy.headers["cache-control"] == IMMUTABLE

    def test_topology_is_pair_independent(self, client):
        key = _structure_key(client)
        first = client.get("/api/structure/topology",
                           params={"k": key, "type": "hydrogen_bond", "idx": 0})
        second = client.get("/api/structure/topology",
                            params={"k": key, "type": "pi_stacking", "idx": 3})
        assert first.content == second.content
        assert len(first.content) == len(second.content)

    def test_trajectory_immutable_with_matching_key(self, client):
        key = _structure_key(client)
        with client.stream("GET", "/api/structure/trajectory",
                           params={"k": key}) as response:
            assert response.status_code == 200
            assert response.headers["cache-control"] == IMMUTABLE

    def test_trajectory_no_store_with_wrong_key(self, client):
        with client.stream("GET", "/api/structure/trajectory",
                           params={"k": "0" * 16}) as response:
            assert response.status_code == 200
            assert response.headers["cache-control"] == NO_STORE

    def test_trajectory_no_store_without_key(self, client):
        with client.stream("GET", "/api/structure/trajectory") as response:
            assert response.status_code == 200
            assert response.headers["cache-control"] == NO_STORE


# ============================================================
# 结构级 CIF 内容与 payload 字段
# ============================================================


def test_cif_has_no_b_factor_tags(client):
    key = _structure_key(client)
    text = client.get("/api/structure/topology", params={"k": key}).text
    rows = [line.split() for line in text.splitlines()
            if line.startswith("ATOM ")]
    assert len(rows) > 100
    values = {float(row[-1]) for row in rows[:150]}
    assert values == {0.0}
    assert max(float(row[-1]) for row in rows[:150]) == 0.0


def test_pair_groups_carry_no_expression(client):
    data = client.get("/api/pair/hydrogen_bond/0").json()
    for group in data["groups"]:
        assert set(group) == GROUP_KEYS
        for atom in group["atoms"]:
            assert set(atom) == ATOM_KEYS


def test_group_expression_semantics_unchanged(client):
    data = client.get("/api/pair/water_bridge/0").json()
    water = [row for row in data["groups"] if row["is_water"]]
    assert len(water) == 1
    assert water[0]["group_expression"] == "chain W and resi 15689"
    protein = [row for row in data["groups"] if not row["is_water"]]
    assert all(row["group_expression"].startswith("chain ")
               for row in protein)
    assert all("b >" not in row["group_expression"] for row in data["groups"])


def test_structure_config_and_script_use_structure_key(client):
    html = client.get("/pair/hydrogen_bond/0").text
    config = json.loads(CONFIG_RE.search(html).group(1))
    assert config["structure_key"]
    js = STRUCTURE_JS.read_text(encoding="utf-8")
    for name in ("topologyUrl", "trajectoryUrl"):
        assert '"?k="' in js
    assert "structure_key" in js
    assert ".expression" not in js


def test_pair_page_stays_200_with_key(client):
    response = client.get("/pair/hydrogen_bond/0")
    assert response.status_code == 200
    config = json.loads(CONFIG_RE.search(response.text).group(1))
    assert config["structure_key"]
