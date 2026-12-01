# -*- coding: utf-8 -*-
"""性能相关契约：结构不变量缓存（P0）、panels 合并 data（P2）、空转与进度（P3）。

缓存测试用真实 Amber D927 结构与 interaction_h5data；换结构用 GROMOS 真实数据。
"""

import re
from pathlib import Path

import pytest

from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.visualizers import structure

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
GROMOS_DIR = REPO_ROOT / "Tests" / "test_MD_case_gromos"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
STATIC_DIR = REPO_ROOT / "DuIvyInteractions" / "web" / "static"
STRUCTURE_JS = STATIC_DIR / "structure.js"
APP_CSS = STATIC_DIR / "app.css"
TPR = AMBER_DIR / "md.tpr"
XTC = AMBER_DIR / "md1ns.xtc"
GROMOS_TPR = GROMOS_DIR / "gromos53a6_md.tpr"
GROMOS_XTC = GROMOS_DIR / "gromos53a6_md10ns.xtc"
CACHE_ATTRS = ("_dii_chains", "_dii_classes")


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


@pytest.fixture(scope="module")
def amber():
    return structure.load_universe(str(TPR), str(XTC))


@pytest.fixture(scope="module")
def interaction():
    return load_interactions(str(H5_DATA_DIR / "hydrogen_bond.h5"))[0]


def _reset(universe) -> None:
    for attr in CACHE_ATTRS:
        universe.__dict__.pop(attr, None)


def _count_chains_calls(monkeypatch) -> list:
    calls = []
    original = structure.residue_chains

    def counted(universe):
        calls.append(universe)
        return original(universe)

    monkeypatch.setattr(structure, "residue_chains", counted)
    return calls


# ============================================================
# P0：结构不变量缓存
# ============================================================


def test_cached_chains_is_stable(amber):
    _reset(amber)
    assert structure.cached_chains(amber) is structure.cached_chains(amber)


def test_cached_chains_matches_pure(amber):
    _reset(amber)
    cached = structure.cached_chains(amber)
    pure = structure.residue_chains(amber)
    assert cached == pure
    for index in list(pure)[:3]:
        assert cached[index] == pure[index]


def test_cached_classes_is_stable_and_matches_pure(amber):
    _reset(amber)
    cached = structure.cached_classes(amber)
    assert cached is structure.cached_classes(amber)
    assert cached == structure._residue_classes(amber)


def test_interaction_expressions_computes_chains_once(monkeypatch, amber,
                                                      interaction):
    _reset(amber)
    calls = _count_chains_calls(monkeypatch)
    first = structure.interaction_expressions(interaction, 0, amber)
    second = structure.interaction_expressions(interaction, 0, amber)
    assert len(calls) == 1
    assert first == second


def test_topology_cif_computes_chains_once(monkeypatch, amber, interaction):
    _reset(amber)
    calls = _count_chains_calls(monkeypatch)
    first = structure.topology_cif(amber)
    second = structure.topology_cif(amber)
    assert len(calls) == 1
    assert first.startswith("data_dii")
    assert second.startswith("data_dii")


def test_new_universe_gets_its_own_cache(amber):
    gromos = structure.load_universe(str(GROMOS_TPR), str(GROMOS_XTC))
    _reset(amber)
    _reset(gromos)
    amber_chains = structure.cached_chains(amber)
    gromos_chains = structure.cached_chains(gromos)
    assert gromos_chains is structure.cached_chains(gromos)
    assert gromos_chains != amber_chains


def test_cached_expressions_match_uncached(amber, interaction):
    _reset(amber)
    first = structure.interaction_expressions(interaction, 0, amber)
    _reset(amber)
    second = structure.interaction_expressions(interaction, 0, amber)
    assert first == second
    assert first["residues"]


# ============================================================
# P2：panels 合并 /api/pair 数据
# ============================================================


def test_panels_carries_same_pair_data():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    panels = client.get("/api/pair/hydrogen_bond/0/panels").json()
    assert set(panels) == {"idx", "n_pairs", "head", "summary", "groups",
                           "data"}
    data = panels["data"]
    assert set(data) == {"groups", "existence", "pt_types", "n_frames",
                         "pair_label", "structure_mismatch", "figure"}
    pair = client.get("/api/pair/hydrogen_bond/0").json()
    for key in ("groups", "existence", "pt_types", "n_frames", "pair_label"):
        assert data[key] == pair[key], key


# ============================================================
# P3：轮询暂停 + pjax 进度条
# ============================================================


def _script() -> str:
    return STRUCTURE_JS.read_text(encoding="utf-8")


def _function_body(name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      _script(), re.S)
    assert match, f"missing function {name}"
    return match.group(0)


def test_poll_frame_pauses_when_hidden_or_dock_hidden():
    body = _function_body("pollFrame")
    assert "if (document.hidden) return;" in body
    assert 'document.getElementById("viewerDock")' in body
    assert "if (!dock || dock.hidden) return;" in body
    assert 'document.addEventListener("visibilitychange"' in _script()
    assert "if (document.hidden) {" in _script()
    assert "stopPlay();" in _script()
    assert "pollFrame();" in _script()


def test_css_has_routing_progress_bar():
    css = APP_CSS.read_text(encoding="utf-8")
    assert "@keyframes routing-bar" in css
    assert "body.routing::before" in css
    assert "animation: routing-bar" in css
