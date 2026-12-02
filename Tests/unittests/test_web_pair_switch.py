# -*- coding: utf-8 -*-
"""单对页页内切 pair：/panels 接口、三段 HTML 同源、前端无跳转切换。

用真实 h5（测试数据目录）渲染，不依赖浏览器；前端行为只做静态断言。
"""

import json
import re
from pathlib import Path

import pytest

H5_DATA_DIR = Path(__file__).resolve().parents[1] / "interaction_h5data"
WEB_DIR = Path(__file__).resolve().parents[2] / "DuIvyInteractions" / "web"
PAIR_JS = WEB_DIR / "static" / "pair.js"
STRUCTURE_JS = WEB_DIR / "static" / "structure.js"
PAIR_TEMPLATE = WEB_DIR / "templates" / "pair.html"
TYPE = "pi_stacking"
PAIR_URL = f"/pair/{TYPE}/1"
PANEL_KEYS = {"idx", "n_pairs", "head", "summary", "groups",
              "data"}
DATA_KEYS = {"groups", "existence", "pt_types", "n_frames",
             "pair_label", "structure_mismatch", "figure"}
SWAP_TARGETS = (("head", "pairHead"), ("summary", "pairSummary"),
                ("groups", "pairGroups"))
FIGURE_PATTERN = r'<script id="pairFigure"[^>]*>(.*?)</script>'


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app
    return TestClient(create_app())


@pytest.fixture
def client():
    client = _client()
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    return client


def _panels(client, idx: int = 1, name: str = TYPE) -> dict:
    response = client.get(f"/api/pair/{name}/{idx}/panels")
    assert response.status_code == 200
    return response.json()


# ============================================================
# /api/pair/{name}/{idx}/panels
# ============================================================


class TestPanelsEndpoint:
    def test_payload_shape(self, client):
        data = _panels(client)
        assert set(data) == PANEL_KEYS
        assert set(data["data"]) == DATA_KEYS
        assert data["idx"] == 1
        assert data["n_pairs"] == 10

    def test_fragments_carry_swap_targets(self, client):
        data = _panels(client)
        assert 'class="section-head"' in data["head"]
        assert 'id="pairTitle"' in data["head"]
        assert 'id="pairMeta"' in data["head"]
        assert 'id="pairSummaryBody"' in data["summary"]
        assert 'id="pairGroupsBody"' in data["groups"]

    def test_fragments_match_whole_page(self, client):
        """三段 HTML 与整页 include 的输出逐字一致（外包容器后子串相等）。"""
        page = client.get(PAIR_URL).text
        data = _panels(client)
        for key, wrapper in SWAP_TARGETS:
            block = '<div id="%s">%s</div>' % (wrapper, data[key])
            assert block in page, key

    def test_neighbour_pair_differs(self, client):
        assert _panels(client, 0)["summary"] != _panels(client, 1)["summary"]

    def test_out_of_range_returns_404(self, client):
        assert client.get(
            f"/api/pair/{TYPE}/10/panels").status_code == 404

    def test_unknown_type_returns_404(self, client):
        assert client.get("/api/pair/nope/0/panels").status_code == 404

    def test_pair_data_contract_unchanged(self, client):
        from DuIvyInteractions.web.app import PAIR_API_KEYS
        data = client.get(f"/api/pair/{TYPE}/1").json()
        assert set(data) == set(PAIR_API_KEYS)
        page = client.get(PAIR_URL).text
        match = re.search(FIGURE_PATTERN, page, re.S)
        assert match and json.loads(match.group(1)) == data["figure"]


# ============================================================
# 模板：可替换容器 + 无 JS 兜底
# ============================================================


class TestPairTemplate:
    def test_page_has_swap_targets_and_nav(self, client):
        html = client.get(PAIR_URL).text
        for _, wrapper in SWAP_TARGETS:
            assert 'id="%s"' % wrapper in html, wrapper
        assert html.count("data-pair-nav") == 2
        assert 'id="pairPrev"' in html and 'id="pairNext"' in html
        prev = re.search(r'<a[^>]*id="pairPrev"[^>]*>', html).group(0)
        assert 'href="/pair/%s/0?frame=0"' % TYPE in prev
        next_link = re.search(r'<a[^>]*id="pairNext"[^>]*>', html).group(0)
        assert 'href="/pair/%s/2?frame=0"' % TYPE in next_link

    def test_no_js_still_renders_content(self, client):
        html = client.get(PAIR_URL).text
        for token in ("summary", "occupancy", "meta-table", 'id="pairChart"',
                      'id="framesTable"', 'id="pairFigure"'):
            assert token in html, token

    def test_head_meta_wrapped_for_swap(self):
        text = PAIR_TEMPLATE.read_text(encoding="utf-8")
        assert '{% include "_pair_head.html" %}' in text
        assert '{% include "_pair_summary.html" %}' in text
        assert '{% include "_pair_groups.html" %}' in text


# ============================================================
# pair.js：页内切换（静态断言）
# ============================================================


def _pair_js() -> str:
    return PAIR_JS.read_text(encoding="utf-8")


def _function_body(text: str, name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name), text,
                      re.S)
    assert match, f"missing function {name}"
    return match.group(0)


class TestPairScript:
    def test_calls_panels_and_uses_data(self):
        text = _pair_js()
        body = _function_body(text, "switchPair")
        assert "/panels" in text
        assert "panelUrl(" in body
        assert "dataUrl(" not in text
        assert "Promise.all" not in body
        assert body.count("fetch(") == 1
        assert "panels.data" in body

    def test_replaces_sections_without_innerhtml(self):
        text = _pair_js()
        assert "innerHTML" not in text
        body = _function_body(text, "replaceSection")
        assert "DOMParser" in body
        assert "replaceChildren" in body

    def test_updates_chart_in_place(self):
        text = _pair_js()
        body = _function_body(text, "reactChart")
        assert "Plotly.react" in body
        assert "PLOT_CONFIG" in body

    def test_calls_structure_update_pair(self):
        text = _pair_js()
        body = _function_body(text, "updateStructure")
        assert "window.DiiStructure" in body
        assert "api.updatePair(payload)" in body
        assert "isMounted()" in body

    def test_updates_history_without_navigation(self):
        text = _pair_js()
        assert "history.replaceState" in text
        for token in ("location.href", "location.assign", "location.reload"):
            assert token not in text, token
        body = _function_body(text, "syncHistory")
        assert '"/pair/" + encodeURIComponent(cfg.type) + "/" + target' in body

    def test_switching_guard_and_frame_reset(self):
        text = _pair_js()
        body = _function_body(text, "switchPair")
        assert "if (switching" in body
        assert "switching = false;" in body
        apply = _function_body(text, "applyPairData")
        assert "frames.state.start = 0;" in apply
        assert "cfg.idx = target;" in apply

    def test_nav_binding_uses_data_attribute(self):
        text = _pair_js()
        assert 'closest("[data-pair-nav]")' in text
        assert "switchPair(cfg.idx + Number(" in text


# ============================================================
# structure.js：updatePair 重建背景层
# ============================================================


class TestStructureBackgroundRebuild:
    def test_update_pair_keeps_background(self):
        text = STRUCTURE_JS.read_text(encoding="utf-8")
        body = _function_body(text, "updatePair")
        assert "buildBackgroundLayers()" not in body
        for token in ("clearResidueLayers()", "clearMeasurements()",
                      "buildResidueLayers()"):
            assert token in body, token
        for token in ("TOPOLOGY_URL", "TRAJECTORY_URL", "loadTrajectoryOnce("):
            assert token not in body, token

    def test_background_cleanup_is_separate_from_pair_switch(self):
        text = STRUCTURE_JS.read_text(encoding="utf-8")
        body = _function_body(text, "clearResidueLayers")
        assert "backgroundRefs" not in body
        assert "residueRefs = [];" in body
        background = _function_body(text, "clearBackgroundLayers")
        assert "backgroundRefs" in background
        assert "residueRefs" not in background


# ============================================================
# Batch2：页内切 pair 的 chrome / URL / 代次守卫
# ============================================================


class TestPairSwitchChrome:
    def test_breadcrumb_and_title_follow_switch(self):
        text = _pair_js()
        body = _function_body(text, "syncPairChrome")
        assert "main.content .breadcrumb" in body
        assert 'last.textContent = "pair " + (target + 1)' in body
        assert 'document.title = "DII · "' in body
        apply = _function_body(text, "applyPairData")
        assert "syncPairChrome(target);" in apply
        assert "if (payload.n_frames) cfg.n_frames = payload.n_frames;" in apply

    def test_history_keeps_frame_param(self):
        text = _pair_js()
        body = _function_body(text, "syncHistory")
        assert '"?frame="' in body
        assert "frameParam()" in body
        assert "location.search" in _function_body(text, "frameParam")

    def test_async_guards_with_nav_and_frames_seq(self):
        text = _pair_js()
        assert "framesSeq" in text
        assert "function navSeq()" in text
        load = _function_body(text, "loadFramePage")
        assert "seq !== framesSeq" in load
        assert "nav !== navSeq()" in load
        switch = _function_body(text, "switchPair")
        assert "nav !== navSeq()" in switch

    def test_frames_failure_restores_buttons(self):
        body = _function_body(_pair_js(), "loadFramePage")
        assert "el.prev.disabled = state.start <= 0;" in body
        assert "el.next.disabled = state.next === null;" in body

    def test_panels_url_carries_current_frame(self):
        body = _function_body(_pair_js(), "panelUrl")
        assert '"?frame="' in body
        assert "frameParam()" in body
        assert 'if (frame !== "")' in body

    def test_png_filename_includes_pair_identity(self):
        body = _function_body(_pair_js(), "downloadChartPng")
        assert '"dii-pair-" + cfg.type + "-" + cfg.idx' in body


def test_panels_propagate_frame_to_head(client):
    default = _panels(client, 1)
    assert "frame=0" in default["head"]
    framed = client.get(f"/api/pair/{TYPE}/1/panels",
                        params={"frame": 7}).json()
    assert "frame=7" in framed["head"]
    assert "frame=0" not in framed["head"]
