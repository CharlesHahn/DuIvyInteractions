# -*- coding: utf-8 -*-
"""水链页（water_chain.html + water_chain.js）：侧栏入口、表单/结果 DOM、API 契约。

后端 `/water-chain` 路由与 `/api/water-chain` 由并行任务实现；本文件只做模板渲染与
前端静态契约断言（无浏览器）。
"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
TEMPLATE_DIR = WEB_DIR / "templates"
STATIC_DIR = WEB_DIR / "static"
APP_CSS = STATIC_DIR / "app.css"
WC_HTML = TEMPLATE_DIR / "water_chain.html"
WC_JS = STATIC_DIR / "water_chain.js"


@pytest.fixture(scope="module")
def env():
    """独立 jinja2 环境：只加载模板目录，不依赖 FastAPI app。"""
    from jinja2 import Environment, FileSystemLoader, select_autoescape

    return Environment(loader=FileSystemLoader(str(TEMPLATE_DIR)),
                       autoescape=select_autoescape(["html", "xml"]))


def _context(**overrides):
    context = {
        "title": "water chain",
        "browse_mode": "picker",
        "root": "/tmp/root",
        "current_topology": "/data/md.tpr",
        "current_trajectory": "/data/md.xtc",
        "from_selection": "resid 10:20",
        "to_selection": "resid 60:70",
        "max_waters": 8,
        "start": 0,
        "stop": 100,
        "stride": 1,
        "max_frames": 200,
    }
    context.update(overrides)
    return context


def _render(env, **overrides) -> str:
    return env.get_template("water_chain.html").render(_context(**overrides))


def _element(html: str, tag: str, element_id: str) -> str:
    match = re.search(r'<%s[^>]*id="%s"[^>]*>' % (tag, element_id), html)
    assert match, "missing <%s id=%s>" % (tag, element_id)
    return match.group(0)


def _function_body(name: str) -> str:
    source = WC_JS.read_text(encoding="utf-8")
    match = re.search(r"  function %s\(.*?\n  \}" % re.escape(name), source,
                      re.S)
    assert match, "missing function %s" % name
    return match.group(0)


class TestSidebarNav:
    def test_three_entries_include_water_chain(self, env):
        html = _render(env)
        aside = html[html.index('<aside class="sidebar">'):]
        for href in ('href="/?add=1"', 'href="/run"', 'href="/water-chain"'):
            assert href in aside, href
        assert "+ load" in aside
        assert "+ run" in aside
        assert "+ water chain" in aside
        assert "data-load-open" in aside
        assert aside.count('<a class="side-action"') == 3

    def test_side_actions_are_single_column(self):
        css = APP_CSS.read_text(encoding="utf-8")
        start = css.index(".side-actions {")
        block = css[start:css.index("}", start)]
        assert "grid-template-columns: minmax(0, 1fr);" in block
        assert "repeat(2" not in block


class TestWaterChainTemplate:
    def test_form_fields_and_result_containers(self, env):
        html = _render(env)
        for element_id, tag in (("wcTopology", "input"),
                                ("wcTrajectory", "input"),
                                ("wcBrowseTopology", "button"),
                                ("wcBrowseTrajectory", "button"),
                                ("wcFrom", "input"), ("wcTo", "input"),
                                ("wcMaxWaters", "input"),
                                ("wcStart", "input"), ("wcStop", "input"),
                                ("wcStride", "input"),
                                ("wcSubmit", "button"),
                                ("wcStatus", "span"),
                                ("wcSummary", "div"), ("wcTable", "div"),
                                ("wcChart", "div"), ("wcDownload", "a")):
            _element(html, tag, element_id)

    def test_download_link_names_h5_file(self, env):
        html = _render(env)
        link = _element(html, "a", "wcDownload")
        assert "download" in link
        assert "download water_chain.h5" in html
        assert "download CSV" not in html

    def test_paths_are_prefilled_and_defaults_match_contract(self, env):
        html = _render(env)
        assert 'value="/data/md.tpr"' in _element(html, "input", "wcTopology")
        assert 'value="/data/md.xtc"' in _element(html, "input", "wcTrajectory")
        assert 'value="8"' in _element(html, "input", "wcMaxWaters")
        assert 'value="0"' in _element(html, "input", "wcStart")
        assert 'value="100"' in _element(html, "input", "wcStop")
        assert 'value="1"' in _element(html, "input", "wcStride")
        assert "max_frames=200" in html

    def test_selections_prefilled_with_examples(self, env):
        html = _render(env)
        assert "resid 10:20" in _element(html, "input", "wcFrom")
        assert "resid 60:70" in _element(html, "input", "wcTo")
        assert "MDAnalysis selection" in html

    def test_server_mode_reuses_filepick_modal(self, env):
        html = _render(env, browse_mode="server")
        assert 'id="filepickModal" data-root="/tmp/root"' in html
        assert "/static/filepick.js" in html

    def test_picker_mode_has_no_filepick(self, env):
        html = _render(env)
        assert 'id="filepickModal"' not in html
        assert "/static/filepick.js" not in html

    def test_scripts_load_plotly_once_and_page_script(self, env):
        html = _render(env)
        assert 'src="/static/plotly-basic.min.js" data-once' in html
        assert 'src="/static/water_chain.js"' in html
        assert html.index('src="/static/plotly-basic.min.js"') < html.index(
            'src="/static/water_chain.js"')


class TestWaterChainScript:
    def test_posts_json_to_contract_endpoint(self):
        text = WC_JS.read_text(encoding="utf-8")
        for token in ('"/api/water-chain"', 'method: "POST"',
                      '"Content-Type": "application/json"',
                      "JSON.stringify(data)", "topology", "trajectory",
                      "from_selection", "to_selection", "max_waters",
                      "start", "stop", "stride"):
            assert token in text, token

    def test_renders_summary_table_chart_download(self):
        text = WC_JS.read_text(encoding="utf-8")
        for token in ("renderSummary", "renderTable", "renderChart",
                      "renderDownload", "TABLE_LIMIT = 200",
                      "PATH_LIMIT = 20", "Plotly.newPlot",
                      'getElementById("wcDownload")',
                      'label.className = "k"', 'shown.className = "v"'):
            assert token in text, token

    def test_table_renders_first_200_rows_only(self):
        body = _function_body("renderTable")
        assert "TABLE_LIMIT" in body
        assert "frames.slice(0, TABLE_LIMIT)" in body
        assert "showing first " in body

    def test_path_column_truncates_long_chains(self):
        body = _function_body("formatPath")
        assert "PATH_LIMIT" in body
        assert '" …"' in body

    def test_plotly_missing_degrades_to_table(self):
        body = _function_body("renderChart")
        assert "typeof Plotly" in body
        assert "see the table above" in body

    def test_submit_error_and_loading_states(self):
        body = _function_body("onSubmit")
        assert "setStatus(" in body
        assert "running water-chain analysis…" in body
        assert "catch(function (error)" in body
        assert "submitBtn.disabled = false;" in body
        read = _function_body("readJson")
        assert "data.error" in read

    def test_browse_prefers_filepick_and_falls_back_to_api_pick(self):
        body = _function_body("bindBrowse")
        assert "window.DiiFilePick" in body
        assert 'getElementById("filepickModal")' in body
        assert "PICK_URL" in body
        text = WC_JS.read_text(encoding="utf-8")
        assert 'PICK_URL = "/api/pick"' in text
        assert 'PICK_BODY = "mode=file&kind=structure"' in text

    def test_no_document_keydown_or_innerhtml(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert "innerHTML" not in text
        assert 'document.addEventListener("keydown"' not in text
        assert "addEventListener" in text


def test_route_renders_page_with_context(monkeypatch, tmp_path):
    """后端并行实现 /water-chain；断言模板被真实上下文渲染（失败即契约漂移）。"""
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    resp = TestClient(create_app()).get("/water-chain")
    assert resp.status_code == 200
    html = resp.text
    assert 'id="wcTopology"' in html
    assert 'id="wcSubmit"' in html
    assert 'src="/static/water_chain.js"' in html
