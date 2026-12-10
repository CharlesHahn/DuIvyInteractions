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
WC_PICK_JS = STATIC_DIR / "water_chain_pick.js"
WC_VIEW_JS = STATIC_DIR / "water_chain_view.js"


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
        assert aside.count('class="side-action ') == 3
        for modifier in ("side-action-load", "side-action-run",
                         "side-action-chain"):
            assert modifier in aside, modifier

    def test_side_action_palettes_and_typography(self):
        css = APP_CSS.read_text(encoding="utf-8")
        start = css.index(".side-action {")
        base = css[start:css.index("}", start)]
        assert "display: flex;" in base
        assert "align-items: center;" in base
        assert "gap: 9px;" in base
        assert "font-size: 13px;" in base
        assert "font-weight: 600;" in base
        assert "padding: 8px 10px;" in base
        assert "border: 1px solid var(--border);" in base
        assert "background: var(--surface);" in base
        assert "text-align: left;" in base
        dot = css[css.index(".side-action::before {"):]
        dot = dot[:dot.index("}")]
        assert "width: 7px;" in dot
        assert "height: 7px;" in dot
        assert "border-radius: 50%;" in dot
        for selector, color in (
                (".side-action-load::before", "#6366f1"),
                (".side-action-run::before", "#14b8a6"),
                (".side-action-chain::before", "#d97706")):
            rule = css[css.index(selector + " {"):]
            rule = rule[:rule.index("}")]
            assert color in rule, selector
        section = css[start:css.index(".side-batch {", start)]
        for old_color in ("#eef2ff", "#c7d2fe", "#3730a3", "#f0fdfa",
                          "#99f6e4", "#0f766e", "#fff7ed", "#fed7aa",
                          "#9a3412"):
            assert old_color not in section, old_color
        assert "dashed" not in section
        hover = css[css.index(".side-action:hover {"):]
        hover = hover[:hover.index("}")]
        assert "background: var(--surface-2);" in hover
        assert "border-color: var(--border-strong);" in hover
        assert "color: var(--text);" in hover

    def test_run_status_margin_is_scoped(self):
        css = APP_CSS.read_text(encoding="utf-8")
        assert ".run-actions .run-status { margin: 0; }" in css
        start = css.index(".run-status {")
        global_rule = css[start:css.index("}", start)]
        assert "margin: 12px 0 0;" in global_rule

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
                                ("wcCancel", "button"),
                                ("wcLoadH5", "button"),
                                ("wcLoadStatus", "span"),
                                ("wcOutputDir", "input"),
                                ("wcBrowseOutput", "button"),
                                ("wcOutputPath", "p"),
                                ("wcStatus", "span"),
                                ("wcWaterStats", "div"),
                                ("wcSummary", "div"), ("wcTable", "div"),
                                ("wcPathCanonical", "button"),
                                ("wcPathUnion", "button"),
                                ("wcChart", "div"), ("wcDownload", "a"),
                                ("wcProgress", "progress"),
                                ("wcProgressWrap", "div"),
                                ("wcProgressText", "span")):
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

    def test_output_dir_field_and_hint(self, env):
        html = _render(env)
        output = _element(html, "input", "wcOutputDir")
        assert 'placeholder="blank = temporary file + download"' in output
        # 排版精简：不再有这条 output 说明
        assert "blank writes a temporary file" not in html

    def test_background_progress_area(self, env):
        html = _render(env)
        wrap = _element(html, "div", "wcProgressWrap")
        assert "hidden" in wrap
        progress = _element(html, "progress", "wcProgress")
        assert 'max="100"' in progress
        assert 'value="0"' in progress
        assert "0 / ? frames" in html
        assert "runs in background" in html
        assert "at most" not in html
        assert "max_frames" not in html
        css = APP_CSS.read_text(encoding="utf-8")
        rule = css[css.index(".wc-progress progress {"):]
        rule = rule[:rule.index("}")]
        assert "flex: 1;" in rule
        assert "width: auto;" in rule
        assert "height: 8px;" in rule
        assert "border-radius: 4px;" in rule
        assert "accent-color: var(--accent);" in rule
        assert "width: 220px" not in rule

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

    def test_submit_starts_background_task(self):
        body = _function_body("onSubmit")
        assert "clearPoll();" in body
        assert "resetProgress();" in body
        assert "starting water-chain task…" in body
        assert "result.task" in body
        assert "startPoll();" in body
        assert "catch(function (error)" in body
        assert "finishWithError(error)" in body
        read = _function_body("readJson")
        assert "data.error" in read

    def test_polling_done_and_failed_branches(self):
        body = _function_body("pollStatus")
        assert "STATUS_URL" in body
        assert 'status.state === "done"' in body
        assert 'status.state === "failed"' in body
        assert "task !== activeTask" in body
        assert "clearPoll();" in body
        assert "render(status);" in body
        assert "finishBusy();" in body
        assert "finishWithError(" in body

    def test_progress_updates_and_indeterminate(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert 'STATUS_URL = "/api/water-chain/status/"' in text
        assert "POLL_INTERVAL_MS = 500" in text
        assert "setInterval(pollStatus, POLL_INTERVAL_MS)" in text
        assert "clearInterval(pollTimer)" in text
        body = _function_body("updateProgress")
        assert 'removeAttribute("value")' in body
        assert "loading trajectory…" in body
        assert "progressEl.value = percent;" in body
        assert "frames (" in body
        assert "%)" in body
        reset = _function_body("resetProgress")
        assert "progressEl.value = 0;" in reset
        assert "0 / ? frames" in reset

    def test_poll_timer_cleared_on_unload_and_pjax(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert 'window.addEventListener("beforeunload", clearPoll)' in text
        assert "window.DiiRouter.onBeforeSwap" in text
        assert "__diiWaterChainRouterBound" in text
        assert "window.__diiWcClearPoll" in text

    def test_browse_prefers_filepick_and_falls_back_to_api_pick(self):
        body = _function_body("bindBrowse")
        assert "window.DiiFilePick" in body
        assert 'getElementById("filepickModal")' in body
        assert "PICK_URL" in body
        text = WC_JS.read_text(encoding="utf-8")
        assert 'PICK_URL = "/api/pick"' in text
        assert 'PICK_BODY = "mode=file&kind=structure"' in text

    def test_cancel_and_url_restore(self):
        text = WC_JS.read_text(encoding="utf-8")
        for token in ("wcCancel", 'CANCEL_URL = "/api/water-chain/cancel/"',
                      "function cancelTask", "cancelling…",
                      "function taskFromUrl", 'TASK_PARAM = "task"',
                      "url.searchParams.set(TASK_PARAM, nextTask)",
                      "url.searchParams.delete(TASK_PARAM)",
                      "function restoreTask", "restoring task…",
                      'cancelBtn.addEventListener("click", cancelTask)',
                      "restoreTask();"):
            assert token in text, token
        poll = _function_body("pollStatus")
        assert 'status.state === "cancelled"' in poll
        assert "error.status === 404" in poll
        assert "clearTaskFromUrl();" in poll
        submit = _function_body("onSubmit")
        assert "clearTaskFromUrl();" in submit
        assert "hideCancel();" in submit
        assert "showCancel();" in submit
        assert "setTaskInUrl(activeTask);" in submit

    def test_progress_wrap_visibility(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert ('var progressWrap = document.getElementById("wcProgressWrap");'
                in text)
        assert "function showProgress()" in text
        assert "function hideProgress()" in text
        submit = _function_body("onSubmit")
        assert "showProgress();" in submit
        assert "hideProgress();" in submit
        restore = _function_body("restoreTask")
        assert "showProgress();" in restore
        poll = _function_body("pollStatus")
        assert "hideProgress();" in poll
        assert "showProgress();" not in poll
        failed = _function_body("finishWithError")
        assert "hideProgress();" in failed

    def test_output_dir_payload_and_browse_mode(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert 'output_dir: textOf("wcOutputDir")' in text
        assert 'PICK_BODY = "mode=file&kind=structure"' in text
        assert 'PICK_DIR_BODY = "mode=dir"' in text
        assert 'bindBrowse("wcBrowseOutput", "wcOutputDir", "dir")' in text
        assert 'kind: wantDir ? "dir" : "file"' in text
        assert "body: wantDir ? PICK_DIR_BODY : PICK_BODY" in text

    def test_output_path_rendered_on_done(self):
        text = WC_JS.read_text(encoding="utf-8")
        body = _function_body("renderOutputPath")
        assert '"saved to " + String(path)' in body
        assert 'outputEl.classList.add("hidden")' in body
        render = _function_body("render")
        assert "renderOutputPath(result.output_path)" in render
        assert render.index("renderDownload(result.download)") < render.index(
            "renderOutputPath(result.output_path)")

    def test_water_stats_table(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert "STATS_LIMIT = 20" in text
        body = _function_body("renderWaterStats")
        assert ".slice(0, STATS_LIMIT)" in body
        assert "no water participation" in body
        render = _function_body("render")
        assert "renderWaterStats(result.water_participation || [])" in render
        mount = _function_body("mountResult3D")
        assert "water_participation: status.water_participation || []" in mount
        assert "frames: status.frames || []" in mount
        assert "frame_paths_union: status.frame_paths_union || {}" in mount

    def test_no_document_keydown_or_innerhtml(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert "innerHTML" not in text
        assert 'document.addEventListener("keydown"' not in text
        assert "addEventListener" in text


def _pick_function(name: str) -> str:
    source = WC_PICK_JS.read_text(encoding="utf-8")
    match = re.search(r"  function %s\(.*?\n  \}" % re.escape(name),
                      source, re.S)
    assert match, "missing function %s" % name
    return match.group(0)


class TestWaterChainPicker:
    def test_head_meta_marks_structure_csp(self, env):
        html = _render(env)
        assert '<meta name="dii-structure-csp" content="1">' in html
        assert html.index('name="dii-structure-csp"') < html.index("</head>")

    def test_pick_buttons_in_input_row(self, env):
        html = _render(env)
        for input_id, button_id, label in (
                ("wcFrom", "wcPickFromBtn", "pick from 3D"),
                ("wcTo", "wcPickToBtn", "pick to 3D")):
            row = re.search(
                r'<div class="run-input-row">(?:(?!</div>).)*id="%s".*?</div>'
                % input_id, html, re.S)
            assert row, "input row for %s missing" % input_id
            # selection 与 pick 同一行（现代 attached input group）
            assert 'id="%s"' % button_id in row.group(0)
            assert label in row.group(0)
        assert "wc-pick-row" not in html
        for legacy in ('"wcPreviewLoad"', '"wcPickFrom"', '"wcPickTo"',
                       '"wcPickClear"', "wc-picker-panel", "wc-pick-mode"):
            assert legacy not in html, legacy

    def test_run_grid_layout(self, env):
        html = _render(env)
        assert 'class="wc-run-grid"' in html
        assert 'class="wc-quick-row"' in html
        assert '<label for="wcStart">start</label>' in html
        assert ('<label for="wcStop" title="stop is exclusive">stop</label>'
                in html)
        assert '<label for="wcStride">step</label>' in html
        assert 'id="wcStride"' in html
        for name in ("wc-field-topology", "wc-field-trajectory",
                     "wc-field-output", "wc-field-from", "wc-field-to",
                     "wc-field-max-waters", "wc-field-start",
                     "wc-field-stop", "wc-field-stride"):
            assert name in html, name
        css = APP_CSS.read_text(encoding="utf-8")
        grid = css[css.index(".wc-run-grid {"):]
        grid = grid[:grid.index("}")]
        assert "repeat(12, minmax(0, 1fr))" in grid
        paths = css[css.index(".wc-field-topology,"):]
        paths = paths[:paths.index("}")]
        assert "grid-column: span 4;" in paths
        quick = css[css.index(".wc-quick-row {"):]
        quick = quick[:quick.index("}")]
        assert "grid-column: span 12;" in quick
        assert ("grid-template-columns: minmax(0, 3fr) minmax(0, 3fr)\n"
                "                         repeat(4, minmax(0, 1fr));") in quick
        numeric = css[css.index('.wc-quick-row input[type="number"] {'):]
        numeric = numeric[:numeric.index("}")]
        assert "width: 100%;" in numeric
        assert "min-width: 0;" in numeric
        assert ".wc-pick-row" not in css
        assert ("@media (max-width: 900px) {\n"
                "  .wc-field-topology,\n"
                "  .wc-field-trajectory,\n"
                "  .wc-field-output { grid-column: span 6; }\n"
                "  .wc-quick-row { grid-template-columns: repeat(2, minmax(0, 1fr)); }\n"
                "  .wc-field-from,\n"
                "  .wc-field-to { grid-column: span 2; }\n"
                "}") in css
        assert ("@media (max-width: 640px) {\n"
                "  .wc-page-head { flex-wrap: wrap; }\n"
                "  .wc-page-head .section-head-actions { justify-content: flex-start; }\n"
                "  .wc-quick-row { grid-template-columns: repeat(2, minmax(0, 1fr)); }\n"
                "  .wc-field-from,\n"
                "  .wc-field-to { grid-column: span 2; }\n"
                "}") in css

    def test_attached_input_group_css(self):
        css = APP_CSS.read_text(encoding="utf-8")
        group = css[css.index(".wc-run-grid .run-input-row {"):]
        group = group[:group.index("}")]
        assert "display: flex;" in group
        assert "gap: 0;" in group
        assert "border: 1px solid var(--border-strong);" in group
        assert "border-radius: 9px;" in group
        assert "overflow: hidden;" in group
        assert "background: var(--surface);" in group
        focus = css[css.index(".wc-run-grid .run-input-row:focus-within {"):]
        focus = focus[:focus.index("}")]
        assert "border-color: var(--accent);" in focus
        assert "box-shadow:" in focus
        input_rule = css[css.index(".wc-run-grid .run-input-row input {"):]
        input_rule = input_rule[:input_rule.index("}")]
        assert "border: 0;" in input_rule
        assert "border-radius: 0;" in input_rule
        button_rule = css[css.index(".wc-run-grid .run-input-row button {"):]
        button_rule = button_rule[:button_rule.index("}")]
        assert "border-left: 1px solid var(--border-strong);" in button_rule
        assert "border-radius: 0;" in button_rule
        assert "white-space: nowrap;" in button_rule

    def test_quick_row_groups_six_fields(self, env):
        html = _render(env)
        quick = html[html.index('class="wc-quick-row"'):]
        quick = quick[:quick.index('class="wc-run-toolbar"')]
        for element_id in ("wcFrom", "wcTo", "wcMaxWaters", "wcStart",
                           "wcStop", "wcStride"):
            assert 'id="%s"' % element_id in quick, element_id
        for label in ("from selection", "to selection", "max waters",
                      "start", "stop", "step"):
            assert label in quick, label

    def test_run_toolbar_primary_and_status(self, env):
        html = _render(env)
        toolbar = html[html.index('class="wc-run-toolbar"'):]
        toolbar = toolbar[:toolbar.index("</div>")]
        for element_id in ("wcSubmit", "wcCancel", "wcStatus"):
            assert 'id="%s"' % element_id in toolbar, element_id
        submit = _element(html, "button", "wcSubmit")
        assert "btn-primary" in submit
        cancel = _element(html, "button", "wcCancel")
        assert "hidden" in cancel
        assert "btn-primary" not in cancel
        css = APP_CSS.read_text(encoding="utf-8")
        assert ".wc-run-toolbar .run-status { margin: 0; }" in css
        rule = css[css.index(".wc-run-toolbar {"):]
        rule = rule[:rule.index("}")]
        assert "align-items: center;" in rule

    def test_load_h5_entry_sits_in_page_head(self, env):
        html = _render(env)
        head = html[html.index('class="section-head'):]
        head = head[:head.index('class="panel"')]
        assert 'class="section-head-actions"' in head
        assert 'id="wcLoadH5"' in head
        assert 'id="wcLoadStatus"' in head
        # 不再塞进 inputs 表单/标题
        assert "wc-panel-head" not in html
        assert '<h2>inputs</h2>' in html
        panel = html[html.index('class="panel"'):html.index('id="wcResult"')]
        assert 'id="wcLoadH5"' not in panel
        assert 'id="wcLoadStatus"' not in panel
        css = APP_CSS.read_text(encoding="utf-8")
        rule = css[css.index(".section-head-actions {"):]
        rule = rule[:rule.index("}")]
        assert "display: flex;" in rule
        assert "align-items: center;" in rule
        assert "gap: 10px;" in rule
        assert "flex-wrap: wrap;" in rule
        assert "justify-content: flex-end;" in rule
        assert ".section-head-actions .run-status { margin: 0; }" in css
        assert ".wc-page-head { flex-wrap: wrap; }" in css

    def test_load_h5_flow(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert 'LOAD_URL = "/api/water-chain/load"' in text
        assert 'H5_PICK_BODY = "mode=file&kind=h5"' in text
        load = _function_body("loadH5")
        assert "JSON.stringify({ h5: h5 })" in load
        assert "activeTask = task;" in load
        assert "busy = true;" in load
        assert "submitBtn.disabled = true;" in load
        assert "setTaskInUrl(task);" in load
        assert "startPoll();" in load
        assert "busy = false;" in load
        assert "submitBtn.disabled = false;" in load
        choose = _function_body("chooseH5")
        assert 'picker.open({ kind: "h5", onPick: loadH5 })' in choose
        assert "body: H5_PICK_BODY" in choose
        assert "loadButton.addEventListener(\"click\", chooseH5)" in text

    def test_filepick_supports_h5_mode(self):
        text = (STATIC_DIR / "filepick.js").read_text(encoding="utf-8")
        for token in ('KIND_H5 = "h5"',
                      'TITLE_H5 = "select water_chain.h5"',
                      "function isH5File", 'H5_SUFFIX = ".h5"',
                      "state.kind === KIND_DIR || state.kind === KIND_H5",
                      "opts.kind === KIND_H5",
                      "isH5File(file.name)"):
            assert token in text, token
        assert "kind=dataset" in text
        # h5 模式不显示 "use this folder"
        assert 'useFolderBtn.classList.toggle("hidden", !dir)' in text
        # 结构文件模式保持原逻辑
        assert "isStructureFile(file.name)" in text

    def test_summary_histogram_removed_and_path_mode_markup(self, env):
        html = _render(env)
        # 不再有独立的大直方图 panel
        assert "chain length distribution" not in html
        assert "wc-histogram" not in html
        assert 'id="wcHistogram"' not in html
        canonical = _element(html, "button", "wcPathCanonical")
        union = _element(html, "button", "wcPathUnion")
        assert "active" in canonical
        assert "active" not in union
        assert "canonical path" in html
        assert "all shortest" in html
        css = APP_CSS.read_text(encoding="utf-8")
        assert ".wc-path-mode .btn.active" in css

    def test_summary_mini_histogram(self):
        text = WC_JS.read_text(encoding="utf-8")
        for token in ("MINI_BAR_MAX = 22", "function histogramCounts",
                      "function miniHistogram", "function appendSummaryHistogram",
                      'hist.className = "wc-mini-hist"',
                      'bar.className = "wc-mini-bar"',
                      'hist.id = "wcHistogram"',
                      'bar.title = index + ": " + count',
                      "Math.max(1,", "count / (max || 1) * MINI_BAR_MAX",
                      '"no data"', "appendSummaryHistogram(summary);"):
            assert token in text, token
        # 不再使用 Plotly 大图
        assert "HISTOGRAM_HEIGHT" not in text
        assert "renderHistogram" not in text
        assert "Plotly.newPlot(histogramEl" not in text
        summary = text[text.index("var SUMMARY_FIELDS"):]
        summary = summary[:summary.index("];")]
        assert "n_waters_histogram" not in summary
        css = APP_CSS.read_text(encoding="utf-8")
        hist = css[css.index(".wc-mini-hist {"):]
        hist = hist[:hist.index("}")]
        assert "width: 120px;" in hist
        assert "height: 26px;" in hist
        assert "align-items: flex-end;" in hist
        bar = css[css.index(".wc-mini-bar {"):]
        bar = bar[:bar.index("}")]
        assert "flex: 1 1 0;" in bar
        assert "min-width: 2px;" in bar
        assert "background: var(--chart-primary);" in bar

    def test_path_mode_switch_uses_union_selectors(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ("frame_paths_union", "framePathsUnion",
                      "var pathMode = \"canonical\"",
                      "function frameSelectors",
                      "function setPathMode",
                      "function updatePathModeButtons",
                      "wcPathCanonical", "wcPathUnion",
                      "union of", "no all-shortest union data"):
            assert token in text, token
        mount = _view_function("mount")
        assert "framePathsUnion = opts.frame_paths_union || {};" in mount
        assert 'pathMode = "canonical";' in mount
        select = _view_function("frameSelection")
        assert "var all = frameSelectors(frame);" in select
        render = _view_function("renderPathForFrame")
        assert "var index = resultIndexForFrame(frame);" in render
        assert "loadOverlay(index)" in render
        assert "if (unionMode) return null;" in _view_function(
            "buildOverlayLayers")
        frame_select = _view_function("frameSelectors")
        assert "framePathsUnion[String(frame)]" in frame_select
        union_js = _view_function("setPathMode")
        assert 'pathMode = next;' in union_js
        assert "renderPathForFrame(frame" in union_js

    def test_conserved_waters_canonical_hint(self, env):
        html = _render(env)
        assert "canonical shortest path" in html
        assert "only that canonical path is counted" in html

    def test_pick_modal_markup(self, env):
        html = _render(env)
        modal = _element(html, "div", "wcPickModal")
        assert "wc-pick-modal" in modal
        assert "hidden" in modal
        for element_id, tag in (("wcPickTitle", "span"),
                                ("wcViewer", "div"),
                                ("wcPickStatus", "span"),
                                ("wcPickClose", "button"),
                                ("wcPickUse", "button"),
                                ("wcPickCancel", "button")):
            _element(html, tag, element_id)
        assert "disabled" in _element(html, "button", "wcPickUse")
        assert "wc-pick-viewer" in _element(html, "div", "wcViewer")
        assert "hidden" in _element(html, "button", "wcCancel")
        assert "conserved waters" in html

    def test_molstar_scripts_precede_picker(self, env):
        html = _render(env)
        assert 'href="/static/vendor/molstar.css"' in html
        assert 'src="/static/vendor/molstar.js" data-once' in html
        assert html.index('src="/static/vendor/molstar.js"') < html.index(
            'src="/static/water_chain_pick.js"')
        assert html.index('src="/static/water_chain_pick.js"') < html.index(
            'src="/static/water_chain.js"')

    def test_pick_modal_fixed_size_css(self):
        css = APP_CSS.read_text(encoding="utf-8")
        modal = css[css.index(".wc-pick-modal {"):]
        modal = modal[:modal.index("}")]
        assert "position: fixed;" in modal
        assert "rgba(" in modal
        panel = css[css.index(".wc-pick-panel {"):]
        panel = panel[:panel.index("}")]
        assert "width: min(1080px, 94vw);" in panel
        assert "height: min(720px, 86vh);" in panel
        assert "100vw" not in panel and "100vh" not in panel
        viewer = css[css.index(".wc-pick-viewer {"):]
        viewer = viewer[:viewer.index("}")]
        assert "position: relative;" in viewer
        assert "width: 100%;" in viewer
        assert "height: 100%;" in viewer
        assert "overflow: hidden;" in viewer
        assert "position: fixed" not in viewer
        assert ".wc-pick-panel { width: 94vw; }" in css
        # Mol* 内部 div 需要 100% 尺寸，否则画布可能按视口撑开
        assert ".wc-pick-viewer > div { width: 100%; height: 100%; }" in css


class TestWaterChainPickScript:
    def test_open_requests_preview_and_mounts_modal_first(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert "function openPicker(nextMode)" in text
        # 不在页面加载时预载：只有两个按钮监听调用 openPicker
        assert text.count("openPicker(") == 3
        assert "loadPreview" not in text
        body = _pick_function("openPicker")
        assert "PREVIEW_URL" in body
        assert 'modal.classList.remove("hidden")' in body
        assert body.index('modal.classList.remove("hidden")') < body.index(
            "molstar.Viewer.create")
        assert 'notify("select topology and trajectory first")' in body

    def test_preview_requires_topology_and_trajectory(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        body = _pick_function("openPicker")
        assert ('var trajectory = String(trajectoryInput.value || "").trim();'
                in body)
        assert "if (!topology || !trajectory)" in body
        assert "trajectoryInput" in text
        assert "!trajectoryInput" in text
        assert ("JSON.stringify({ topology: topology, trajectory: trajectory })"
                in body)

    def test_viewer_options_match_pair_page(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("layoutIsExpanded: false",
                      "layoutShowControls: true",
                      "layoutShowLeftPanel: true",
                      "collapseLeftPanel: true",
                      "collapseRightPanel: false",
                      "layoutShowSequence: true",
                      "layoutShowLog: false",
                      "layoutShowRemoteState: false",
                      "viewportShowControls: true",
                      "viewportShowSettings: true",
                      "viewportShowSelectionMode: false",
                      "viewportShowAnimation: true",
                      "viewportShowTrajectoryControls: true"):
            assert token in text, token
        assert "layoutShowControls: false" not in text
        assert "viewportShowControls: false" not in text

    def test_default_preset_is_cartoon_before_load(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert ('DEFAULT_PRESET_CONFIG = '
                '"structure.default-representation-preset"') in text
        assert 'CARTOON_PRESET = "polymer-cartoon"' in text
        body = _pick_function("openPicker")
        assert ("viewer.plugin.config.set(DEFAULT_PRESET_CONFIG, "
                "CARTOON_PRESET)") in body
        assert body.index("DEFAULT_PRESET_CONFIG, CARTOON_PRESET") < body.index(
            "loadStructureFromUrl")

    def test_wait_for_structure_before_clear(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("STRUCTURE_WAIT_INTERVAL_MS = 100",
                      "STRUCTURE_WAIT_TIMEOUT_MS = 5000",
                      "function waitForStructure", "no structure after "):
            assert token in text, token
        body = _pick_function("openPicker")
        assert body.index("waitForStructure()") < body.index(
            "clearDefaultComponents()")
        wait = _pick_function("waitForStructure")
        assert "structures()" in wait
        assert "setTimeout(poll, STRUCTURE_WAIT_INTERVAL_MS)" in wait

    def test_clear_defaults_logs_removed_and_resizes(self):
        clear = _pick_function("clearDefaultComponents")
        assert "console.warn(" in clear
        assert "removed" in clear
        open_body = _pick_function("openPicker")
        assert open_body.count("viewer.handleResize()") >= 2

    def test_cartoon_background_and_ligand_sticks(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("function clearDefaultComponents",
                      "tryCreateComponentStatic(structureRef(), keyword",
                      'buildStaticLayer("polymer", "polymer-cartoon"',
                      "{ type: CARTOON_TYPE }",
                      'buildStaticLayer("ligand", "ligand-sticks"',
                      "function buildStaticLayer", "waitForStructure"):
            assert token in text, token

    def test_selection_layer_sticks_and_replaced(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("function clearSelectionLayer", "builder.delete(ref)",
                      "selectionRef", "stickParams(0.22)",
                      "sizeAspectRatio: 1", "function buildSelectionLayer"):
            assert token in text, token
        expr = _pick_function("selectionExpression")
        assert '"chain " + chain + " and resi " + resi' in expr
        assert ': "resi " + resi' in expr
        assert 'chain === "?"' in expr
        assert 'resi === "?"' in expr

    def test_stick_params_use_type_params(self):
        body = _pick_function("stickParams")
        assert "typeParams: {" in body
        assert "sizeFactor: sizeFactor || 0.22" in body
        assert "sizeAspectRatio: 1" in body
        # sizeFactor/sizeAspectRatio 必须挂在 typeParams 里
        assert body.index("typeParams: {") < body.index("sizeFactor:")

    def test_handle_resize_after_load(self):
        body = _pick_function("openPicker")
        assert "viewer.handleResize()" in body

    def test_click_does_not_write_input(self):
        body = _pick_function("onPick")
        assert "selectResidue(" in body
        assert "input.value" not in body
        assert "closeAndDispose" not in body
        select = _pick_function("selectResidue")
        assert 'setStatus("selected " + label' in select
        assert "pending = { resindex" in select
        assert "useBtn.disabled = false;" in select

    def test_use_enabled_before_async_highlight(self):
        body = _pick_function("selectResidue")
        assert "pending = { resindex" in body
        assert "useBtn.disabled = false;" in body
        assert "clearSelectionLayer()" in body
        # pending/use 先于异步高亮（highlight 失败不影响确认）
        assert body.index("useBtn.disabled = false;") < body.index(
            "clearSelectionLayer()")
        assert "(highlight failed)" in body

    def test_use_writes_input_and_closes(self):
        body = _pick_function("useSelection")
        assert "if (!pending) return;" in body
        assert 'input.value = "resindex " + pending.resindex;' in body
        assert "closeAndDispose();" in body

    def test_discard_paths_do_not_write(self):
        body = _pick_function("closeAndDispose")
        assert "pending = null;" in body
        assert "useBtn.disabled = true;" in body
        assert "disposeViewer();" in body
        assert "closeModal();" in body
        assert "input.value" not in body

    def test_close_paths_dispose_viewer(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("function closeAndDispose",
                      'closeBtn.addEventListener("click", closeAndDispose)',
                      'useBtn.addEventListener("click", useSelection)',
                      'cancelBtn.addEventListener("click", closeAndDispose)',
                      'modal.addEventListener("keydown"', "ESCAPE_KEY",
                      "event.target === modal"):
            assert token in text, token

    def test_click_subscription_reads_residue_properties(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for token in ("behaviors.interaction.click", ".subscribe(onPick)",
                      "StructureElement.Loci.getFirstLocation",
                      "current && current.loci ? current.loci : current",
                      "getFirstLocation(loci)",
                      "StructureProperties.residue",
                      "props.label_seq_id", "props.auth_seq_id",
                      "props.auth_comp_id", "props.auth_asym_id"):
            assert token in text, token

    def test_water_residues_ignored_without_entity_type(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert "entity_type" not in text
        body = _pick_function("onPick")
        assert body.index("props.auth_comp_id") < body.index("WATER_RESNAMES")
        assert body.index("WATER_RESNAMES") < body.index(
            "cannot resolve label_seq_id")
        assert 'setStatus("water residue ignored"' in body

    def test_water_resname_set_matches_backend(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        for name in ("SOL", "HOH", "WAT", "TIP3", "TIP4", "HO4", "HO5",
                     "H2O", "OH2", "TIP3P", "TIP5", "SPC", "SPCE", "OPC"):
            assert name in text, name

    def test_property_getter_called_with_location(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        body = _pick_function("onPick")
        assert "propertyValue(props.auth_comp_id, location)" in body
        assert "propertyValue(props.label_seq_id, location)" in body
        assert "propertyValue(props.auth_seq_id, location)" in body
        assert "propertyValue(props.auth_comp_id, unit" not in text
        getter = _pick_function("propertyValue")
        assert "getter(location)" in getter
        assert "getter(location.element)" in getter

    def test_resindex_mapping(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert "resindex = label_seq_id - 1" in text
        body = _pick_function("onPick")
        assert "Number(labelSeq) - 1" in body
        assert 'setStatus("cannot resolve label_seq_id' in body

    def test_no_innerhtml_or_document_keydown(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert "innerHTML" not in text
        assert "document.addEventListener" not in text

    def test_viewer_disposed_on_reload_and_pjax(self):
        text = WC_PICK_JS.read_text(encoding="utf-8")
        assert "function disposeViewer" in text
        assert "viewer.dispose()" in text
        assert "__diiWaterChainPickBound" in text
        assert "DiiRouter.onBeforeSwap" in text


def _view_function(name: str) -> str:
    source = WC_VIEW_JS.read_text(encoding="utf-8")
    match = re.search(r"  function %s\(.*?\n  \}" % re.escape(name),
                      source, re.S)
    assert match, "missing function %s" % name
    return match.group(0)


class TestWaterChainResult3D:
    def test_result_panel_is_hidden_and_sized(self, env):
        html = _render(env)
        panel = _element(html, "div", "wcResult3D")
        assert "panel" in panel
        assert "hidden" in panel
        assert "3D water path" in html
        assert "use Mol* trajectory controls to change frame" in html
        _element(html, "div", "wcResult3DStatus")
        viewer = _element(html, "div", "wcResult3DViewer")
        assert "wc-result-viewer" in viewer

    def test_chain_existence_bar_present(self, env):
        html = _render(env)
        bar = _element(html, "div", "wcChainExistence")
        assert "structure-existence" in bar
        assert 'role="slider"' in bar
        assert 'aria-label="water chain frames"' in bar
        # 不复用 pair 页 dock 的 existenceBar id（base 里只有那一个）
        assert html.count('id="existenceBar"') == 1
        legend = html[html.index("wc-chain-legend"):]
        legend = legend[:legend.index("</div>")]
        assert "pt-legend" in legend
        assert "water chain" in legend
        assert "no path" in legend
        assert "#3c5488" in legend
        assert "var(--border)" in legend
        css = APP_CSS.read_text(encoding="utf-8")
        assert ".wc-chain-legend { margin-top: 4px; }" in css

    def test_view_script_loaded_after_molstar(self, env):
        html = _render(env)
        assert 'src="/static/water_chain_view.js"' in html
        assert html.index('src="/static/vendor/molstar.js"') < html.index(
            'src="/static/water_chain_view.js"')
        assert html.index('src="/static/water_chain_view.js"') < html.index(
            'src="/static/water_chain.js"')

    def test_no_per_row_3d_button(self):
        source = WC_JS.read_text(encoding="utf-8")
        table = _function_body("renderTable")
        assert 'createElement("button")' not in table
        assert "wcRow3D" not in source
        assert "data-preview" not in source

    def test_result_viewer_css(self):
        css = APP_CSS.read_text(encoding="utf-8")
        rule = css[css.index(".wc-result-viewer {"):]
        rule = rule[:rule.index("}")]
        assert "position: relative;" in rule
        assert "width: 100%;" in rule
        assert "height: 620px;" in rule
        assert "overflow: hidden;" in rule
        assert ".wc-result-viewer > div { width: 100%; height: 100%; }" in css


class TestWaterChainViewScript:
    def test_exposes_mount_and_dispose(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        assert "window.DiiWaterChainView = { mount: mount, dispose: dispose }" in text
        assert "function mount(options)" in text
        assert "function dispose()" in text

    def test_fetches_topology_and_trajectory_urls(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ('RESULT_URL = "/api/water-chain/result/"',
                      '"/topology"', '"/trajectory"',
                      "kind: MODEL_KIND", 'kind: "coordinates-url"',
                      "isBinary: true", "format: TRAJECTORY_FORMAT",
                      "viewer.loadTrajectory({"):
            assert token in text, token
        body = _view_function("loadTrajectory")
        assert 'fetch(base + "/topology")' in body
        assert 'url: base + "/trajectory"' in body

    def test_native_trajectory_controls_options(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ("layoutShowControls: true",
                      "layoutShowLeftPanel: true",
                      "layoutShowSequence: true",
                      "viewportShowAnimation: true",
                      "viewportShowTrajectoryControls: true",
                      "viewportShowSettings: true"):
            assert token in text, token

    def test_cartoon_ligand_and_frequency_styling(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ('"wc-polymer"',
                      "{ type: CARTOON_TYPE }",
                      '"wc-ligand"',
                      "ENDPOINT_SIZE = 0.30", "LIGAND_SIZE = 0.28",
                      "function stickParams(fraction)",
                      "sizeFactor: 0.20 + 0.12 * value",
                      "alpha: 0.35 + 0.65 * value",
                      "plainStickParams(ENDPOINT_SIZE)",
                      "participationMap(opts.water_participation)"):
            assert token in text, token
        # 不再传 Mol* Color：5.13 uniform theme 期望 Color 对象，number 会崩
        for token in ("colorParams", "molstarColor", "lerpColor",
                      "waterColor"):
            assert token not in text, token

    def test_frame_paths_polled_and_rebuilt_only(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ("Model.TrajectoryInfo", "currentFrameIndex",
                      "setInterval(pollFrame, FRAME_POLL_MS)",
                      "clearInterval(frameTimer)", "renderPathForFrame",
                      "framePaths[String(frame)]", "clearPathLayers()"):
            assert token in text, token
        body = _view_function("pollFrame")
        assert "currentFrameIndex()" in body
        assert "renderPathForFrame(index" in body
        assert "selectFrame" not in body
        assert "applyMolstarFrame" not in body
        # 无自定义帧控件
        for token in ("framePrev", "frameNext", 'type="range"', "slider"):
            assert token not in text, token

    def test_path_lines_and_w_labels(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ("MAX_LABELED = 50", "DASH_LENGTH", "LINES_SIZE",
                      "managers.structure.measurement",
                      "options.customText = text",
                      '"W" + (index + 1)', "deleteMeasurementCells",
                      "function clearPathLayers"):
            assert token in text, token
        body = _view_function("drawPathLines")
        assert "!locations || !locations.length" in body
        assert "!fromLoci || !toLoci" in body
        assert "addDistance(points[index], points[index + 1], label)" in body
        assert "MAX_LABELED" in body

    def test_per_water_components_use_fraction_styling(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        assert '"wc-water-" + index' in text
        assert "stickParams(participation[selector])" in text
        assert "refs.push(info.ref)" in text
        assert "waterLoci.push(loci)" in text
        assert "MAX_LABELED" in _view_function("frameSelection")
        overlay = _view_function("buildOverlayLayers")
        assert ("buildWaterLayers(rootRef, root, selection.selectors, seq,"
                in overlay)
        assert "drawPathLines(locations)" in overlay

    def test_chain_existence_bar_rendering(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ('existenceEl = document.getElementById("wcChainExistence")',
                      "function renderExistence",
                      "function waterChainAt", "entry.connected",
                      "entry.max_waters_exceeded",
                      '" waters"', '"no water chain"',
                      'span.className = on ? "on" : ""',
                      "function highlightExistence",
                      "function resultIndexForFrame",
                      "aria-valuenow"):
            assert token in text, token

    def test_chain_existence_bar_click_drag_and_keys(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ("DRAG_DEBOUNCE_MS = 60",
                      "function requestBarFrame", "showFrame(target)",
                      "function onBarPointerDown", "function onBarPointerMove",
                      "function onBarPointerUp", "setPointerCapture",
                      "scheduleBarFrame(index)",
                      'existenceEl.addEventListener("pointerdown"',
                      'existenceEl.addEventListener("keydown"',
                      "onBarKeyDown", '"ArrowRight"', '"ArrowLeft"',
                      '"Home"', '"End"'):
            assert token in text, token
        assert "framePrev" not in text
        assert "frameNext" not in text

    def test_chain_existence_synced_with_poll_and_dispose(self):
        poll = _view_function("pollFrame")
        assert "highlightExistence(index);" in poll
        assert poll.index("highlightExistence(index);") < poll.index(
            "renderPathForFrame(index")
        dispose = _view_function("dispose")
        assert "existenceEl.removeChild" in dispose
        assert 'existenceEl.classList.add("hidden")' in dispose
        mount = _view_function("mount")
        assert "frames = opts.frames || [];" in mount
        assert "renderExistence();" in mount

    def test_frame_overlay_loading_and_fallback(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        for token in ('FRAME_URL = "/api/water-chain/frame/"',
                      "function loadOverlay", '?mode=" + pathMode',
                      'viewer.loadStructureFromUrl(cifUrl, "mmcif")',
                      "function waitForOverlay", "waitForOverlay(before)",
                      "function clearEntryComponents",
                      "hierarchy.remove([entry], true)",
                      "function buildOverlayLayers",
                      "function buildMainFallback",
                      "overlay failed —",
                      "function resultIndexForFrame",
                      "entryRef(entry)", "entryRoot(entry)"):
            assert token in text, token
        render = _view_function("renderPathForFrame")
        assert "var index = resultIndexForFrame(frame);" in render
        assert "not sampled in result" in render
        assert "buildMainFallback(frame, seq, hint)" in render
        assert "buildOverlayLayers(frame, seq, hint)" in render
        overlay = _view_function("buildOverlayLayers")
        assert ("buildWaterLayers(rootRef, root, selection.selectors, seq,"
                in overlay)
        assert "if (unionMode) return null;" in overlay
        fallback = _view_function("buildMainFallback")
        assert "fallbackRefs" in fallback
        assert ("setPathStatus(frame, selection, unionMode, hint, true)"
                in fallback)
        cleanup = _view_function("clearPathLayers")
        assert "hierarchy.remove([entry], true)" in cleanup
        assert "fallbackRefs" in cleanup

    def test_initial_frame_prefers_first_path(self):
        body = _view_function("framesWithPaths")
        assert "sort(" in body
        mount = _view_function("mount")
        assert "framesWithPaths()" in mount
        assert "showFrame(first)" in mount
        assert "renderPathForFrame(target" in mount
        jump = _view_function("showFrame")
        assert "update({ modelIndex: frame })" in jump
        assert "update.commit(" in jump

    def test_dispose_releases_viewer_and_pjax(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        assert "viewer.dispose()" in text
        assert "__diiWaterChainViewBound" in text
        assert "DiiRouter.onBeforeSwap" in text
        body = _view_function("dispose")
        assert "stopFramePolling()" in body
        assert 'panel.classList.add("hidden")' in body

    def test_no_innerhtml_or_document_listeners(self):
        text = WC_VIEW_JS.read_text(encoding="utf-8")
        assert "innerHTML" not in text
        assert "document.addEventListener" not in text


class TestResult3DMountHook:
    def test_mounts_after_done_and_disposes_on_rerun(self):
        text = WC_JS.read_text(encoding="utf-8")
        assert "function mountResult3D(status, task)" in text
        assert "DiiWaterChainView" in text
        assert "from_selectors: status.from_selectors || []" in text
        assert "to_selectors: status.to_selectors || []" in text
        assert "frame_paths: status.frame_paths || {}" in text
        poll = _function_body("pollStatus")
        assert "mountResult3D(status, task)" in poll
        assert poll.index("render(status)") < poll.index(
            "mountResult3D(status, task)")
        submit = _function_body("onSubmit")
        assert "disposeResult3D();" in submit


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
