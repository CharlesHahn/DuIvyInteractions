# -*- coding: utf-8 -*-
"""单对页导出 UI：pair CSV 链接 + 曲线 PNG 按钮 + 页内切 pair 后链接跟随。"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
PAIR_JS = WEB_DIR / "static" / "pair.js"
PAIR_TEMPLATE = WEB_DIR / "templates" / "pair.html"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
TYPE = "hydrogen_bond"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app
    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    return client


def _function_body(name: str) -> str:
    source = PAIR_JS.read_text(encoding="utf-8")
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      source, re.S)
    assert match, "missing function %s" % name
    return match.group(0)


def test_pair_page_has_csv_and_png_controls():
    html = _client().get("/pair/%s/0" % TYPE).text
    assert "<h2>curves</h2>" in html
    link = re.search(r'<a[^>]*id="pairCsv"[^>]*>', html)
    assert link, "pairCsv link missing"
    assert 'href="/download/pair-csv/%s/0"' % TYPE in link.group(0)
    assert 'id="downloadPairChart"' in html


def test_template_uses_urlencoded_type_and_idx():
    template = PAIR_TEMPLATE.read_text(encoding="utf-8")
    assert "/download/pair-csv/" in template
    assert "{{ type | urlencode }}" in template
    assert "{{ idx }}" in template


def test_pair_js_exports_chart_png():
    source = PAIR_JS.read_text(encoding="utf-8")
    assert "Plotly.downloadImage(chart, {" in source
    assert 'filename: "dii-pair-" + cfg.type + "-" + cfg.idx' in source
    assert 'format: "png"' in source
    assert "saveDataUrl" not in source
    assert "downloadChartPng" in _function_body("bindChartDownload")


def test_apply_pair_data_updates_csv_link():
    body = _function_body("applyPairData")
    assert 'getElementById("pairCsv")' in body
    assert 'csv.href = "/download/pair-csv/"' in body
    assert "encodeURIComponent(cfg.type)" in body


def test_png_export_reports_errors_with_toast():
    """Plotly 缺失/导出失败必须给用户可见反馈（toast），不能只 console.warn。"""
    body = _function_body("downloadChartPng")
    assert "toast(" in body
    assert "Plotly.downloadImage" in body
    assert 'console.warn("[dii] Plotly is unavailable' not in body


def test_png_export_toast_is_not_sticky():
    """错误提示不能常驻：showToast 不带 sticky，4s 自动消失。"""
    body = _function_body("toast")
    assert "window.showToast(text);" in body
    assert "showToast(text, true)" not in body
