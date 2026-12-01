# -*- coding: utf-8 -*-
"""类型页矩阵前端契约：rows 上限参数 + matched/returned 切片与文案。"""

import re
from pathlib import Path

MATRIX_JS = (Path(__file__).resolve().parents[2] / "DuIvyInteractions"
             / "web" / "static" / "matrix.js")


def _source() -> str:
    return MATRIX_JS.read_text(encoding="utf-8")


def _function_body(name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      _source(), re.S)
    assert match, "missing function %s" % name
    return match.group(0)


def test_matrix_url_carries_limit():
    body = _function_body("matrixUrl")
    assert '"&limit=" + encodeURIComponent(cfg.limit)' in body
    assert "cfg.limit !== undefined" in body
    assert '"&sort_dir=" + encodeURIComponent(cfg.sort_dir || "desc")' in body


def test_apply_matrix_slices_returned_rows():
    body = _function_body("applyMatrix")
    assert "data.returned" in body
    assert "data.rows.slice(0, returned)" in body


def test_info_reports_matched_with_fallback():
    body = _function_body("applyMatrix")
    assert "data.matched === undefined" in body
    assert 'rows.length + " of " + data.matched + " matched / "' in body
    assert 'rows.length + " / " + data.total_pairs + " pairs"' in body


def test_active_info_no_longer_uses_old_direct_assignment():
    source = _source()
    assert 'info.textContent = rows.length + " / "' not in source
