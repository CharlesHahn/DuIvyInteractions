# -*- coding: utf-8 -*-
"""服务端目录浏览（browse.js）：use this folder 以路径输入框为准。"""

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BROWSE_JS = REPO_ROOT / "DuIvyInteractions" / "web" / "static" / "browse.js"


def _source() -> str:
    return BROWSE_JS.read_text(encoding="utf-8")


def _function_body(name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}" % re.escape(name),
                      _source(), re.S)
    assert match, "missing function %s" % name
    return match.group(0)


def test_use_button_follows_path_input():
    body = _function_body("updateControls")
    assert "useBtn.disabled = state.loading || !pathInput.value.trim();" in body
    assert "state.listed" not in body


def test_use_click_uses_trimmed_path_input():
    body = _function_body("onUseClick")
    assert "pathInput.value.trim()" in body
    assert "submitPath(" in body
    assert "state.path" not in body


def test_empty_path_reports_error_instead_of_submitting():
    body = _function_body("onUseClick")
    assert "showError(" in body


def test_list_failure_error_display_kept():
    text = _source()
    assert "could not load this folder" in text
    assert "showError(" in text
