# -*- coding: utf-8 -*-
"""数据集刷新 UI：overview 每个数据集块带 /select/reload 表单（与 remove 并排）。"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
INDEX_TEMPLATE = (REPO_ROOT / "DuIvyInteractions" / "web" / "templates"
                  / "index.html")
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"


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


def test_dataset_block_has_reload_form():
    html = _client().get("/").text
    form = re.search(r'<form method="post" action="/select/reload">.*?</form>',
                     html, re.S)
    assert form, "reload form missing"
    markup = form.group(0)
    assert 'name="path"' in markup
    assert 'value="%s"' % H5_DATA_DIR.resolve() in markup
    assert ">reload</button>" in markup


def test_reload_form_sits_in_dataset_head_next_to_remove():
    html = _client().get("/").text
    head = html[html.index('class="ds-block-head"'):
                html.index('class="grid"')]
    assert 'action="/select/reload"' in head
    assert 'action="/select/remove"' in head
    assert head.index('action="/select/reload"') < head.index(
        'action="/select/remove"')


def test_template_posts_dataset_path():
    template = INDEX_TEMPLATE.read_text(encoding="utf-8")
    assert 'action="/select/reload"' in template
    assert 'name="path" value="{{ g.path }}"' in template
