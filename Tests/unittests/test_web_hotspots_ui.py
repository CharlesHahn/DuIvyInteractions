# -*- coding: utf-8 -*-
"""热点下钻 UI：残基/类型 chip 链接到类型页，type_links 映射与 urlencode。"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
HOTSPOTS_TEMPLATE = WEB_DIR / "templates" / "hotspots.html"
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


def _residues_url(**params) -> str:
    from urllib.parse import quote
    ds = str(H5_DATA_DIR.resolve())
    query = "&".join("%s=%s" % (key, quote(str(value), safe=""))
                     for key, value in params.items())
    return "/residues?ds=%s" % quote(ds, safe="/") + (
        "&" + query if query else "")


def _page(**params) -> str:
    return _client().get(_residues_url(**params)).text


def test_filtered_residue_label_links_to_type_page():
    html = _page(type="hydrogen_bond")
    link = re.search(
        r'<td class="mono"><a href="/type/hydrogen_bond\?search=([^"]+)">'
        r'([^<]+)</a></td>', html)
    assert link, "filtered residue label is not a type-page link"
    assert link.group(2)


def test_unfiltered_residue_label_stays_plain():
    html = _page()
    assert '<td class="mono"><a' not in html


def test_types_chips_link_to_type_pages():
    html = _page()
    chips = re.findall(r'<a class="chip" href="/type/([^"?]+)\?search=', html)
    assert chips, "no linked type chips"
    assert '<span class="chip static">' not in html


def test_chip_falls_back_to_static_without_type_links(monkeypatch):
    """type_links 缺失（空映射）时不猜链接：chip 退回 span（原样式）。"""
    _inject_type_links(monkeypatch, {})
    html = _page()
    assert '<span class="chip static">' in html
    assert '<a class="chip" href="/type/' not in html


def _inject_type_links(monkeypatch, mapping):
    from DuIvyInteractions.web import app as web_app
    original = web_app.TEMPLATES.TemplateResponse

    def fake(request, name, context=None, **kwargs):
        merged = dict(context or {})
        if name == "hotspots.html":
            merged["type_links"] = mapping
        return original(request, name, merged, **kwargs)

    monkeypatch.setattr(web_app.TEMPLATES, "TemplateResponse", fake)


def test_type_links_maps_display_names(monkeypatch):
    _inject_type_links(monkeypatch, {"hydrogen_bond": "hb_display"})
    html = _page()
    assert "/type/hb_display?search=" in html


def test_ambiguous_type_renders_static_chip(monkeypatch):
    """映射里不存在的 raw type（歧义/缺失）必须是 span，不能指向错误类型页。"""
    _inject_type_links(monkeypatch, {"hydrogen_bond": "hb_display"})
    html = _page()
    assert '<span class="chip static">' in html
    assert re.search(r'<span class="chip static">(?!hydrogen_bond)', html)


def test_template_urlencodes_type_and_residue_label():
    template = HOTSPOTS_TEMPLATE.read_text(encoding="utf-8")
    assert "{{ type | urlencode }}" in template
    assert "{{ row.label | urlencode }}" in template
    assert "{{ type_links_map[t.type] | urlencode }}" in template
    assert "t.type in type_links_map" in template
