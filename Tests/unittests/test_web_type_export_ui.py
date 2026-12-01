# -*- coding: utf-8 -*-
"""类型页导出 UI：xvg/xpm zip 链接 + 矩阵 rows 上限选择。"""

import json
import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
TYPE_TEMPLATE = WEB_DIR / "templates" / "type.html"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
TYPE = "hydrogen_bond"
MATRIX_RE = re.compile(r'<script id="matrixConfig"[^>]*>(.*?)</script>', re.S)
ROWS_RE = re.compile(r'<select name="rows">(.*?)</select>', re.S)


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


def _rows_options(html: str) -> str:
    match = ROWS_RE.search(html)
    assert match, "rows select missing"
    return match.group(1)


def _matrix_cfg(html: str) -> dict:
    match = MATRIX_RE.search(html)
    assert match, "matrixConfig missing"
    return json.loads(match.group(1))


def test_type_page_has_zip_export_link():
    html = _client().get("/type/%s" % TYPE).text
    assert 'href="/download/export/%s"' % TYPE in html
    assert "xvg/xpm (zip)" in html


def test_rows_select_lists_limits_and_selects_current():
    options = _rows_options(_client().get("/type/%s" % TYPE).text)
    for value in ("100", "200", "500", "1000", "0"):
        assert 'value="%s"' % value in options, value
    assert ">all</option>" in options
    assert re.search(r'value="200"\s+selected', options)


def test_rows_query_selects_and_reaches_matrix_config():
    html = _client().get("/type/%s?rows=500" % TYPE).text
    options = _rows_options(html)
    assert re.search(r'value="500"\s+selected', options)
    assert not re.search(r'value="200"\s+selected', options)
    assert _matrix_cfg(html)["limit"] == 500


def test_matrix_config_carries_rows_limit():
    assert _matrix_cfg(_client().get("/type/%s" % TYPE).text)["limit"] == 200
    template = TYPE_TEMPLATE.read_text(encoding="utf-8")
    assert '"limit": rows_limit' in template


def _empty_frames_dir(tmp_path):
    """n_frames=0 的 h5（有 pair 但无帧）：用于验证空数据不出导出链接。"""
    import numpy as np
    from DuIvyInteractions.core.datas import AtomData, Group, Interaction
    from DuIvyInteractions.io.h5 import save_interactions

    directory = tmp_path / "empty_frames"
    directory.mkdir()
    atom_a = AtomData(atom_global_idx=0, atom_idx_in_residue=0, atom_name="N",
                      atom_type="N", atom_element="N", atom_charge=0.0,
                      atom_mass=0.0)
    atom_b = AtomData(atom_global_idx=1, atom_idx_in_residue=1, atom_name="H",
                      atom_type="H", atom_element="H", atom_charge=0.0,
                      atom_mass=0.0)
    donor = Group(group_id=0, group_type="H_donor", molecule="m",
                  residue_name="LYS", residue_id=1, atoms=[atom_a, atom_b])
    acceptor = Group(group_id=1, group_type="H_acceptor", molecule="m",
                     residue_name="ASP", residue_id=2, atoms=[atom_a, atom_b])
    interaction = Interaction(
        interaction_type="hydrogen_bond", groups=[(donor, acceptor)],
        existence=np.zeros((1, 0), dtype=bool),
        metrics={"distance": np.zeros((1, 0))},
        times=np.zeros(0))
    save_interactions([interaction], str(directory / "hydrogen_bond.h5"))
    return directory


def test_empty_type_page_hides_zip_export(tmp_path):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(_empty_frames_dir(tmp_path))})
    html = client.get("/type/hydrogen_bond").text
    assert "/download/export/" not in html
    assert "/download/csv/" in html
