# -*- coding: utf-8 -*-
"""CSV 公式注入防护：pair / 聚合表 / 热点 / zip summary。"""

import csv
import io
import zipfile
from types import SimpleNamespace

import numpy as np
import pytest

from DuIvyInteractions.core.datas import Interaction
from DuIvyInteractions.visualizers.data import csv_safe_cell, pair_csv_table
from DuIvyInteractions.web import app as web_app


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _rows(text):
    return list(csv.reader(io.StringIO(text)))


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    return TestClient(create_app())


def test_dangerous_string_prefixes_are_escaped():
    for value in ("=cmd", "+1", "-1+1", "@SUM", "\tcmd", "\rcmd"):
        assert csv_safe_cell(value) == "'" + value
    assert csv_safe_cell("normal") == "normal"
    assert csv_safe_cell(1) == 1
    assert csv_safe_cell(-1) == -1
    assert csv_safe_cell(np.nan) is np.nan


def _malicious_interaction():
    return Interaction(
        interaction_type="pi_stacking", groups=[None],
        existence=np.array([[1, 0]], dtype=bool),
        metrics={"distance": np.array([[3.5, np.nan]]),
                 "pistacking_type": np.array([["=cmd", "@SUM"]],
                                             dtype=object)},
        times=np.array([0.0, 1.0]))


def test_pair_csv_endpoint_escapes_stacking_type(monkeypatch):
    interaction = _malicious_interaction()
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: interaction)
    response = _client().get("/download/pair-csv/evil/0")
    assert response.status_code == 200
    rows = _rows(response.text)
    assert rows[1][-1] == "'=cmd"
    assert rows[2][-1] == "'@SUM"
    assert rows[1][3] == "3.5"
    assert rows[2][3] == ""


def test_aggregate_csv_endpoint_escapes_cells(monkeypatch):
    table = {"columns": ["pair_label", "occupancy", "avg_x"],
             "rows": [{"pair_label": "=cmd", "occupancy": 0.5,
                       "avg_x": "-1.25"}]}
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: SimpleNamespace())
    monkeypatch.setattr(web_app, "export_table", lambda *args, **kwargs: table)
    response = _client().get("/download/csv/evil")
    assert response.status_code == 200
    assert "'=cmd" in response.text
    assert "0.5" in response.text
    assert "-1.25" in response.text
    assert "'-1.25" not in response.text


def test_hotspot_csv_endpoint_escapes_label_and_types(monkeypatch):
    row = {"label": "=cmd", "occupancy": 0.5, "frames_active": 1,
           "n_pairs": 1, "n_partners": 1, "n_types": 1,
           "types": [{"type": "@SUM", "occupancy": 0.5}]}
    monkeypatch.setattr(web_app, "_hotspot_dataset",
                        lambda state, ds: {"path": "/x", "name": "x"})
    monkeypatch.setattr(web_app, "_hotspot_rows",
                        lambda *args, **kwargs: [row])
    response = _client().get("/download/residues.csv", params={"ds": "/x"})
    assert response.status_code == 200
    rows = _rows(response.text)
    assert rows[1][0] == "'=cmd"
    assert rows[1][-1] == "'@SUM:0.500"


class _FakeExporter:
    def save_xvg_count(self, interaction, path):
        open(path, "w", encoding="utf-8").write("# count\n")

    def save_xvg(self, interaction, metric, path):
        open(path, "w", encoding="utf-8").write("# metric\n")

    def save_xpm(self, interaction, path):
        open(path, "w", encoding="utf-8").write("/* XPM */\n")

    def to_csv_summary(self, interaction, path):
        with open(path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["pair_label", "occupancy", "avg_distance"])
            writer.writerow(["=cmd", "0.5", "-1.25"])
            writer.writerow(["normal", "0.25", "2.0"])


def test_zip_summary_is_sanitized(monkeypatch):
    interaction = SimpleNamespace(interaction_type="hydrogen_bond",
                                  n_pairs=1, n_frames=1, metrics={})
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: interaction)
    monkeypatch.setattr(web_app, "get_exporter",
                        lambda value: _FakeExporter())
    response = _client().get("/download/export/evil")
    assert response.status_code == 200
    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
        text = archive.read("hydrogen_bond_summary.csv").decode()
    rows = _rows(text)
    assert rows[1][0] == "'=cmd"
    assert rows[1][2] == "-1.25"
    assert rows[2][0] == "normal"
