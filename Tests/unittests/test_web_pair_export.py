# -*- coding: utf-8 -*-
"""单对逐帧 CSV 下载（原始帧，不下采样）。"""

import csv
import io
import math
import re
from types import SimpleNamespace
from pathlib import Path

import numpy as np
import pytest

from DuIvyInteractions.core.datas import Interaction
from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.visualizers.data import (
    PT_METRIC, numeric_metrics, pair_csv_table)

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
B_H5 = REPO_ROOT / "Tests" / "web_run_test"
TYPE = "pi_stacking"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client(data_dir=A_H5):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(data_dir)})
    return client


def _interaction(path=A_H5 / f"{TYPE}.h5"):
    return next(it for it in load_interactions(str(path))
                if it.interaction_type == TYPE)


def _rows(response):
    return list(csv.reader(io.StringIO(response.text)))


def _table(interaction, idx=0):
    response = _client().get(f"/download/pair-csv/{TYPE}/{idx}")
    assert response.status_code == 200
    return response, _rows(response)


class TestPairCsv:
    def test_status_headers_and_attachment_name(self):
        response = _client().get(f"/download/pair-csv/{TYPE}/0")
        assert response.status_code == 200
        assert response.headers["content-type"].startswith("text/csv")
        disposition = response.headers["content-disposition"]
        assert 'attachment; filename="dii-pair-pi_stacking-0.csv"' in disposition

    def test_headers_include_numeric_metrics_and_stacking_type(self):
        interaction = _interaction()
        _, rows = _table(interaction)
        expected = ["frame", "time_ps", "existence"]
        expected.extend(numeric_metrics(interaction))
        expected.append("stacking_type")
        assert rows[0] == expected
        assert rows[0][-1] == "stacking_type"

    def test_rows_cover_every_frame_without_downsampling(self):
        interaction = _interaction()
        _, rows = _table(interaction)
        body = rows[1:]
        assert len(body) == interaction.n_frames
        assert [int(row[0]) for row in body] == list(
            range(interaction.n_frames))
        assert {row[2] for row in body} <= {"0", "1"}

    def test_values_match_raw_metrics_and_nan_is_empty(self):
        interaction = _interaction()
        _, rows = _table(interaction)
        columns = rows[0]
        body = rows[1:]
        for frame in (0, 50, interaction.n_frames - 1):
            row = body[frame]
            assert float(row[1]) == pytest.approx(
                float(interaction.times[frame]))
            for metric in numeric_metrics(interaction):
                cell = row[columns.index(metric)]
                raw = float(interaction.metrics[metric][0][frame])
                if math.isnan(raw):
                    assert cell == ""
                else:
                    assert float(cell) == pytest.approx(raw)
        assert "P" in {row[-1] for row in body}

    def test_pair_csv_table_handles_long_series_and_nan(self):
        frames = 2500
        existence = np.ones((1, frames), dtype=bool)
        distance = np.full((1, frames), np.nan)
        distance[0, 0] = 3.5
        types = np.array([["P"] * frames], dtype=object)
        interaction = Interaction(
            interaction_type=TYPE, groups=[None], existence=existence,
            metrics={"distance": distance, "pistacking_type": types},
            times=np.arange(frames, dtype=float))
        columns, rows = pair_csv_table(interaction, 0)
        assert columns == ["frame", "time_ps", "existence", "distance",
                           "stacking_type"]
        assert len(rows) == frames
        assert rows[0][3] == 3.5
        assert rows[1][3] == ""
        assert rows[-1][0] == frames - 1

    def test_out_of_range_and_unknown_type_404(self):
        client = _client()
        assert client.get(
            f"/download/pair-csv/{TYPE}/999").status_code == 404
        assert client.get(
            "/download/pair-csv/no_such_type/0").status_code == 404

    def test_type_name_with_at_sign_is_safe(self):
        from fastapi.testclient import TestClient
        from DuIvyInteractions.web.app import create_app

        client = TestClient(create_app())
        client.post("/select", data={"path": str(A_H5)})
        client.post("/select", data={"path": str(B_H5)})
        name = "pi_stacking@pi_stacking.h5"
        response = client.get(f"/download/pair-csv/{name}/0")
        assert response.status_code == 200, response.text
        disposition = response.headers["content-disposition"]
        assert disposition.startswith("attachment;")
        assert "filename=\"dii-pair-pi_stacking%40pi_stacking.h5-0.csv\"" in disposition
        assert response.headers["content-disposition"].isascii()

# ============================================================
# 导出规模上限
# ============================================================

def _fake_interaction(n_pairs, n_frames):
    return SimpleNamespace(n_pairs=n_pairs, n_frames=n_frames, metrics={})


def test_pair_csv_too_large_returns_413(monkeypatch):
    from DuIvyInteractions.web import app as web_app

    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: _fake_interaction(1, 10_000_000))
    response = _client().get("/download/pair-csv/huge/0")
    assert response.status_code == 413
    assert "export too large" in response.json()["detail"]


def test_pair_csv_small_frames_ignores_huge_pair_count(monkeypatch):
    from DuIvyInteractions.web import app as web_app

    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: _fake_interaction(300000, 100))
    monkeypatch.setattr(web_app, "pair_csv_table",
                        lambda interaction, idx: (["frame"], [[0]]))
    response = _client().get("/download/pair-csv/large/0")
    assert response.status_code == 200


def test_pair_csv_boundary_passes(monkeypatch):
    from DuIvyInteractions.web import app as web_app

    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: _fake_interaction(4000, 5000))
    monkeypatch.setattr(web_app, "pair_csv_table",
                        lambda interaction, idx: (["frame"], [[0]]))
    response = _client().get("/download/pair-csv/boundary/0")
    assert response.status_code == 200
