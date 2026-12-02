# -*- coding: utf-8 -*-
"""类型导出 zip：与 dii export 同源、π 类型附加 xpm、空数据 400。"""

import argparse
import io
import zipfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from DuIvyInteractions.DII import _run_export
from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.web import app as web_app

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(A_H5)})
    return client


def _unzip(response):
    assert response.status_code == 200, response.text
    return zipfile.ZipFile(io.BytesIO(response.content))


def _payload_lines(text):
    return [line for line in text.splitlines()
            if not line.startswith(("#", "@"))]


def test_zip_status_headers_and_member_names():
    response = _client().get("/download/export/pi_stacking")
    assert response.headers["content-type"] == "application/zip"
    assert ('attachment; filename="dii-export-pi_stacking.zip"'
            in response.headers["content-disposition"])
    with _unzip(response) as archive:
        names = set(archive.namelist())
    assert "pi_stacking_count.xvg" in names
    assert "pi_stacking_existence.xpm" in names
    assert "pi_stacking_summary.csv" in names
    assert "pi_stacking_type.xpm" in names
    assert "pi_stacking_angle.xvg" in names
    assert all(name.startswith("pi_stacking_") for name in names)


def test_content_matches_cli_export(tmp_path):
    response = _client().get("/download/export/pi_stacking")
    with _unzip(response) as archive:
        zipped_summary = archive.read("pi_stacking_summary.csv")
        zipped_count = archive.read("pi_stacking_count.xvg").decode()
        zipped_distance = archive.read(
            "pi_stacking_distance.xvg").decode()
    cli_dir = tmp_path / "cli"
    _run_export(argparse.Namespace(
        input=str(A_H5 / "pi_stacking.h5"), output=str(cli_dir)))
    assert (cli_dir / "pi_stacking_summary.csv").read_bytes() == zipped_summary
    assert _payload_lines(
        (cli_dir / "pi_stacking_count.xvg").read_text()) == _payload_lines(
            zipped_count)
    assert _payload_lines(
        (cli_dir / "pi_stacking_distance.xvg").read_text()) == _payload_lines(
            zipped_distance)


def test_empty_interaction_returns_400(monkeypatch):
    client = _client()
    fake = SimpleNamespace(interaction_type="hydrogen_bond",
                           n_pairs=0, n_frames=0)
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: fake)
    response = client.get("/download/export/hydrogen_bond")
    assert response.status_code == 400
    assert response.json() == {"detail": "nothing to export"}


def test_pi_stacking_has_type_xpm_but_others_do_not():
    client = _client()
    pi = _unzip(client.get("/download/export/pi_stacking"))
    hb = _unzip(client.get("/download/export/hydrogen_bond"))
    try:
        assert "pi_stacking_type.xpm" in pi.namelist()
        assert not any(name.endswith("_type.xpm") for name in hb.namelist())
        assert "hydrogen_bond_count.xvg" in hb.namelist()
    finally:
        pi.close()
        hb.close()


def test_export_writes_no_repository_temp_files():
    pattern = "**/pi_stacking_count.xvg"
    before = set(REPO_ROOT.glob(pattern))
    assert _client().get("/download/export/pi_stacking").status_code == 200
    assert set(REPO_ROOT.glob(pattern)) == before


def test_unknown_type_is_404():
    assert _client().get("/download/export/no_such_type").status_code == 404

# ============================================================
# 导出规模上限
# ============================================================

def _fake_interaction(n_pairs, n_frames):
    return SimpleNamespace(n_pairs=n_pairs, n_frames=n_frames,
                           interaction_type="hydrogen_bond", metrics={})


def test_export_too_large_returns_413(monkeypatch):
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: _fake_interaction(5000, 5000))
    response = _client().get("/download/export/huge")
    assert response.status_code == 413
    assert "export too large" in response.json()["detail"]


def test_export_boundary_passes(monkeypatch, tmp_path):
    directory = tmp_path / "boundary"
    directory.mkdir()
    archive = directory / "export.zip"
    archive.write_bytes(b"PK")
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: _fake_interaction(4000, 5000))
    monkeypatch.setattr(web_app, "_export_archive_file",
                        lambda value: (archive, str(directory)))
    response = _client().get("/download/export/boundary")
    assert response.status_code == 200
    assert not directory.exists()


# ============================================================
# zip 成员命名安全 / count 冲突
# ============================================================

def _pi_with_metric(name):
    interaction = load_interactions(str(A_H5 / "pi_stacking.h5"))[0]
    interaction.metrics[name] = np.zeros(
        (interaction.n_pairs, interaction.n_frames))
    return interaction


def test_metric_count_does_not_clobber_active_count(monkeypatch):
    interaction = _pi_with_metric("count")
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: interaction)
    response = _client().get("/download/export/pi_stacking")
    with _unzip(response) as archive:
        names = set(archive.namelist())
    assert "pi_stacking_count.xvg" in names
    assert "pi_stacking_metric_count.xvg" in names
    assert all("\n" not in name and "/" not in name for name in names)


def test_metric_name_is_sanitized(monkeypatch):
    interaction = _pi_with_metric("weird/name\n")
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: interaction)
    response = _client().get("/download/export/pi_stacking")
    with _unzip(response) as archive:
        names = archive.namelist()
    assert "pi_stacking_weird_name_.xvg" in names
    assert all("/" not in name and "\n" not in name for name in names)


class _MinimalExporter:
    def save_xvg_count(self, interaction, path):
        open(path, "w", encoding="utf-8").write("# count\n")

    def save_xvg(self, interaction, metric, path):
        open(path, "w", encoding="utf-8").write("# metric\n")

    def save_xpm(self, interaction, path):
        open(path, "w", encoding="utf-8").write("/* XPM */\n")

    def to_csv_summary(self, interaction, path):
        open(path, "w", encoding="utf-8").write("pair_label,occupancy\n")


def test_unsafe_interaction_type_cannot_escape_temp(monkeypatch):
    fake = SimpleNamespace(interaction_type='../pi"\n', n_pairs=1,
                           n_frames=1, metrics={})
    monkeypatch.setattr(web_app, "_get_interaction",
                        lambda state, name: fake)
    monkeypatch.setattr(web_app, "get_exporter",
                        lambda value: _MinimalExporter())
    response = _client().get("/download/export/evil")
    assert response.status_code == 200
    with _unzip(response) as archive:
        names = archive.namelist()
    assert names
    for name in names:
        assert "/" not in name and "\\" not in name
        assert '"' not in name and "\n" not in name
        assert ".." not in name


def test_export_temp_directory_is_removed(monkeypatch, tmp_path):
    created = []
    real_mkdtemp = web_app.tempfile.mkdtemp

    def tracked(*args, **kwargs):
        directory = real_mkdtemp(*args, dir=str(tmp_path), **kwargs)
        created.append(Path(directory))
        return directory

    monkeypatch.setattr(web_app.tempfile, "mkdtemp", tracked)
    response = _client().get("/download/export/pi_stacking")
    assert response.status_code == 200
    assert created
    assert all(not path.exists() for path in created)


def test_concurrent_export_requests_do_not_interfere():
    from concurrent.futures import ThreadPoolExecutor

    def fetch(_):
        client = _client()
        response = client.get("/download/export/pi_stacking")
        return response.status_code, zipfile.ZipFile(
            io.BytesIO(response.content)).namelist()

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(fetch, range(2)))
    assert all(status == 200 for status, _ in results)
    assert results[0][1] == results[1][1]
