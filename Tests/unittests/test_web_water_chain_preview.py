# -*- coding: utf-8 -*-
"""water-chain 拓扑预览：CSP、mmCIF、指纹缓存、LRU 与路径约束。"""

import gzip
from collections import OrderedDict

from fastapi.testclient import TestClient

from DuIvyInteractions.web import app as web_app


def _client(tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    (root / "md.tpr").write_text("fake topology", encoding="utf-8")
    (root / "md.xtc").write_text("fake trajectory", encoding="utf-8")
    return TestClient(web_app.create_app(root=str(root))), root


def _patch_preview(monkeypatch):
    calls = []

    def fake_cif(universe):
        calls.append(universe)
        return "data_test\n#\n"

    import MDAnalysis as mda
    from types import SimpleNamespace
    monkeypatch.setattr(
        mda, "Universe",
        lambda topology, trajectory: SimpleNamespace(trajectory=[None]))
    monkeypatch.setattr(web_app, "preview_cif", fake_cif)
    return calls


def test_water_chain_page_sets_structure_csp(tmp_path):
    client, _ = _client(tmp_path)
    response = client.get("/water-chain")
    assert response.status_code == 200
    csp = response.headers["content-security-policy"]
    assert "unsafe-eval" in csp
    assert "connect-src 'self' data:" in csp


def test_preview_post_key_cache_and_cif(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    calls = _patch_preview(monkeypatch)
    first = client.post("/api/water-chain/preview",
                        json={"topology": str(root / "md.tpr"),
                                 "trajectory": str(root / "md.xtc")})
    assert first.status_code == 200
    payload = first.json()
    assert payload["ok"] is True
    assert len(payload["preview"]) == 16
    assert payload["cif_url"] == (
        f"/api/water-chain/preview/{payload['preview']}/cif")
    second = client.post("/api/water-chain/preview",
                         json={"topology": str(root / "md.tpr"),
                                 "trajectory": str(root / "md.xtc")})
    assert second.status_code == 200
    assert second.json()["preview"] == payload["preview"]
    assert len(calls) == 1
    text = client.get(payload["cif_url"],
                      headers={"Accept-Encoding": "identity"})
    assert text.status_code == 200
    assert text.headers["content-type"].startswith("chemical/x-mmcif")
    assert text.text == "data_test\n#\n"
    assert text.headers["cache-control"] == (
        "private, max-age=31536000, immutable")
    with client.stream("GET", payload["cif_url"],
                       headers={"Accept-Encoding": "gzip"}) as response:
        raw = b"".join(response.iter_raw())
        assert response.status_code == 200
        assert response.headers["content-encoding"] == "gzip"
        assert response.headers["cache-control"] == (
            "private, max-age=31536000, immutable")
    assert gzip.decompress(raw) == b"data_test\n#\n"


def test_preview_path_outside_root_or_missing_is_400(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    _patch_preview(monkeypatch)
    outside = client.post("/api/water-chain/preview",
                          json={"topology": "/etc/passwd",
                                 "trajectory": str(root / "md.xtc")})
    assert outside.status_code == 400
    assert outside.json()["error"]
    missing = client.post("/api/water-chain/preview",
                          json={"topology": str(root / "missing.tpr"),
                                 "trajectory": str(root / "md.xtc")})
    assert missing.status_code == 400
    assert missing.json()["error"]


def test_preview_bad_payload_is_400(tmp_path, monkeypatch):
    client, _ = _client(tmp_path)
    _patch_preview(monkeypatch)
    assert client.post("/api/water-chain/preview",
                       json={}).status_code == 400
    assert client.post("/api/water-chain/preview",
                       content=b"{bad", headers={"content-type":
                                                "application/json"}
                       ).status_code == 400


def test_preview_unknown_key_is_404(tmp_path):
    client, _ = _client(tmp_path)
    response = client.get("/api/water-chain/preview/nope/cif")
    assert response.status_code == 404
    assert response.json()["error"] == "preview not found"


def test_preview_lru_is_two_and_does_not_touch_structures():
    state = {"structures": OrderedDict()}
    for index in range(3):
        web_app._water_chain_preview_store(state, f"k{index}", f"cif{index}")
    assert len(state["water_chain_previews"]) == 2
    assert web_app._water_chain_preview_lookup(state, "k0") is None
    assert web_app._water_chain_preview_lookup(state, "k2") == "cif2"
    assert state["structures"] == OrderedDict()


def test_preview_create_does_not_touch_structure_registry(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    _patch_preview(monkeypatch)
    state = {"structures": OrderedDict(),
             "water_chain_previews": OrderedDict()}
    response = web_app._water_chain_preview_create(
        state, str(root), str(root / "md.tpr"), str(root / "md.xtc"))
    assert response.status_code == 200
    assert state["structures"] == OrderedDict()
    assert len(state["water_chain_previews"]) == 1


def _preview_universe():
    import MDAnalysis as mda
    import numpy as np

    positions = np.arange(45, dtype=float).reshape(15, 3)
    universe = mda.Universe.empty(
        15, n_residues=6,
        atom_resindex=[0, 0, 0, 1, 1, 2, 2, 2, 3, 3, 3, 4, 5, 5, 5],
        trajectory=True)
    names = ["N", "CA", "C", "N", "CA", "C1", "H1", "O1",
             "OW", "HW1", "HW2", "NA", "N", "C", "O"]
    elements = ["N", "C", "C", "N", "C", "C", "H", "O",
                "O", "H", "H", "NA", "N", "C", "O"]
    resnames = ["ASN", "ALA", "LIG", "SOL", "NA", "GLY"]
    resids = [10, 20, 30, 40, 50, 60]
    universe.add_TopologyAttr("name", names)
    universe.add_TopologyAttr("element", elements)
    universe.add_TopologyAttr("resname", resnames)
    universe.add_TopologyAttr("resid", resids)
    universe.atoms.positions = positions
    return universe


def _cif_rows(text):
    return [line for line in text.splitlines()
            if line.startswith("ATOM ")]


def test_preview_cif_keeps_backbone_and_ligand_heavy_atoms_only():
    from DuIvyInteractions.visualizers import structure

    universe = _preview_universe()
    full = structure.topology_cif(universe)
    preview = structure.preview_cif(universe)
    rows = _cif_rows(preview)
    assert len(_cif_rows(full)) > len(rows)
    assert len(rows) == 10  # ASN N/CA/C, ALA N/CA, GLY N/C/O, LIG C1/O1
    assert all(" SOL " not in row and " NA " not in row for row in rows)
    assert not any(" H1 " in row for row in rows)
    columns = [line.split()[0] for line in preview.splitlines()
               if line.startswith("_atom_site.")]
    tokens = [row.split() for row in rows]
    assert [int(row[1]) for row in tokens] == list(range(1, 11))
    label_index = columns.index("_atom_site.label_seq_id")
    auth_index = columns.index("_atom_site.auth_seq_id")
    comp_index = columns.index("_atom_site.label_comp_id")
    atom_index = columns.index("_atom_site.label_atom_id")
    polymer = [row for row in tokens
               if row[comp_index] in {"ASN", "ALA", "GLY"}]
    assert {row[atom_index] for row in polymer} <= {"N", "CA", "C", "O"}
    ca = next(row for row in tokens
              if row[comp_index] == "ASN" and row[atom_index] == "CA")
    assert ca[label_index] == "1"
    assert ca[auth_index] == "10"


def test_preview_missing_trajectory_is_400(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    _patch_preview(monkeypatch)
    response = client.post("/api/water-chain/preview",
                           json={"topology": str(root / "md.tpr")})
    assert response.status_code == 400
    assert "trajectory" in response.json()["error"]


def test_preview_key_changes_with_trajectory(tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    _patch_preview(monkeypatch)
    (root / "md2.xtc").write_text("other xtc", encoding="utf-8")
    first = client.post("/api/water-chain/preview",
                        json={"topology": str(root / "md.tpr"),
                              "trajectory": str(root / "md.xtc")})
    second = client.post("/api/water-chain/preview",
                         json={"topology": str(root / "md.tpr"),
                               "trajectory": str(root / "md2.xtc")})
    assert first.status_code == second.status_code == 200
    assert first.json()["preview"] != second.json()["preview"]


def test_preview_opens_topology_with_trajectory_at_frame_zero(
        tmp_path, monkeypatch):
    client, root = _client(tmp_path)
    opened = []
    frames = []

    class FakeTrajectory(list):
        def __getitem__(self, index):
            frames.append(index)
            return None

    class FakeUniverse:
        def __init__(self, topology, trajectory):
            opened.append((topology, trajectory))
            self.trajectory = FakeTrajectory([None])

    import MDAnalysis as mda
    monkeypatch.setattr(mda, "Universe", FakeUniverse)
    monkeypatch.setattr(web_app, "preview_cif", lambda universe: "data_test\n")
    response = client.post("/api/water-chain/preview",
                           json={"topology": str(root / "md.tpr"),
                                 "trajectory": str(root / "md.xtc")})
    assert response.status_code == 200
    assert opened == [(str(root / "md.tpr"), str(root / "md.xtc"))]
    assert frames == [0]
