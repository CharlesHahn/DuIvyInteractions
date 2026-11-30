# -*- coding: utf-8 -*-
"""结构级 CIF 预压缩缓存与 HTTP 响应分支。

覆盖：按 Universe 缓存的 gzip 字节、只压缩一次、Accept-Encoding 两条路径、
immutable/no-store 缓存头不回归、压缩体积合理。
"""

import gzip
import json
import re
from pathlib import Path

import pytest

from DuIvyInteractions.visualizers import structure

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
TPR = AMBER_DIR / "md.tpr"
XTC = AMBER_DIR / "md1ns.xtc"
IMMUTABLE = "private, max-age=31536000, immutable"
NO_STORE = "no-store"
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)
GZIP_BYTES_LIMIT = 2_500_000


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


@pytest.fixture
def client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    opened = client.post("/api/structure/select", data={
        "topology": str(TPR), "trajectory": str(XTC)})
    assert opened.status_code == 200
    return client


@pytest.fixture
def universe():
    fingerprint = structure.structure_fingerprint(str(TPR), str(XTC))
    return structure.load_universe(str(TPR), str(XTC), fingerprint)


def _structure_key(client) -> str:
    html = client.get("/pair/hydrogen_bond/0").text
    return json.loads(CONFIG_RE.search(html).group(1))["structure_key"]


def _reset_gzip(universe) -> None:
    universe.__dict__.pop("_dii_cif_gzip", None)


def _raw_get(client, url, params, encoding):
    with client.stream("GET", url, params=params,
                       headers={"Accept-Encoding": encoding}) as response:
        raw = b"".join(response.iter_raw())
        return response, raw


# ============================================================
# 纯函数缓存
# ============================================================


def test_cached_cif_gzip_returns_same_bytes(universe):
    _reset_gzip(universe)
    first = structure.cached_cif_gzip(universe)
    second = structure.cached_cif_gzip(universe)
    assert first is second
    assert first[:2] == b"\x1f\x8b"


def test_gzip_decompresses_to_cif(universe):
    _reset_gzip(universe)
    compressed = structure.cached_cif_gzip(universe)
    text = gzip.decompress(compressed).decode("utf-8")
    assert text == structure.cached_cif(universe)
    assert text.startswith("data_dii")


def test_gzip_is_computed_once(monkeypatch, universe):
    _reset_gzip(universe)
    calls = []
    original = structure.gzip.compress

    def counted(data, compresslevel=9, *args, **kwargs):
        calls.append(data)
        return original(data, compresslevel=compresslevel, *args, **kwargs)

    monkeypatch.setattr(structure.gzip, "compress", counted)
    structure.cached_cif_gzip(universe)
    structure.cached_cif_gzip(universe)
    assert len(calls) == 1


# ============================================================
# HTTP 分支
# ============================================================


class TestTopologyEncoding:
    def test_gzip_response_is_precompressed(self, client, universe):
        key = _structure_key(client)
        _reset_gzip(universe)
        response, raw = _raw_get(client, "/api/structure/topology",
                                 {"k": key}, "gzip")
        assert response.status_code == 200
        assert response.headers["content-encoding"] == "gzip"
        assert "accept-encoding" in response.headers["vary"].lower()
        assert response.headers["cache-control"] == IMMUTABLE
        assert int(response.headers["content-length"]) == len(raw)
        assert raw == structure.cached_cif_gzip(universe)
        assert gzip.decompress(raw).decode("utf-8") == structure.cached_cif(
            universe)

    def test_identity_response_is_plain_cif(self, client, universe):
        key = _structure_key(client)
        response = client.get("/api/structure/topology", params={"k": key},
                              headers={"Accept-Encoding": "identity"})
        assert response.status_code == 200
        assert "content-encoding" not in response.headers
        assert "accept-encoding" in response.headers["vary"].lower()
        assert response.headers["cache-control"] == IMMUTABLE
        assert response.text == structure.cached_cif(universe)

    def test_unknown_encoding_is_plain_cif(self, client):
        response = client.get("/api/structure/topology",
                              headers={"Accept-Encoding": "br"})
        assert response.status_code == 200
        assert "content-encoding" not in response.headers
        assert response.text.startswith("data_dii")

    def test_cache_headers_unchanged_for_gzip_path(self, client):
        key = _structure_key(client)
        matched = client.get("/api/structure/topology", params={"k": key},
                             headers={"Accept-Encoding": "gzip"})
        wrong = client.get("/api/structure/topology",
                           params={"k": "0" * 16},
                           headers={"Accept-Encoding": "gzip"})
        assert matched.headers["cache-control"] == IMMUTABLE
        assert matched.headers["content-encoding"] == "gzip"
        assert wrong.headers["cache-control"] == NO_STORE

    def test_compressed_size_is_reasonable(self, universe):
        _reset_gzip(universe)
        compressed = structure.cached_cif_gzip(universe)
        raw_size = len(structure.cached_cif(universe).encode("utf-8"))
        assert len(compressed) < GZIP_BYTES_LIMIT
        assert len(compressed) < raw_size // 2
