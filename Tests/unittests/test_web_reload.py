# -*- coding: utf-8 -*-
"""数据集刷新：替换 items、保持顺序、丢弃该批次旧结构。"""

import re
import threading
from collections import OrderedDict
from pathlib import Path
from types import SimpleNamespace

import pytest

from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.web import app as web_app

REPO_ROOT = Path(__file__).resolve().parents[2]
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
TPR = AMBER_DIR / "md.tpr"
XTC = AMBER_DIR / "md1ns.xtc"
CONFIG_RE = re.compile(
    r'<script id="structureConfig"[^>]*>(.*?)</script>', re.S)


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")
    monkeypatch.setattr(web_app, "add_recent", lambda path: None)


def _client(data_dir=A_H5):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(data_dir)})
    return client


def _state():
    return {"sources": [], "batch_items": {}, "items": [],
            "structure": None, "structures": OrderedDict(),
            "structure_lock": threading.RLock(), "structure_version": 0}


def _interaction(name="pi_stacking"):
    return next(it for it in load_interactions(str(A_H5 / f"{name}.h5"))
                if it.interaction_type == name)


def _fake_structures(key):
    structure = {"key": "old", "source": key}
    return OrderedDict([(key, structure)]), structure


def test_reload_replaces_items_and_forgets_structure(tmp_path, monkeypatch):
    source = tmp_path / "batch"
    source.mkdir()
    h5 = A_H5 / "pi_stacking.h5"
    state = _state()
    web_app._add_batch(state, str(source),
                       [("hydrogen_bond", str(h5), _interaction("hydrogen_bond"))])
    registry, legacy = _fake_structures(web_app._batch_key(str(source)))
    state["structures"] = registry
    state["structure"] = legacy
    fresh = _interaction("pi_stacking")
    monkeypatch.setattr(web_app, "parse_datasource",
                        lambda path: [("pi_stacking", str(h5), fresh)])
    response = web_app._reload_batch(state, str(source))
    assert response.status_code == 303
    key = web_app._batch_key(str(source))
    assert [name for name, _, _ in state["batch_items"][key]] == ["pi_stacking"]
    assert state["structures"] == {}
    assert state["structure"] is None


def test_reload_keeps_batch_order(tmp_path, monkeypatch):
    first = tmp_path / "first"
    second = tmp_path / "second"
    first.mkdir()
    second.mkdir()
    h5 = A_H5 / "pi_stacking.h5"
    item = _interaction()
    state = _state()
    web_app._add_batch(state, str(first), [("pi_stacking", str(h5), item)])
    web_app._add_batch(state, str(second), [("pi_stacking", str(h5), item)])
    order = [source["path"] for source in state["sources"]]
    monkeypatch.setattr(web_app, "parse_datasource",
                        lambda path: [("pi_stacking", str(h5), item)])
    assert web_app._reload_batch(state, str(first)).status_code == 303
    assert [source["path"] for source in state["sources"]] == order


def test_reload_twice_is_idempotent(tmp_path, monkeypatch):
    source = tmp_path / "batch"
    source.mkdir()
    h5 = A_H5 / "pi_stacking.h5"
    item = _interaction()
    state = _state()
    web_app._add_batch(state, str(source), [("pi_stacking", str(h5), item)])
    monkeypatch.setattr(web_app, "parse_datasource",
                        lambda path: [("pi_stacking", str(h5), item)])
    assert web_app._reload_batch(state, str(source)).status_code == 303
    first_names = list(state["batch_items"])
    assert web_app._reload_batch(state, str(source)).status_code == 303
    assert list(state["batch_items"]) == first_names
    assert len(state["batch_items"][web_app._batch_key(str(source))]) == 1


def test_reload_invalid_path_reports_error_and_keeps_state(tmp_path):
    state = _state()
    state["sources"] = [{"path": str(tmp_path / "gone")}]
    state["batch_items"] = {str(tmp_path / "gone"): []}
    response = web_app._reload_batch(state, str(tmp_path / "missing"))
    assert response.status_code == 303
    assert "error=" in response.headers["location"]
    assert state["sources"][0]["path"] == str(tmp_path / "gone")


def test_select_replacement_clears_structure(tmp_path, monkeypatch):
    source = tmp_path / "batch"
    source.mkdir()
    state = _state()
    web_app._add_batch(state, str(source),
                       [("pi_stacking", str(A_H5 / "pi_stacking.h5"),
                         _interaction())])
    key = web_app._batch_key(str(source))
    registry, legacy = _fake_structures(key)
    state["structures"] = registry
    state["structure"] = legacy
    monkeypatch.setattr(web_app, "parse_datasource",
                        lambda path: [("pi_stacking",
                                       str(A_H5 / "pi_stacking.h5"),
                                       _interaction())])
    assert web_app._select(state, str(source)).status_code == 303
    assert key not in state["structures"]
    assert state["structure"] is None


def test_http_reload_clears_old_key_and_pair_config(monkeypatch):
    client = _client()
    installed = client.post("/api/structure/select", data={
        "topology": str(TPR), "trajectory": str(XTC),
        "type": "pi_stacking"}).json()
    old_key = installed["structure_key"]
    fresh = _interaction()
    h5 = A_H5 / "pi_stacking.h5"
    monkeypatch.setattr(web_app, "parse_datasource",
                        lambda path: [("fake_type", str(h5), fresh)])
    first = client.post("/select/reload", data={"path": str(A_H5)},
                        follow_redirects=False)
    assert first.status_code == 303
    status = client.get("/api/structure/status",
                        params={"type": "fake_type"}).json()
    assert status["has_structure"] is False
    page = client.get("/pair/fake_type/0").text
    config = __import__("json").loads(CONFIG_RE.search(page).group(1))
    assert config["structure_key"] == ""
    assert config["has_structure"] is False
    assert client.get("/api/structure/topology",
                      params={"k": old_key}).status_code == 409
    second = client.post("/select/reload", data={"path": str(A_H5)},
                         follow_redirects=False)
    assert second.status_code == 303
    assert client.get("/pair/fake_type/0").status_code == 200


def test_forget_clears_unattributed_legacy(tmp_path):
    state = _state()
    key = web_app._batch_key("/tmp/ds")
    state["sources"] = [{"path": key}]
    state["batch_items"] = {key: []}
    state["items"] = []
    state["structure"] = {"key": "old", "source": ""}
    web_app._forget_structure(state, key)
    assert state["structure"] is None
    assert web_app._structure_by_key(state, "old") is None
    assert web_app._structure_status(state, "")["has_structure"] is False


def test_remove_clears_unattributed_legacy(tmp_path):
    state = _state()
    key = web_app._batch_key("/tmp/ds")
    state["sources"] = [{"path": key}]
    state["batch_items"] = {key: []}
    state["items"] = []
    state["structure"] = {"key": "old", "source": ""}
    web_app._remove_batch(state, "/tmp/ds")
    assert state["structure"] is None
    assert web_app._structure_by_key(state, "old") is None


def test_select_forgets_structure_before_adding(tmp_path, monkeypatch):
    source = tmp_path / "batch"
    source.mkdir()
    key = web_app._batch_key(str(source))
    item = ("pi_stacking", str(A_H5 / "pi_stacking.h5"), _interaction())
    state = _state()
    web_app._add_batch(state, str(source), [item])
    registry, legacy = _fake_structures(key)
    state["structures"] = registry
    state["structure"] = legacy
    seen = {}
    original = web_app._add_batch

    def capturing_add(state, path, items):
        seen["in_registry"] = key in state["structures"]
        seen["legacy"] = state["structure"]
        original(state, path, items)

    monkeypatch.setattr(web_app, "parse_datasource", lambda path: [item])
    monkeypatch.setattr(web_app, "_add_batch", capturing_add)
    assert web_app._select(state, str(source)).status_code == 303
    assert seen["in_registry"] is False
    assert seen["legacy"] is None
