# -*- coding: utf-8 -*-
"""类型页 run provenance：数据层 payload 与页面渲染/旧 h5 降级。

TestClient 的最近数据源缓存重定向到 tmp，避免写用户 ~/.cache。
"""

import shlex
from pathlib import Path
from typing import Dict

import h5py
import numpy as np
import pytest

from DuIvyInteractions.core.datas import AtomData, Group, Interaction
from DuIvyInteractions.io.h5 import (
    RunMeta, load_interactions, save_interactions)
from DuIvyInteractions.visualizers import interaction_meta, run_meta
from DuIvyInteractions.visualizers.data import BYTES_PER_KB

TYPE = "hydrogen_bond"
FRAMES = 2
PAIRS = 1
TOPOLOGY_BYTES = 2048
TRAJECTORY_BYTES = 3072
CREATED_AT = "2026-11-29T12:00:00+08:00"
EXTREME_MTIME = 1e12  # 超出 datetime 可表示范围
RUN_PAYLOAD_KEYS = {
    "topology", "trajectory", "output", "ff", "strategy", "interactions",
    "select", "pairing", "mark_redundant", "argv", "cwd", "created_at",
    "dii_version", "command", "inputs",
}


def _atom(index: int, name: str, element: str) -> AtomData:
    return AtomData(atom_global_idx=index, atom_idx_in_residue=0,
                    atom_name=name, atom_type="", atom_element=element,
                    atom_charge=0.0, atom_mass=0.0)


def _group(group_id: int, group_type: str, base: int, residue_name: str,
           residue_id: int, n_atoms: int = 1) -> Group:
    return Group(group_id=group_id, group_type=group_type, molecule="test",
                 residue_name=residue_name, residue_id=residue_id,
                 atoms=[_atom(base + offset, f"C{offset}", "C")
                        for offset in range(n_atoms)])


def _interaction() -> Interaction:
    groups = [(_group(0, "H_donor", 0, "LYS", 1, n_atoms=2),
               _group(1, "H_acceptor", 10, "ASP", 2))]
    return Interaction(
        interaction_type=TYPE, groups=groups,
        existence=np.ones((PAIRS, FRAMES), dtype=bool),
        metrics={"distance": np.full((PAIRS, FRAMES), 3.0)},
        times=np.arange(FRAMES, dtype=float))


def _run_meta(topology: Path, trajectory: Path, output: Path) -> RunMeta:
    return RunMeta(topology=str(topology), trajectory=str(trajectory),
                   output=str(output), ff="amber", strategy="two_pass",
                   interactions=(TYPE, "pi_stacking"),
                   select=("segid A", "segid B"), pairing="between",
                   mark_redundant=True,
                   argv=("dii", "run", "-t", str(topology),
                         "--select", "segid A"),
                   cwd="/work", created_at=CREATED_AT, dii_version="0.1.0")


def _save_h5(directory: Path, run=None) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{TYPE}.h5"
    save_interactions([_interaction()], str(path), run=run)
    return path


def _set_input_mtime(h5_path: Path, mtime: float) -> None:
    """直接改写 run/inputs 的 mtime attrs（模拟异常记录）。"""
    with h5py.File(h5_path, "a") as handle:
        inputs = handle["run"]["inputs"]
        inputs.attrs["topology_mtime"] = mtime
        inputs.attrs["trajectory_mtime"] = mtime


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


@pytest.fixture
def input_files(tmp_path):
    topology = tmp_path / "md.tpr"
    trajectory = tmp_path / "md.xtc"
    topology.write_bytes(b"t" * TOPOLOGY_BYTES)
    trajectory.write_bytes(b"x" * TRAJECTORY_BYTES)
    return topology, trajectory


@pytest.fixture
def run_h5(tmp_path, input_files):
    return _save_h5(tmp_path / "out",
                    _run_meta(*input_files, tmp_path / "out"))


@pytest.fixture
def legacy_h5(tmp_path):
    return _save_h5(tmp_path / "legacy")


# ============================================================
# 数据层：run_meta payload
# ============================================================


class TestRunMetaPayload:

    def test_payload_keys_and_values(self, run_h5, input_files):
        meta = run_meta(str(run_h5))
        assert set(meta) == RUN_PAYLOAD_KEYS
        assert meta["topology"] == str(input_files[0])
        assert meta["trajectory"] == str(input_files[1])
        assert meta["ff"] == "amber"
        assert meta["strategy"] == "two_pass"
        assert meta["pairing"] == "between"
        assert meta["mark_redundant"] is True
        assert meta["interactions"] == [TYPE, "pi_stacking"]
        assert meta["select"] == ["segid A", "segid B"]
        assert meta["cwd"] == "/work"
        assert meta["created_at"] == CREATED_AT
        assert meta["dii_version"] == "0.1.0"

    def test_command_uses_shlex_join(self, run_h5):
        meta = run_meta(str(run_h5))
        assert meta["command"] == shlex.join(meta["argv"])
        assert meta["command"].startswith("dii run -t ")

    def test_recorded_inputs_size_and_mtime(self, run_h5, input_files):
        topology, trajectory = input_files
        inputs = run_meta(str(run_h5))["inputs"]
        topology_kb = round(topology.stat().st_size / BYTES_PER_KB, 1)
        trajectory_kb = round(trajectory.stat().st_size / BYTES_PER_KB, 1)
        assert inputs["topology"]["size_kb"] == topology_kb == 2.0
        assert inputs["trajectory"]["size_kb"] == trajectory_kb == 3.0
        assert inputs["topology"]["mtime"] is not None
        assert inputs["trajectory"]["mtime"] is not None

    def test_unrecorded_inputs_are_none(self, tmp_path):
        path = _save_h5(
            tmp_path / "out",
            _run_meta(tmp_path / "gone.tpr", tmp_path / "gone.xtc",
                      tmp_path / "out"))
        inputs = run_meta(str(path))["inputs"]
        assert inputs["topology"] == {"size_kb": None, "mtime": None}
        assert inputs["trajectory"] == {"size_kb": None, "mtime": None}

    def test_legacy_h5_returns_none(self, legacy_h5):
        assert run_meta(str(legacy_h5)) is None

    def test_empty_path_returns_none(self):
        assert run_meta("") is None

    def test_missing_file_returns_none(self, tmp_path):
        assert run_meta(str(tmp_path / "nope.h5")) is None

    def test_unreadable_file_returns_none(self, tmp_path):
        broken = tmp_path / "broken.h5"
        broken.write_text("not an hdf5 file")
        assert run_meta(str(broken)) is None


# ============================================================
# 数据层：interaction_meta 集成
# ============================================================


class TestInteractionMetaRun:

    def test_run_embedded(self, run_h5):
        interaction = load_interactions(str(run_h5))[0]
        meta = interaction_meta(interaction, str(run_h5))
        assert meta["run"] == run_meta(str(run_h5))
        assert meta["run"]["ff"] == "amber"

    def test_legacy_run_is_none(self, legacy_h5):
        interaction = load_interactions(str(legacy_h5))[0]
        meta = interaction_meta(interaction, str(legacy_h5))
        assert meta["run"] is None
        assert meta["h5_path"] == str(legacy_h5)


# ============================================================
# 3D 结构面板：run_meta 仅保留既有契约字段
# ============================================================


class TestPairRunMetaProjection:

    def test_3d_payload_keeps_legacy_contract(self, run_h5, input_files):
        from DuIvyInteractions.web.app import PAIR_RUN_KEYS, _pair_run_meta
        meta = _pair_run_meta(str(run_h5))
        assert set(meta) == set(PAIR_RUN_KEYS)
        assert meta["topology"] == str(input_files[0])
        assert meta["interactions"] == [TYPE, "pi_stacking"]
        assert "select" not in meta and "command" not in meta


# ============================================================
# 类型页：run provenance / legacy 降级
# ============================================================


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app
    return TestClient(create_app())


def _select(client, h5_path: Path) -> None:
    response = client.post("/select", data={"path": str(h5_path.parent)})
    assert response.status_code in (200, 303)


def _recorded_text(inputs: Dict[str, Dict], stem: str) -> str:
    """单个输入文件在页面上合并展示的 recorded 文本。"""
    entry = inputs[stem]
    return f"{entry['size_kb']} KB · {entry['mtime']}"


def _assert_run_labels(html: str) -> None:
    """run provenance 块的人话字段标签。"""
    for label in ("created at", "dii version", "force field", "mark redundant",
                  "run interactions", "select expressions"):
        assert label in html, label


class TestTypePageRunProvenance:

    def test_run_fields_rendered(self, run_h5, input_files):
        client = _client()
        _select(client, run_h5)
        html = client.get(f"/type/{TYPE}").text
        assert "run provenance" in html
        _assert_run_labels(html)
        assert CREATED_AT in html and "0.1.0" in html
        assert "two_pass" in html and "between" in html
        assert f"{TYPE}, pi_stacking" in html
        assert "segid A · segid B" in html
        assert str(input_files[0]) in html and str(input_files[1]) in html
        inputs = run_meta(str(run_h5))["inputs"]
        assert "topology recorded" in html
        assert _recorded_text(inputs, "topology") in html
        assert "trajectory recorded" in html
        assert _recorded_text(inputs, "trajectory") in html
        assert "equivalent command" in html
        assert 'class="mono run-command"' in html
        assert "dii run -t " in html

    def test_legacy_h5_shows_muted_notice(self, legacy_h5):
        client = _client()
        _select(client, legacy_h5)
        html = client.get(f"/type/{TYPE}").text
        assert "run provenance" in html
        assert "run metadata not recorded (legacy h5)" in html
        assert 'class="muted run-meta-missing"' in html
        assert "equivalent command" not in html
        assert "h5 file" in html and str(legacy_h5) in html

    def test_extreme_input_mtime_degrades_without_500(self, run_h5):
        _set_input_mtime(run_h5, EXTREME_MTIME)
        assert run_meta(str(run_h5)) is None
        client = _client()
        _select(client, run_h5)
        response = client.get(f"/type/{TYPE}")
        assert response.status_code == 200
        assert "run metadata not recorded (legacy h5)" in response.text
