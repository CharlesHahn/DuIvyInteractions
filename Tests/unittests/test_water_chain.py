# -*- coding: utf-8 -*-
"""水链核心算法、h5 round-trip 与 CLI smoke。"""

import sys
from pathlib import Path

import h5py
import MDAnalysis as mda
import numpy as np
import pytest

from DuIvyInteractions.analysis.water_chain import (
    WaterChainError, WaterChainFrame, WaterChainParticipation,
    analyze_water_chain,
    participation_from_frames)
from DuIvyInteractions.io.h5 import RunMeta
from DuIvyInteractions.io.water_chain import (
    load_water_chain, save_water_chain)

BOX = 10.0


def _universe(waters, from_pos, to_pos, box=None, endpoint_elements=None,
              water_resname="SOL", water_names=("OW", "HW1", "HW2")):
    positions = [from_pos, to_pos]
    endpoint_elements = endpoint_elements or ["C", "C"]
    names = ["C", "C"]
    elements = list(endpoint_elements)
    resnames = ["LIG", "LIG"]
    resids = [1, 2]
    atom_resindex = [0, 1]
    for index, (oxygen, hydrogen1, hydrogen2) in enumerate(waters):
        positions += [oxygen, hydrogen1, hydrogen2]
        names += list(water_names)
        elements += ["O", "H", "H"]
        resnames.append(water_resname)
        resids.append(3 + index)
        atom_resindex += [2 + index] * 3
    universe = mda.Universe.empty(
        len(positions), n_residues=len(resnames),
        atom_resindex=atom_resindex, trajectory=True)
    universe.add_TopologyAttr("name", names)
    universe.add_TopologyAttr("element", elements)
    universe.add_TopologyAttr("resname", resnames)
    universe.add_TopologyAttr("resid", resids)
    universe.atoms.positions = np.asarray(positions, dtype=float)
    if box is not None:
        universe.dimensions = [box, box, box, 90.0, 90.0, 90.0]
    return universe


def _custom_universe(from_atoms, to_atoms, waters, bonds=()):
    """端点可含多个原子/键的合成 Universe。"""
    positions, names, elements, resnames, resids = [], [], [], [], []
    atom_resindex = []
    for residue_index, atoms in enumerate((from_atoms, to_atoms)):
        resnames.append("LIG")
        resids.append(residue_index + 1)
        for name, element, position in atoms:
            positions.append(position)
            names.append(name)
            elements.append(element)
            atom_resindex.append(residue_index)
    for index, (oxygen, hydrogen1, hydrogen2) in enumerate(waters):
        positions += [oxygen, hydrogen1, hydrogen2]
        names += ["OW", "HW1", "HW2"]
        elements += ["O", "H", "H"]
        resnames.append("SOL")
        resids.append(3 + index)
        atom_resindex += [2 + index] * 3
    universe = mda.Universe.empty(
        len(positions), n_residues=len(resnames),
        atom_resindex=atom_resindex, trajectory=True)
    universe.add_TopologyAttr("name", names)
    universe.add_TopologyAttr("element", elements)
    universe.add_TopologyAttr("resname", resnames)
    universe.add_TopologyAttr("resid", resids)
    if bonds:
        universe.add_TopologyAttr("bonds", list(bonds))
    universe.atoms.positions = np.asarray(positions, dtype=float)
    return universe


def _water(x, y=0.0, h1=None, h2=None):
    oxygen = np.array([x, y, 0.0], dtype=float)
    h1 = np.array(h1 if h1 is not None else [x + 1.0, y, 0.0])
    h2 = np.array(h2 if h2 is not None else [x, y + 1.0, 0.0])
    return oxygen, h1, h2


def _chain(count, spacing=3.0):
    waters = []
    for index in range(count):
        x = index * spacing
        h1 = [x + 1.0, 0.0, 0.0]
        h2 = [x, 1.0, 0.0]
        waters.append(_water(x, h1=h1, h2=h2))
    return waters


def _analyze(waters, from_pos, to_pos, **kwargs):
    universe = _universe(waters, np.asarray(from_pos, dtype=float),
                         np.asarray(to_pos, dtype=float),
                         box=kwargs.pop("box", None))
    return analyze_water_chain(universe, "resid 1", "resid 2", **kwargs)


def test_one_water_bridge():
    waters = _chain(1)
    result = _analyze(waters, [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    frame = result.frames[0]
    assert frame.n_waters == 1
    assert frame.path == (2,)
    assert frame.path_union == (2,)
    assert frame.n_shortest_paths == 1


@pytest.mark.parametrize("count", [2, 4])
def test_water_chain_length(count):
    waters = _chain(count)
    endpoints = ([-3.0, 0.0, 0.0], [(count - 1) * 3.0 + 3.0, 0.0, 0.0])
    result = _analyze(waters, *endpoints)
    frame = result.frames[0]
    assert frame.n_waters == count
    assert frame.path == tuple(range(2, 2 + count))
    assert frame.n_shortest_paths == 1


def test_disconnected_returns_minus_one():
    waters = _chain(2, spacing=20.0)
    result = _analyze(waters, [-3.0, 0.0, 0.0], [23.0, 0.0, 0.0])
    frame = result.frames[0]
    assert frame.n_waters == -1
    assert frame.connected is False
    assert frame.n_shortest_paths == 0
    assert frame.path == ()
    assert frame.max_waters_exceeded is False


def test_direct_endpoint_contact_is_zero():
    waters = _chain(2, spacing=20.0)
    result = _analyze(waters, [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    frame = result.frames[0]
    assert frame.n_waters == 0
    assert frame.connected is True
    assert frame.path == ()
    assert np.isnan(frame.min_hbond_distance)


def test_pbc_cross_box():
    waters = [_water(9.0, h1=[9.2, 0.0, 0.0], h2=[9.0, 1.0, 0.0]),
              _water(1.2, h1=[2.2, 0.0, 0.0], h2=[1.2, 1.0, 0.0])]
    result = _analyze(waters, [7.5, 0.0, 0.0], [2.5, 0.0, 0.0], box=BOX)
    assert result.frames[0].n_waters == 1


def test_multiple_shortest_paths_and_canonical_tie_break():
    waters = [
        _water(0.0, h1=[1.0, 0.0, 0.0], h2=[0.0, 1.0, 0.0]),
        _water(3.0, h1=[3.0, 1.0, 0.0], h2=[3.0, -1.0, 0.0]),
        _water(0.0, 3.0, h1=[1.0, 3.0, 0.0], h2=[0.0, 4.0, 0.0]),
        _water(3.0, 3.0, h1=[4.0, 3.0, 0.0], h2=[3.0, 4.0, 0.0]),
    ]
    result = _analyze(waters, [-3.0, 0.0, 0.0], [6.0, 3.0, 0.0])
    frame = result.frames[0]
    assert frame.n_waters == 3
    assert frame.n_shortest_paths >= 2
    assert frame.path == (2, 3, 5)  # W0 -> first lexicographic W1 -> W3
    assert frame.path_union == (2, 3, 4, 5)


def test_max_waters_truncates_path():
    waters = _chain(4)
    result = _analyze(waters, [-3.0, 0.0, 0.0], [12.0, 0.0, 0.0],
                      max_waters=2)
    assert result.frames[0].n_waters == -1
    assert result.frames[0].max_waters_exceeded is True
    assert result.frames[0].path_union == ()
    assert result.summary.truncated_fraction == 1.0
    assert result.summary.disconnected_fraction == 0.0
    full = _analyze(waters, [-3.0, 0.0, 0.0], [12.0, 0.0, 0.0],
                    max_waters=4)
    assert full.frames[0].n_waters == 4
    assert full.frames[0].max_waters_exceeded is False


def test_h5_round_trip_and_no_coordinate_fields(tmp_path):
    result = _analyze(_chain(4), [-3.0, 0.0, 0.0], [12.0, 0.0, 0.0])
    path = tmp_path / "water_chain.h5"
    run = RunMeta(topology="/t.tpr", trajectory="/t.xtc",
                  output=str(path), ff="water_chain", strategy="water_chain",
                  select=("resid 1", "resid 2"),
                  argv=("dii", "water-chain"))
    save_water_chain(result, str(path), run=run)
    loaded = load_water_chain(str(path))
    assert loaded.query == result.query
    assert loaded.frames == result.frames
    assert loaded.summary == result.summary
    names = []
    attrs = []
    with h5py.File(path, "r") as handle:
        handle.visit(names.append)
        for group in (handle, handle["query"], handle["frames"],
                      handle["summary"], handle["run"]):
            attrs.extend(f"{group.name}/{name}" for name in group.attrs)
    tokens = [name.lower() for name in names + attrs]
    assert "coordinates" not in names and "positions" not in names
    assert not any("atom" in name for name in tokens)
    assert not any("oxygen" in name for name in tokens)
    assert any(name.endswith("from_residue_ids") for name in names)


def test_empty_selection_is_friendly():
    universe = _universe(_chain(1), [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    with pytest.raises(WaterChainError):
        analyze_water_chain(universe, "resid 99", "resid 2")


def test_cli_dispatches_water_chain(monkeypatch):
    from DuIvyInteractions import DII

    seen = {}

    def fake_run(args):
        seen.update(vars(args))

    monkeypatch.setattr(DII, "_run_water_chain", fake_run)
    monkeypatch.setattr(sys, "argv", [
        "dii", "water-chain", "-t", "t.tpr", "-f", "t.xtc",
        "-o", "out.h5", "--from", "resid 1", "--to", "resid 2",
        "--max-waters", "5", "--start", "1", "--stride", "2"])
    DII.main()
    assert seen["command"] == "water-chain"
    assert seen["max_waters"] == 5
    assert seen["from_sel"] == "resid 1"
    assert seen["start"] == 1 and seen["stride"] == 2


def test_hbond_endpoint_mode_uses_water_hydrogens():
    waters = [
        _water(0.0, h1=[-0.5, 0.0, 0.0], h2=[0.5, 0.0, 0.0]),
        _water(3.0, h1=[3.5, 0.0, 0.0], h2=[3.0, 1.0, 0.0]),
    ]
    universe = _universe(waters, np.array([-2.0, 0.0, 0.0]),
                         np.array([5.0, 0.0, 0.0]),
                         endpoint_elements=["O", "O"])
    result = analyze_water_chain(
        universe, "resid 1", "resid 2", endpoint_mode="hbond",
        hbond_distance=3.5, hbond_angle=120.0)
    assert result.frames[0].n_waters == 2


def test_query_stop_keeps_requested_value_with_unaligned_stride():
    from DuIvyInteractions.analysis import water_chain as wc
    universe = _universe(_chain(1), [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    to_atoms = universe.select_atoms("resid 2")
    from_atoms = universe.select_atoms("resid 1")
    query = wc._query("resid 1", "resid 2", "contact", 2.5, 120.0, 8,
                      [0, 3, 6], 10, 3, from_atoms, to_atoms)
    assert query.stop == 10
    assert query.start == 0 and query.stride == 3


@pytest.mark.parametrize("resname", ["HO4", "HO5", "TIP4"])
def test_extended_water_resnames(resname):
    waters = _chain(1)
    universe = _universe(waters, np.array([-3.0, 0.0, 0.0]),
                         np.array([3.0, 0.0, 0.0]),
                         water_resname=resname)
    result = analyze_water_chain(universe, "resid 1", "resid 2")
    assert result.frames[0].n_waters == 1
    assert result.frames[0].path == (2,)


def test_path_count_cap_is_flagged(monkeypatch):
    from DuIvyInteractions.analysis import water_chain as wc
    waters = [
        _water(0.0, h1=[1.0, 0.0, 0.0], h2=[0.0, 1.0, 0.0]),
        _water(3.0, h1=[3.0, 1.0, 0.0], h2=[3.0, -1.0, 0.0]),
        _water(0.0, 3.0, h1=[1.0, 3.0, 0.0], h2=[0.0, 4.0, 0.0]),
        _water(3.0, 3.0, h1=[4.0, 3.0, 0.0], h2=[3.0, 4.0, 0.0]),
    ]
    monkeypatch.setattr(wc, "MAX_PATH_COUNT", 1)
    result = _analyze(waters, [-3.0, 0.0, 0.0], [6.0, 3.0, 0.0])
    frame = result.frames[0]
    assert frame.n_waters == 3
    assert frame.n_shortest_paths == 1
    assert frame.path_count_capped is True
    assert result.summary.any_path_count_capped is True


def test_default_hbond_cutoff_is_2_5():
    result = _analyze(_chain(2), [-3.0, 0.0, 0.0], [6.0, 0.0, 0.0])
    assert result.query.hbond_distance == 2.5


def test_cli_provenance_keeps_ff_empty(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from DuIvyInteractions import DII
    from DuIvyInteractions.io import water_chain as io_wc

    universe = _universe(_chain(1), [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    captured = {}
    monkeypatch.setattr("MDAnalysis.Universe", lambda tpr, xtc: universe)
    monkeypatch.setattr(io_wc, "save_water_chain",
                        lambda result, path, run=None: captured.update(
                            run=run, result=result))
    monkeypatch.setattr(io_wc, "load_water_chain",
                        lambda path: captured["result"])
    args = SimpleNamespace(
        tpr="t.tpr", xtc="t.xtc", output=str(tmp_path / "wc.h5"),
        from_sel="resid 1", to_sel="resid 2", max_waters=8,
        hbond_distance=2.5, hbond_angle=120.0, endpoint_mode="contact",
        start=0, stop=1, stride=1)
    DII._run_water_chain(args)
    assert captured["run"].ff == ""
    assert captured["run"].strategy == "water_chain"


def test_h5_round_trip_preserves_cap_flag(monkeypatch, tmp_path):
    from DuIvyInteractions.analysis import water_chain as wc
    waters = [
        _water(0.0, h1=[1.0, 0.0, 0.0], h2=[0.0, 1.0, 0.0]),
        _water(3.0, h1=[3.0, 1.0, 0.0], h2=[3.0, -1.0, 0.0]),
        _water(0.0, 3.0, h1=[1.0, 3.0, 0.0], h2=[0.0, 4.0, 0.0]),
        _water(3.0, 3.0, h1=[4.0, 3.0, 0.0], h2=[3.0, 4.0, 0.0]),
    ]
    monkeypatch.setattr(wc, "MAX_PATH_COUNT", 1)
    result = _analyze(waters, [-3.0, 0.0, 0.0], [6.0, 3.0, 0.0])
    path = tmp_path / "capped.h5"
    save_water_chain(result, str(path))
    loaded = load_water_chain(str(path))
    assert loaded.frames[0].path_count_capped is True
    assert loaded.summary.any_path_count_capped is True


def test_cap_propagates_when_sink_first_discovered_from_capped_node(
        monkeypatch):
    """Cap at upstream U must propagate to sink T first discovered from U."""
    from DuIvyInteractions.analysis import water_chain as wc
    monkeypatch.setattr(wc, "MAX_PATH_COUNT", 1)
    adjacency = {0: [1, 2], 1: [0, 3], 2: [0, 3], 3: [1, 2, 4],
                 4: [3]}
    path, count, capped, _ = wc._shortest_path({0}, {4}, adjacency, 10)
    assert path == [0, 1, 3, 4]
    assert count == 1
    assert capped is True
    frame = wc._frame(0, 0.0, len(path), count, tuple(path), 2.0, 150.0,
                      capped)
    assert frame.path_count_capped is True


def test_exact_path_count_at_cap_is_not_flagged(monkeypatch):
    from DuIvyInteractions.analysis import water_chain as wc
    monkeypatch.setattr(wc, "MAX_PATH_COUNT", 1)
    adjacency = {0: [1], 1: [0, 2], 2: [1]}
    path, count, capped, _ = wc._shortest_path({0}, {2}, adjacency, 10)
    assert path == [0, 1, 2]
    assert count == 1
    assert capped is False


def test_hydrogen_names_o1_and_hw_are_recognized():
    waters = [_water(0.0)]
    universe = _universe(waters, np.array([-3.0, 0.0, 0.0]),
                         np.array([3.0, 0.0, 0.0]),
                         water_names=("O1", "HW", "HW"))
    result = analyze_water_chain(universe, "resid 1", "resid 2")
    assert result.frames[0].n_waters == 1


def test_max_waters_non_integer_and_upper_bound():
    universe = _universe(_chain(1), [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    with pytest.raises(WaterChainError):
        analyze_water_chain(universe, "resid 1", "resid 2", max_waters=1.5)
    with pytest.raises(WaterChainError):
        analyze_water_chain(universe, "resid 1", "resid 2", max_waters=1001)


def test_edge_angle_mean_uses_all_hbonds():
    from DuIvyInteractions.analysis import water_chain as wc

    nodes = [wc._WaterNode(1, 0, (1, 2, 3)), wc._WaterNode(2, 4, ())]
    positions = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0],
                          [1.5, 0.4, 0.0], [1.5, -0.4, 0.0],
                          [2.0, 0.0, 0.0]])
    topology = wc._water_topology(nodes)
    oxygen = positions[topology.oxygen_indices]
    hydrogens = positions[topology.hydrogen_indices]
    parents = positions[topology.parent_indices]
    _, angles = wc._edge_stats(0, 1, topology, oxygen, hydrogens, parents,
                               2.5, 0.0, None)
    assert len(angles) == 3
    distance, mean = wc._path_metrics([1, 2], topology, oxygen, hydrogens,
                                      parents, 2.5, 0.0, None)
    assert distance > 0
    assert mean == pytest.approx(float(np.mean(angles)))


def test_ch_endpoint_is_not_water_hbond_donor():
    from_atoms = [("C", "C", [-2.0, 0.0, 0.0]),
                  ("H", "H", [-0.5, 0.0, 0.0])]
    to_atoms = [("C", "C", [6.0, 0.0, 0.0])]
    universe = _custom_universe(from_atoms, to_atoms, _chain(1),
                                bonds=[(0, 1)])
    result = analyze_water_chain(universe, "resid 1", "resid 2",
                                 endpoint_mode="hbond")
    assert result.frames[0].n_waters == -1


def test_nh_endpoint_is_not_acceptor():
    from_atoms = [("N", "N", [1.0, 0.0, 0.0]),
                  ("H", "H", [1.5, 0.0, 0.0])]
    to_atoms = [("C", "C", [6.0, 0.0, 0.0])]
    waters = [_water(0.0, h1=[0.5, 0.0, 0.0], h2=[0.0, 1.0, 0.0])]
    universe = _custom_universe(from_atoms, to_atoms, waters,
                                bonds=[(0, 1)])
    result = analyze_water_chain(universe, "resid 1", "resid 2",
                                 endpoint_mode="hbond")
    assert result.frames[0].n_waters == -1


def test_normal_oh_donor_and_carbonyl_acceptor_connect():
    from_atoms = [("O", "O", [-2.0, 0.0, 0.0]),
                  ("H", "H", [-1.0, 0.0, 0.0])]
    to_atoms = [("O", "O", [3.0, 0.0, 0.0])]
    waters = [_water(0.0, h1=[2.0, 0.0, 0.0], h2=[0.0, 1.0, 0.0])]
    universe = _custom_universe(from_atoms, to_atoms, waters,
                                bonds=[(0, 1)])
    result = analyze_water_chain(universe, "resid 1", "resid 2",
                                 endpoint_mode="hbond")
    assert result.frames[0].n_waters == 1


def test_h5_round_trip_preserves_max_waters_exceeded(tmp_path):
    result = _analyze(_chain(3), [-3.0, 0.0, 0.0], [9.0, 0.0, 0.0],
                      max_waters=2)
    assert result.frames[0].max_waters_exceeded is True
    path = tmp_path / "truncated.h5"
    save_water_chain(result, str(path))
    loaded = load_water_chain(str(path))
    assert loaded.frames[0].max_waters_exceeded is True
    assert loaded.summary.truncated_fraction == 1.0
    assert loaded.summary.n_truncated == 1
    assert loaded.summary.disconnected_fraction == 0.0


def test_io_missing_hbond_distance_defaults_to_2_5(tmp_path):
    result = _analyze(_chain(1), [-3.0, 0.0, 0.0], [3.0, 0.0, 0.0])
    path = tmp_path / "legacy.h5"
    save_water_chain(result, str(path))
    with h5py.File(path, "a") as handle:
        del handle["query"].attrs["hbond_distance"]
    loaded = load_water_chain(str(path))
    assert loaded.query.hbond_distance == 2.5


def test_vectorized_topology_matches_node_reference():
    from DuIvyInteractions.analysis import water_chain as wc
    universe = _universe(_chain(2), [-3.0, 0.0, 0.0], [6.0, 0.0, 0.0])
    reference = wc._water_topology(wc._water_nodes(universe))
    vectorized = wc._universe_water_topology(universe)
    for name in ("oxygen_indices", "hydrogen_indices", "parent_indices",
                 "hydrogen_owners", "residue_ids", "hydrogen_offsets"):
        assert np.array_equal(getattr(reference, name),
                              getattr(vectorized, name))


def test_participation_from_frames_sorts_and_counts_runs():
    frames = (
        WaterChainFrame(0, 0.0, 2, True, 1, (10, 11), 1.9, 150.0),
        WaterChainFrame(1, 1.0, 2, True, 1, (10, 12), 1.9, 150.0),
        WaterChainFrame(2, 2.0, 2, True, 1, (10, 11), 1.9, 150.0))
    rows = participation_from_frames(frames)
    assert rows == (
        WaterChainParticipation(10, 3, 1.0, 3),
        WaterChainParticipation(11, 2, 2 / 3, 1),
        WaterChainParticipation(12, 1, 1 / 3, 1))


def test_h5_round_trip_participation_and_old_fallback(tmp_path):
    result = _analyze(_chain(3), [-3.0, 0.0, 0.0], [9.0, 0.0, 0.0])
    assert result.participation
    path = tmp_path / "participation.h5"
    save_water_chain(result, str(path))
    loaded = load_water_chain(str(path))
    assert loaded.participation == result.participation
    with h5py.File(path, "a") as handle:
        assert "participation" in handle
        assert set(handle["participation"]) == {
            "residue_id", "frames", "fraction", "max_run"}
        del handle["participation"]
    fallback = load_water_chain(str(path))
    assert fallback.participation == result.participation


def test_shortest_path_union_contains_all_shortest_nodes():
    from DuIvyInteractions.analysis import water_chain as wc
    adjacency = {0: [1, 2], 1: [0, 3], 2: [0, 3], 3: [1, 2, 4],
                 4: [3]}
    union = wc._shortest_path_union({0}, {4}, adjacency, 10)
    assert union == (0, 1, 2, 3, 4)


def test_h5_union_round_trip_and_legacy_fallback(tmp_path):
    result = _analyze(_chain(4), [-3.0, 0.0, 0.0], [12.0, 0.0, 0.0])
    path = tmp_path / "union.h5"
    save_water_chain(result, str(path))
    loaded = load_water_chain(str(path))
    assert loaded.frames == result.frames
    assert loaded.frames[0].path_union == result.frames[0].path
    with h5py.File(path, "a") as handle:
        del handle["frames/path_union_offsets"]
        del handle["frames/path_union_water_residue_ids"]
    legacy = load_water_chain(str(path))
    assert legacy.frames[0].path_union == legacy.frames[0].path
