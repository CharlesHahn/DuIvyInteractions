# Reference

This section is intended for **researchers who want to understand the principles and customize the tool**: core concepts, force-field type mapping, group identification rules, interaction criteria, data format, the Python API, and extension methods.

## Current-State Overview

The reference implementation state of DuIvyInteractions 0.3.0 is as follows (each item corresponds to the code in `DuIvyInteractions/`):

- **Two-stage architecture**: ① group identification — performed once and frame-independent, deterministically identifying groups from tpr atom types + bonding graph + explicit hydrogens + charges; ② geometric determination — per-frame distance/angle/planarity criteria for 8 interaction types. See [Core Concepts](concepts), [Group Identification Rules](group_rules), and [Interaction Criteria](criteria).
- **4 force-field identifiers**: the Amber family (proteins + GAFF/GAFF2), GROMOS 53A6/54A7, CHARMM36/C36m (including CGenFF), and OPLS-AA/L, managed by the `IDENTIFIER_CLASSES` registry; water exclusion uses each identifier's own `WATER_RESIDUES` class attribute (correctly excluding CHARMM TIP3, OPLS HO4/HO5, etc.). See [Force-Field Type Mapping](force_field) and [Python API](api).
- **8 interaction types × 3 strategies**: `two_pass` (default, best performance) / `per_frame` (current) / `per_tuple` (strategy one, in a "may be deprecated" state); H-bond acceptor determination has been revised by fix A1 (removing non-acceptor N such as ammonium/guanidinium/H-bearing pyrrole; evidence in `doc/acceptor_identification_evidence.md`).
- **Water-chain analysis (separate subcommand)**: `dii water-chain` computes the per-frame shortest water chain between two atom selections and writes a standalone `water_chain.h5` (`kind=water_chain`); it is not one of the 8 interaction types. The Web UI provides a `/water-chain` page. The CLI defaults to `contact` (4.0 Å heavy-atom contact), while the Web UI is fixed to `hbond` (H···O ≤ 2.5 Å, D–H···O ≥ 120°). See [Water-Chain Analysis](../guide/water_chain.md) and [HDF5 Storage Format](data_format).
- **Storage and export**: lossless HDF5 serialization (format version 1.0) + 8 exporters producing xvg/xpm/csv; command line `dii run` / `dii export`. See [HDF5 Storage Format](data_format) and [Command Reference](../guide/command.md).
- **Web UI**: `dii web` reads h5 directly and provides a multi-source overview, pairs × frames matrix, frame inspector, aggregate table/CSV, residue hotspots, and a Mol\* 3D view for one pair; the `/run` form launches `dii run` in the background. The 3D view is residue-level sticks with group-center lines, not an atom-pair representation; it listens on loopback by default and auto-generates a token for non-loopback bindings. See the [Web Interface Guide](../guide/web.md).
- **User group selection & filtering (--select/--pairing)**: `dii run` and `Pipeline.run()` restrict the participation pool with MDAnalysis selection expressions (`--select`, each an independent atom set) and optionally require cross-select candidate pairs (`--pairing between`); a group is retained only if one select fully covers all its atoms, water always belongs to the constant implicit water side, and ambiguous/empty states exit with a friendly `error: ...` message. See [Python API](api) and [Known Limitations](limitations).
- **Real-data test cases**: three real MD datasets — Amber KRAS–RBD D927, GROMOS 53A6 (protein + 6 ligands), and CHARMM36 SMO–BST (`Tests/test_MD_case_*`), covering all 8 interaction types.
- **Periodic-boundary (PBC) handling**: all eight interaction types × the `two_pass`/`per_frame` strategies are processed under the minimum-image convention (MIC) — distances, angles, charge-center / ring-center aggregate coordinates and projection offsets; the `per_tuple` strategy is not PBC-enabled. See [Known Limitations](limitations) and the design document `doc/pbc_design.md`.
- **Water-bridge criteria (explicit hydrogens)**: `per_frame`/`two_pass` judge one hydrogen bond on each side (H···A ≤ 2.5 Å, D-H···A ≥ 120°), retaining the "water in between" constraint (∠donor H–Ow–acceptor A ∈ [71°,140°]) and a three-layer quota (≤2 bridges per water). See [Criteria](criteria) and `doc/water_bridge_design.md`.
- **Hydrophobic-aromatic overlap marking**: `dii run --mark-redundant` marks hydrophobic pair-frames overlapping π-π stacking at atom level × per frame (**mark only, never remove**), with an optional h5 `flags/` group + CSV `avg_redundant_pi_stacking` column; a hydrophobic-only run auto-runs π-π. See [Command Reference](../guide/command.md) and `doc/redundancy_marking_design.md`.
- **Scope and limitations**: metal coordination geometry is not matched; the Web 3D view is residue-level, and the matrix caps rows by default (`rows`, default 200) but still builds every row before slicing; see [Known Limitations](limitations).

```{toctree}
:maxdepth: 1
:caption: Core Concepts

concepts
glossary
```

```{toctree}
:maxdepth: 1
:caption: Scientific Details

force_field
group_rules
criteria
```

```{toctree}
:maxdepth: 1
:caption: Data and Extension

data_format
api
extension
```

```{toctree}
:maxdepth: 1
:caption: Scope and Limitations

limitations
```
