# Known Limitations and Version Information

This document describes the tool's version information, supported scope, and known limitations to help users judge its applicability.

## Version Information

| Item | Value |
|:---|:---|
| Software version | 0.3.0 |
| HDF5 result format version | 1.0 |
| Supported Python | >= 3.9 |
| Package name (PyPI) | `duivyinteractions` |
| Command-line entry point | `dii` |

## Supported Scope

- **Force fields (4 families)**:
  - **Amber family**: amber03/94/96/99/99SB/99SB-ildn/GS/14SB proteins + GAFF/GAFF2 ligands (all-atom with explicit hydrogens)
  - **GROMOS 53A6/54A7**: united-atom force field with explicit polar H; paired with the SPC/SPC-E water model (`SOL`); coarse types compensated by structural criteria
  - **CHARMM36/C36m**: proteins + CGenFF ligands; default TIP3/HOH water model
  - **OPLS-AA/L**: includes `opls_XXX` number mapping; HOH/SPC, HO4/TIP4P, HO5/TIP5P water models
- **Topology**: GROMACS tpr (read via MDAnalysis)
- **Trajectory**: formats readable by MDAnalysis (xtc, etc.)
- **Structure**: donor determination relies on explicit H (a D–H bond with q(H)>0); in united-atom force fields (GROMOS) there is no explicit aliphatic H, so donor and hydrophobic-neighborhood determinations are correspondingly restricted (hydrophobicity is compensated by a type whitelist + polar-neighbor exclusion)

## Boundaries

- **GROMOS ligands are not supported**: GROMOS ligands require ATB (Automatic Topology Builder) topology parameterization, which this project does not cover; the identifier is validated for GROMOS protein residues.
- **The per_tuple strategy (strategy one) is in a "may be deprecated" state**: it is a per-candidate-tuple reference implementation whose tests are not run and whose results are not current; the current strategies are `per_frame` and `two_pass`.

## Known Limitations

### Detection Criteria Related

- **PBC handled**: interactions under periodic boundary conditions are processed with the minimum-image convention (MIC), covering all eight interaction types × the `two_pass`/`per_frame` strategies — hydrophobic / metal (distance), hydrogen bond (distance + angle), water bridge (distance + angle), halogen bond (distance + angle, including R-padding expand-reduce for acc_angle), salt bridge (charge-center wrapping + distance), and π-cation / π-stacking (ring-atom wrapping → ring center / normal / projection offset). The `per_tuple` strategy (possibly to be dropped) is not PBC-enabled. See `doc/pbc_design.md`.
- **Metal coordination geometry not matched**: only a distance criterion is used, with no matching of coordination geometries such as linear/trigonal/tetrahedral/octahedral; purely water-coordinated sites are excluded (`metal_binding` groups exclude `WATER_RESIDUES`)
- **Water-bridge criteria now use explicit hydrogens (per_frame/two_pass)**: each side is judged as a hydrogen bond (H···A ≤ 2.5 Å, D-H···A ≥ 120°) with a three-layer quota (≤2 bridges per water); the `per_tuple` strategy (no longer maintained) still uses the legacy PLIP criteria. See `doc/water_bridge_design.md`
- **Hydrophobic-aromatic overlap not removed by default**: π stacking and hydrophobic interactions may still double-count the same physical contact; `dii run --mark-redundant` marks overlapping hydrophobic pair-frames in `Interaction.flags` (and exports a CSV column), but original records are **not removed** and xvg/xpm are not filtered. The `per_tuple` strategy does not support marking. Marking is decided by **ring membership** (one hydrophobic atom belongs to ring A, the other to ring B, and A-B form a π-π pair in that frame) and does **not** verify that the atom pair is the stacking contact point — contacts on the far side of the two rings are also marked for T-shaped stacking
- **Rough nitrogen group classification**: positively charged nitrogen groups are all classified as "tertiary amine" (reproducing the PLIP definition, which actually covers all sp3 N), without distinguishing primary/secondary/tertiary amines; this classification only affects the metadata label, not the charged-group determination (a protein N-terminal NH₃⁺ being classified as positively charged is correct)
- **No extra angle filtering for ligand tertiary amine π-cation (design decision)**: PLIP applies an additional angle criterion to **ligand** tertiary amine cations (angle between the amine substituent-plane normal and the ring normal: kept when ≤30°, excluded when >30°, intended to remove "through the ligand" false positives); this project does **not** apply that filter. Impact: when a cationic ligand contains a tertiary amine and the aromatic ring lies on its substituent side, this project may report that π-cation where PLIP would not. Rationale is in `doc/TODO.md` #7 (PLIP's implementation has two defects — order-dependent neighbor selection for the normal, and a `break` that skips other cation groups of the same ring; the protein side is unaffected by this criterion anyway; the current test systems contain no true tertiary amines)

### User Group Selection and Filtering (--select / --pairing)

- **Geometric selects are evaluated statically at the first frame**: selection keywords such as `around` / `sphzone` / `point` / `prop` are resolved once on the first-frame coordinates (`u.trajectory[0]`) and never re-evaluated per frame, so the selected atom set does not track conformational drift; for trajectories with large conformational changes prefer static attribute selections or the Python API. A geometric selection that cuts through a residue (e.g. `around` without `byres`) also excludes groups whose atoms are not fully inside the selection — if this leaves no non-water groups, the run aborts with the "participation pool" error quoted in [Python API](api.md)
- **Explicit water selection + water_bridge yields an empty result (by design)**: in a water bridge the water molecule is the bridge, not a pair end; explicitly selecting water (e.g. `--select "resname SOL"`) makes water present in the pool but still not an end, so when donor and acceptor fall on the same side there is no cross-side pair and the result is empty. This is the designed semantics, not a bug; for water-bridge analysis keep the implicit water side (do not explicitly select water)
- **Atom-level selects can make groups span multiple selects → not retained**: e.g. `--select "name N" --select "name H"` spreads the atoms of one donor/acceptor group across two selects; because a group is retained only when a single select fully covers all its atoms, such groups are dropped. This is a deterministic rule rather than an error, and residue/molecule-level selects (`segid`, `resname`, `byres`, ...) never trigger this branch
- **Group coverage is always the retention rule**: a group is kept only if one select fully covers all its atoms; intra-molecular analysis is expressed as a single `--select "segid X"` (pairing defaults to `any`). Overlapping selects are never auto-deduplicated — the user must rewrite them explicitly (e.g. `protein and not (byres around 6 ...)`)

### Performance Related

- **Long trajectory memory usage**: the PerFrame strategy pre-allocates a `(n_pairs, n_frames)` matrix for all candidate pairs; 1μs-scale long trajectories (hundreds of thousands of frames) have high memory usage (e.g., a distance matrix for 42,603 candidates × 500,000 frames can reach hundreds of GB); the TwoPass strategy does not have this problem (sparse storage + full metrics computed only for active pairs)

### Functional Scope

- **Visualization and Web inspection**: results can be exported as xvg/xpm by `dii export` for plotting with external tools such as DuIvyTools/Xmgrace; 0.3.0 also provides the local `dii web` interface, which reads h5 directly for interactive inspection (overview, pairs × frames matrix, frame inspector, aggregate table/CSV, residue hotspots, and a Mol\* 3D view for one pair). The Web 3D view is a **residue-level stick representation with group-center lines**, not an atom-pair dashed-line representation; bulk background water is not drawn, and only groups involved in the current interaction (including a bridging water in a water bridge) are shown. See the [Web Interface Guide](../guide/web.md).
- **H-bond acceptor determination (fix A1, 2026-09-30)**: the cross-force-field issue of "ammonium/guanidinium/H-bearing pyrrole and other non-acceptor N being misjudged as acceptors" is fixed — all four force fields now exclude ordinary amide/ammonium/H-bearing pyrrole/guanidinium N type by type (based on force field types + chemical facts + literature), while retaining Pro N / H-free pyridine-type His N / neutral amines / nucleic-acid amino groups; measured effect (GROMOS system): acceptors 336→206, H-bond pairs 108→86, water bridges 2541→1698. The item-by-item justification is in `doc/acceptor_identification_evidence.md`

### Web UI (dii web)

- **3D requires server-side structure files**: both topology and trajectory must be provided; their paths must be inside `--root` and readable by the Web process. Auto-load depends on the h5 `run/` record and input file-size fingerprints; missing files or size changes are never loaded silently and require user confirmation.
- **3D is residue-level**: interacting residues are emphasized as sticks and lines are drawn between group geometric centers; there is no per-atom contact geometry or atom-pair dashed line, so it cannot replace an atom-level interaction diagram.
- **The matrix row cap does not reduce server-side work**: the matrix endpoint supports `rows` (page; default 200; choices 100/200/500/1000/all) and `limit`/`offset`, which only reduce the payload and front-end rendering; the server still builds every pair row under the current filter/sort before slicing, and true server-side row pagination or virtual scrolling is not implemented. Existence is encoded as compressed RLE runs, so the first request can still be slow with very many pairs or very long trajectories.
- **Web exports are built in memory in full**: the pair CSV and the type xvg/xpm zip are assembled completely inside the request thread before being returned, with no streaming; a single export is capped at `n_pairs × n_frames = 20,000,000` (the pair CSV is additionally checked against `n_frames × (numeric metrics + 3)`), larger requests return 413, and exactly the cap is allowed; conflicting metric names inside the zip get a `metric_` prefix. A very large system can still consume a lot of memory or hold the request thread for a long time.
- **Single-user, in-process state**: loaded data sources, jobs, and the recent-job list live in Web-process memory and are lost on restart; there is no isolation when multiple users share one server, and no persistent job queue.
- **h5 data sources only**: the Web UI does not read xvg/xpm/csv and does not replace `dii export`; the file browser lists directories and `*.h5` only (structure selection applies a separate suffix allowlist) and skips hidden directories and escaping symlinks.
- **No file uploads**: all paths are read by the server; a Web-launched calculation only writes into the specified output directory, and there are no endpoints to delete or modify h5 files.
- **The token provides no transport encryption**: tokens for non-loopback bindings travel over plain HTTP; do not expose the service directly to an untrusted network. For cross-machine access, use an SSH tunnel or an HTTPS reverse proxy. On Windows, a system-reserved port (`WinError 10013`) requires another port (e.g. `--port 9000`).

### Water-Chain Analysis

Water chains are documented separately (see [Water-Chain Analysis](../guide/water_chain.md)); only the boundaries are listed here:

- **Participation counts the canonical path only**: `participation/` in `water_chain.h5` and the Web conserved-waters table count only the canonical path chosen by `lexicographic_residue_id`; waters from other equally short paths are not included. Use `frames/path_union_*` (new h5 files) or the 3D all-shortest display for the union; a union is only a node set and provides no `W1..Wn` order.
- **Whole-residue selections include the backbone N/O**: water-chain endpoints are **atom-level**, so selections such as `resid 1` / `byres around ...` also pull in backbone donors/acceptors; the chain may route through the backbone and become shorter or take an unexpected direction. With hydrophobic side chains only and no donors/acceptors (especially in `hbond` mode), no source/sink is produced and every frame reports `n_waters=-1`, which must not be read as "no water around the endpoints". Use atom-level selections (e.g. `resid 1 and name NZ`) to focus on side chains.
- **CLI contact and Web hbond are not interchangeable**: the CLI defaults to `contact` (water oxygen within 4.0 Å of any endpoint atom; a fixed constant), while Web `/water-chain` is fixed to `hbond` (H···O ≤ 2.5 Å, D–H···O ≥ 120°). The endpoint definitions differ, so results are not directly comparable; reproducing the Web from the CLI requires `--endpoint-mode hbond`.
- **The PBC overlay is display-level**: 3D expands "endpoints + current-frame path/union waters" under MIC for visualization only; it does not change the residue ids or any statistic in the h5 and does not represent the true diffusive path. Endpoint coordinates themselves are not unwrapped.
- **The h5 stores no coordinates or atom indices**: only water residue ids and per-frame paths, so a `water_chain.h5` alone cannot rebuild the 3D scene; the topology and trajectory that produced it are required (the Web `load water_chain.h5` relies on the paths in `run/`).
- **Truncation and count caps**: when the shortest path exceeds `--max-waters`, `n_waters=-1` with `max_waters_exceeded=true` (not a true disconnection), and the cap must be increased and the run repeated; the equally-short path count is capped at 1,000,000, beyond which only `path_count_capped=true` is guaranteed and `n_shortest_paths` is a lower bound. `hbond` mode also depends on explicit hydrogens and bond information.
- **No browser E2E / large-trajectory limits**: the repository's Web tests are mainly server-side rendering and static assertions, with **no browser end-to-end (E2E) tests**; key front-end functions are checked by script-level tests only when `node` is available, which cannot replace real-browser verification. For large systems/long trajectories, 3D downloads the full topology and trajectory, requests overlay data per frame, and has no cross-session persistent cache, so the first load and frame dragging may be slow; the per-frame table shows only the first 200 frames by default.

## Notes

- Thresholds are consistent with PLIP for easy result comparison, but specific systems may require adjustment as needed (constants are at the top of the detector files; rerun the unit tests of the affected types after changing them)
- Group identification is performed once and is frame-independent; geometric evaluation is performed per frame, and the computational cost grows linearly with the number of frames
- Water residue exclusion is force-field specific (the `WATER_RESIDUES` class attribute: Amber SOL/HOH/WAT, GROMOS SOL, CHARMM TIP3/HOH/SOL/WAT, OPLS HOH/HO4/HO5/SOL/WAT); always choose the `--ff` matching the system when running
