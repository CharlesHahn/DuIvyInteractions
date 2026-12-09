# Changelog

## v0.3.0 (2026-12-09)

### Water-chain analysis

- New `dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 --from <selection> --to <selection>`: computes the shortest water chain between two atom selections per frame and writes a standalone h5; supports `--max-waters`, H-bond distance/angle and endpoint modes
- New Web `/water-chain` page: load by path or run in the background, per-frame statistics, 3D water chains, length histogram, all shortest paths and PBC display expansion
- Water-chain h5 files can be loaded and downloaded independently; results are decoupled from interactive analysis and do not require rerunning the trajectory

### Run Logs

- `dii run` now appends to `dii-run.log` in the output directory on every run: log header (time / command line / cwd / version) + stdout/stderr; failures are recorded too; an unwritable log only warns and never interrupts detection
- the Web job page's full log prefers that file and falls back to the in-process log when it is absent

### Web Exports and Matrix Row Limit

- pair page: new CSV (per-frame data) and PNG (curve chart) exports
- type page: new `xvg/xpm (zip)` — a single-type export archive from the same code path as the CLI `dii export`
- matrix: new `rows` cap (default 200; choices 100/200/500/1000/all) and `limit`/`offset`/`matched` fields on `/api/matrix`; the server still filters and sorts every row before slicing

### Web Interaction and Workflow

- overview datasets support reload (re-parse the h5 files and discard that dataset's old 3D structure)
- parameter reuse from the job page (`/run?job=`; failed and cancelled jobs can be reused too)
- hot-spot type chips drill down to a type page filtered by residue; ambiguous same-type multiple-h5 cases fall back to plain text
- Web-downloaded CSVs prefix `'` to formula-dangerous prefixes (`= + - @`, tab, CR)
- folder browser: `use this folder` follows the path input and starts from `--root`; the current path remains selectable even when directory listing fails (no longer permanently greyed out)

### Web Review Fixes

- fixed the structure form / browse buttons breaking after pjax page changes (now delegated at document level)
- exports gain a size cap (> 20 million pair-frames returns 413); zip member names are sanitized and conflicting metric names get a `metric_` prefix
- the matrix API returns 422 for negative `limit`/`offset`

### Web Native Controls and PNG Fixes

- curve PNG export now uses Plotly's official `downloadImage`, and the CSP allows `blob:` images (fixes `[object Event]`)
- 3D playback/speed/screenshots are back on Mol*'s native controls/panels; the custom buttons and implementation are removed
- PNG error messages dismiss automatically after 4 s instead of staying pinned

### Global Review Fixes

- folder-browser `browse` delegation no longer hits the run page (scoped to `#structureForm`)
- `_structure_mismatch`: relative/absolute path fingerprints unified; pair single snapshot and frame-count consistency
- hot-spot type filtering fixed for multi-Interaction h5 files
- pair CSV 413 false positives, negative-number CSV prefixing, job log line loss, rows counting
- pjax whole-page CSP upgrade, `data-once` onload registration, async navigation generations, teardown, pair-switch breadcrumb/frame/legend
- dead code removal, modal/recent-jobs partial deduplication

## v0.2.0 (2026-11-29)

### Web visualization

- New local `dii web` UI: multiple datasets, type overview, pairs × frames matrix, pair drill-down, frame inspector and CSV download
- 3D structure view (Mol\*): native trajectory frame switching, interaction residue sticks, group-center lines and P/T coloring
- Residue hotspot analysis: dataset/type hotspots with per-molecule distribution bars
- Run from the Web: `dii run` form, background jobs, live log, cancel and job history
- Optional h5 `run/` provenance group; type page metadata shows run parameters, input fingerprints and equivalent command
- Security hardening: token, root boundary, file-browse allowlist and security headers
- Packaging fix: wheel includes `web/templates`, `web/static` and vendored Mol\*/Plotly assets

## v0.1.0 (2026-11-17)

### 2026-11-14

- **Hydrophobic-aromatic overlap marking (TODO #2)**: `dii run --mark-redundant` marks hydrophobic pair-frames overlapping π-π stacking in `Interaction.flags` (key `redundant_pi_stacking`), **marking only, never removing**:
  - atom-level × per-frame; `flags = overlap & existence`, guaranteeing `flags ⊆ existence`
  - a hydrophobic-only run auto-runs `pi_stacking` (its h5 is retained); an explicitly requested π-π run is not duplicated
  - write-back uses a same-directory temporary file + `os.replace`; marking runs only when this run's hydro and pi both succeed
  - `hydrophobic.h5` gains an optional `flags/` group (format 1.0 unchanged); `dii export` adds `avg_redundant_pi_stacking` to the summary CSV (fraction of active frames marked True), while xvg/xpm are not filtered
  - missing `hydrophobic` / `per_tuple` errors out; hydro/pi failure writes no flags and exits non-zero
  - D927 measured (after same-residue aggregation removal): two_pass 2366 pairs / 67 pairs / 749 pair-frames; per_frame 2351 pairs / 67 pairs / 749 pair-frames

### 2026-11-16

- **Removed the hydrophobic same-residue deduplication** (user ruling: hydrophobic is an **atomic-level** interaction; same-residue dedup discards real atom-pair contacts and harms data accuracy; PLIP `refine_hydrophobic` rules 2/3 not adopted):
  - removed per_frame `_deduplicate` (cross-frame global decision + "best-for-all-keys" chain deletion; 37% of contact groups vanished entirely on D927) and per_tuple `_post_process` (dead code)
  - after removal, both strategies align: identical marking counts (67 pairs / 749 pair-frames); the pair-count residual (2351 vs 2366) comes only from the candidate strategy
  - test baselines updated: D927 per_frame 705→2351; CHARMM 25→157, GROMOS 16→79 (old values were artifacts of 1001-frame global dedup)
  - design/review: `doc/redundancy_marking_design.md`

### 2026-11-06

- **Water-bridge criteria switched to explicit-hydrogen standard + three-layer quota** (`per_frame` / `two_pass`):
  - each side is judged as a hydrogen bond (Baker & Hubbard 1984): donor side `H···Ow ≤ 2.5 Å` and `D-H···Ow ≥ 120°`; acceptor side `Hw···A ≤ 2.5 Å` and `Ow-Hw···A ≥ 120°`
  - the "water in between" constraint is retained: `∠(donor H–Ow–acceptor A) ∈ [71°, 140°]` (PLIP `omega` semantics)
  - three-layer quota (per frame): each water hydrogen maps to at most 1 acceptor, each water oxygen to at most 2 donors, and each water yields at most 2 bridges
  - metrics are now `dist_h_ow` / `angle_dh_ow` / `dist_d_ow` / `dist_hw_a` / `angle_ow_hw_a` / `dist_ow_a` / `angle_h_ow_a` (the old `dist_dw`/`dist_wa`/`theta`/`omega` are retired)
  - the `per_tuple` strategy (no longer maintained) keeps the legacy PLIP criteria
  - design document: `doc/water_bridge_design.md`

## v0.0.4 (2026-10-14)

### 2026-10-14

- **Periodic-boundary-condition (PBC) handling — all 8 interaction types × `two_pass`/`per_frame`**: interactions under periodic boundary conditions are processed with the minimum-image convention (MIC) —
  - **Distance-only**: hydrophobic, metal coordination — candidate discovery via `capped_distance/self_capped_distance(method='pkdtree', box)`, per-frame distance via `calc_bonds(box)`
  - **Distance+angle**: hydrogen bond, water bridge — angles via `calc_angles(box)` (H-bond D-H···A apex H; water-bridge theta apex donor H, omega apex water O)
  - **Distance+angle (R-padding selection)**: halogen bond — acc_angle via acceptor R-padding expand-reduce + `calc_angles(box)` + argmin selection
  - **Aggregate coordinates**: salt bridge (charge center), π-cation, π-stacking — atoms are first MIC-wrapped around the group's first atom (`minimize_vectors` flatten-wrap-restore) before aggregation / normal computation, and the projection-offset t vector is also MIC-processed
  - Architecture: the base `run_pass2` is a unified template with 3 protected hooks (`_build_indices_from_sparse`/`_init_metrics`/`_get_box`); the 8 two-pass subclasses only override the hooks (~300 lines of duplication removed); the `per_tuple` strategy (possibly to be dropped) is not PBC-enabled
  - Design document: `doc/pbc_design.md` (including two adversarial-review corrections: the base-class box-argument TypeError, the projection-offset t-vector MIC, etc.)
- **PBC unit tests**: `Tests/unittests/test_pbc.py` (30 tests) — cross-box distances/angles/aggregate wrapping, lower bounds, box-free fallback, degenerate configurations, triclinic cells, unwrapped coordinates, two-stage boundary consistency
- **Real-data verification**: on KRAS–RBD (Amber), all 8 types × 2 strategies show pairwise/frame-wise identical new-vs-old existence (PBC enabled without changing non-cross-boundary judgments); adversarial review confirmed that the decision criteria (thresholds / apply_threshold / metric_names) are unchanged
- **Identifier H-selection non-determinism registered** (`doc/TODO.md` item 18, found by adversarial review): donor groups of residues with equivalent hydrogens (e.g. ARG guanidinium HH21/HH22) may pick different H across runs because Python hash ordering is not fully deterministic — unrelated to PBC, to be fixed separately

## v0.0.3 (2026-10-09)

### 2026-10-09

- **CLI user group selection & filtering (--select / --pairing)**: `dii run` and `Pipeline.run()` now accept `--select` (MDAnalysis AtomSelection syntax; repeatable or space-separated multi-value, each value an independent atom set that is never merged) and `--pairing` (`any` default — all pool candidates without a pairing constraint; `between` — keep only candidate pairs whose two ends belong to different selects, requiring ≥ 2 selects). A group is retained only if one select fully covers all its atoms; `group_type == "water"` bridging water groups always belong to the constant implicit "water side" and skip select assignment; select syntax errors, empty selects, atom overlaps between selects, and a pool with zero non-water groups all exit via a friendly `error: ...` message with no traceback; explicitly selecting water residues exempts their water-residue H_donor/H_acceptor groups from `WATER_RESIDUES` exclusion for non-water-bridge types (e.g. protein × water hydrogen bonds). Design: `doc/group_selection_design.md`
- **Documentation sync**: Both docs/ and docs_en/ sites updated for this feature (command/quickstart/api/concepts/glossary/limitations/changelog); `CLAUDE.md` renamed to `AGENTS.md` (directory tree, usage examples, stage-five status synced); `skills/duivyinteractions-skill/SKILL.md` capability boundaries and argument notes aligned (four `--ff` force fields, `--select`/`--pairing`)

## v0.0.2 (2026-10-09)

### 2026-10-09

- **CHARMM36 real-data test case (SMO–BST)**: Added CHARMM36 real test data (Smoothened–β-sitosterol complex, CHARMM36 + CGenFF + SPC/E water, GROMACS 2018.1, source Mendeley v94vzbwzf3, Omar et al. 2020, *Data in Brief*) and 64 real-data tests (28 identifier tests + 16 per strategy two + 16 per strategy three + 4 water-bridge tests); two tpr variants are included (a water-stripped complex and a full-atom system with 63,055 SOL waters); the real-data tests now exercise all eight interaction types (the SMO–BST system contains no halogen or metal centre, so halogen bonds and metal coordination are covered by zero-result assertions)
- **Test-artifact gitignore**: Added the whole `Tests/interaction_h5data/` directory to `.gitignore` (h5/csv/xpm artifacts generated by test runs are kept out of version control)

### 2026-10-08

- **Cross-force-field water residue handling**: The `GroupIdentifier.WATER_RESIDUES` class attribute is now the single entry point (amber={SOL,HOH,WAT}, gromos={SOL}, charmm including TIP3, opls including HO4/HO5); `_find_water` / `_find_metal_binding` were switched to `self.WATER_RESIDUES` (fixing water leakage in metal-coordination); the water_bridge detectors now exclude water donors/acceptors data-driven by the water-group atom set (residue-name independent, force-field agnostic)
- **Testing convention (strategy one not run)**: per_tuple strategy files (`test_*.py` with no strategy suffix) are marked as "possibly to be dropped"; full test runs use an explicit file list covering only strategy two (`*_per_frame.py`) and strategy three (`*_two_pass.py`)

### 2026-10-06 ~ 10-07

- **GROMOS 53A6 real-data integration tests**: Identifier + strategy two/three integration tests on `gromos53a6_md.tpr` (130-residue protein + 6 ligands ZIN1–6); assertion baselines are flagged as "not yet manually verified" (except aromatic-ring and charged-residue counts cross-checked against the protein sequence)
- **GROMOS real test data**: Added `Tests/test_MD_case_gromos/`; renamed the amber real-data directory `test_MD_case` → `test_MD_case_amber`

### 2026-10-04

- **Four force-field identifiers available**: GROMOS 53A6/54A7, CHARMM36/C36m and OPLS-AA/L group identifiers merged into dev (each with synthetic SystemData unit tests); the `IDENTIFIER_CLASSES` registry is complete for amber/gromos/charmm/opls, and `dii run --ff` accepts all four force fields

### 2026-09-30

- **H-bond acceptor misclassification fix (A1, four force fields)**: Removed H-bearing non-acceptor N types (plain amides, ammonium, pyrrole N with H, guanidinium-type) from the acceptor pool, while retaining Pro N, unprotonated His pyridine-type N, neutral amines and nucleic-acid amino groups; implemented per force field via atom-type + H-neighbor counting (Amber), rtf types (CHARMM), type tables (OPLS) and structural criteria (GROMOS); the item-by-item rationale is in `doc/acceptor_identification_evidence.md`
- **Three pending items verified**: Confirmed one by one — GAFF `n2` (imine-type sp2 N, judged an acceptor per the official type table), the CGenFF `NG*` family (each type assessed against the official MASS-section annotations for retain/exclude), and nucleic-acid glycosidic `N*` (purine N9 / pyrimidine N1: three-bond in-ring sp2 N attached to sugar → excluded as non-acceptor); adversarial-review corrections applied (glycosidic `N*` excluded, CGenFF ligand tests locked); the rationale is documented in `doc/acceptor_identification_evidence.md`
- **Survey and design documents**: Multi-force-field compatibility survey (GROMOS/CHARMM/OPLS correspondence assessment), the GROMOS identifier design proposal, the competitor survey series and paper framework v1

### 2026-09-28

- **English documentation site**: Added `docs_en/` (a standalone ReadTheDocs project), with the CLI also English-ified in sync

## v0.0.1 (2026-09-19)

### 2026-09-18 ~ 09-19

- **Internationalization and release**: English user-facing CLI messages + bilingual README; PyPI metadata completed (GPL-3.0 license) and the initial v0.0.1 package published
- **Test strengthening**: Unit tests for GmxTprDumpReader / Pipeline / DII CLI, h5 load error paths, and reader consistency tests
- **Chinese documentation professional revision**: Removed marketing wording, added details, and corrected technical accuracy issues

### 2026-09-17

- **Adversarial documentation revision**: Created the Chinese user documentation site (guide + reference); optimized the main index directory structure; fixed MyST internal cross-references; corrected the label formats for hydrophobic interactions/halogen bonds in Interpreting Results and the description of the h5 string metric storage mechanism

### 2026-09-16

- **XPM bug fix**: Bypassed the DuIvyTools `refresh_by_value_matrix` remapping and added `_build_discrete_xpm` to manually build the Discrete XPM (value_matrix is the color index; colors/notes are aligned by index), fixing heatmap color misalignment when the value set is incomplete
- **dii export enhancement**: Iterates over all Interactions (same-type duplicates get serial numbers), skips export for empty data/0 frames, reports corrupted h5 files gracefully, rejects bool for pair_indices plus order-preserving deduplication
- **h5 serialization hardening**: metadata supports fallback serialization for numpy types; type validation for the path parameter (rejects garbage files such as BytesIO/None)
- **Dependency completion**: Added `h5py` / `scipy` / `DuIvyTools` to pyproject
- **Adversarial testing**: Added tests for XPM manual construction (9 cases), DII export (4 cases), and path validation (4 cases)

### 2026-09-14

- **Command-line tools**: Added `dii run` (interaction detection + h5 saving) and `dii export` (export xvg/xpm/csv + overview)
- **Pipeline orchestration**: Chains Reader → Identifier → Detector → h5 saving

### 2026-09-05 ~ 09-13

- **Result serialization**: Lossless HDF5 storage/loading (full roundtrip of Interaction/Group/Atom)
- **Exporter**: InteractionExporter base class + 8 subclasses (xvg/xpm/CSV); CSV summary, three-value XPM for π stacking types
- **Result time series**: Added the times field to Interaction

### 2026-08-12 ~ 09-03

- **Interaction detection**: All 8 types × 3 strategies (PerTuple / PerFrame / TwoPass) implemented
- **TwoPass performance optimization**: After pre-filtering water bridges with KDTree, the runtime dropped from 65 h to ~5 s
- **Directory refactoring**: `input_readers` → `system_readers`; added the `io/` directory

### 2026-08-11 (Group identification completed)

- Group identification module completed (Amber force field)
- Full pipeline from tpr to functional groups validated (D927 system verification)
- The type mapping table shows zero conflicts across the entire Amber family (amber03/94/96/99/99sb/99sb-ildn/GS/14sb + GAFF)