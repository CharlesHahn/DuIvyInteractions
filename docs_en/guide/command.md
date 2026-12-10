# dii Command Reference

`dii` is the command-line entry point of DuIvyInteractions (registered in `[project.scripts]` in `pyproject.toml`, pointing to `DuIvyInteractions.DII:main`), providing four subcommands: `run` (detection), `water-chain` (per-frame shortest water chain), `web` (local Web UI), and `export` (export).

## Global Usage

```bash
dii [-h] {run,water-chain,web,export} ...
```

`dii --help` prints the usage above; `dii run --help`, `dii water-chain --help`, `dii web --help`, and `dii export --help` show the full arguments of each subcommand.

## Subcommand: run — Run Interaction Detection

Detect interactions in the specified trajectory and save the results as HDF5 files (format version 1.0):

```bash
dii run -t TPR -f XTC -o OUTPUT --ff FF [--interactions LIST] [--strategy STRATEGY]
        [--select SELEXP ...] [--pairing any|between] [--mark-redundant]
```

### Arguments

| Argument | Required | Default | Description |
|:-----|:----|:----|:-----|
| `-t, --tpr` | ✅ | — | GROMACS topology file (input to group identification) |
| `-f, --xtc` | ✅ | — | Trajectory file (any format readable by MDAnalysis, e.g. xtc) |
| `-o, --output` | ✅ | — | Output directory (created automatically) |
| `--ff` | ✅ | — | Force field: `amber` / `gromos` / `charmm` / `opls` (argparse choices generated from the `IDENTIFIER_CLASSES` registry) |
| `--interactions` | No | `all` | Interaction types to detect, comma-separated (case-insensitive), e.g. `hydrogen_bond,pi_stacking` |
| `--strategy` | No | `two_pass` | Detection strategy: `two_pass` / `per_frame` / `per_tuple` |
| `--select` | No | — | MDAnalysis selection string, `action="append", nargs="+"`: may be **repeated** or given as **space-separated multi-values** (e.g. `--select "segid A" "segid B"`); each value defines an **independent** atom set (never merged). A group must be **fully covered by one select** to enter the participation pool (see "User Group Selection & Filtering" below) |
| `--pairing` | No | `any` | Pairing rule: `any` = all pool candidates without a pairing constraint (default); `between` = keep only candidate pairs whose two ends belong to different selects (requires ≥ 2 selects, otherwise an error) |
| `--mark-redundant` | No | Off | Mark hydrophobic pair-frames overlapping π-π stacking (**mark only, never remove**). If only `hydrophobic` is requested, `pi_stacking` is auto-run and its h5 retained. Errors if `hydrophobic` is not requested or `per_tuple` is used |

The four `--ff` values map to the identifiers (`DuIvyInteractions/group_identifiers/__init__.py`):

| Value | Identifier | Covered force fields |
|:-----|:-----|:-----|
| `amber` | `AmberFFGroupIdentifier` | Amber 03/94/96/99/99sb/99sb-ildn/GS/14sb protein + GAFF/GAFF2 ligands |
| `gromos` | `GromosFFGroupIdentifier` | GROMOS 53A6 / 54A7 (united-atom force field, SPC/SPC-E water) |
| `charmm` | `CharmmFFGroupIdentifier` | CHARMM36 / C36m (including CGenFF ligands) |
| `opls` | `OplsFFGroupIdentifier` | OPLS-AA / L |

An unknown `--ff` aborts and lists all available values; an unknown `--interactions` type aborts and lists all available types (`ALL_INTERACTIONS`); `--select` / `--pairing` configuration errors (syntax errors, empty selects, overlapping selects, too few selects for `between`, an empty pool) abort with a friendly `error: ...` message (see "User Group Selection & Filtering" and "Exit Codes" below).

### The 8 Supported Interaction Types

`hydrogen_bond` (hydrogen bond), `pi_stacking` (π-π stacking), `salt_bridge` (salt bridge), `hydrophobic` (hydrophobic interaction), `halogen_bond` (halogen bond), `metal_coordination` (metal coordination), `water_bridge` (water bridge), `pi_cation` (π-cation interaction).

- The `--interactions` value is lowercased, whitespace-stripped, and split on commas (`main` in `DII.py`).
- `all` is the default and is equivalent to "all 8 types"; **`all` cannot be mixed with other types** — mixing aborts with `'all' cannot be mixed with other types`.
- A per-type detection failure (e.g. the system contains no metals or halogens) only prints `[WARN] <type> detection failed: <reason>` without interrupting the other types.

### Hydrophobic-Aromatic Overlap Marking (--mark-redundant)

Aromatic ring carbons also satisfy the hydrophobic definition, so π-π stacking and hydrophobic interactions may double-count the same physical contact. `--mark-redundant` performs atom-level, per-frame marking **without deleting** any original record:

```bash
# Hydrophobic-only run is safe: pi_stacking is auto-run and its h5 retained
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
        --interactions hydrophobic --mark-redundant

# pi_stacking explicitly requested: use this run's result, no duplicate auto-run
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
        --interactions hydrophobic,pi_stacking --mark-redundant
```

Behavior:
- Marks are written to `hydrophobic.h5` as `flags/redundant_pi_stacking` (bool matrix, `flags ⊆ existence`); `dii export -i out/hydrophobic.h5` adds an `avg_redundant_pi_stacking` CSV column (fraction of active frames marked True).
- A hydrophobic-only run auto-runs `pi_stacking` (`[INFO] auto-running ...`), so the output directory gains a `pi_stacking.h5`; it may be kept or deleted after marking (flags are embedded in hydrophobic.h5).
- Errors if `hydrophobic` is not requested or `--strategy per_tuple` is used; if either hydro/pi detection fails, no flags are written and the command exits non-zero (no silent success).
- Marking only adds a column; **xvg/xpm data are not filtered**. For a "clean" result, filter using the CSV column.
- Re-running without `--mark-redundant` regenerates `hydrophobic.h5` and clears existing flags.
- Marking is produced only during `dii run`; existing h5 files cannot be marked post hoc — rerun the command.
- If `--select` cuts an aromatic ring, that ring does not enter π-π (consistent with an explicit π-π run), so its hydrophobic pairs are not marked.

### User Group Selection & Filtering (--select / --pairing)

`--select` and `--pairing` restrict the scope of the analysis: `--select` defines the **participation pool** of groups that may participate in detection, and `--pairing` defines the pairing rule for candidate pairs. The selection syntax reuses the **MDAnalysis Atom selection language** (MDAnalysis is already a dependency of this project — no new syntax is introduced); selection and pairing act only on the group-pool and candidate-pair level, so the detectors' internal geometric criteria and thresholds are **left completely unchanged**. Core usage:

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
       [--select "SELEXP" ["SELEXP" ...]] [--pairing any|between]
```

- `--select` is declared as `action="append", nargs="+"`: it may be **repeated**, or given as **space-separated multi-values** in a single occurrence; the values are flattened into one list of selection strings. Each value is an MDAnalysis selection string that defines an **independent** atom set, and multiple selects are **never merged**. The two forms below are equivalent:

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber --select "segid A" --select "segid B"
dii run -t md.tpr -f md.xtc -o out/ --ff amber --select "segid A" "segid B"
```

- `--pairing` is `any` (default) or `between`: `any` = all pool candidates without a pairing constraint; `between` = keep only **cross-select** candidate pairs (requires ≥ 2 selects, otherwise an error).

#### Syntax Cheat-Sheet

Each `--select` value is an MDAnalysis selection-language string; the commonly used forms:

| Category | Syntax | Examples |
|:-----|:-----|:-----|
| Property selection | `segid` / `resname` / `resid` / `resnum` / `name` / `type` / `moltype` / `index` / `bynum` | `segid seg_0_RBD_pro`, `resname LIG`, `resid 1:30`, `resnum 1 to 5`, `name CA`, `type X`, `moltype M`, `index 0:100`, `bynum 1:100` |
| Standard sets | `protein` / `backbone` / `nucleic` / `nucleicbase` / `nucleicsugar` | `--select "protein"` |
| Boolean combinators | `and` / `or` / `not`, parentheses | `protein and not (resname ALA or resname LYS)` |
| Wildcards | `*` / `[ ]` / `?` | `GL*`, `GL[YN]`, `?` |
| Geometric keywords (evaluated statically at the first frame) | `around` / `byres` / `sphzone` / `point` / `prop` | `around 6 (resname LIG)`, `byres around 6 (resname LIG)`, `sphzone 6 (protein)`, `point X Y Z D`, `prop z > 5` |

> The authoritative reference for the full syntax and the semantics of each keyword is the MDAnalysis official Atom selection language documentation.

#### Semantics

**Group retention rule** (what makes up the participation pool):

- A group is retained ⇔ **all** of its atoms are fully covered by **one** select set (all atoms ∈ a single select);
- Neither "belongs only to the union of several selects" nor a group spanning across selects is accepted;
- Therefore **atom-level** selects (e.g. `name N` + `name H`) make groups span selects → not retained; this is a deterministic rule, not an error. **Residue/molecule-level** selections (`segid` / `resname` / `byres`) never trigger this branch.

**Water side (implicit and constant)**:

- Bridging-water groups with `group_type == "water"` always belong to the "water side" — an implicit select that the user cannot disable and does not need to select; water groups are always retained and skip select assignment;
- H_donor / H_acceptor groups identified on water residues (SOL etc.) do **not** belong to the water side; they are retained only if fully covered by a select (this prevents water-residue donors from polluting the participation pool);
- `between` pairing judgement **skips the water side**.

**Pairing rule (`between`)**:

- Keep only candidate pairs whose two ends belong to **different** selects; pairs with an end assigned to the water side (or not assigned at all) are excluded;
- The constraint-position table is fixed and not user-configurable: hydrogen_bond / pi_stacking / salt_bridge / hydrophobic / halogen_bond / metal_coordination / pi_cation → `(0, 1)` (both ends); water_bridge `(donor, water, acceptor)` → `(0, 2)`, with the water molecule neutral (never participating in pairing judgement);
- Intra-molecular analysis = a single `--select` + the default `any` (no pairing constraint); no extra argument is needed.

**Explicit water selection (scheme A)**:

- Without `--select` (`assignment=None`), water-residue groups are excluded via `WATER_RESIDUES` exactly as in previous versions;
- When water residues are explicitly selected (e.g. `--select "resname SOL"`), the water-residue H_donor / H_acceptor groups assigned to a **concrete select (not the water side)** are **exempted** from the `WATER_RESIDUES` exclusion for non-water-bridge detectors and can participate in hydrogen-bond-type detection (e.g. "protein × water hydrogen bonds").

#### Examples

```bash
# Protein–protein interface (Amber real data: RBD × KRAS, between)
dii run -t Tests/test_MD_case_amber/md.tpr -f Tests/test_MD_case_amber/md1ns.xtc \
        -o out_rbd/ --ff amber \
        --select "segid seg_0_RBD_pro" --select "segid seg_2_KRAS_pro" --pairing between

# Protein–ligand interface (CHARMM36 real data: SMO protein × BST ligand, between)
dii run -t Tests/test_MD_case_charmm36/SMO-BST_md_complex.tpr \
        -f Tests/test_MD_case_charmm36/SMO-BST_md_complex.xtc \
        -o out_smo/ --ff charmm \
        --select "protein" --select "resname BST" --pairing between

# Intra-molecular analysis (single select, pairing defaults to any)
dii run -t Tests/test_MD_case_amber/md.tpr -f Tests/test_MD_case_amber/md1ns.xtc \
        -o out_rbd_only/ --ff amber --select "segid seg_0_RBD_pro"
```

Generic forms (replace the placeholders): protein–ligand interface `--select "protein" --select "resname LIG" --pairing between`; trimer pairwise interfaces `--select "segid A" --select "segid B" --select "segid C" --pairing between` (all pairwise combinations of N selects are retained); ligand pocket residues `--select "byres around 6 (resname LIG)"`; explicit water (protein × water hydrogen bonds) `--select "segid seg_0_RBD_pro" --select "resname SOL" --pairing between`.

> **Geometric-selection note**: without `byres`, `around 6 (resname LIG)` may leave part of a contacting residue's atoms outside the region; such groups are excluded because they are not "fully covered", which can trigger the empty-pool error below. Adding `byres` guarantees that whole residues enter the selected set.

#### Error Messages

Selection configuration errors are always converted into **friendly errors** (`SystemExit`, printing `error: ...` without a traceback). The message text is Chinese by design (it is the literal CLI output); an English gloss is given in parentheses:

| Case | Printed message |
|:-----|:-----|
| select string has a syntax error | `error: select 语法错误: '<expression>' → <MDAnalysis reason>` (select syntax error: `<expression>` → `<MDAnalysis reason>`) |
| a select matches 0 atoms | `error: select #N 未选中任何原子` (select #N matched no atoms) |
| atomic overlap between selects | `error: select #N 与 select #M 原子重叠 (K 个原子)，请用 and not 显式剔除后重试` (select #N overlaps select #M by K atoms; please exclude them explicitly with `and not` and retry) |
| `between` with fewer than 2 selects | `error: --pairing between 需要至少 2 个 --select` (--pairing between requires at least 2 --select) |
| zero non-water groups in the participation pool | `error: 参与池内无可用基团（非水基团 0 个）。若使用了 around/sphzone 几何选择，基团可能因部分原子在圈外被排除，请改用 byres around …` (no usable groups in the pool, 0 non-water groups; if you used an `around`/`sphzone` geometric selection, groups may have been excluded because some atoms fell outside the region — switch to `byres around …`) |

The empty-pool check is based on **zero non-water groups**: bridging-water groups on the water side are always retained, so a wrong user selection (e.g. `--select "name CA"` matching bare atoms) cannot be masked by an all-water pool silently producing empty results. Atomic overlap between selects **must be fixed by the user in the selection string** (e.g. `protein and not ...`); the tool never auto-deduplicates or re-assigns.

#### Limitations

- **Geometric selections are a static approximation**: `around` / `sphzone` / `point` / `prop` are evaluated once against the **first-frame coordinates** and are not dynamic per frame; if the ligand drifts far from its first-frame position, the selected set is not updated. Selection evaluation is the only coordinate-dependent step and is fixed after the first frame — it does not conflict with the "group identification once, frame-independent" architecture;
- **Explicit water + water bridge**: in a water bridge the water molecule is the bridge, not an end; when water is explicitly selected, water still never becomes an end — if the donor and acceptor ends belong to the same select, there are no cross-side candidate pairs → an empty result (designed semantics, not a bug). For water-bridge analysis, keep the implicit water side (do not explicitly select water);
- Custom pairing rules beyond the "cross-select" semantics fall back to the Python API `tuple_filter` (see {doc}`/reference/api`).

### Internal Flow

1. The tpr is read with `GmxTprReader` and the identifier performs group identification once (frame-independent, done a single time);
2. The trajectory is loaded with `mda.Universe(tpr, xtc)`; the water-residue names are taken from the identifier's `WATER_RESIDUES` (water exclusion is correct across force fields);
3. (When `--select` is given) the trajectory is first advanced to the first frame (`u.trajectory[0]`), and each selection string is evaluated into an independent atom set (geometric selections are evaluated statically against the first-frame coordinates); after validating syntax / empty / pairwise overlap, each group is assigned to the select that fully covers it (`group_type == "water"` bridging-water groups always belong to the water side), and the participation pool is filtered accordingly (see "User Group Selection & Filtering" above);
4. For each type, the groups are filtered by the detector's `required_group_types` (water excluded except for the water bridge; water-residue groups explicitly assigned to a concrete select are exempted from the exclusion), with `between` keeping only cross-select candidate tuples via the tuple-level predicate; detection runs frame by frame, and the result is saved as `<output>/<type>.h5`.

### Output

One h5 file is generated per type: `<output>/<interaction_type>.h5`. For example:

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber
# generates out/hydrogen_bond.h5, out/pi_stacking.h5, out/salt_bridge.h5,
#           out/hydrophobic.h5, out/halogen_bond.h5, out/metal_coordination.h5,
#           out/water_bridge.h5, out/pi_cation.h5
```

The h5 format version is 1.0 (`FORMAT_VERSION` in `io/h5.py`), gzip-compressed; see {doc}`/reference/data_format`.

### Run Log

Every `dii run` also appends to `dii-run.log` in the output directory (append; multiple runs share one file):

- each run first writes a log header: timestamp, full command line, working directory, and `dii` version;
- during the run, stdout and stderr are written to both the terminal and the log file, including `[INFO]` / `[WARN]` / `error:` output;
- a failed detection (e.g. `ValueError`) is likewise written to disk as `error: ...`, for after-the-fact diagnosis;
- if the log file cannot be created or written (e.g. a read-only directory), only a warning is printed to stderr — **detection is not interrupted**;
- `dii-run.log` is not part of the h5 format, and both `dii export` and Web data-source loading ignore it.

Calculations launched from the Web write the same file through the CLI subprocess; the job page and type page can download it directly (see the [Web Interface Guide](web.md)).

### Strategy Descriptions

| Strategy | Mechanism | Use Case |
|:-----|:-----|:---------|
| `two_pass` (default) | Pass1 discovers active group tuples frame by frame with exact criteria (KDTree pre-screening, sparse storage) → Pass2 fills full-frame metrics for the discovered tuples | Large systems and long trajectories; best performance (water bridge: 65 h → ~5 s after KDTree pre-screening) |
| `per_frame` | Vectorized frame-by-frame computation over all candidate tuples, with a pre-allocated dense matrix | Types with very large candidate sets (e.g. water bridge); note the dense-matrix memory usage on long trajectories |
| `per_tuple` | Iterates all frames per candidate tuple and vectorizes | Control implementation in the "possibly to be removed" state (not run by tests); extremely slow with many candidates |

## Subcommand: water-chain — Compute the Shortest Water Chain

`water-chain` is a **separate subcommand**, not a ninth interaction type: `dii run` still detects only the 8 interaction types, and water-chain results are written to a standalone `water_chain.h5` — never to `<output>/<type>.h5` — and are not exported by `dii export`.

```bash
dii water-chain -t TPR -f XTC -o WATER_CHAIN_H5 --from SELEXP --to SELEXP
                  [--max-waters N] [--endpoint-mode contact|hbond]
                  [--hbond-distance A] [--hbond-angle DEG]
                  [--start N] [--stop N] [--stride N]
```

### Arguments

| Argument | Required | Default | Description |
|:-----|:----|:----|:-----|
| `-t, --tpr` | ✅ | — | GROMACS topology file (supplies water molecules, explicit hydrogens, and bond information) |
| `-f, --xtc` | ✅ | — | Trajectory file (any MDAnalysis-readable format) |
| `-o, --output` | ✅ | — | Output water-chain h5 **file path** (not a directory; the parent directory is created automatically) |
| `--from` | ✅ | — | MDAnalysis selection string for the starting endpoint (atom-level selection) |
| `--to` | ✅ | — | MDAnalysis selection string for the ending endpoint (atom-level selection) |
| `--max-waters` | No | `8` | Maximum number of waters per chain (path nodes, excluding endpoints; range 0–1000) |
| `--endpoint-mode` | No | `contact` | Endpoint attachment criterion: `contact` (heavy-atom contact) or `hbond` (hydrogen bond) |
| `--hbond-distance` | No | `2.5` | H···O/A distance cutoff (Å); used for water–water edges in both modes and additionally for endpoint attachment in `hbond` mode |
| `--hbond-angle` | No | `120` | D–H···A angle cutoff (degrees); used for water–water edges in both modes and additionally for endpoint attachment in `hbond` mode |
| `--start` | No | `0` | First frame (absolute frame index, inclusive) |
| `--stop` | No | all frames | Last frame (absolute frame index, **exclusive**) |
| `--stride` | No | `1` | Frame stride (labelled `step` in the Web form) |

### Behavior

- For each frame it finds the shortest path on the "water graph": nodes are water molecules, edges are water–water hydrogen bonds (H···O ≤ `--hbond-distance`, D–H···O ≥ `--hbond-angle`; computed under the minimum-image convention when a box is present). `W1` must also satisfy the endpoint criterion with the `--from` endpoint, and `Wn` with the `--to` endpoint; intermediate waters only need water–water edges.
- The endpoint criterion is selected by `--endpoint-mode`:
  - `contact` (CLI default): a water oxygen within 4.0 Å of any selected endpoint atom can serve as `W1`/`Wn`; when any endpoint atom pair is within 4.0 Å, `n_waters=0`. The 4.0 Å value is a fixed constant, not controlled by `--hbond-distance`.
  - `hbond`: the endpoint and the water form a hydrogen bond (the water may be donor or acceptor; default H···O/A ≤ 2.5 Å, D–H···A ≥ 120°); when the two endpoints form a direct hydrogen bond, `n_waters=0`. This requires explicit hydrogens and bond information in the topology.
- Endpoint selections are **atom-level**: every selected atom participates in the endpoint criterion. A whole-residue selection includes backbone N/O, so a chain may route through the backbone. If only hydrophobic side-chain atoms are selected and there are no donors/acceptors (especially in `hbond` mode), no source/sink is produced and `n_waters=-1` in every frame.
- Endpoint selections are resolved once when the trajectory is loaded; geometric keywords such as `around`/`sphzone` are evaluated statically against the first-frame coordinates (same as `--select`).
- When several shortest paths exist, the canonical path is chosen by `lexicographic_residue_id`; `n_shortest_paths` counts the number of shortest paths (capped at 1,000,000, with `path_count_capped=true` on overflow). Conserved waters on the water-chain page count the canonical path only.
- `--start` / `--stop` / `--stride` refer to absolute trajectory frame indices; `--stop` is an exclusive upper bound.

### n_waters and Truncation

| Value | connected | Meaning |
|:--|:--|:--|
| `0` | true | The endpoints interact directly (contact or H-bond); no bridging water |
| `≥1` | true | The shortest path passes through that many waters |
| `-1` | false | No path found; interpret together with `max_waters_exceeded` |

- `max_waters_exceeded=true`: the water graph is connected without a depth limit, but the shortest path exceeds `--max-waters`; increase the cap and rerun — this is not a true disconnection.
- `max_waters_exceeded=false` with `n_waters=-1`: no path under the current criterion. This may be a true disconnection, or the endpoint selections may contain no donors/acceptors (an empty source/sink set).

### Examples

```bash
# contact mode (CLI default): water oxygens within 4.0 Å of endpoints can be W1/Wn
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"

# reproduce the Web page's endpoint criterion (H-bond, 2.5 Å / 120°)
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" --endpoint-mode hbond

# sample a subset of frames: start=0, stop=500 (exclusive), stride=10
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "protein and resid 10:20" --to "protein and resid 60:70" \
    --start 0 --stop 500 --stride 10
```

`--from` / `--to` use the MDAnalysis selection language (the same syntax as `dii run --select`). Prefer atom-level or `name`/`resname` selections for specific side-chain atoms, so a whole-residue selection does not pull backbone N/O into the endpoints.

### Output and Summary

- The output is the standalone `water_chain.h5` format (top-level `kind=water_chain`, `format_version=1.0`); field definitions are in {doc}`/reference/data_format`. It is not an interaction h5 and `dii export` is not used to read it.
- On success the terminal prints a one-line summary (frames, occupancy, mean n_waters, output path) plus the top 5 water residues by participating frames (frames/fraction/max_run).
- Empty or malformed selections, an invalid frame range (`start`/`stop`/`stride` out of bounds), `max_waters` outside 0–1000, and h5 write failures all exit with a friendly `error: ...` message.

### CLI vs Web Endpoint Mode

- The CLI defaults to `contact` (4.0 Å heavy-atom contact); the Web `/water-chain` page is fixed to `hbond` (H···O ≤ 2.5 Å, D–H···O ≥ 120°).
- The endpoint definitions differ, so results are not directly comparable: `contact` only requires heavy-atom contact, while `hbond` additionally requires donors/acceptors and a D–H···A angle.
- To align the CLI with the Web page, pass `--endpoint-mode hbond` and keep the default `--hbond-distance 2.5 --hbond-angle 120`.

> Water chains are not a ninth interaction type; `dii run --interactions` does not accept `water_chain`.

## Subcommand: export — Export Results

Reads h5 files, exports them as xvg/xpm/csv, and prints an overview to the terminal:

```bash
dii export -i INPUT -o OUTPUT
```

### Arguments

| Argument | Required | Description |
|:-----|:----|:-----|
| `-i, --input` | ✅ | h5 file path |
| `-o, --output` | ✅ | Output directory (created automatically) |

### Behavior

- Supports h5 files containing multiple Interactions (`dii run` generates one file per type, which fits this scenario; `load_interactions` in `io/h5.py` returns a list of Interactions).
- If the h5 contains multiple Interactions of the same type, a sequence number is appended to the filenames to avoid overwrites (e.g. `salt_bridge_2_count.xvg`).
- Empty data (0 pairs or 0 frames) prints `[skip] <type>: nothing to export (pairs=0, frames=0)` and skips that Interaction.
- A missing or corrupted h5 aborts with `cannot read h5 file: <path> (file may be corrupted or missing)` (`SystemExit`).
- An h5 with no results at all aborts with `no interaction results in h5: <path>` (`SystemExit`).
- An h5 containing an unknown type aborts with `unknown interaction type: '<type>'. Available: ...` (`SystemExit`).
- Exported xvg files cover numeric metrics only (string metrics such as the π-stacking `pistacking_type` are not exported as xvg; they appear in the type.xpm instead).

### Overview Output

An overview is printed for each exported Interaction (`_print_overview` in `DII.py`):

```
===== Salt Bridge overview =====
Type:     salt_bridge
Pairs:    47
Frames:   101
Time range: 0.0 ~ 1000.0 ps

Top 5 occupancies:
  1. ARG210(3443-3451)···ASP211(3461-3463)  100.0%
  ...
```

`Pairs` is the number of group pairs of this type (`Interaction.n_pairs`), `Frames` is the number of frames, `Time range` is the first-to-last frame time (ps, one decimal place), and `Top 5` is sorted in descending occupancy (`OVERVIEW_TOP_N = 5`).

### Output Files

For each Interaction, the following files are generated in the output directory:

| File | Content |
|:-----|:-----|
| `<type>_count.xvg` | Number of active interactions per frame (X axis: time in ps) |
| `<type>_<metric>.xvg` | Time series of each numeric metric, one curve per column (corresponding to one group pair) |
| `<type>_existence.xpm` | Existence heatmap (rows = pairs, columns = frames; white = No, blue = Yes) |
| `<type>_type.xpm` | π-stacking only: stacking-type map (0=none / 1=T-shaped / 2=parallel) |
| `<type>_summary.csv` | Per-pair summary statistics (`pair_label, occupancy, avg_<metric>, std_<metric>`; hydrophobic with `--mark-redundant` appends `avg_redundant_pi_stacking`) |

Numeric metrics per type (they determine the `<type>_<metric>.xvg` filenames; data from the `metric_labels` of each exporter):

| Type | Metrics (corresponding xvg filenames) |
|:-----|:-----|
| `hydrogen_bond` | `distance` (D-A distance), `angle` (D-H···A angle) |
| `salt_bridge` | `distance` (charge-center distance) |
| `pi_stacking` | `distance` (ring-center distance), `angle` (normal-vector angle), `offset` |
| `hydrophobic` | `distance` |
| `halogen_bond` | `distance` (X···A distance), `don_angle` (C-X···A angle), `acc_angle` (X···A-R angle) |
| `metal_coordination` | `distance` (metal-ligand distance) |
| `water_bridge` | `dist_h_ow` (H···Ow), `angle_dh_ow` (D-H···Ow angle), `dist_d_ow` (D···Ow), `dist_hw_a` (Hw···A), `angle_ow_hw_a` (Ow-Hw···A angle), `dist_ow_a` (Ow···A), `angle_h_ow_a` (donor H–Ow···A angle) |
| `pi_cation` | `distance` (ring-charge distance), `offset` |

Filenames are based on the interaction type rather than the Interaction index in the h5 — the raw h5 filenames produced by `dii run` (`<type>.h5`) correspond one-to-one to the export filenames (`<type>_*`).

## Subcommand: web — Start the Local Web UI

Starts a browser interface on this machine for browsing h5 results and launching `dii run` from the Web:

```bash
dii web [--host HOST] [--port PORT] [--root DIR] [--token TOKEN]
```

### Arguments

| Argument | Required | Default | Description |
|:-----|:----|:----|:-----|
| `--host` | No | `127.0.0.1` | Listen address. The default allows local access only; `0.0.0.0` or a specific interface address enables LAN access |
| `--port` | No | `8888` | Starting port. When occupied, the server advances by +1 for at most 10 ports starting from it (i.e. `8888`–`8897` by default); exits with an error if none is free |
| `--root` | No | see below | Restricts file browsing, data sources, 3D structure paths, and Web calculation inputs/outputs to DIR |
| `--token` | No | empty | Access token. Auto-generated for non-loopback bindings when omitted; it may also be set explicitly for loopback bindings |

### Behavior

- **Listens on `127.0.0.1` by default**: local use needs no token by default; the server prints the actual URL and opens the default browser. When the port is occupied the actual port may not be 8888 — use the URL printed in the terminal.
- **`--root` default**: unrestricted browsing for loopback bindings; the current working directory at startup for non-loopback bindings. Passing `--root` explicitly is recommended for remote/LAN use.
- **Non-loopback bindings auto-generate a token**: the terminal prints a `?token=...` URL; after the first query-based verification the token is stored in an HttpOnly cookie, so later requests need not repeat it. A fixed token can be supplied with `--token`.
- **What it provides**: loading a single h5 or a directory, multiple data sources, overview/type/pair pages, the pairs × frames matrix, frame inspector, aggregate table and CSV, residue hotspots, the Mol\* 3D view, and the `/run` form for background calculations. See the [Web Interface Guide](web.md) for page and endpoint details.
- **No file uploads**: topology/trajectory/h5 files are read by the server from paths confined by `--root`; directory browsing skips hidden directories and rejects escaping symlinks.
- **Host validation and security headers**: the server validates the Host header (reducing DNS-rebinding risk) and sets common security response headers.
- **Windows reserved ports**: if binding fails with `WinError 10013`, the port is system-reserved/excluded; use another port, e.g. `dii web --port 9000`.
- Press `Ctrl+C` to stop. Loaded data sources and job history live in the process and are lost on restart.

> `dii web` only starts the server and accepts no `dii run` arguments; use the command line or the Web form for calculations with fixed parameters. Install the Web optional dependencies with `pip install "duivyinteractions[viz]"`.

## Exit Codes

- `0`: success
- Non-zero: argument errors, missing/corrupted files, unknown types, empty results, etc., all raised via `SystemExit` (e.g. `unknown interaction type: 'xxx'. Available: ...`, `'all' cannot be mixed with other types`, `cannot read h5 file: ...`).
- `--select` / `--pairing` errors also exit non-zero: a friendly message prefixed with `error:` is printed without a traceback (e.g. `error: select 语法错误: ...`, `error: select #1 未选中任何原子`, `error: --pairing between 需要至少 2 个 --select`, `error: 参与池内无可用基团（非水基团 0 个）...`).
- `--mark-redundant` errors also exit non-zero: `hydrophobic` not requested (`error: --mark-redundant requires hydrophobic`), `per_tuple` (`error: --mark-redundant does not support per_tuple`), or hydro/pi detection/write failure (`error: mark-redundant skipped: ...`). Successful marking (including zero overlaps) exits 0.
- `water-chain` errors (empty/malformed selections, invalid frame range, `max_waters` out of range, h5 write failure) also exit non-zero with an `error:`-prefixed message.
- `dii web` stops normally with `Ctrl+C`; startup failures (e.g. none of 10 consecutive ports is free, or the bind address fails) exit non-zero.

## Next Steps

- Format and meaning of each output file, see [Interpreting Results](result).
- Scientific semantics, endpoint-selection caveats, and h5/Web usage for water chains, see [Water-Chain Analysis](water_chain.md).
- Loading data, the matrix, 3D view, hotspots, the water-chain page, and Web-launched calculations, see the [Web Interface Guide](web.md).
- A complete runnable example on real data, see [Quick Start](quickstart).
