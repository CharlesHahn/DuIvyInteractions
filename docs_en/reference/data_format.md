# HDF5 Storage Format

`dii run` saves the detection results as an HDF5 file, and `dii export` reads this file and exports it to visualizations/tables. This document describes the h5 storage format field by field, following the read/write logic of `DuIvyInteractions/io/h5.py`, to help understand the data organization, reuse across tools, or debugging.

> The `water_chain.h5` written by `dii water-chain` uses an **independent format** (top-level `kind="water_chain"`) and is not the interaction h5 described here: it has no `n_interactions` or `interaction_<i>` subgroups and stores no coordinates or atom indices. Its fields are described in "Independent Format: water_chain.h5" at the end of this page.

## Top-Level Structure

The top level of an h5 file is an HDF5 container holding attributes and multiple interaction subgroups. `save_interactions` writes the top-level attributes `format_version` (currently `"1.0"`, see `FORMAT_VERSION` in `h5.py`) and `n_interactions`, then writes each `Interaction` as an `interaction_<i>` subgroup; on reading, `n_interactions` serves as the loop bound for reading them back. In 0.3.0 an optional top-level `run/` provenance group may also be present (older h5 files do not have it).

```
<file.h5>/
├── attrs
│   ├── format_version = "1.0"      # format version (validated on reading; rejected if not matching)
│   └── n_interactions              # number of Interaction objects (read loop bound)
├── run/                            # optional: dii run provenance group (absent in older h5)
│   ├── attrs
│   │   ├── topology, trajectory, output   # input/output paths (absolute)
│   │   ├── ff, strategy, pairing          # force field, strategy, pairing rule
│   │   ├── mark_redundant                 # bool: whether --mark-redundant was requested
│   │   └── created_at, dii_version, cwd   # creation time, version, working directory
│   ├── interactions/                # string-array dataset: requested types
│   ├── select/                      # string-array dataset: --select expressions
│   ├── argv/                        # string-array dataset: equivalent command line
│   └── inputs/                      # input file fingerprints
│       └── attrs: topology_size, topology_mtime,
│                  trajectory_size, trajectory_mtime
├── interaction_0/                  # first Interaction
├── interaction_1/                  # second (if any)
└── ...
```

> Like `flags/`, `run/` is an **optional** group: old readers ignore unknown groups without error; old code that loads and re-saves a file loses the group. Adding it does **not** bump `format_version` (still `1.0`).

### Optional `run/` Provenance Group

`run/` is written by `save_run_group` and records the origin of one `dii run`; the Web type page uses it for provenance and the pair page's 3D area uses it to try loading the structure automatically:

| Location | Field | Meaning |
|:-----|:-----|:-----|
| `run/attrs` | `topology` / `trajectory` / `output` | tpr, trajectory, and output directory of this run (normalized to absolute paths when written) |
| `run/attrs` | `ff` / `strategy` / `pairing` | force field, detection strategy, pairing rule |
| `run/attrs` | `mark_redundant` | whether `--mark-redundant` was requested (bool) |
| `run/attrs` | `created_at` / `dii_version` / `cwd` | creation time (local-timezone ISO string), package version, working directory |
| `run/interactions` | string array | requested interaction types. An empty array usually means the default `all` was used (or the field was not recorded); actual results are defined by the `interaction_<i>` subgroups |
| `run/select` | string array | `--select` expressions for this run; empty when unused |
| `run/argv` | string array | canonical `dii` command line equivalent to this run |
| `run/inputs/attrs` | `topology_size` / `topology_mtime` | tpr size in bytes and modification time (`-1` when stat failed) |
| `run/inputs/attrs` | `trajectory_size` / `trajectory_mtime` | trajectory size in bytes and modification time (`-1` when stat failed) |

`run/` records the paths and file fingerprints **at the time the h5 was generated**; it does not guarantee the files are still there. Web auto-load compares the current size with the recorded value; a missing file or a size change blocks auto-load and asks the user to confirm the paths. The group only affects display and auto-load, never the interaction statistics.

## Interaction Subgroup Structure

Each `interaction_<i>` subgroup is written by `_write_interaction`:

```
interaction_<i>/
├── attrs
│   ├── interaction_type    # "hydrogen_bond", "pi_stacking", ... (string)
│   ├── n_pairs             # number of pairs
│   └── n_frames            # number of frames
├── existence/              # existence matrix, (n_pairs, n_frames) bool (gzip)
├── times/                  # time per frame, (n_frames,) float (from trajectory ts.time, unit ps)
├── metrics/                # metric dict, one dataset per metric
│   ├── distance/           # numeric metric, (n_pairs, n_frames) float, stored as-is
│   └── pistacking_type/    # string metric (π stacking type P/T/N): flattened to a 1D string list,
│                           #   the original shape is stored in this dataset's attrs['shape'],
│                           #   and restored by reshape on reading
├── flags/                  # optional flag group (only in hydrophobic.h5 with --mark-redundant)
│   └── redundant_pi_stacking/  # (n_pairs, n_frames) bool (gzip), True = overlaps π-π
└── groups/                 # pair data (group metadata + flattened atom data)
    ├── group_id/           # (n_groups,) global group ID (int64)
    ├── pair_index/         # (n_groups,) index of the pair each group belongs to (int64)
    ├── group_index_in_pair # (n_groups,) position of the group within the pair (0,1,...)
    ├── group_type/         # group type ("aromatic_ring", "H_donor", ..., UTF-8 string)
    ├── molecule/           # name of the molecule it belongs to (UTF-8 string)
    ├── residue_name/       # residue name (UTF-8 string)
    ├── residue_id/         # global residue index (int64, 0-based; contiguous in topology residue order; the tpr resid is not stored separately)
    ├── metadata_json/      # JSON string of group metadata (ensure_ascii=False + numpy fallback)
    └── atoms/              # atom data (flattened storage, one record per atom)
        ├── pair_index          # (n_atoms,) the pair this atom belongs to
        ├── group_index_in_pair # (n_atoms,) the position of the group this atom belongs to within the pair
        ├── atom_global_idx     # global atom index (int64)
        ├── atom_idx_in_residue # in-residue atom index (int64)
        ├── atom_name           # atom name (UTF-8 string)
        ├── atom_type           # force field type, e.g., "ca" (UTF-8 string)
        ├── atom_element        # element symbol (UTF-8 string)
        ├── atom_charge         # charge (float64)
        └── atom_mass           # atomic mass (float64)
```

> `flags/` is an **optional** group: old readers ignore unknown groups without error; old code that loads and re-saves a file loses the group. Adding an optional group does **not** bump `format_version` (still `1.0`), because bumping would make old readers' exact-version check reject the file. `flags` has the same shape as `existence`; `redundant_pi_stacking` guarantees `flags ⊆ existence`.

> Note: the `(gzip)` marker indicates that the dataset is written with gzip compression when `compress=True` (the default). **Attributes are never compressed** — the `compression` parameter applies only to datasets created by `create_dataset`.

## Key Design

### Interaction Is Stored as Matrices

An Interaction object = **all results of one type** (all pairs × all frames), rather than record-by-record entries:

- `existence[i][j]`: whether the i-th pair exists in frame j
- `metrics["distance"][i][j]`: the distance of the i-th pair in frame j
- `groups[i]`: the i-th pair (the row `existence[i]` corresponds to it)

### Flattened Atoms/Groups + Index Reconstruction

All atoms under `groups/atoms` are **flattened** into one long array; group metadata is likewise flattened (one record per group). On reading, groups are rebuilt using `(pair_index, group_index_in_pair)` as the key (`_read_groups`): for each pair, groups are taken consecutively with `group_index_in_pair = 0, 1, ...` to form a `Tuple[Group, ...]`, and each group's atoms are retrieved from the flattened atom data under the same key, finally reassembled into `List[Tuple[Group, ...]]`.

### Two Encodings of Metrics

`_write_interaction` distinguishes two encodings by dtype:

- **Numeric metrics** (e.g., distance, angle): stored as-is via `create_dataset(name, data=values)`, with shape `(n_pairs, n_frames)`.
- **String metrics** (dtype kind `U`/`S`/`O`, e.g., the `pistacking_type` of π stacking): first `flatten()`ed to a 1D list of strings and stored with the UTF-8 string dtype (`h5py.string_dtype(encoding='utf-8')`); **the original shape is stored separately in the dataset's `attrs['shape']`**. On reading, the strings are first decoded into a Python str list (`_decode_strings`) and then `reshape`d to the stored shape, restoring a NumPy string array of the same shape (e.g., `pistacking_type` as a single-character `'P'`/`'T'`/`'N'` array).

### Group Metadata Serialization

`Group.metadata` is stored as the `metadata_json` string via `json.dumps(g.metadata, ensure_ascii=False, default=_json_default)`. `_json_default` converts numpy types as a fallback: ndarray → list, np.integer → int, np.floating → float, np.bool_ → bool, anything else → `str`. On reading, it is restored with `json.loads`.

### Compression

gzip compression is enabled by default for datasets (`compress=True`), and bool/float arrays compress well. For small-file scenarios, pass `compress=False` to disable compression in exchange for speed; the compression parameter affects writing only, not reading, and does not change the field structure of the h5.

## Losslessness

The `save_interactions` → `load_interactions` round trip guarantees losslessness: existence, times, all metrics (including string metrics and their `shape` restoration), groups and their atoms, and metadata (including the numpy scalar/array fallback) can all be reproduced exactly. The project unit test `test_io_h5.py` covers this guarantee.

## Multiple Interactions

`dii run` stores one separate h5 file per type (`<output>/<type>.h5`), so a single h5 usually contains only one Interaction. However, `save_interactions` accepts a `List[Interaction]` and writes multiple `interaction_<i>` subgroups; `dii export` also supports iterating over multiple Interactions (duplicates of the same type automatically get a sequence number in the output file name, e.g., `salt_bridge_2_*`), and skips empty Interactions with 0 pairs or 0 frames.

## Interacting with Python

```python
from DuIvyInteractions.io import load_interactions
from DuIvyInteractions.io.h5 import load_run_meta

its = load_interactions("out/salt_bridge.h5")  # List[Interaction]
it = its[0]
print(it.interaction_type, it.n_pairs, it.n_frames)
print(it.existence.shape, it.metrics.keys(), it.times)

record = load_run_meta("out/salt_bridge.h5")   # None for an older h5 without run/
if record is not None:
    print(record.meta.ff, record.meta.strategy, record.meta.created_at)
    print(record.topology_size, record.topology_mtime)
```

## Compatibility

- The top-level `format_version` is validated on reading; a mismatch with `FORMAT_VERSION = "1.0"` raises `ValueError` (older/newer files of a different version are rejected).
- `run/` is optional: `load_interactions` reads only `interaction_<i>` subgroups, so the presence or absence of `run/` never changes the results; `load_run_meta` returns `None` for older h5 files. Adding `run/` does not bump the format version, which remains `1.0`.
- `run/` records absolute paths and size/mtime fingerprints from run time; it does not guarantee the files still exist or are unchanged. Web auto-load uses them for its check and never silently uses an inconsistent structure.
- The `path` parameter accepts `str` or `pathlib.Path`; an empty path raises `ValueError`, and illegal types such as BytesIO/None raise `TypeError` (to avoid silently producing junk files).
- String reading is encoding-tolerant: `bytes` elements read back by h5py are uniformly `decode('utf-8')`d to str, ensuring cross-environment readability.

## Independent Format: water_chain.h5

The `water_chain.h5` produced by `dii water-chain` and the interaction h5 above are **two different formats**: the top-level attributes are `kind="water_chain"` and `format_version="1.0"`, there is no `n_interactions`, and there are no `interaction_<i>` subgroups. `load_interactions` and `dii export` are not used to read it; the reader is `load_water_chain` in `DuIvyInteractions/io/water_chain.py`. It stores **no coordinates and no atom indices**, only residue ids and per-frame statistics.

### water_chain.h5 Top-Level Structure

```
<water_chain.h5>/
├── attrs
│   ├── kind = "water_chain"        # format marker (validated on reading)
│   ├── format_version = "1.0"      # independent format version (validated on reading)
│   └── created_at, dii_version
├── run/                            # optional provenance group (same layout as in interaction h5)
│   ├── attrs topology, trajectory, output, ff="", strategy="water_chain",
│   │        pairing="any", mark_redundant=false, created_at, dii_version, cwd
│   ├── interactions/               # empty array
│   ├── select/                     # [--from selection, --to selection]
│   ├── argv/
│   └── inputs/
├── query/
│   ├── attrs
│   │   ├── from_selection, to_selection     # endpoint selection strings
│   │   ├── endpoint_mode                    # "contact" / "hbond"
│   │   ├── hbond_distance, hbond_angle      # endpoint / water–water thresholds
│   │   ├── max_waters, start, stop, stride
│   │   ├── tie_break = "lexicographic_residue_id"
│   │   └── algorithm_version = "1.0"
│   ├── from_residue_ids/           # global residue ids covered by the from selection (sorted, unique)
│   └── to_residue_ids/
├── frames/
│   ├── frame/ time/ n_waters/ connected/
│   ├── n_shortest_paths/ n_shortest_paths_capped/ max_waters_exceeded/
│   ├── path_offsets/ path_water_residue_ids/
│   ├── path_union_offsets/ path_union_water_residue_ids/   # optional
│   ├── path_min_hbond_distance/ path_mean_hbond_angle/
├── summary/
│   ├── attrs n_frames, occupancy, disconnected_fraction,
│   │        mean_n_waters, any_path_count_capped,
│   │        truncated_fraction, n_truncated
│   └── n_waters_histogram/
└── participation/
    ├── residue_id/ frames/ fraction/ max_run/
```

### query/

| Location | Field | Meaning |
|:-----|:-----|:-----|
| `query/attrs` | `from_selection` / `to_selection` | Start/end MDAnalysis selection strings |
| `query/attrs` | `endpoint_mode` | `contact` or `hbond` |
| `query/attrs` | `hbond_distance` / `hbond_angle` | H···O/A distance cutoff (Å) and D–H···A angle cutoff (degrees); used for water–water edges in both endpoint modes and for the `hbond` endpoint criterion |
| `query/attrs` | `max_waters` / `start` / `stop` / `stride` | Path water cap (0–1000), first frame, requested stop frame (exclusive), frame stride |
| `query/attrs` | `tie_break` / `algorithm_version` | Canonical rule for equally short paths (`lexicographic_residue_id`) and algorithm version (`1.0`) |
| `query/from_residue_ids` | int32 array | Global residue ids covered by the `--from` selection (sorted, unique; used by the Web UI to render endpoints) |
| `query/to_residue_ids` | int32 array | Global residue ids covered by the `--to` selection |

`start` is the absolute frame number of the first sampled frame; `stop` records the requested stop frame (the total frame count when the CLI `--stop` is omitted), and `stride` is the step. All frame numbers are 0-based absolute trajectory indices and are not renumbered by `start`/`stride`.

### frames/

Paths use **offset + flat array** encoding (the same flattening idea as `groups` in the interaction h5) to avoid variable-length object arrays:

- the canonical path of frame i = `path_water_residue_ids[path_offsets[i] : path_offsets[i+1]]`; elements are global water residue indices in `W1 → … → Wn` order;
- `path_offsets` has length `n_frames + 1`; `path_water_residue_ids` is a 1D int32 array concatenating all frame paths.

| Dataset | dtype | Meaning |
|:-----|:-----|:-----|
| `frame` | int32 | Absolute trajectory frame index of each frame |
| `time` | float64 | Frame time (ps, from `trajectory.time`) |
| `n_waters` | int32 | Number of waters on the canonical path: `0` = endpoints interact directly (contact or H-bond); `≥1` = path length; `-1` = not found |
| `connected` | bool | `n_waters >= 0` (`0` also counts as connected) |
| `n_shortest_paths` | int32 | Number of equally short shortest paths; 1 for a direct-interaction frame; capped at 1,000,000 |
| `n_shortest_paths_capped` | bool | Whether the path count exceeded the cap (logical name `path_count_capped` in Python/Web) |
| `max_waters_exceeded` | bool | The water graph is connected without a depth limit, but the shortest path exceeds `max_waters` (truncation, not a true disconnection) |
| `path_offsets` | int64 | Canonical-path offsets, length `n_frames + 1` |
| `path_water_residue_ids` | int32 | Concatenated canonical-path water residue indices for all frames |
| `path_union_offsets` | int64 | **Optional**; offsets of the union of water nodes over all equally short shortest paths, length `n_frames + 1` |
| `path_union_water_residue_ids` | int32 | **Optional**; union water residue indices (deduplicated, ascending; a union has no defined order) |
| `path_min_hbond_distance` | float32 | Minimum H···O distance (Å) over internal water–water edges of the path; NaN when fewer than 2 waters |
| `path_mean_hbond_angle` | float32 | Mean D–H···O angle (degrees) over internal water–water edges of the path; NaN when fewer than 2 waters |

> `path_min_hbond_distance` / `path_mean_hbond_angle` cover **only the water–water edges inside the path**, not the endpoint–W1 or Wn–endpoint segments; the latter are governed by `query/endpoint_mode` and its thresholds.

### summary/

| Location | Field | Meaning |
|:-----|:-----|:-----|
| `summary/attrs` | `n_frames` | Number of sampled frames |
| `summary/attrs` | `occupancy` | Fraction of frames with `connected=true` (includes `n_waters=0`) |
| `summary/attrs` | `disconnected_fraction` | Fraction of frames that are not connected and not truncated by the cap |
| `summary/attrs` | `mean_n_waters` | Mean `n_waters` over `connected=true` frames only (includes 0) |
| `summary/attrs` | `any_path_count_capped` | Whether any frame reached the path-count cap |
| `summary/attrs` | `truncated_fraction` | Fraction of frames with `max_waters_exceeded=true` |
| `summary/attrs` | `n_truncated` | Number of frames with `max_waters_exceeded=true` |
| `summary/n_waters_histogram` | int64 array | Length `max_waters + 1`; index k is the number of connected frames with `n_waters=k` (k = 0..max_waters) |

By definition, `occupancy + disconnected_fraction + truncated_fraction = 1` (truncated frames are not counted as disconnected).

### participation/

Participation statistics of waters on the canonical path (waters from other equally short paths are not counted):

| Dataset | dtype | Meaning |
|:-----|:-----|:-----|
| `residue_id` | int32 | Global residue index of the water |
| `frames` | int32 | Number of sampled frames in which the water appears on the canonical path (deduplicated per frame) |
| `fraction` | float64 | `frames / n_frames` |
| `max_run` | int32 | Longest run of consecutive sampled frames in the result sequence (with `stride>1` this follows the sampled sequence, not raw frame-number gaps) |

Rows are sorted by `(-frames, residue_id)`; the Web conserved-waters table then sorts by `fraction` and `frames`, top 20.

### run/

`run/` is an optional provenance group with exactly the same layout as the interaction h5 `run/` group (see above), but with different values:

- `strategy` is always `"water_chain"`, `ff` is an empty string, `pairing` is `"any"`, and `mark_redundant` is `false`;
- `interactions` is an empty array; `select` records `[--from selection, --to selection]`; `argv` records the equivalent command;
- `topology` / `trajectory` / `output` / `inputs` fingerprints are used by the Web `load water_chain.h5` button to restore 3D inputs.

A water-chain h5 without `run/` can still be read by `load_water_chain` for frame statistics, but the Web `load water_chain.h5` button cannot restore topology/trajectory and refuses to load it.

### Differences from the Interaction h5

| Item | interaction h5 | water_chain.h5 |
|:-----|:-----|:-----|
| Top-level identity | `format_version="1.0"` + `n_interactions` | `kind="water_chain"` + `format_version="1.0"` |
| Result subgroups | `interaction_<i>/` (matrix style) | `query/`, `frames/`, `summary/`, `participation/` |
| Coordinates/atom indices | `groups/atoms` contains `atom_global_idx` etc. | **None**; residue indices only |
| Reading/export | `load_interactions`, `dii export` | `load_water_chain`, Web `/water-chain` |
| `run/` strategy | actual `--ff` / strategy | `strategy="water_chain"`, `ff=""` |

### Compatibility and Fallbacks

- Reading validates the top-level `kind` and `format_version`; a mismatch of either raises `ValueError`.
- When an older water-chain h5 lacks `participation/`, `load_water_chain` rebuilds it from the canonical paths in `frames/` (`participation_from_frames`); when `path_union_*` is missing, `path_union` falls back to the canonical path itself.
- A water-chain h5 has no coordinates or atom indices, so the file alone cannot rebuild the structure; 3D requires the topology and trajectory that produced it.
- `path_count_capped` is the logical field name in the Python dataclass / Web payload; the corresponding h5 dataset is `frames/n_shortest_paths_capped`.
