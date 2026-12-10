# Water-Chain Analysis

`dii water-chain` computes one **shortest water chain** between two atom selections per frame and writes it to a standalone `water_chain.h5`. It is a **separate subcommand, not a ninth interaction type**: `dii run` still detects only the 8 interaction types listed in the [Command Reference](command.md), water-chain results are never written to `<output>/<type>.h5`, and they are not part of the per-type `dii export` output.

A water chain answers "is there a hydrogen-bonded pathway built from water molecules between the two ends, how many waters does it contain, and which waters recur", not "does a given group pair interact in a given frame". The two results have independent data structures, readers, and Web pages.

## Scientific Semantics

### Water graph and shortest path

Each water molecule in the system is a graph node, and two waters are connected by an **undirected edge** when they satisfy the water–water hydrogen-bond criterion (edges are stored in both donor→acceptor and acceptor→donor directions):

- edge criterion: the water donor H to water acceptor O distance ≤ `--hbond-distance` (default 2.5 Å), and the D–H···O angle ≥ `--hbond-angle` (default 120°);
- when a periodic box is present, distances and angles are computed under the minimum-image convention (MIC), so a chain may cross a periodic boundary;
- the endpoint-attachment criterion applies only to `W1` / `Wn` at the two ends (see below); **intermediate waters are not checked against the endpoint criterion** — they only need to lie on water–water hydrogen-bond edges.

For each frame, the code first checks the "direct endpoint interaction" case and only then searches the water graph:

1. If the two endpoint atom sets already satisfy the current endpoint criterion (direct contact or direct hydrogen bond), the frame is recorded as `n_waters=0` (no bridging water) and no water search is performed;
2. Otherwise it collects the source set (waters satisfying the endpoint criterion with `--from`) and the sink set (waters satisfying it with `--to`);
3. It runs a breadth-first search between source and sink, where the path length is the **number of water nodes**; `--max-waters` is the maximum allowed node count (default 8, range 0–1000).

There are two endpoint criteria, selected by `--endpoint-mode`:

| Mode | CLI default | Endpoint–water criterion | Endpoint–endpoint direct criterion |
|:-----|:-----|:-----|:-----|
| `contact` | ✅ | Water oxygen within 4.0 Å of any selected endpoint atom | Any endpoint atom pair within 4.0 Å |
| `hbond` | — | Water and endpoint form a hydrogen bond: water as donor (H···A ≤ 2.5 Å, D–H···A ≥ 120°) or water as acceptor (endpoint D–H···O: H···O ≤ 2.5 Å, D–H···O ≥ 120°) | The two endpoints form a direct hydrogen bond (either direction) |

The 4.0 Å value in `contact` mode is a fixed constant and cannot be changed with `--hbond-distance`. `--hbond-distance` / `--hbond-angle` govern the **water–water edges** in both modes, and additionally govern endpoint attachment in `hbond` mode. In `hbond` mode endpoint acceptors are O/S or H-free N, and donors require explicit hydrogens and bond information in the topology; if the topology does not provide them, no source/sink may be found.

### Canonical path and all shortest paths

A frame may contain several equally short shortest paths. The implementation selects one **canonical path** by `lexicographic_residue_id` (lexicographic order of global residue indices):

- `frames/path_water_residue_ids` stores the canonical path;
- `frames/n_shortest_paths` is the number of equally short shortest paths, capped at 1,000,000; when the cap is reached `path_count_capped=true`;
- the optional `frames/path_union_*` datasets store the union of water nodes over all equally short shortest paths (deduplicated, ascending) for the 3D all-shortest mode;
- `participation/` and the Web conserved-waters table **count the canonical path only**, never the union.

`path_min_hbond_distance` and `path_mean_hbond_angle` cover only the water–water edges inside the path (over all qualifying donor/acceptor pairs): the former is the minimum H···O distance and the latter the mean D–H···O angle; both are NaN when the path contains fewer than 2 waters (including `n_waters=0`).

### n_waters, truncation, and disconnection

| `n_waters` | `connected` | Meaning |
|:--|:--|:--|
| `0` | true | The endpoints interact directly (contact or H-bond); there is **no** bridging water |
| `≥ 1` | true | The shortest path passes through that many waters |
| `-1` | false | No path was found under the current criterion |

`n_waters=-1` must be read together with `max_waters_exceeded`:

- `max_waters_exceeded=true`: the water graph still connects source and sink **without a depth limit**; only the shortest path exceeds `--max-waters`. Increase the cap and rerun — this is not evidence of a disconnection.
- `max_waters_exceeded=false`: no path exists under the current criterion. This may be a true disconnection, or the endpoint selections may contain no donors/acceptors at all (an empty source/sink set, especially with hydrophobic-only selections in `hbond` mode), or no water attaches to the endpoints in the water graph.

`occupancy` counts every `connected=true` frame (including `n_waters=0` direct-interaction frames); `disconnected_fraction` counts only frames that are not connected and not truncated by the cap; `truncated_fraction` counts frames with `max_waters_exceeded=true`. The three sum to 1.

With `--max-waters 0`, only direct-interaction frames are accepted; if a bridging path exists, `n_waters=-1` with `max_waters_exceeded=true`.

## Endpoint-Selection Caveats

- **Endpoints are atom-level**: `--from` / `--to` are MDAnalysis selection strings, and every selected atom participates in the endpoint criterion — not one representative atom per residue.
- **Whole-residue selections include backbone N/O**: `resid 1` or `byres around 6 (...)` also pulls backbone donors/acceptors into the endpoints, so a chain may route through the backbone and become shorter or take an unexpected direction. To focus on side chains, use atom-level selections (e.g. `resid 1 and name NZ`, `resid 1 and name OD1 OD2`).
- **Hydrophobic side chains only, with no donors/acceptors**: in `hbond` mode there is no source/sink and every frame reports `n_waters=-1`. This does not mean there is physically no water around the endpoints; it means the current endpoint criterion finds no donor/acceptor to attach to. `contact` mode only checks heavy-atom distances and will usually still find endpoint waters.
- **Selections are resolved once**: `universe.select_atoms()` runs at load time; geometric keywords such as `around` / `sphzone` / `point` / `prop` are evaluated statically against the first-frame coordinates and do not follow conformational drift (same behavior as `dii run --select`).
- **The two selections need not be disjoint**: if the endpoint atoms themselves satisfy the contact/H-bond criterion, the frame directly yields `n_waters=0`; for interface analysis, `--from` and `--to` normally belong to different sides.
- `hbond` mode depends on explicit hydrogens and bond information; united-atom force fields, bond-less topologies, or water models without hydrogens may fail to form endpoint hydrogen bonds. `contact` mode does not require explicit hydrogens.

## CLI Usage

```bash
dii water-chain -t TPR -f XTC -o WATER_CHAIN_H5 --from SELEXP --to SELEXP
                  [--max-waters N] [--endpoint-mode contact|hbond]
                  [--hbond-distance A] [--hbond-angle DEG]
                  [--start N] [--stop N] [--stride N]
```

- `-o` is the water-chain h5 **file path**, not a directory; the parent directory is created automatically.
- `--max-waters` defaults to 8; `--endpoint-mode` defaults to `contact`; `--hbond-distance` defaults to 2.5 Å; `--hbond-angle` defaults to 120°.
- `--start` defaults to 0, `--stop` defaults to the last frame (exclusive), and `--stride` defaults to 1; frame numbers are absolute trajectory indices.
- The full argument table and exit codes are in the [Command Reference](command.md).

### Examples

```bash
# contact mode (CLI default): water oxygens within 4.0 Å of endpoints can be W1/Wn
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"

# reproduce the Web page's endpoint criterion (H-bond, 2.5 Å / 120°)
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" --endpoint-mode hbond

# focus on side-chain polar atoms so backbone N/O cannot contribute to the chain
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1 and name NZ" --to "resid 100 and name OD1 OD2" \
    --endpoint-mode hbond

# sample a subset of frames: start=0, stop=500 (exclusive), stride=10
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "protein and resid 10:20" --to "protein and resid 60:70" \
    --start 0 --stop 500 --stride 10
```

On success the terminal prints a one-line summary (frames, occupancy, mean n_waters, output path) plus the top 5 water residues by participating frames (`frames` / `fraction` / `max_run`). Empty or malformed selections, an invalid frame range, `max_waters` out of range, and similar errors exit with a friendly `error: ...` message.

## water_chain.h5 Format

The water-chain h5 uses an **independent format**, not the interaction h5: top-level attributes `kind="water_chain"` and `format_version="1.0"`, with no `n_interactions` and no `interaction_<i>` subgroups. It stores **no coordinates and no atom indices**, only residue ids and per-frame statistics. Top-level layout:

```
water_chain.h5/
├── attrs: kind="water_chain", format_version="1.0", created_at, dii_version
├── query/           # selections, endpoint mode, thresholds, max_waters, frame range, endpoint residue ids
├── frames/          # per-frame n_waters / connected / path / shortest-path count / truncation flags / path metrics
├── summary/         # frame count, occupancy, disconnected/truncated fractions, n_waters histogram
├── participation/   # participation statistics of waters on the canonical path
└── run/             # optional: topology/trajectory/output/argv/select/... provenance
```

The full field list, encoding (`path_offsets` + `path_water_residue_ids`), `summary` definitions, and compatibility behavior (older h5 files missing `participation/` or `path_union_*` fall back to `frames`) are in {doc}`/reference/data_format`.

Reading example:

```python
from DuIvyInteractions.io.water_chain import load_water_chain

result = load_water_chain("water_chain.h5")
print(result.summary.occupancy, result.summary.mean_n_waters)
for frame in result.frames[:3]:
    print(frame.frame, frame.n_waters, frame.path)
```

`dii export` targets interaction h5 and is not used for `water_chain.h5`; the main Web `+ load` also targets interaction h5. Load a water-chain h5 with the `load water_chain.h5` button on the `/water-chain` page.

## Web Page

### Entry and jobs

Open the page via `+ water chain` in the sidebar or the `/water-chain` URL.

- **Inputs**: topology / trajectory paths, `from` / `to` selections (the `pick from 3D` / `pick to 3D` buttons generate selections by picking residues in the structure), `max waters`, `start`, `stop`, and `step` (the CLI `--stride`).
- **Endpoint mode is fixed to `hbond`**: the Web page does not expose `contact`; endpoint attachment and water–water edges use H···O ≤ 2.5 Å and D–H···O ≥ 120° (endpoint acceptors may also be N/O/S under the same distance/angle thresholds). To reproduce Web results from the CLI, pass `--endpoint-mode hbond`.
- **Background job**: submitting returns a task id; the page polls progress every 500 ms and shows `done / total` frames; `cancel` is available while running. The task id is written to the URL as `?task=`, so a page refresh or returning from history restores polling/results without recomputation.
- **Output directory**:
  - blank: results go to a server temporary directory (`dii-water-chain-*`) and the page offers `download water_chain.h5`;
  - filled: results are written to exactly `<dir>/water_chain.h5`, with a **fixed filename and overwrite of an existing file** (atomic replace); the page shows `saved to ...` and still offers the download.

### Result views

- **summary**: frame count, mean waters, occupancy, disconnected fraction, truncated fraction, truncated frames, and a mini `waters histogram` (x-axis: water count 0..max_waters; y-axis: frame count);
- **frames table**: frame, time (ps), n_waters, connected, shortest paths, path, max waters exceeded, paths capped; at most the first 200 frames are shown, with a note below the table when there are more;
- **waters per frame**: a Plotly line/scatter chart of per-frame `n_waters` (including `-1`, which helps locate disconnected frames);
- **conserved waters**: participation table over the canonical path (water / frames / fraction / max run), sorted by fraction and frames, top 20. Only the canonical path is counted; waters from other equally short paths do not appear;
- **existence bar**: the per-frame bar under the 3D area highlights frames that are `connected` and not truncated by the cap; click it or use the arrow keys to change frames;
- **3D water path**: see below.

### Loading an existing h5

The header button `load water_chain.h5` opens an existing water-chain h5 **without recomputing the trajectory**:

- topology and trajectory are restored from the h5 `run/` record (`run/topology` and `run/trajectory` must exist and be readable); the per-frame table, participation, and 3D are then rendered;
- a missing `run/` record or unreadable paths produce a friendly error;
- the file picker supports h5: the server-side browser filters with `kind=h5`, and the native picker offers the `*.h5` filter (plus All files).

> The main `+ load` targets interaction h5. Passing `water_chain.h5` to `+ load` does not open the water-chain page (it is not an interaction format and is skipped); use the `load water_chain.h5` button on `/water-chain` instead.

### 3D water chain

- Rendered with the bundled Mol\*; **playback, speed, screenshots, and frame changes use Mol\*'s native trajectory controls/panels** — the page adds no custom playback buttons.
- Endpoint residues are emphasized as sticks, and the current frame's canonical-path waters are emphasized one by one; `n_waters=0` frames show only the endpoints, with no water spheres.
- The `canonical path` / `all shortest` buttons switch the display:
  - canonical: lines are drawn between waters in `W1 → … → Wn` order;
  - all shortest: shows the union of water nodes over all equally short shortest paths for the current frame (deduplicated), with **no ordered lines** (a union does not define a unique order).
- **PBC display overlay**: 3D builds a display-only overlay of "endpoints + current-frame path/union waters", unwrapping waters by MIC to the nearest image of the endpoints or of the previous water so a chain crossing a periodic boundary looks continuous. This unwrapping is **display-level only**: it does not change the residue ids stored in the h5 or any statistic, and the endpoint coordinates themselves are not unwrapped.
- Each frame's overlay is generated on demand by the server (`/api/water-chain/frame/...`); changing frames or modes triggers a new request.

## Boundary with Interaction Analysis

- The 8 interaction types from `dii run` and `dii water-chain` are independent features: the former writes matrix-style Interactions to `<output>/<type>.h5`, the latter writes per-frame paths to `water_chain.h5`; they share neither the h5 reader nor the Web data source.
- A water-chain h5 **cannot** be exported to xvg/xpm/csv with `dii export`, and it never appears as a type card on the Web overview page.
- Endpoint criteria differ: the CLI defaults to `contact`, the Web page is fixed to `hbond`; results from the two are not directly comparable, so align `--endpoint-mode` and thresholds before comparing.
- Water-chain analysis does not replace water-bridge (`water_bridge`) detection: a water bridge is a donor–water–acceptor three-body interaction, whereas a water chain is a path statistic over the shortest water pathway between two endpoints; their selections, outputs, and statistics all differ.

## Limitations

- **Participation counts the canonical path only**: other waters on equally short paths do not enter `participation/` or the Web conserved-waters table; use `frames/path_union_*` (new h5 files) or the 3D all-shortest mode for the full union.
- **Endpoint selections are atom-level, and whole residues include the backbone**: a whole-residue selection may route the chain through backbone N/O; with hydrophobic side chains only and no donors/acceptors, `hbond` mode reports `n_waters=-1` in every frame and cannot be read as "no water around the endpoints".
- **CLI contact vs Web hbond**: the CLI defaults to 4.0 Å heavy-atom contact, while the Web is fixed to 2.5 Å / 120° hydrogen bonding; results cannot be mixed directly, and reproducing the Web requires `--endpoint-mode hbond`.
- **The PBC overlay is display-level**: 3D MIC unwrapping only serves visualization and never changes the h5 or the statistics; it does not repair discontinuities in the topology/trajectory and does not represent the true diffusive path.
- **The h5 stores no coordinates or atom indices**: only residue ids and path statistics, so a `water_chain.h5` alone cannot rebuild the 3D scene; the originating topology and trajectory must be available (the Web `load` also relies on the paths in `run/`).
- **Truncation and count caps**: when the path exceeds `--max-waters`, `n_waters=-1` with `max_waters_exceeded=true`, and the cap must be increased and the run repeated; the equally-short path count is capped at 1,000,000, beyond which only `path_count_capped=true` is guaranteed and `n_shortest_paths` is a lower bound.
- **hbond depends on explicit hydrogens and bond information**: united-atom or bond-less topologies may fail to form endpoint hydrogen bonds; static geometric selections are evaluated at the first frame and do not follow the trajectory.
- **Web coverage**: the repository's Web tests are mainly server-side rendering and static assertions, with **no browser end-to-end (E2E) tests**; key front-end functions are checked by script-level tests only when `node` is available, which cannot replace real-browser interaction verification. For large systems/long trajectories, 3D downloads the full topology and trajectory, requests overlay data per frame, and has no cross-session persistent cache, so the first load and frame dragging may be slow; the per-frame table shows only the first 200 frames by default.

## Related Pages

- Commands and all arguments: [Command Reference](command.md)
- h5 fields and compatibility: {doc}`/reference/data_format`
- Known boundaries: {doc}`/reference/limitations`
- Other Web pages: [Web Interface Guide](web.md)
