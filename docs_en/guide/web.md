# Web Interface Guide

`dii web` is the local Web UI shipped with DuIvyInteractions 0.3.0. It lets you browse existing h5 results in a browser, inspect the pairs × frames matrix and per-frame details, examine interactions in a Mol\* 3D view, and launch a `dii run` calculation from the Web page. It is designed for single-user, local-first use: it listens on `127.0.0.1` by default, **does not provide file uploads**, and reads every input path on the machine running the Web server. The `/water-chain` page additionally provides background water-chain jobs, per-frame statistics, and 3D water-chain inspection (see "Water Chain Page" below).

> The Web UI reads h5 files directly, so `dii export` is not required first. xvg/xpm/csv export remains the right choice for offline plotting and archiving; the Web UI is for interactive inspection and presentation.

## Installing the Web Dependencies

The Web dependencies are an optional `viz` extra and are not installed by the base install:

```bash
pip install "duivyinteractions[viz]"
```

For a source install:

```bash
pip install -e ".[viz]"
```

The `[viz]` extra adds FastAPI, uvicorn, Jinja2, and httpx. The 0.3.0 wheel already contains `web/templates`, `web/static`, and the vendored Mol\* / Plotly assets, so running the Web UI requires neither a Node.js build chain nor a CDN.

After installation, check the subcommand:

```bash
dii web --help
```

## Starting and Accessing

Run this from any directory:

```bash
dii web
```

Default behavior:

- binds to `127.0.0.1:8888`;
- if 8888 is occupied, automatically tries `8889`, `8890`, … for at most 10 consecutive ports (`8888`–`8897`); exits with an error if none is free;
- prints the actual URL and opens it in the default browser;
- press `Ctrl+C` to stop.

The terminal prints something like:

```text
[INFO] dii web serving at http://127.0.0.1:8888
[INFO] file access: unrestricted (loopback only)
[INFO] press Ctrl+C to stop
```

### Options

| Option | Default | Description |
|:-----|:-----|:-----|
| `--host` | `127.0.0.1` | Listen address. The default allows local access only; `0.0.0.0` or a specific interface address enables LAN access and automatically generates a token |
| `--port` | `8888` | Starting port; when occupied, the server advances by +1 for at most 10 ports |
| `--token` | empty | Access token. Auto-generated for non-loopback bindings when omitted; it may also be set explicitly for loopback bindings |
| `--root` | see below | Restricts the directories that may be browsed, loaded, or used as calculation inputs |

> When `--token` is set explicitly on a loopback binding, the auto-opened URL does not include the token; append `?token=...` manually once, and the cookie keeps you signed in afterwards.

### Default `--root`

- **Loopback binding** (default): file browsing is unrestricted; `--root` can tighten it;
- **Non-loopback binding**: browsing is restricted to the current working directory at startup; passing `--root` explicitly is recommended.

`--root` constrains data-source paths, topology/trajectory paths for the 3D view, and topology/trajectory/output paths when launching a calculation from the Web UI. It is not a substitute for operating-system permissions: what the Web process can actually read or write still depends on the permissions of the account running it.

### LAN Access

For example, restrict results to one directory and allow LAN access:

```bash
dii web --host 0.0.0.0 --root D:\md\results
```

The server prints the token plus loopback and LAN URLs. On first access, append `?token=...` to the URL:

```text
http://192.168.1.20:8888/?token=<generated token>
```

After successful verification, the token is stored in an HttpOnly cookie (`dii_token`), so later pages do not need the query parameter. The token travels over plain HTTP; **do not expose the service directly to an untrusted network**. For cross-machine access, prefer an SSH tunnel or an HTTPS reverse proxy.

### Windows Reserved Ports

On Windows, a port in a system-reserved/excluded range may fail to bind with `WinError 10013`. Use another port:

```bash
dii web --port 9000
```

## Loading Data

### `+ load`

The `+ load` entry in the sidebar opens the load dialog:

- type or paste a path and press Enter;
- click `browse…` for the native directory picker (when tkinter is available locally); if the native picker is unavailable, the server-side folder browser is used instead;
- the server-side folder browser follows the path input at the top of the dialog: `use this folder` takes the path from that input; the initial path comes from `--root` (or the current directory `.` when it is unset); if the directory listing fails, the current path still remains selectable, so the button is never permanently greyed out by a listing failure;
- the path may be a single `.h5` file or a directory; a directory loads every `*.h5` inside it (subdirectories are not scanned recursively);
- the dialog lists recently used data sources (at most 5 shown); click one to reload it.

One h5 file may contain multiple Interactions; a directory produced by `dii run` usually contains one h5 per type, so loading an output directory yields several type cards.

> `+ load` targets **interaction h5**. `water_chain.h5` uses an independent format (it is not an interaction h5) and cannot be browsed through `+ load`; use the header `load water_chain.h5` button on the `/water-chain` page instead (see "Water Chain Page" below).

### Multiple Data Sources

Repeat `+ load` to keep several data sources at once. Each source forms its own group in the sidebar and on the overview page; when type names collide, a display name is suffixed with `@filename` and a sequence number to avoid overwriting. A source can be removed individually, or all sources cleared with `clear all`.

Loaded data sources live in the Web server process and are never written back to h5. Restarting the Web server requires loading them again; the recent-path list is retained.

### `+ run`

The `+ run` entry opens the calculation form, described under "Launching a Calculation from the Web UI" below.

## Overview Page

The overview page groups cards by data source. Each interaction type gets one card showing:

- the type name, number of pairs, and number of frames;
- an occupancy distribution histogram;
- the names of any flags present in that h5 (e.g. `redundant_pi_stacking`);
- `no data` when the h5 is empty.

Click a card to open that type's detail page; `hot spots` next to the group heading opens the residue hot-spot page for that dataset.

Each dataset block's header provides `reload` next to `remove`: it re-parses that dataset's h5 file list (`POST /select/reload`) so results can be refreshed in place after a rerun; reload discards the dataset's loaded 3D structure, and later requests with the old structure key return 409.

## Type Page

The type page presents metadata, the matrix, the frame inspector, the aggregate table, hotspots, and distributions.

The toolbar at the top of the page provides `CSV (all rows)` and `xvg/xpm (zip)`; the latter downloads a single-type xvg/xpm/csv archive produced by the same code path as the CLI `dii export` (`GET /download/export/<type>`, containing `<type>_count.xvg`, one xvg per numeric metric, `<type>_existence.xpm`, the π-stacking `<type>_type.xpm`, and `<type>_summary.csv`).

### Metadata and Run Provenance

The metadata panel shows the h5 path, type, pairs/frames, time range, metric list, and flags, plus file size, modification time, format version, and the number of Interactions in the file.

If the h5 was produced by `dii run` in 0.3.0, a `run provenance` block also shows:

- creation time, `dii` version, force field, strategy, pairing mode, and whether redundant marking was requested;
- the interaction types and `--select` expressions requested by that run;
- topology/trajectory/output paths and the working directory;
- the input file sizes and modification times recorded in `run/inputs`;
- an expandable equivalent command line.

An older h5 without a `run/` group shows `run metadata not recorded (legacy h5)`; nothing else is affected. Field definitions are in {doc}`/reference/data_format`.

### Pairs × Frames Matrix

- rows are pairs, columns are frames; the color indicates whether the interaction exists in that frame;
- hovering a cell shows that pair's metric values at that frame (fetched on demand from `/api/cell/...`);
- clicking a matrix row/cell opens the pair page; clicking a column header on the time axis moves the frame inspector to that frame;
- `matrix window` accepts start/end frames and displays only the columns in that window; the window is a display filter, not a data change;
- the search, minimum-occupancy, and sort controls above the matrix apply to both the matrix and the aggregate table;
- `rows` caps how many rows the matrix delivers per request (default 200; choices 100/200/500/1000/all); the page renders via `GET /type/<name>?rows=N`, and `/api/matrix` accepts `limit` / `offset` and returns `matched` / `offset` / `limit` / `returned`;
- π-stacking matrices are colored by P/T (P = parallel, T = T-shaped), with a matching legend.

The canvas draws only the visible window; the matrix endpoint slices rows at the `rows` cap (existence is encoded as compressed runs) but still filters and sorts every pair row on the server before slicing. With very large pair counts only the payload and front-end rendering shrink — server-side computation is unchanged.

### Frame Inspector

Enter a frame number or use `‹ prev` / `next ›` to inspect all active pairs at that frame: labels, occupancy, metric values, and flags. A single request returns at most 200 rows by default, with `load more` for the remainder; clicking a row opens the corresponding pair page.

### Aggregate Table

The aggregate table lists each pair's occupancy, numeric-metric mean/std, string-metric mode, and flag fractions. It supports:

- search by pair label;
- sorting by occupancy / label / index;
- minimum-occupancy filtering;
- first-page pagination plus `load more`;
- `CSV (all rows)` downloads all rows under the current filter and sort order.

### Distributions and Hotspots

- `active pairs per frame`: number of active pairs in each frame;
- `occupancy distribution`: histogram of pair occupancies;
- `metric distributions`: min/mean/max/std and distribution over active frames only;
- `string metrics`: value counts for string metrics such as `pistacking_type`;
- `top residues · this type`: residue hotspots for this type, sorted by occupancy, with a per-molecule segmented bar chart.

## Pair Page and 3D Structure

Click a pair in the matrix, aggregate table, or frame inspector to open the pair page. The page starts with the 3D structure area, followed by summary, groups, metric curves, and the per-frame table.

The metric-curve panel's title bar offers `CSV` and `PNG`: `CSV` downloads the current pair's per-frame data (`GET /download/pair-csv/<type>/<idx>`; columns `frame,time_ps,existence,<numeric metrics...>`, plus `stacking_type` for π-stacking; raw per-frame values, no downsampling, NaN left empty), and `PNG` exports the current curve chart from the browser via Plotly.

### Structure Source

The 3D view needs both a topology and a trajectory, read on the server; nothing is uploaded from the browser:

- **Auto-load**: if the h5 has a `run/` record, the first opening of the 3D area tries the recorded paths and labels the source as the run record on success;
- **Manual load**: without a `run/` record (legacy h5) or when auto-load fails, enter paths under `structure source`, or use `browse…`;
- **Fingerprint check**: auto-load compares recorded file sizes; if a file is missing or its size changed, the structure is not loaded automatically; the reason is shown and the paths are prefilled for confirmation.

The topology and trajectory should match the inputs that produced the h5. The 3D endpoint checks that the h5's global atom indices fit within the structure's atom count and returns an alignment error otherwise; it does **not** verify atom order or chemical identity. Use the original topology/trajectory from the run, not another structure with the same atom count.

### 3D Representation

- rendered with the bundled Mol\*;
- the protein backbone is shown as a cartoon background, ligands/ions as sticks;
- the groups participating in the interaction are emphasized as **residue-level sticks**, not atom-pair dashed lines;
- dashed lines connect **group geometric centers** (a water bridge with three groups draws two segments) and show the pair label/distance;
- bulk background water is not drawn; only groups involved in the interaction are emphasized, and a bridging water in a water bridge appears as one of those groups;
- the `existence` vector bar shows per-frame existence and, for π-stacking pairs, P/T coloring; use the mouse or the left/right arrow keys to change frames.
- 3D playback, speed, and screenshots use Mol\*'s native controls/panels (the viewport and the right-hand Controls); this page adds no custom buttons.

### Frame Switching and Page Navigation

- switching frames within one structure only updates the trajectory's current frame and the measurement lines; it **does not rebuild the representation or reset the camera**;
- `previous pair` / `next pair`, matrix clicks, and aggregate-table links use pjax within the same structure: the existing Mol\* instance and trajectory are reused, and only the residue sticks, measurement lines, curves, and tables are updated; changing pairs refocuses the camera;
- if the target pair belongs to a different structure, or no structure has been selected, the structure is loaded again according to its source;
- the pair page also provides summary, groups (residue/atom/force-field type/charge), metric curves, and a per-frame table; very long trajectories bucket-aggregate the curves, while the per-frame table keeps exact values.

## Residue Hot-Spot Page

Open `/residues` from `hot spots` on the overview page or `top residues` on a type page:

- dataset-level aggregation covers every type currently loaded from that source; type-level aggregation covers one type;
- each residue is summarized by occupancy, active frames, number of pairs, number of partners, types involved, and per-type fractions;
- the bar chart is segmented by molecule (the h5 `molecule` field), colored by each residue's dominant interaction type;
- search, sorting, and an include-water toggle (bridging water is excluded by default) are available;
- `CSV` downloads the current filtered result.
- a type chip links to `/type/<type>?search=<residue>`; when the page is already filtered by type, the residue label links to that page too. If several h5 files of the same type exist in one dataset and no unique mapping is possible, the chip degrades to plain text instead of linking to a partial data page.

Residue identity is taken directly from the h5 `residue_id` / `residue_name`; no PDB remapping is performed.

## Launching a Calculation from the Web UI

The `/run` form is equivalent to running `dii run` on the server:

- topology / trajectory / output: server-side paths, selectable with `browse…`;
- force field: `amber` / `gromos` / `charmm` / `opls`;
- strategy: `two_pass` / `per_frame` / `per_tuple`;
- interactions: eight checkboxes, all selected by default; at least one is required;
- advanced: `select` (one MDAnalysis selection expression per line), `pairing` (`any` / `between`), and `mark redundant`;
- the page previews the equivalent `dii run` command live.

After submission the job runs in the background and the job page:

- polls log increments every 800 ms;
- shows status, elapsed time, the equivalent command, and the log tail;
- offers `cancel` while running; cancellation terminates the process and kills it after a grace period if needed;
- lists the `*.h5` files in the output directory when finished; **you must click `open results` to load that output directory as the current data source** — it is not loaded automatically;
- provides the full log as a download (preferring the output directory's `dii-run.log`, falling back to the in-process log when the file is absent; same format as the CLI).
- provides `reuse parameters` once the job ends (`/run?job=<id>`), equivalent to prefilling the `/run` form with that job's parameters; it is visible after completion, failure, or cancellation, and hidden while the job is running.

Only one job may run at a time; the five most recent jobs are kept in process memory and are lost on restart. The form provides no file uploads; every path is confined by `--root` (or the default scope described above when it is unset).

## Water Chain Page

Open the page via `+ water chain` in the sidebar or the `/water-chain` URL. It computes the shortest water chain between two atom selections per frame and writes a standalone `water_chain.h5`; it is **not an interaction h5** and never appears as a type card on the overview page.

> Water chains are a feature of the separate `dii water-chain` subcommand, not one of the 8 interaction types from `dii run`. Scientific semantics and selection caveats are in [Water-Chain Analysis](water_chain.md).

### Inputs and Endpoint Mode

- **topology / trajectory**: server-side paths, selectable with `browse…`.
- **from / to selection**: MDAnalysis selection strings for the start and end points; `pick from 3D` / `pick to 3D` generate selections by picking residues in the structure view. Endpoints are **atom-level**: a whole-residue selection also pulls in backbone N/O and may route the chain through the backbone.
- **max waters** (default 8), **start**, **stop** (exclusive), and **step** (the CLI `--stride`).
- **Endpoint mode is fixed to `hbond`**: endpoint attachment and water–water edges use H···O ≤ 2.5 Å and D–H···O ≥ 120° (endpoint acceptors may also be N/O/S under the same distance/angle thresholds); the page does not expose `contact`. To reproduce Web results from the CLI, pass `--endpoint-mode hbond` (the CLI defaults to `contact`; see the [Command Reference](command.md)).

### Background Job and Output Directory

- Submitting creates a background job; the page polls progress every 500 ms (`done / total` frames), and `cancel` is available while running.
- The task id is written to the URL as `?task=`; refreshing the page or returning from history restores polling/results without recomputation.
- **Output directory left blank**: results go to a server temporary directory, and the page offers `download water_chain.h5`.
- **Output directory filled**: results are written to exactly `<dir>/water_chain.h5` — a **fixed filename with overwrite of an existing file** (atomic replace); the page shows `saved to ...` and still offers the download.

### Result Views

- **summary**: frame count, mean waters, occupancy, disconnected fraction, truncated fraction, truncated frames, and a mini `waters histogram` (frame counts for water numbers 0..max waters).
- **frames table**: frame, time (ps), n_waters, connected, shortest paths, path, max waters exceeded, paths capped; at most the first 200 frames are shown, with a note below the table when there are more.
- **waters per frame**: a Plotly line/scatter chart of per-frame `n_waters` (`-1` is plotted as-is, helping locate disconnected frames).
- **conserved waters**: participation table over the **canonical path** (water / frames / fraction / max run), sorted by fraction and frames, top 20; waters from other equally short paths are not counted.
- **existence bar**: the per-frame bar below the 3D area highlights frames that are `connected` and not truncated by the cap; click a bar or use the left/right arrow keys to change frames.

### 3D Water Chain

- Rendered with the bundled Mol\*; **playback, speed, screenshots, and frame changes use Mol\*'s native trajectory controls/panels** — the page adds no custom playback buttons.
- Endpoint residues are emphasized as sticks, and the current frame's canonical-path waters are emphasized one by one; `n_waters=0` frames show only the endpoints, with no water spheres.
- The `canonical path` / `all shortest` toggle:
  - canonical: lines are drawn between waters in `W1 → … → Wn` order;
  - all shortest: shows the union of water nodes over all equally short shortest paths in the current frame (deduplicated), with **no ordered lines** (a union does not define a unique order). When an older h5 lacks `path_union_*`, this mode falls back to the canonical path's water set.
- **PBC display overlay**: 3D builds a display-only overlay of "endpoints + current-frame path/union waters", unwrapping waters by MIC to the nearest image of the endpoints or of the previous water so a chain crossing a periodic boundary looks continuous. This unwrapping is **display-level only**: it does not change the residue ids stored in the h5 or any statistic, and the endpoint coordinates themselves are not unwrapped.
- Each frame's overlay is generated on demand by the server; changing frames or modes triggers a new request.

### Loading an Existing water_chain.h5

The header button `load water_chain.h5` opens an existing water-chain h5 **without recomputing the trajectory**:

- topology and trajectory are restored from the h5 `run/` record (`run/topology` and `run/trajectory` must exist and be readable), and the per-frame table, conserved waters, and 3D are rendered;
- a missing `run/` record or unreadable paths produce a friendly error;
- the file picker supports h5: the server-side browser filters with `kind=h5`, and the native picker offers the `*.h5` filter (plus All files).

> The main `+ load` targets interaction h5; `water_chain.h5` is not an interaction format and is skipped. Use this page's `load water_chain.h5` button instead.

## Security Boundaries

- binds to `127.0.0.1` by default and is not exposed externally;
- non-loopback bindings auto-generate a token; the token is validated from the query once and then stored in an HttpOnly cookie;
- a Host-header allowlist reduces DNS-rebinding risk, and responses carry common security headers;
- two CSP variants are served per page: normal pages use `script-src 'self' 'unsafe-inline'` and `connect-src 'self'`; 3D pages additionally allow `'unsafe-eval'` (Mol\* needs `new Function`) and relax `connect-src` to `'self' data:` (WASM loads through data: URLs). Both variants set `img-src 'self' data: blob:` (Plotly's PNG export loads SVG through a blob URL).
- `--root` confines browsing, data sources, structures, and calculation paths; directory browsing skips hidden directories and rejects symlinks that resolve outside the boundary;
- there are no endpoints for uploading, deleting, or modifying h5 files; a Web-launched calculation only writes new results into the specified output directory;
- the server-side file browser lists directories and `*.h5` files only (structure selection lists supported topology/trajectory suffixes), with a per-request entry limit.

## The `run/` Provenance Group in h5

`dii run` in 0.3.0 writes an optional top-level `run/` group recording topology/trajectory/output, force field, strategy, select/pairing, `--mark-redundant`, creation time, `dii` version, working directory, and the equivalent argv; `run/inputs` separately stores size/mtime fingerprints of the input files.

The group is optional: an older h5 without it reads exactly as before through `load_interactions` and `dii export`, and `format_version` remains `1.0`. The type page uses it for provenance, and the pair page's 3D area uses it for auto-load. See {doc}`/reference/data_format` for the full field list and compatibility notes.

## Known Limitations

- **3D is residue-level**: interacting residues are emphasized as sticks with lines between group centers; there are no atom-pair dashed lines or per-atom contact geometry;
- **Background water is not drawn**: only groups participating in the current interaction are shown; a bridging water in a water bridge is an interacting group and does appear;
- **The matrix row cap does not reduce server-side work**: the `rows` cap (default 200; choices 100/200/500/1000/all) only reduces the payload and front-end rendering; the server still filters and sorts every pair row before slicing. True server-side row pagination or virtual scrolling is not implemented yet;
- **Web exports are built in memory in full**: the pair CSV and the type xvg/xpm zip are assembled completely inside the request thread before being returned, with no streaming; a single export is capped at 20 million pair-frames (`n_pairs × n_frames`; the pair CSV is additionally checked against `n_frames × (numeric metrics + 3)`), larger requests return 413, and exactly the cap is allowed; interaction-type/metric names inside the zip are sanitized, and a metric name that collides with `count` / `existence` / `summary` / `type` gets a `metric_` prefix (e.g. `pi_stacking_metric_count.xvg`). A very large system can still consume a lot of memory or hold the request thread for a long time;
- **CSV formula-injection guard**: Web-downloaded CSVs (pair, aggregate table, hotspots, and the type summary) prefix a `'` to string cells starting with `=`, `+`, `-`, `@`, tab, or CR; numbers are unchanged;
- **3D loading depends on server files**: topology/trajectory must be readable by the Web process and inside the root; auto-load requires a `run/` record and unchanged file sizes; the alignment check validates only the atom-index range, not atom order or chemical identity;
- **3D first-load size**: entering the 3D view of any pair downloads the full topology (size grows with the number of atoms; the mmCIF for the Amber test system in this repository is 9.6 MB) and the trajectory file (43.7 MB for the same system); there is no cross-session persistent cache yet, so a page refresh downloads them again;
- **Single-user, in-process state**: data sources, jobs, and the recent-job list are not persisted to a database; there is no isolation between users sharing one server;
- **h5 data sources only**: the Web UI does not read xvg/xpm/csv directly and does not replace `dii export`.

## Next Steps

- Full command and option reference, see [Command Reference](command.md);
- h5 fields and the `run/` group, see {doc}`/reference/data_format`;
- Result file formats and statistics, see [Interpreting Results](result.md);
- Installation and optional dependencies, see [Installation and Environment Setup](install.md).
