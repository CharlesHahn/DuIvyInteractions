# DuIvyInteraction

基于 MD 拓扑力场参数的分子间相互作用判定工具。

## 解决什么问题

现有工具（PLIP / ProLIF）分析 MD 轨迹时，通过 OpenBabel / RDKit 从坐标重建化学信息（键序、芳香性、加氢），丢弃了 MD 力场拓扑中原有的化学语义。这导致：

- 对 trjconv 导出的 PDB（无 CONECT / 键序）芳香性判定失败
- 每帧重复推断，效率低
- 推断结果与力场参数不自洽

## 核心思路

**直接从 GROMACS tpr 拓扑中读取力场原子类型**，确定性识别化学基团，与模拟力场完全自洽。

力场原子类型（如 GAFF 的 `ca` = 芳香碳、`na` = 吡咯氮）是参数化时由 antechamber / sobtop 做出的化学判决的留存记录。直接读取 = 零损失、零歧义，不需要从坐标反推。

## 工具优势

- **确定性**：基团鉴定基于力场原子类型，不依赖几何推断
- **与力场自洽**：结果与模拟使用的力场参数同源
- **全原子显式 H**：H 键供体（D–H 键）、水桥（SOL 残基）、金属（元素+电荷）全部零推断
- **Amber 全家族兼容**：已验证 amber03/94/96/99/99sb/99sb-ildn/GS/14sb + GAFF，类型映射零冲突
- **支持 8 种相互作用类型**：氢键、π-π 堆积、盐桥、π-阳离子、卤键、疏水、金属配位、水桥
- **水链分析（独立子命令）**：`dii water-chain` 逐帧求两端原子选择之间的最短水链，输出独立的 `water_chain.h5`；它**不是第 9 类 interaction**，`dii run` 仍只检测上述 8 类

## 依赖

- Python >= 3.9
- NumPy >= 1.20
- SciPy >= 1.7
- MDAnalysis >= 2.0
- h5py >= 3.0
- DuIvyTools >= 0.6.0
- GROMACS（`gmx dump`，用于文本格式 tpr 解析）
- Web UI 可选依赖（`[viz]`）：FastAPI >= 0.100、Uvicorn >= 0.20、Jinja2 >= 3.0、httpx >= 0.24

## 安装

```bash
pip install duivyinteractions
```

## 项目状态

- **基团鉴定**：4 个力场识别器（amber / gromos / charmm / opls）
- **相互作用检测**：8 类相互作用；现行策略 `two_pass`（默认）/ `per_frame`，支持 PBC（MIC）、`--select/--pairing` 与 `--mark-redundant`
- **水链分析**：独立子命令 `dii water-chain`（逐帧最短水链 → 独立 `water_chain.h5`）；Web `/water-chain` 页面支持后台任务、逐帧表、conserved waters、长度直方图与 3D 水链
- **结果输出**：HDF5（format 1.0，含可选 `flags/` 标记组与顶层 `run/` 溯源组）、xvg / xpm / CSV 导出
- **Web UI（0.3.0）**：浏览、单对 3D、残基热点，并可从 Web 发起 `dii run`
- **待定与限制**：`per_tuple` 策略处于待定状态（可能被舍弃）；GROMOS 配体不支持，详见 `docs/reference/limitations.md`

## 使用

```bash
# 运行相互作用检测并保存 h5（--ff 必选，可选 amber/gromos/charmm/opls）
dii run -t md.tpr -f md.xtc -o out/ --ff amber
# 输出目录会追加 dii-run.log（时间/命令/输出；失败也记录）
# 可选参数：
#   --interactions hydrogen_bond,pi_stacking   只检测部分类型（默认 all=8类）
#   --strategy two_pass|per_frame|per_tuple    检测策略（默认 two_pass）
#   --mark-redundant                           标记与 π-π 重叠的疏水对-帧（只标记不删除）

# 只检测两个 select 之间的界面（--select 可重复/多值，--pairing 取 between）
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
    --select "segid seg_0_RBD_pro" "segid seg_2_KRAS_pro" --pairing between

# 导出 h5 结果为 xvg/xpm/csv 并打印概览（支持多 Interaction h5）
dii export -i out/salt_bridge.h5 -o out_export/

# 计算两端原子选择之间的最短水链（独立子命令，不是第 9 类 interaction）
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"
# 与 Web 页面一致的端点判据（氢键）：--endpoint-mode hbond

# 启动 Web UI（可选 --host / --root / --token）
dii web --port 8888
```

支持的 8 种相互作用类型：氢键、π-π 堆积、盐桥、π-阳离子、卤键、疏水、金属配位、水桥。

在 Python 中调用：

```python
from DuIvyInteractions.pipeline import Pipeline

# 配置：力场 + 策略
pipeline = Pipeline(ff="amber", strategy="two_pass")
pipeline.run("md.tpr", "md.xtc", "out/", interactions=None)  # None=全部8类
```

## 水链分析（water chain）

`dii water-chain` 是**独立子命令**，不是第 9 类 interaction：`dii run` 仍然只检测上述 8 类相互作用，水链结果写入独立的 `water_chain.h5`，不写入 `<output>/<type>.h5`。

```bash
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" \
    --max-waters 8 --endpoint-mode hbond
```

- 逐帧求两端原子选择之间的一条最短水链；`W1`/`Wn` 必须与端点形成氢键（`hbond`）或接触（`contact`），中间水只需满足水–水氢键边。
- `--max-waters` 默认 8；`--endpoint-mode contact|hbond`，**CLI 默认 `contact`**；Web 页面固定使用 `hbond`（H···O ≤ 2.5 Å、D–H···O ≥ 120°）。要用 CLI 复现 Web 结果，需显式 `--endpoint-mode hbond`。
- `n_waters=0` 表示端点直接接触/直接氢键、无桥接水；`-1` 表示未找到；`max_waters_exceeded` 表示水图连通但最短路径超过上限，需与真正断开区分。
- 输出 h5 是独立格式（顶层 `kind=water_chain`、`format_version=1.0`，含 `query/`、`frames/`、`summary/`、`participation/` 与可选 `run/`），**不是 interaction h5**，不写坐标或原子索引。

Web 侧从 `/water-chain` 页面发起后台任务（进度、取消、`?task=` URL 恢复）：输出目录留空时生成临时文件并提供下载，填写时固定写 `<目录>/water_chain.h5`（覆盖旧文件）。标题栏的 `load water_chain.h5` 可直接载入已有 h5（不重算，要求 h5 内有 `run/topology` 与 `run/trajectory`）；3D 支持 Mol\* 原生轨迹控件、canonical/all-shortest 切换与 PBC 显示展开。完整说明见 `docs/guide/water_chain.md`。

## Web UI

```bash
pip install "duivyinteractions[viz]"
dii web --port 8888          # 可选 --host / --root / --token
```

启动本地 Web 界面（默认 `127.0.0.1:8888`，端口占用时顺延，自动打开浏览器）：用 `+ load` 载入 **interaction h5** 文件或输出目录，即可查看类型总览、pairs × frames 矩阵、逐帧明细、残基热点与单对 3D 结构；也可从 `+ run` 在后台发起 `dii run`。`/water-chain` 页面可后台计算水链，并用标题栏的 `load water_chain.h5` 载入已有水链 h5（不重算）；`+ load` 面向 interaction h5，不用于 `water_chain.h5`。默认只监听本机、不提供文件上传。详见 `docs/guide/web.md`。

## 文档

- 在线文档：https://duivyinteractions.readthedocs.io/
- 中文源：`docs/`；English：`docs_en/`
- 水链分析：`docs/guide/water_chain.md`
- 历史设计文档与论证归档：`doc/`（用于溯源，不作为当前行为规范）

---

# DuIvyInteraction (English)

Molecular interaction detection tool based on MD topology force-field parameters.

## Problem Statement

Existing tools (PLIP / ProLIF) analyze MD trajectories by reconstructing chemistry (bond orders, aromaticity, protonation) from coordinates via OpenBabel / RDKit, discarding the chemical semantics already present in the MD force-field topology. This leads to:

- Failed aromaticity detection on PDB files exported by `trjconv` (no CONECT / bond orders)
- Repeated per-frame inference, inefficient
- Results inconsistent with the force-field parameters

## Core Idea

**Read force-field atom types directly from the GROMACS tpr topology** to identify chemical groups deterministically, fully consistent with the simulation force field.

Force-field atom types (e.g., GAFF `ca` = aromatic carbon, `na` = pyrrole nitrogen) are the retained record of chemical decisions made during parameterization by antechamber / sobtop. Reading them directly means zero loss, zero ambiguity, and no need to reverse-engineer chemistry from coordinates.

## Advantages

- **Deterministic**: group identification relies on force-field atom types, not geometric inference
- **Consistent with the force field**: results share the same origin as the parameters used in the simulation
- **All-atom explicit H**: H-bond donors (D–H bonds), water bridges (SOL residues), and metals (element + charge) all require zero inference
- **Full Amber family support**: validated against amber03/94/96/99/99sb/99sb-ildn/GS/14sb + GAFF, zero type-mapping conflicts
- **8 interaction types**: hydrogen bond, π-π stacking, salt bridge, π-cation, halogen bond, hydrophobic, metal coordination, water bridge
- **Water-chain analysis (separate subcommand)**: `dii water-chain` computes the shortest water chain between two atom selections per frame and writes a standalone `water_chain.h5`; it is **not a ninth interaction type** — `dii run` still detects only the 8 types above

## Dependencies

- Python >= 3.9
- NumPy >= 1.20
- SciPy >= 1.7
- MDAnalysis >= 2.0
- h5py >= 3.0
- DuIvyTools >= 0.6.0
- GROMACS (`gmx dump`, for text-format tpr parsing)
- Optional Web UI dependencies (`[viz]`): FastAPI >= 0.100, Uvicorn >= 0.20, Jinja2 >= 3.0, httpx >= 0.24

## Installation

```bash
pip install duivyinteractions
```

## Project Status

- **Group identification**: 4 force-field identifiers (amber / gromos / charmm / opls)
- **Interaction detection**: 8 interaction types; current strategies `two_pass` (default) / `per_frame`, with PBC (MIC), `--select/--pairing`, and `--mark-redundant`
- **Water-chain analysis**: separate subcommand `dii water-chain` (per-frame shortest water chain → standalone `water_chain.h5`); the Web `/water-chain` page supports background jobs, a per-frame table, conserved waters, a length histogram, and 3D water chains
- **Output**: HDF5 (format 1.0, with an optional `flags/` group and a top-level `run/` provenance group), xvg / xpm / CSV export
- **Web UI (0.3.0)**: browsing, per-pair 3D, residue hotspots, and launching `dii run` from the browser
- **Pending and limitations**: the `per_tuple` strategy is pending (may be dropped); GROMOS ligands are unsupported; see `docs_en/reference/limitations.md`

## Usage

```bash
# run interaction detection and save h5 (--ff required: amber/gromos/charmm/opls)
dii run -t md.tpr -f md.xtc -o out/ --ff amber
# the output directory also receives dii-run.log (header + stdout/stderr; failures included)
# optional arguments:
#   --interactions hydrogen_bond,pi_stacking    detect only selected types (default all=8)
#   --strategy two_pass|per_frame|per_tuple     detection strategy (default two_pass)
#   --mark-redundant                           mark hydrophobic pair-frames overlapping π-π (mark only, not remove)

# detect only the interface between two selects (--select repeatable/multi-value; --pairing between)
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
    --select "segid seg_0_RBD_pro" "segid seg_2_KRAS_pro" --pairing between

# export h5 results to xvg/xpm/csv and print overview (supports multi-Interaction h5)
dii export -i out/salt_bridge.h5 -o out_export/

# compute the shortest water chain between two atom selections
# (separate subcommand, not a ninth interaction type)
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"
# to reproduce the Web page's endpoint criterion (H-bond):
#   --endpoint-mode hbond

# launch the Web UI (optional --host / --root / --token)
dii web --port 8888
```

The 8 supported interaction types: hydrogen bond, π-π stacking, salt bridge, π-cation, halogen bond, hydrophobic, metal coordination, water bridge.

Usage in Python:

```python
from DuIvyInteractions.pipeline import Pipeline

# configuration: force field + strategy
pipeline = Pipeline(ff="amber", strategy="two_pass")
pipeline.run("md.tpr", "md.xtc", "out/", interactions=None)  # None = all 8 types
```

## Water Chain

`dii water-chain` is a **separate subcommand**, not a ninth interaction type: `dii run` still detects only the 8 types above, and water-chain results go to a standalone `water_chain.h5` rather than `<output>/<type>.h5`.

```bash
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" \
    --max-waters 8 --endpoint-mode hbond
```

- For each frame it finds one shortest water chain between the two atom selections; `W1`/`Wn` must form a hydrogen bond (`hbond`) or contact (`contact`) with the endpoints, while intermediate waters only need water–water hydrogen-bond edges.
- `--max-waters` defaults to 8; `--endpoint-mode contact|hbond`, with **`contact` as the CLI default**. The Web page is fixed to `hbond` (H···O ≤ 2.5 Å, D–H···O ≥ 120°); to reproduce Web results from the CLI, pass `--endpoint-mode hbond` explicitly.
- `n_waters=0` means the endpoints interact directly (contact or H-bond) with no bridging water; `-1` means not found; `max_waters_exceeded` means the water graph is connected but the shortest path exceeds the cap — distinguish this from a true disconnection.
- The output is a standalone format (top-level `kind=water_chain`, `format_version=1.0`, with `query/`, `frames/`, `summary/`, `participation/`, and an optional `run/` group), **not an interaction h5**; it stores no coordinates or atom indices.

On the Web side, the `/water-chain` page launches background jobs (progress, cancel, `?task=` URL restore): leaving the output directory blank produces a temporary file plus a download, while filling it writes exactly `<dir>/water_chain.h5` (overwriting an existing file). The header button `load water_chain.h5` loads an existing h5 without recomputation (it requires `run/topology` and `run/trajectory` in the h5); 3D offers Mol\* native trajectory controls, canonical/all-shortest switching, and PBC display expansion. See `docs_en/guide/water_chain.md` for details.

## Web UI

```bash
pip install "duivyinteractions[viz]"
dii web --port 8888          # optional --host / --root / --token
```

Starts the local Web UI (default `127.0.0.1:8888`, port advances if occupied, opens the browser): use `+ load` to open **interaction h5** files or an output directory and inspect the type overview, pairs × frames matrix, per-frame details, residue hotspots, and per-pair 3D structures; `+ run` can launch `dii run` in the background. The `/water-chain` page runs water-chain analysis in the background and its header button `load water_chain.h5` opens an existing water-chain h5 without recomputation; `+ load` targets interaction h5 and is not used for `water_chain.h5`. It listens on loopback by default and provides no file uploads. See `docs_en/guide/web.md`.

## Documentation

- Online documentation: https://duivyinteractions.readthedocs.io/
- Chinese source: `docs/`; English: `docs_en/`
- Water-chain guide: `docs_en/guide/water_chain.md`
- Historical design documents and rationale archive: `doc/` (for provenance, not the current behavioral specification)
