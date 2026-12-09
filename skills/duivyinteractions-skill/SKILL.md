---
name: duivyinteractions-skill
description: 操作 DuIvyInteractions（dii）命令行与 Web 工具：对 GROMACS tpr+xtc 轨迹运行分子相互作用检测（氢键、π-π 堆积、盐桥、疏水、卤键、金属配位、水桥、π-阳离子共 8 类），将 h5 结果导出为 xvg/xpm/csv，或用 `dii web` 在浏览器中查看 h5（总览/矩阵/单对 3D/残基热点/发起 run）。当用户要求运行 dii、做分子相互作用分析、处理 MD 轨迹的相互作用，或导出/查看 .h5 相互作用结果时使用本技能。即使用户没有明确说出 "dii"，只要任务涉及 MD 轨迹中蛋白-配体/分子间相互作用（氢键、堆积、盐桥等）的检测、导出或可视化，也应主动使用本技能。
compatibility: Requires Python 3.9+ with numpy / MDAnalysis / h5py / scipy / DuIvyTools; installs via pip install duivyinteractions; Web UI additionally requires the `[viz]` extra
---

# DuIvyInteractions（dii）操作指南

DuIvyInteractions（命令 `dii`）是分子动力学（MD）相互作用分析工具：直接读 GROMACS tpr 中的力场原子类型确定性识别化学基团，逐帧检测相互作用，结果存 h5，可导出 xvg/xpm/csv，也可用 `dii web` 本地浏览。本技能说明如何正确使用 `dii run`（检测）、`dii export`（导出）、`dii web`（查看）以及常见坑。具体参数细节以 `dii run --help` / `dii export --help` / `dii web --help` 为准，本技能只讲要点。

## 环境

- `dii` 是已安装的命令行工具：PyPI 安装 `pip install duivyinteractions`，或源码目录 `pip install -e .`
- 两种调用方式等价：
  - `dii ...`（CLI 入口）
  - `python -m DuIvyInteractions.DII ...`（入口不可用时兜底）
- 依赖：Python >= 3.9，numpy / MDAnalysis / h5py / scipy / DuIvyTools；dii 直接读 tpr 二进制（MDAnalysis），无需 GROMACS / gmx dump
- Web 额外依赖：`pip install "duivyinteractions[viz]"`（FastAPI / Uvicorn / Jinja2 / httpx）；只跑 CLI 不需要
- 动手前先确认可用：`dii --help`；需要完整参数时让 agent 自己跑 `dii run --help` / `dii export --help` / `dii web --help`

## 快速开始示例

**输入/输出对示例：**

> **输入**：用户提供 `md.tpr` 和 `md.xtc`，要求"分析这个体系里有哪些氢键和盐桥"
> **输出**：
> 1. `dii run -t md.tpr -f md.xtc -o out/ --ff amber --interactions hydrogen_bond,salt_bridge`
> 2. 确认 `out/hydrogen_bond.h5`、`out/salt_bridge.h5` 生成
> 3. `dii export -i out/salt_bridge.h5 -o out_export/`
> 4. 向用户汇报 `out_export/salt_bridge_summary.csv` 中 occupancy 最高的前几对

> **输入**：用户提供轨迹，要求"只看分子 A 与 B 之间（界面）的相互作用"
> **输出**：
> 1. `dii run -t md.tpr -f md.xtc -o out/ --ff amber --select "segid A" --select "segid B" --pairing between`
> 2. 说明：`--select` 各定义一侧原子集合（MDAnalysis 语法），`--pairing between` 只保留跨侧对（界面分析）
> 3. 单 select（如 `--select "segid A"`）为分子内分析；`--select "byres around 6 (resname LIG)"` 限定口袋残基

> **输入**：用户已有 `out/*.h5`，要求"在网页里看看结果/3D"
> **输出**：
> 1. `pip install "duivyinteractions[viz]"`（若未装 Web 依赖）
> 2. `dii web --port 8888 --root /path/to/data`（root 应覆盖 h5 及 topology/trajectory；本机可省略 root）
> 3. 浏览器打开 `http://127.0.0.1:8888`，从总览载入 h5；3D 需要 topology + trajectory，能自动读 h5 的 `run/` 记录时自动载入，否则在结构面板手动选择

## dii run —— 检测相互作用

```
dii run -t <topology.tpr> -f <trajectory.xtc> -o <out_dir> --ff amber [选项]
```

- 必填：`-t/--tpr`、`-f/--xtc`、`-o/--output`、`--ff`（支持 `amber` / `gromos` / `charmm` / `opls` 四个取值，分别对应 Amber 全家族 + GAFF、GROMOS 53A6/54A7、CHARMM36/C36m、OPLS-AA/L 的类型映射）
- 可选：`--interactions`（逗号分隔，默认 all）；`--strategy`（`two_pass` 默认 / `per_frame` / `per_tuple`）；`--select`（MDAnalysis 选择串，可重复/多值，限定参与池）；`--pairing`（`any` 默认 / `between`，仅保留跨 select 对）；`--mark-redundant`（标记与 π-π 重叠的疏水对-帧，只标记不删除；只跑 hydrophobic 时自动补跑 pi_stacking；不支持 per_tuple）
- 8 种类型：`hydrogen_bond, pi_stacking, salt_bridge, hydrophobic, halogen_bond, metal_coordination, water_bridge, pi_cation`

要点：
- 每个类型输出独立 `<type>.h5` 到输出目录；输出目录还会落 `dii-run.log`（本次运行的 argv、cwd、版本、警告；Web 任务页可下载）
- 单个类型失败不中断其余，打印 `[WARN] <type> detection failed: <原因>`
- 策略：`two_pass` 默认且最快（KDTree 优化）；长轨迹（数万帧以上）优先 `two_pass`，避免 `per_frame` 预分配大矩阵；`per_tuple` 是旧参考实现，**不推荐使用**——已不维护、测试不跑，且 PBC、新水桥判据、`--mark-redundant` 均不支持，后续可能移除
- `--mark-redundant`：输出 `hydrophobic.h5` 的 `flags/redundant_pi_stacking` 与 CSV 的 `avg_redundant_pi_stacking` 列；xvg/xpm 不删数据；只跑 hydrophobic 时自动补跑 π-π（多一个 `pi_stacking.h5`）
- 先跑少量类型验证命令正确，再全量

## dii export —— 导出结果

```
dii export -i <result.h5> -o <export_dir>
```

- 一个 h5 可含多个 Interaction；同类型重复自动加 `_2` 序号
- 每个 Interaction 的产物：
  - `<type>_count.xvg`：每帧活跃相互作用数
  - `<type>_<metric>.xvg`：数值指标时间序列（字符串指标如 pistacking_type 跳过）
  - `<type>_existence.xpm`：存在性热力图
  - `<type>_summary.csv`：每对汇总（occupancy、均值/标准差；occupancy=0 或全 NaN 的对跳过）
  - π-stacking 额外 `<type>_type.xpm`（0=无、1=T 型、2=P 型）
- 终端打印概览：`Type / Pairs / Frames / Time range / Top 5 occupancies`

## dii web —— 本地查看结果（可选）

```
pip install "duivyinteractions[viz]"
dii web --port 8888 [--host 0.0.0.0] [--root <data_dir>] [--token <token>]
```

- 读取目录中的 `*.h5`，页面包括：总览（数据集/多来源）、类型页（pairs × frames 矩阵、聚合表、逐帧表、曲线、导出）、单对页（summary + 残基级 3D + 帧浏览）、残基热点页、run / job 页（可从网页发起 `dii run`）
- **3D 依赖 topology + trajectory**：两条路径都必须在 `--root` 内且 Web 进程可读；h5 有 `run/` 记录时可自动载入（文件缺失或大小变化会要求确认，不会静默加载）；没有记录时在结构面板手动选择
- **目录浏览器**：`browse…` 打开服务端目录弹窗；`use this folder` 以弹窗顶部路径输入框为准，初始路径取 `--root`（未设时当前目录）；目录列表失败时仍可用当前路径
- **安全/范围**：默认只监听 127.0.0.1；绑定非回环时会自动生成 token（也可 `--token` 指定），但 token 走明文 HTTP，公网访问请用 SSH 隧道/HTTPS 反代；`--root` 限制可浏览/可读路径
- **单用户、进程内状态**：数据源、任务、最近任务在内存中，重启即丢；没有多用户隔离/文件上传/持久化队列
- Web 也可下载结果：单对 CSV、曲线 PNG、类型 `xvg/xpm (zip)`、任务日志；下载失败时以浏览器返回内容为准
- 具体页面与限制见 `docs/guide/web.md`

## 能力边界（避免误用）

1. **`--select` 限定参与池**（`--pairing between` 做界面分析）：基团须**完整属于某一个 select**（全部原子被覆盖）才进入参与池；select 间原子重叠会报错，需用 `and not` 显式剔除；几何选择（`around`/`sphzone`/`point`/`prop`）按**第一帧坐标静态求值**；更复杂的自定义过滤回落 Python API 的 `tuple_filter` 参数（Pipeline 检测器的 `detect(..., tuple_filter=...)`，接受 `(Tuple[Group, ...]) -> bool` 函数）
2. **联合原子力场**（无显式 H，如 GROMOS）供体鉴定依赖显式 H 会受限——GROMOS 识别器已用结构判据补偿，但 GROMOS **配体**不支持（需 ATB 参数化）
3. **策略差异**：`--strategy per_frame` / `per_tuple` 用第一帧坐标做候选预筛（硬编码 cutoff），会遗漏"首帧相距远、后续帧才靠近"的相互作用；默认 `two_pass` 逐帧精确发现，无此问题。构象变化大的体系务必用默认 `two_pass`

## 常见错误与处理

| 现象 | 原因 | 处理 |
|---|---|---|
| `cannot read h5 file: <path>` | h5 损坏或路径不存在 | 检查路径；重新 `dii run` |
| `no interaction results in h5: <path>` | h5 为空（0 个 Interaction） | 确认 run 是否成功产出 |
| `unknown interaction type: '<name>'` | 类型名拼错 | 用 8 类之一 |
| `unknown force field: '<name>'` | `--ff` 传了 4 力场之外的值 | 改用 `--ff amber` / `gromos` / `charmm` / `opls` 之一 |
| `error: select 语法错误: ...` | `--select` 选择串语法错误 | 用 MDAnalysis 选择语法（如 `segid X`、`resname LIG`） |
| `error: select #N 与 select #M 原子重叠` | 两个 select 选中同一批原子 | 用 `and not` 从其中一侧显式剔除重叠原子 |
| `error: --pairing between 需要至少 2 个 --select` | `between` 只给了 0/1 个 select | 至少给 2 个 `--select` |
| `'all' cannot be mixed with other types` | `all` 与具体类型混用 | 要么只用 `all`，要么只列具体类型 |
| `[skip] <type>: nothing to export` | 该类型 0 对或 0 帧 | 正常提示，跳过导出 |
| `[WARN] <type> detection failed: ...` | 该类型检测异常 | 看错误原因；其余类型不受影响 |
| `ModuleNotFoundError: fastapi/uvicorn` | 只装了基础包，没装 Web 依赖 | `pip install "duivyinteractions[viz]"` |
| Web 打不开 / 3D 一直空 | 没有载入 h5、或 3D 缺 topology/trajectory | 先载入 h5；在结构面板手动选拓扑/轨迹，或让 h5 的 `run/` 记录指向可读文件 |
| `structure path outside root` | 结构文件不在 `--root` 内 | 调大/调整 `--root`，或把文件放进 root |
| 非本机访问要求 token | `--host` 不是回环地址 | 用启动时打印的 token，或显式 `--token`；建议 SSH 隧道 |

## 工作流建议

1. 先用少量类型/小轨迹验证可跑通，再全量
2. run 完成后用 `dii export` 出可视化产物，或用 `dii web` 交互查看
3. 分析 `_summary.csv` 按 occupancy 排序，找高占位相互作用对
4. 需要看图时用 DuIvyTools：`dit xvg_show -f <file>.xvg`、`dit xpm_show -f <file>.xpm`
