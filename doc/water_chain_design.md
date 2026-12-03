# 水链分析（`dii water-chain`）设计

## 问题定义

给定同一个 MD 拓扑/轨迹上的两个端点选择（from/to），逐帧寻找从 from 到 to 的
**最短水桥链**。链中的节点是水分子，边是两个水分子之间的氢键（供体水 H···受体水 O）。
端点可以通过接触（水 O 距端点原子 ≤ 4.0 Å）或氢键连接到链。

输出独立文件 `water_chain.h5`，**只记录 0-based 全局残基编号**；不保存坐标、不保存
任何 O/H 原子索引、不保存 atom index。

## 语义

- `n_waters = -1`：在给定 `max_waters` 内没有找到水链；由 `max_waters_exceeded` 区分：
  - `True`：端点之间**存在**更长水链，但超过 `max_waters`（截断）；
  - `False`：水图中真正不连通。
- `n_waters = 0`：端点直接接触（contact 模式）或直接形成氢键（hbond 模式），无需水。
- `n_waters >= 1`：最短路径上的水分子数（不含端点）。`n_waters=1` 时路径没有内部
  水–水边，`min_hbond_distance`/`mean_hbond_angle` 为 NaN。
- `path_water_residue_ids`：最短路径水分子按顺序的 `resindex`（MDAnalysis
  0-based 全局残基序号）；与项目 h5 的 `residue_id` 同为 0-based 口径。
- `n_shortest_paths`：最短水数的路径条数（BFS DP；上限 `MAX_PATH_COUNT`）。
  若发生截断，`n_shortest_paths_capped=True`（每帧），摘要
  `any_path_count_capped=True`，避免把上限值误读为精确计数。
- canonical path：BFS 相邻水按残基编号升序，起点/后继均取编号最小者；tie-break 固定为
  `lexicographic_residue_id`。

## 算法

1. 从拓扑中识别水残基（`resname` 白名单），每个水取一个 O 和全部显式 H；缺失显式 H 的水
   不构成节点，全部缺失则报错。
2. 端点：
   - `contact`：水 O 与端点任意原子距离 ≤ 4.0 Å；
   - `hbond`：水作为供体对端点受体原子形成 H 键，或端点供体 H 对水 O 形成 H 键。
     供体 H 的 parent 必须是 N/O/S/F（C–H 不计供体）；N 受体若带任何 H（N–H）
     排除，O/S 为受体；无元素/键信息时保守处理（无法判断就不计）。
3. 水–水图：
   - 供体水 H 与受体水 O 距离 **H···O ≤ 2.5 Å**（`--hbond-distance` 默认 2.5 Å，
     这是显式 H 判据，不是 O–O 3.5 Å）；
   - D–H···O 角度 ≥ 120°（`--hbond-angle` 默认 120°）；
   - 这是 **water_bridge 的单腿显式-H 阈值**，不是通用 `hydrogen_bond` 检测器的
     D–A 4.1 Å / 100° 判据；两种定义不混用，但均与 `doc/water_bridge_design.md`
     的显式-H 水桥单腿判据一致。
   - 距离/角度均按当前帧 PBC 最小镜像计算（`MDAnalysis.lib.distances`）。
4. 端点直接接触/氢键先判定，返回 0；否则对水图做 BFS，最短路径按水数计。
5. 沿 canonical path 计算边的 `min_hbond_distance` 与 `mean_hbond_angle`；
   路径为空（0/-1）或仅 1 个水（无内部水–水边）时为 NaN。
6. `max_waters` 必须是整数且 `0 <= max_waters <= MAX_WATERS_ALLOWED(1000)`；
   非整数/超界抛 `WaterChainError`（histogram 内存有界）。

## 帧范围

`--start`、`--stop`（exclusive）、`--stride`，默认全部帧、步长 1。`query/start,stop,stride`
保存**用户请求的原值**（`stop=None` 时为轨迹总帧数；不因 stride 未对齐而改写）。
`frames/frame` 保存实际采样轨迹帧号。

## h5 schema

```
attrs: format_version="1.0", kind="water_chain", created_at, dii_version
run/       # 复用项目 run/ 溯源：topology/trajectory/argv/cwd + inputs size/mtime
           # ff=""（水链计算不适用力场），strategy="water_chain"
query/
  attrs: from_selection,to_selection,endpoint_mode,hbond_distance,hbond_angle,
         max_waters,start,stop,stride,tie_break,algorithm_version
  datasets: from_residue_ids,to_residue_ids (int32)
frames/
  frame(int32), time(float64), n_waters(int32), connected(bool),
  n_shortest_paths(int32), n_shortest_paths_capped(bool),
  max_waters_exceeded(bool),
  path_offsets(int64,n_frames+1),
  path_water_residue_ids(int32,flat),
  path_min_hbond_distance(float32), path_mean_hbond_angle(float32)
summary/
  attrs: n_frames, occupancy, disconnected_fraction, mean_n_waters,
         any_path_count_capped, truncated_fraction, n_truncated
  dataset: n_waters_histogram(int64, length max_waters+1)
```

数值数据集使用 gzip；写文件采用同目录临时文件 + `os.replace` 原子替换。
`load_water_chain` 校验 `kind/format_version` 并返回 dataclass。

## 限制

- 仅处理显式全原子的水模型；已支持 SOL/HOH/WAT/TIP3/TIP3P/TIP4/TIP5/SPC/SPCE/OPC/
  H2O/OH2/HO4/HO5 等常见名，但**非标准水名仍可能漏检**，需要扩展
  `WATER_RESNAMES`。
- 水链只按水–水氢键连通，不描述连续水网络中的协同/分叉氢键细节。
- `max_waters` 截断后 `n_waters=-1` 且 `max_waters_exceeded=True`；摘要
  `truncated_fraction`/`n_truncated` 统计此类帧；`disconnected_fraction` 只统计真
  不连通。路径计数超过 `MAX_PATH_COUNT` 时计数封顶，并由
  `n_shortest_paths_capped` / `any_path_count_capped` 标记。
- **contact 模式是 4 Å 水 O–端点接触，不等于完整 water_bridge 判据**；单水链
  （n_waters=1）也不自动满足 water_bridge 的供体-受体双侧几何。审查实测中
  14/14 个 `n_waters=1` 案例并不满足 water_bridge 判据，因此水链结果不能直接
  当作“界面水桥”结论。
- bulk 水网络近乎全连通（Amber 测试体系最大连通分量约 99.85%），最短水链可能沿
  蛋白/界面表面绕行，属于拓扑最短链而非必然的物理界面水桥。
- 端点 hbond 模式依赖拓扑中的键信息以及元素字段；无 H/键信息时该端点可能无连接。
- 0-based 全局残基序号由 MDAnalysis `resindex` 定义；与 PDB residue 编号（`resid`）不同，
  需要时按 topology 的残基顺序映射。

## 实测校验（Amber KRAS-RBD，frame 0）

命令参数：`--from "resid 1" --to "resid 100" --start 0 --stop 1`（contact 模式，
H···O 2.5 Å / 120°）：

| 端点对 | max_waters | n_waters | max_waters_exceeded | occupancy |
|---|---:|---:|---|---:|
| resid 1 → 100 | 20 | 17 | False | 1.000 |
| resid 1 → 100 | 10 | -1 | True | 0.000 |
| resid 1 → 20 | 20 | 14 | False | 1.000 |

- 截断用例 summary：`truncated_fraction=1.0`、`disconnected_fraction=0.0`；
  证明 -1 未与真不连通混淆。
- 单帧耗时约 2.5 s。
- 导出 h5 中未出现坐标、atom index、O/H 原子索引字段。

## 性能优化（WATER-CHAIN-FAST）

优化仅改实现，不改判据、语义或输出字段：

- 水拓扑一次向量化预处理（`_universe_water_topology`），不再逐帧/逐残基 Python 循环；
- 端点 donor/acceptor 索引每帧只切片一次；contact 模式跳过键合遍历；
- `_water_graph` 向量化：`capped_distance` 候选 + 一次数组化 `calc_angles`，
  `np.unique`/编码去重 + CSR 邻接，避免逐边 `calc_angles`/`calc_bonds`；
- **边 metrics 延迟到 canonical path 确定后**，只计算路径上 ≤max_waters 条边；
- `_bfs_to` 限制到 `max_waters`；仅在无候选时用连通性 BFS 区分
  `max_waters_exceeded` 与真断链；
- contact 端点对少量端点原子使用向量化 MIC 距离，避免重复 KDTree。

Amber `md.tpr/md1ns.xtc`（37,021 水，contact，H···O 2.5 Å/120°，max_waters=20）实测：

| 端点 | 3 帧总耗时 | 每帧 | 路径 n（frame 0） |
|---|---:|---:|---:|
| resid 1→100 | 0.653 s | 0.218 s | 17 |
| resid 1→20 | 0.657 s | 0.219 s | 14 |
| ASP47→ASP190 | 0.639 s | 0.213 s | 12 |

- 优化前同机单帧 1.55–1.64 s；稳定态约 **7×**，低于 0.25 s/帧目标。
- 边数 frame 0：65,541；peak RSS 约 258.5 MB（优化前约 259.7 MB，基本持平）。
- 等价验证：优化前导出的 frame 0 h5 与优化后 `n_waters/path/n_shortest_paths/`
  `max_waters_exceeded/path_count_capped` 完全一致（resid 1→100、1→20 两组）；
  30 条合成/PBC/截断测试全绿。
