# 水链分析（water chain）

`dii water-chain` 逐帧计算两组原子选择之间的一条**最短水链**，并把结果写成独立的 `water_chain.h5`。它是**独立子命令，不是第 9 类 interaction**：`dii run` 仍然只检测[命令参考](command.md)中列出的 8 类相互作用，水链结果不写入 `<output>/<type>.h5`，也不参与 `dii export` 的单类型导出。

水链回答的是“两端之间是否有一条由水分子搭成的氢键通路、这条通路有几级水、哪些水反复出现”，而不是“某一对基团在某帧是否存在相互作用”。两套结果的数据结构、读取方式与 Web 页面都相互独立。

## 科学语义

### 水分子图与最短路径

把体系中的每个水分子视为图的一个节点，把满足水–水氢键判据的两个水分子连成一条**无向边**（供体→受体与受体→供体都写入邻接表）：

- 边判据：水供体 H 与水受体 O 的距离 ≤ `--hbond-distance`（默认 2.5 Å），且 D–H···O 角度 ≥ `--hbond-angle`（默认 120°）；
- 存在周期盒时，距离与角度都按最小镜像（MIC）计算，因此水链可以跨周期边界；
- 端点附着判据只施加在路径首尾的 `W1` / `Wn` 上（见下节）；**中间水不直接与端点判据挂钩**，只要求它们位于水–水氢键边上。

对每一帧，先在“端点直接相互作用”与“水图最短路径”之间做选择：

1. 若两端点原子本身已满足当前端点判据（直接接触或直接氢键），该帧记为 `n_waters=0`（无桥接水），不再搜索水图；
2. 否则找出所有与 `--from` 端点满足端点判据的水（source 集合）和所有与 `--to` 端点满足端点判据的水（sink 集合）；
3. 在 source 与 sink 之间做广度优先搜索，路径长度按**水分子节点数**计；`--max-waters` 是允许的最大节点数（默认 8，范围 0–1000）。

端点判据有两种，由 `--endpoint-mode` 选择：

| 模式 | CLI 默认 | 端点–水判据 | 端点–端点直接判据 |
|:-----|:-----|:-----|:-----|
| `contact` | ✅ | 水氧与任一选中端点原子的距离 ≤ 4.0 Å | 任一端点原子对距离 ≤ 4.0 Å |
| `hbond` | — | 水与端点形成氢键：水作供体（H···A ≤ 2.5 Å、D–H···A ≥ 120°）或水作受体（端点 D–H···O：H···O ≤ 2.5 Å、D–H···O ≥ 120°） | 两端点之间形成直接氢键（任一方向） |

`contact` 的 4.0 Å 是固定常量，不能用 `--hbond-distance` 调整；`--hbond-distance` / `--hbond-angle` 在两种模式下都控制**水–水边**，在 `hbond` 模式下还控制端点附着。`hbond` 模式的端点受体为 O/S 或无 H 的 N，供体需要拓扑中存在显式 H 与键信息；如果拓扑没有提供这些信息，可能找不到 source/sink。

### canonical path 与 all-shortest

同一帧可能存在多条等长最短路径。实现按 `lexicographic_residue_id`（残基全局索引的字典序）选出一条 **canonical path**：

- `frames/path_water_residue_ids` 存 canonical path；
- `frames/n_shortest_paths` 是等长最短路径的条数，上限 1,000,000；超过上限时 `path_count_capped=true`；
- 可选 `frames/path_union_*` 存所有等长最短路径上的水节点并集（去重、升序），供 3D 的 all-shortest 模式显示；
- `participation/` 与 Web 的 conserved waters **只统计 canonical path**，不统计 union。

`path_min_hbond_distance` 与 `path_mean_hbond_angle` 只统计路径内部相邻水–水边的指标（取所有满足条件的供体/受体配对）：前者为最小 H···O 距离，后者为平均 D–H···O 角度；路径水数 < 2（含 `n_waters=0`）时为 NaN。

### n_waters、截断与断开

| `n_waters` | `connected` | 含义 |
|:--|:--|:--|
| `0` | true | 两端点直接接触/直接氢键，**没有**桥接水 |
| `≥ 1` | true | 最短路径经过该数量的水 |
| `-1` | false | 当前判据下未找到路径 |

`n_waters=-1` 必须结合 `max_waters_exceeded` 解读：

- `max_waters_exceeded=true`：水图在**无深度限制**下仍能把 source 与 sink 连起来，只是最短路径超过 `--max-waters`。增大上限重跑即可，不能据此判断“断开”。
- `max_waters_exceeded=false`：当前判据下没有路径。可能是真正断开，也可能是端点选择根本没有供体/受体（source/sink 为空，尤其见于只选疏水侧链的 `hbond` 模式），或水图本身不含端点附着的水。

`occupancy` 统计所有 `connected=true` 的帧（包括 `n_waters=0` 的直接相互作用帧）；`disconnected_fraction` 只统计“未连通且未被上限截断”的帧；`truncated_fraction` 统计 `max_waters_exceeded=true` 的帧。三者之和为 1。

`--max-waters 0` 时只接受直接相互作用帧；若存在桥接路径，`n_waters=-1` 且 `max_waters_exceeded=true`。

## 端点选择注意

- **端点是原子级的**：`--from` / `--to` 是 MDAnalysis 选择串，选中的每个原子都参与端点判据，而不是“每个残基只取一个代表原子”。
- **整残基选择会包含主链 N/O**：`resid 1`、`byres around 6 (...)` 之类的选择会把主链供体/受体一起纳入，水链可能通过主链成链，得到比预期更短或方向不同的路径。若只关心侧链，请用原子级选择（如 `resid 1 and name NZ`、`resid 1 and name OD1 OD2`）。
- **只选疏水侧链且无供体/受体**：`hbond` 模式下不会有 source/sink，逐帧 `n_waters=-1`；这并不表示“空间上一定没有水”，而是当前端点判据找不到可附着的供体/受体。`contact` 模式只看重原子距离，通常仍能找到端点水。
- **选择只解析一次**：`universe.select_atoms()` 在载入时执行一次；`around` / `sphzone` / `point` / `prop` 等几何关键字按第一帧坐标静态求值，后续帧不随构象更新（与 `dii run --select` 的行为一致）。
- **两端选择不要求互斥**：若两端原子本身满足接触/氢键，会直接得到 `n_waters=0`；分析界面穿越时通常应让 `--from` 与 `--to` 分属不同侧。
- `hbond` 模式依赖显式 H 与键信息；联合原子力场、缺少键的拓扑或无水 H 的水模型可能无法形成端点氢键。`contact` 模式不要求显式 H。

## CLI 用法

```bash
dii water-chain -t TPR -f XTC -o WATER_CHAIN_H5 --from SELEXP --to SELEXP
                  [--max-waters N] [--endpoint-mode contact|hbond]
                  [--hbond-distance A] [--hbond-angle DEG]
                  [--start N] [--stop N] [--stride N]
```

- `-o` 是水链 h5 的**文件路径**，不是目录；父目录会自动创建。
- `--max-waters` 默认 8；`--endpoint-mode` 默认 `contact`；`--hbond-distance` 默认 2.5 Å；`--hbond-angle` 默认 120°。
- `--start` 默认 0，`--stop` 默认为轨迹末帧（开区间），`--stride` 默认 1；帧号是轨迹的绝对帧号。
- 完整参数表与退出码见[命令参考](command.md)。

### 示例

```bash
# contact 模式（CLI 默认）：端点原子 4.0 Å 内的水氧可作为 W1/Wn
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"

# 复现 Web 页面的端点判据（氢键，2.5 Å / 120°）
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" --endpoint-mode hbond

# 只关心侧链极性原子，避免主链 N/O 参与成链
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1 and name NZ" --to "resid 100 and name OD1 OD2" \
    --endpoint-mode hbond

# 采样部分帧：start=0、stop=500（开区间）、stride=10
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "protein and resid 10:20" --to "protein and resid 60:70" \
    --start 0 --stop 500 --stride 10
```

成功时终端打印一行摘要（帧数、occupancy、mean n_waters、输出路径）以及参与帧数最多的前 5 个水残基（`frames` / `fraction` / `max_run`）。选择为空、选择语法错误、帧范围非法、`max_waters` 越界等以 `error: ...` 友好退出。

## water_chain.h5 格式

水链 h5 使用**独立格式**，不是 interaction h5：顶层属性 `kind="water_chain"`、`format_version="1.0"`，没有 `n_interactions` 与 `interaction_<i>` 子组，**不写坐标、不写 atom index**，只保存残基编号与逐帧统计。顶层结构：

```
water_chain.h5/
├── attrs: kind="water_chain", format_version="1.0", created_at, dii_version
├── query/           # 选择串、端点模式、阈值、max_waters、帧范围、端点残基编号
├── frames/          # 逐帧 n_waters / connected / 路径 / 最短路径数 / 截断标记 / 路径指标
├── summary/         # 帧数、occupancy、断开/截断比例、n_waters 直方图
├── participation/   # canonical path 上的水残基参与统计
└── run/             # 可选：topology/trajectory/output/argv/select/... 溯源
```

完整字段、编码方式（`path_offsets` + `path_water_residue_ids`）、`summary` 统计口径与兼容性（旧 h5 缺 `participation/` 或 `path_union_*` 时从 `frames` 回退）见{doc}`/reference/data_format`。

读取示例：

```python
from DuIvyInteractions.io.water_chain import load_water_chain

result = load_water_chain("water_chain.h5")
print(result.summary.occupancy, result.summary.mean_n_waters)
for frame in result.frames[:3]:
    print(frame.frame, frame.n_waters, frame.path)
```

`dii export` 面向 interaction h5，不用于读取 `water_chain.h5`；Web 主界面的 `+ load` 也面向 interaction h5。水链 h5 请用 `/water-chain` 页面的 `load water_chain.h5` 按钮载入。

## Web 页面

### 入口与任务

左侧栏的 `+ water chain` 或地址 `/water-chain` 进入水链页面。

- **输入**：topology / trajectory 路径、`from` / `to` 选择（可用 `pick from 3D` / `pick to 3D` 从结构点选残基生成选择串）、`max waters`、`start`、`stop`、`step`（即 CLI 的 `--stride`）。
- **端点模式固定为 `hbond`**：Web 页面不接受 `contact`，按 H···O ≤ 2.5 Å、D–H···O ≥ 120° 判定水–水边与端点附着（端点受体也可为 N/O/S，同一距离/角度阈值）；要从 CLI 复现 Web 结果，必须 `--endpoint-mode hbond`。
- **后台任务**：提交后返回任务 id，页面每 500 ms 轮询进度，显示 `done / total` 帧；运行中可 `cancel`；任务 id 写入 URL 的 `?task=`，刷新页面或从历史记录返回时可恢复轮询/结果，不重新计算。
- **输出目录**：
  - 留空：结果写到服务端临时目录（`dii-water-chain-*`），页面提供 `download water_chain.h5`；
  - 填写：固定写到 `<目录>/water_chain.h5`，**固定文件名并覆盖旧文件**（原子替换），页面显示 `saved to ...`，同时保留下载按钮。

### 结果视图

- **summary**：帧数、mean waters、occupancy、disconnected fraction、truncated fraction、truncated frames，以及 `waters histogram` 迷你长度直方图（横轴为水数 0..max_waters，纵轴为帧数）；
- **frames 表**：frame、time (ps)、n_waters、connected、shortest paths、path、max waters exceeded、paths capped；默认最多显示前 200 帧，超出时在表下注明；
- **waters per frame**：Plotly 折线/散点，逐帧 `n_waters`（`-1` 也照实绘制，便于定位断链帧）；
- **conserved waters**：按 canonical path 统计的参与水残基表（water / frames / fraction / max run），按 fraction 与 frames 降序取前 20；只统计 canonical path，等长多路径中的其他水不会进入此表；
- **existence 向量条**：3D 区下方的逐帧条形，`connected` 且未被上限截断为高亮，可直接点击或用方向键切帧；
- **3D water path**：见下节。

### 载入已有 h5

页面标题栏的 `load water_chain.h5` 按钮可直接载入已有的水链 h5，**不重算轨迹**：

- 使用 h5 的 `run/` 记录恢复 topology 与 trajectory（必须有 `run/topology` 与 `run/trajectory` 且文件可读），再渲染逐帧表、participation 与 3D；
- 缺少 `run/` 记录或路径不可读时返回友好错误；
- 文件选择器支持 h5：服务端文件浏览器按 `kind=h5` 过滤，原生选择框的过滤器为 `*.h5`（另有 All files）。

> 主界面的 `+ load` 面向 interaction h5。把 `water_chain.h5` 交给 `+ load` 不会得到水链页面（它不是 interaction 格式，会被跳过）；请使用 `/water-chain` 页面的 `load water_chain.h5` 按钮。

### 3D 水链

- 使用随包分发的 Mol\* 渲染；**播放、倍速、截图与帧切换使用 Mol\* 原生轨迹控件/面板**，页面不额外提供自定义播放按钮。
- 端点残基以棍棒强调，当前帧 canonical path 的水分子逐个强调；`n_waters=0` 的帧只显示端点，没有水球。
- `canonical path` / `all shortest` 两个按钮切换显示：
  - canonical：按 `W1 → … → Wn` 顺序绘制水分子之间的连线；
  - all shortest：显示当前帧所有等长最短路径的水节点并集（去重），**不绘制有顺序的连线**（并集本身不定义唯一顺序）。
- **PBC display overlay**：3D 对“端点 + 当前帧路径/并集水”生成显示用 overlay，水分子按最小镜像展开到端点或前一个水附近，使跨周期边界的水链在视觉上连续。该展开是**显示级**的，不改变 h5 中保存的残基编号，也不改变任何统计结果；端点本身不做坐标展开。
- 3D 的每一帧 overlay 由服务端按需生成（`/api/water-chain/frame/...`），切换帧/模式会重新请求。

## 与 interaction 分析的边界

- `dii run` 的 8 类 interaction 与 `dii water-chain` 是两个独立功能：前者输出 `<output>/<type>.h5` 的矩阵式 Interaction，后者输出 `water_chain.h5` 的逐帧路径；两者不共享 h5 读取器，也不共享 Web 数据源。
- 水链 h5 **不能**用 `dii export` 导出为 xvg/xpm/csv，也不会出现在 Web 总览页的类型卡片中。
- 端点判据不同：CLI 默认 `contact`，Web 固定 `hbond`；同一体系下两者不可直接比较，比较前请统一 `--endpoint-mode` 与阈值。
- 水链分析不替代水桥（water_bridge）检测：水桥是“供体–水–受体”的三元相互作用，水链是“两端点之间最短水通路”的路径统计；两者的选择、输出与统计口径均不同。

## 限制

- **participation 只统计 canonical path**：等长多路径的其他水不会进入 `participation/` 与 Web conserved waters；需要完整并集时使用 `frames/path_union_*`（新 h5）或 3D 的 all-shortest 模式。
- **端点选择是原子级且整残基会含主链**：整残基选择可能使水链经由主链 N/O 成链；只选疏水侧链且无供体/受体时 `hbond` 模式逐帧 `n_waters=-1`，不能据此判断空间上没有水。
- **CLI contact 与 Web hbond 不同**：CLI 默认 4.0 Å 重原子接触，Web 固定 2.5 Å / 120° 氢键；结果不可直接混用，复现 Web 需显式 `--endpoint-mode hbond`。
- **PBC overlay 是显示级**：3D 的 MIC 展开只服务于可视化，不改变 h5 与统计；它不修复拓扑/轨迹本身的不连续性，也不代表真实的扩散路径。
- **h5 不写坐标与 atom index**：只有残基编号与路径统计，因此单独一个 `water_chain.h5` 不能重建 3D；必须同时提供生成它的 topology 与 trajectory（Web `load` 也依赖 `run/` 记录中的路径）。
- **截断与计数上限**：路径超过 `--max-waters` 时 `n_waters=-1` 且 `max_waters_exceeded=true`，需增大上限重跑；等长路径计数上限为 1,000,000，超过时只保证 `path_count_capped=true`，`n_shortest_paths` 为下限。
- **hbond 依赖显式 H 与键信息**：联合原子/缺键拓扑可能无法形成端点氢键；静态几何选择按第一帧求值，不随构象更新。
- **Web 覆盖范围**：仓库的 Web 测试以服务端渲染与静态断言为主，**没有浏览器端到端（E2E）测试**；前端关键函数仅在 `node` 可用时做脚本级校验，不能替代真实浏览器中的交互验证。大体系/长轨迹下 3D 需要下载完整拓扑与轨迹、逐帧请求 overlay，且没有跨会话持久缓存，首次加载与拖动帧可能较慢；逐帧表默认只显示前 200 帧。

## 相关页面

- 命令与全部参数：[命令参考](command.md)
- h5 字段与兼容性：{doc}`/reference/data_format`
- 已知边界：{doc}`/reference/limitations`
- Web 其他页面：[Web 界面使用指南](web.md)
