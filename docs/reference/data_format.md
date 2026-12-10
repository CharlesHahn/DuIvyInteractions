# HDF5 序列化格式

`dii run` 将检测结果保存为 HDF5 文件，`dii export` 读取该文件导出为可视化/表格。本文档按 `DuIvyInteractions/io/h5.py` 的读写逻辑逐字段说明 h5 的存储格式，帮助理解数据组织、跨工具复用或调试。

> `dii water-chain` 写出的 `water_chain.h5` 使用**独立格式**（顶层 `kind="water_chain"`），不是本文描述的 interaction h5：没有 `n_interactions` 与 `interaction_<i>` 子组，不写坐标/原子索引。其字段见文末“独立格式：water_chain.h5”。

## 顶层结构

h5 文件顶层是一个 HDF5 容器，含属性（attrs）与多个 interaction 子组。`save_interactions` 写入顶层属性 `format_version`（当前 `"1.0"`，见 `h5.py` 的 `FORMAT_VERSION`）与 `n_interactions`，随后每个 `Interaction` 写为一个 `interaction_<i>` 子组；读取时以 `n_interactions` 为循环上界逐个读回。0.3.0 还可在顶层写出可选的 `run/` 运行溯源组（旧 h5 没有该组）。

```
<file.h5>/
├── attrs
│   ├── format_version = "1.0"      # 格式版本（读取时校验，不匹配则拒读）
│   └── n_interactions              # Interaction 对象数量（读取循环上界）
├── run/                            # 可选：dii run 运行溯源组（旧 h5 无此组）
│   ├── attrs
│   │   ├── topology, trajectory, output   # 输入/输出路径（绝对路径）
│   │   ├── ff, strategy, pairing          # 力场、策略、配对规则
│   │   ├── mark_redundant                 # bool，是否请求 --mark-redundant
│   │   └── created_at, dii_version, cwd   # 创建时间、版本、工作目录
│   ├── interactions/                # 字符串数组数据集：请求的类型
│   ├── select/                      # 字符串数组数据集：--select 表达式
│   ├── argv/                        # 字符串数组数据集：等价命令行
│   └── inputs/                      # 输入文件指纹
│       └── attrs: topology_size, topology_mtime,
│                  trajectory_size, trajectory_mtime
├── interaction_0/                  # 第一个 Interaction
├── interaction_1/                  # 第二个（若有）
└── ...
```

> `run/` 与 `flags/` 一样是**可选**组：旧读者忽略未知组，不报错；旧代码读入后重存会丢失该组。新增该组不升 `format_version`（仍为 `1.0`）。

### 可选 `run/` 溯源组

`run/` 由 `save_run_group` 写出，记录一次 `dii run` 的来源参数，供 Web 类型页展示 provenance、供单对页 3D 区尝试自动载入结构：

| 位置 | 字段 | 含义 |
|:-----|:-----|:-----|
| `run/attrs` | `topology` / `trajectory` / `output` | 本次运行的 tpr、轨迹与输出目录（生成时归一为绝对路径） |
| `run/attrs` | `ff` / `strategy` / `pairing` | 力场、检测策略、配对规则 |
| `run/attrs` | `mark_redundant` | 是否请求 `--mark-redundant`（bool） |
| `run/attrs` | `created_at` / `dii_version` / `cwd` | 创建时间（本地时区 ISO 字符串）、包版本、工作目录 |
| `run/interactions` | 字符串数组 | 请求的相互作用类型。空数组通常表示使用默认 `all`（或该字段未记录），实际结果以 `interaction_<i>` 子组为准 |
| `run/select` | 字符串数组 | 本次的 `--select` 表达式；未使用时为空数组 |
| `run/argv` | 字符串数组 | 与本次参数等价的规范 `dii` 命令行 |
| `run/inputs/attrs` | `topology_size` / `topology_mtime` | tpr 的字节数与修改时间（stat 失败记 `-1`） |
| `run/inputs/attrs` | `trajectory_size` / `trajectory_mtime` | 轨迹的字节数与修改时间（stat 失败记 `-1`） |

`run/` 记录的是**生成 h5 时**的路径与文件指纹，不保证文件后来仍在原处。Web 的自动 3D 载入会比较当前的 size 与记录值：文件缺失或大小变化时拒绝自动加载，改由用户确认路径。该组只影响展示与自动载入，不参与相互作用统计。

## Interaction 子组结构

每个 `interaction_<i>` 子组由 `_write_interaction` 写出：

```
interaction_<i>/
├── attrs
│   ├── interaction_type    # "hydrogen_bond", "pi_stacking", ...（字符串）
│   ├── n_pairs             # 基团对数量
│   └── n_frames            # 帧数
├── existence/              # 存在性矩阵，(n_pairs, n_frames) bool（gzip）
├── times/                  # 每帧时间，(n_frames,) float（来自轨迹 ts.time，单位 ps）
├── metrics/                # 指标字典，每个指标一个数据集
│   ├── distance/           # 数值指标，(n_pairs, n_frames) float，原样存储
│   └── pistacking_type/    # 字符串指标（π 堆积类型 P/T/N）：展平为 1D 字符串列表存储，
│                           #   原始 shape 存于该数据集的 attrs['shape']，读取时 reshape 还原
├── flags/                  # 可选标记组（仅 --mark-redundant 的 hydrophobic.h5 出现）
│   └── redundant_pi_stacking/  # (n_pairs, n_frames) bool（gzip），True = 与 π-π 重叠
└── groups/                 # 基团对数据（基团元数据 + 平铺原子数据）
    ├── group_id/           # (n_groups,) 全局基团 ID（int64）
    ├── pair_index/         # (n_groups,) 每个基团所属的 pair 索引（int64）
    ├── group_index_in_pair # (n_groups,) 基团在 pair 内的位置（0,1,...）
    ├── group_type/         # 基团类型（"aromatic_ring", "H_donor", ...，UTF-8 字符串）
    ├── molecule/           # 所属分子名（UTF-8 字符串）
    ├── residue_name/       # 残基名（UTF-8 字符串）
    ├── residue_id/         # 全局残基索引（int64，0 基；按拓扑残基顺序从 0 连续编号；tpr 的 resid 不单独存储）
    ├── metadata_json/      # 基团 metadata 的 JSON 字符串（ensure_ascii=False + numpy 兜底）
    └── atoms/              # 原子数据（平铺存储，每条记录一个原子）
        ├── pair_index          # (n_atoms,) 该原子所属 pair
        ├── group_index_in_pair # (n_atoms,) 该原子所属基团在 pair 内的位置
        ├── atom_global_idx     # 全局原子索引（int64）
        ├── atom_idx_in_residue # 残基内索引（int64）
        ├── atom_name           # 原子名（UTF-8 字符串）
        ├── atom_type           # 力场类型，如 "ca"（UTF-8 字符串）
        ├── atom_element        # 元素符号（UTF-8 字符串）
        ├── atom_charge         # 电荷（float64）
        └── atom_mass           # 原子质量（float64）
```

> `flags/` 是**可选**组：旧代码读取时忽略未知组，不报错；旧代码读入后重存会丢失该组。
> 新增可选组不升 `format_version`（仍为 `1.0`），因为升版会让旧读者的精确版本校验直接拒读。
> `flags` 与 `existence` 同 shape；`redundant_pi_stacking` 实现保证 `flags ⊆ existence`。

> 注：`(gzip)` 标记表示该数据集在 `compress=True`（默认）时以 gzip 压缩写入。**属性（attrs）不做压缩**——`compression` 参数只作用于 `create_dataset` 创建的数据集。

## 关键设计

### Interaction 是矩阵式存储

一个 Interaction 对象 = **一种类型的全部结果**（所有 pair × 全部帧），而非逐条记录：

- `existence[i][j]`：第 i 个基团对在第 j 帧是否存在
- `metrics["distance"][i][j]`：第 i 个基团对在第 j 帧的距离
- `groups[i]`：第 i 个基团对（`existence[i]` 行与之对应）

### 原子/基团平铺 + 索引重建

`groups/atoms` 下所有原子**平铺**为一个长数组；基团元数据同样平铺（每条记录一个基团）。读取时以 `(pair_index, group_index_in_pair)` 为键重建：对每个 pair，按 `group_index_in_pair = 0, 1, ...` 连续取出基团组成 `Tuple[Group, ...]`，每个基团的原子从 `atoms` 平铺数据中按同一键取回，最终重组为 `List[Tuple[Group, ...]]`（`_read_groups`）。

### 指标的两种编码

`_write_interaction` 按 dtype 区分两种编码：

- **数值指标**（如 distance、angle）：`create_dataset(name, data=values)` 原样存储，shape 为 `(n_pairs, n_frames)`。
- **字符串指标**（dtype kind 为 `U`/`S`/`O`，如 π 堆积的 `pistacking_type`）：先 `flatten()` 为 1D 字符串列表，以 UTF-8 字符串 dtype（`h5py.string_dtype(encoding='utf-8')`）存储；**原始 shape 单独存于该数据集的 `attrs['shape']`**。读取时先把字符串解码为 Python str 列表（`_decode_strings`），再按 `shape` `reshape` 还原为同 shape 的 NumPy 字符串数组（如 `pistacking_type` 为单字符 `'P'`/`'T'`/`'N'` 数组）。

### 基团 metadata 序列化

`Group.metadata` 经 `json.dumps(g.metadata, ensure_ascii=False, default=_json_default)` 存为 `metadata_json` 字符串。`_json_default` 兜底 numpy 类型：ndarray → list、np.integer → int、np.floating → float、np.bool_ → bool，其余转 `str`。读取时 `json.loads` 还原。

### 压缩

默认对数据集启用 gzip 压缩（`compress=True`），bool/float 数组压缩率高。小文件场景可传 `compress=False` 关闭以换取速度；压缩参数只影响写出，不影响读取，且不影响 h5 的字段结构。

## 无损性

`save_interactions` → `load_interactions` 往返保证无损：existence、times、全部 metrics（含字符串指标及 `shape` 还原）、groups 及其原子、metadata（含 numpy 标量/数组兜底）均可精确还原。项目单元测试 `test_io_h5.py` 覆盖此保证。

## 多 Interaction

`dii run` 每类型存一个独立 h5 文件（`<output>/<类型>.h5`），因此单个 h5 通常只含一个 Interaction。但 `save_interactions` 接受 `List[Interaction]`，会写出多个 `interaction_<i>` 子组；`dii export` 也支持遍历多个 Interaction（同类型重复时输出文件名自动加序号，如 `salt_bridge_2_*`），并跳过 0 对或 0 帧的空 Interaction。

## 与 Python 交互

```python
from DuIvyInteractions.io import load_interactions
from DuIvyInteractions.io.h5 import load_run_meta

its = load_interactions("out/salt_bridge.h5")  # List[Interaction]
it = its[0]
print(it.interaction_type, it.n_pairs, it.n_frames)
print(it.existence.shape, it.metrics.keys(), it.times)

record = load_run_meta("out/salt_bridge.h5")   # 旧 h5 无 run/ 组时为 None
if record is not None:
    print(record.meta.ff, record.meta.strategy, record.meta.created_at)
    print(record.topology_size, record.topology_mtime)
```

## 兼容性

- 读取时校验顶层 `format_version`，与 `FORMAT_VERSION = "1.0"` 不匹配则抛 `ValueError`（拒绝不同版本的旧/新文件）。
- `run/` 是可选组：`load_interactions` 只读 `interaction_<i>`，不会因缺少/存在 `run/` 改变结果；`load_run_meta` 在旧 h5 上返回 `None`。新增 `run/` 不升格式版本，仍为 `1.0`。
- `run/` 记录的是运行时的绝对路径与 size/mtime 指纹，不保证文件仍存在或未被替换；Web 的自动 3D 载入据此判断，不会静默使用不一致的结构。
- `path` 参数接受 `str` 或 `pathlib.Path`；空路径抛 `ValueError`，传入 BytesIO/None 等非法类型抛 `TypeError`（避免静默生成垃圾文件）。
- 字符串读取按编码兜底：h5py 读回的 `bytes` 元素统一 `decode('utf-8')` 为 str，保证跨环境可读。

## 独立格式：water_chain.h5

`dii water-chain` 输出的 `water_chain.h5` 与本文前面的 interaction h5 是**两种不同格式**：顶层属性 `kind="water_chain"`、`format_version="1.0"`，没有 `n_interactions`，也没有 `interaction_<i>` 子组；`load_interactions` 与 `dii export` 不用于读取它，读取入口是 `DuIvyInteractions/io/water_chain.py` 的 `load_water_chain`。它**不写坐标、不写 atom index**，只保存残基编号与逐帧统计。

### water_chain.h5 顶层结构

```
<water_chain.h5>/
├── attrs
│   ├── kind = "water_chain"        # 格式标识（读取时校验）
│   ├── format_version = "1.0"      # 独立格式版本（读取时校验）
│   └── created_at, dii_version
├── run/                            # 可选：溯源组（布局同 interaction h5 的 run/）
│   ├── attrs topology, trajectory, output, ff="", strategy="water_chain",
│   │        pairing="any", mark_redundant=false, created_at, dii_version, cwd
│   ├── interactions/               # 空数组
│   ├── select/                     # [--from 选择串, --to 选择串]
│   ├── argv/
│   └── inputs/
├── query/
│   ├── attrs
│   │   ├── from_selection, to_selection     # 端点选择串
│   │   ├── endpoint_mode                    # "contact" / "hbond"
│   │   ├── hbond_distance, hbond_angle      # 端点/水–水判据阈值
│   │   ├── max_waters, start, stop, stride
│   │   ├── tie_break = "lexicographic_residue_id"
│   │   └── algorithm_version = "1.0"
│   ├── from_residue_ids/           # 端点选择覆盖的残基全局索引（排序去重）
│   └── to_residue_ids/
├── frames/
│   ├── frame/ time/ n_waters/ connected/
│   ├── n_shortest_paths/ n_shortest_paths_capped/ max_waters_exceeded/
│   ├── path_offsets/ path_water_residue_ids/
│   ├── path_union_offsets/ path_union_water_residue_ids/   # 可选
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

| 位置 | 字段 | 含义 |
|:-----|:-----|:-----|
| `query/attrs` | `from_selection` / `to_selection` | 起点/终点 MDAnalysis 选择串 |
| `query/attrs` | `endpoint_mode` | `contact` 或 `hbond` |
| `query/attrs` | `hbond_distance` / `hbond_angle` | H···O/A 距离上限（Å）与 D–H···A 角度下限（度）；两种端点模式下的水–水边都用它，`hbond` 端点判据也用它 |
| `query/attrs` | `max_waters` / `start` / `stop` / `stride` | 路径水数上限（0–1000）、起始帧、请求的结束帧（开区间）、帧步长 |
| `query/attrs` | `tie_break` / `algorithm_version` | 等长路径的 canonical 规则（当前 `lexicographic_residue_id`）与算法版本（`1.0`） |
| `query/from_residue_ids` | int32 数组 | `--from` 选择覆盖的残基全局索引（排序去重；Web 用它渲染端点） |
| `query/to_residue_ids` | int32 数组 | `--to` 选择覆盖的残基全局索引 |

`start` 是首个采样帧的绝对帧号，`stop` 记录请求的结束帧（CLI 未给 `--stop` 时为轨迹总帧数），`stride` 为步长。帧号均为轨迹的 0-based 绝对帧号，不随 `start`/`stride` 重编号。

### frames/

路径采用**偏移量 + 平铺数组**编码（与 interaction h5 的 groups 平铺思路一致），避免变长路径写入对象数组：

- 第 i 帧的 canonical path = `path_water_residue_ids[path_offsets[i] : path_offsets[i+1]]`，元素为全局水残基索引，按 `W1 → … → Wn` 顺序排列；
- `path_offsets` 长度为 `n_frames + 1`；`path_water_residue_ids` 是全部帧路径拼接后的 1D int32 数组。

| 数据集 | dtype | 含义 |
|:-----|:-----|:-----|
| `frame` | int32 | 每帧的绝对轨迹帧号 |
| `time` | float64 | 每帧时间（ps，来自 `trajectory.time`） |
| `n_waters` | int32 | canonical path 的水数：`0` = 端点直接接触/直接氢键；`≥1` = 路径水数；`-1` = 未找到 |
| `connected` | bool | `n_waters >= 0`（`0` 也算连通） |
| `n_shortest_paths` | int32 | 等长最短路径条数；直接相互作用帧为 1；上限 1,000,000 |
| `n_shortest_paths_capped` | bool | 路径计数是否超过上限（Python/Web 逻辑字段名为 `path_count_capped`） |
| `max_waters_exceeded` | bool | 水图在无深度限制下连通、但最短路径超过 `max_waters`（截断，不是真断开） |
| `path_offsets` | int64 | canonical path 的偏移量，长度 `n_frames + 1` |
| `path_water_residue_ids` | int32 | 所有帧 canonical path 的水残基索引拼接 |
| `path_union_offsets` | int64 | **可选**；所有等长最短路径水节点并集的偏移量，长度 `n_frames + 1` |
| `path_union_water_residue_ids` | int32 | **可选**；并集水残基索引（去重、升序；并集不定义顺序） |
| `path_min_hbond_distance` | float32 | 路径内部相邻水–水边的最小 H···O 距离（Å）；水数 < 2 时为 NaN |
| `path_mean_hbond_angle` | float32 | 路径内部相邻水–水边的平均 D–H···O 角度（度）；水数 < 2 时为 NaN |

> `path_min_hbond_distance` / `path_mean_hbond_angle` **只统计路径内部的水–水边**，不包含端点–W1 / Wn–端点那两段；后两者的判据由 `query/endpoint_mode` 与阈值决定。

### summary/

| 位置 | 字段 | 含义 |
|:-----|:-----|:-----|
| `summary/attrs` | `n_frames` | 采样帧数 |
| `summary/attrs` | `occupancy` | `connected=true` 的帧占比（包含 `n_waters=0`） |
| `summary/attrs` | `disconnected_fraction` | 未连通且未被上限截断的帧占比 |
| `summary/attrs` | `mean_n_waters` | 仅对 `connected=true` 帧求 `n_waters` 均值（包含 0） |
| `summary/attrs` | `any_path_count_capped` | 是否有任一帧的路径计数超过上限 |
| `summary/attrs` | `truncated_fraction` | `max_waters_exceeded=true` 的帧占比 |
| `summary/attrs` | `n_truncated` | `max_waters_exceeded=true` 的帧数 |
| `summary/n_waters_histogram` | int64 数组 | 长度 `max_waters + 1`；下标 k 为 `n_waters=k` 的连通帧数（k 取 0..max_waters） |

三者满足 `occupancy + disconnected_fraction + truncated_fraction = 1`（按定义，截断帧不计入断开帧）。

### participation/

canonical path 上的水残基参与统计（等长多路径中的其他水不计入）：

| 数据集 | dtype | 含义 |
|:-----|:-----|:-----|
| `residue_id` | int32 | 水的全局残基索引 |
| `frames` | int32 | 该水出现在 canonical path 上的采样帧数（每帧去重） |
| `fraction` | float64 | `frames / n_frames` |
| `max_run` | int32 | 在结果序列中最长连续出现的采样帧数（`stride>1` 时按采样序列计，不按原始帧号间隔断开） |

行按 `(-frames, residue_id)` 排序；Web 的 conserved waters 在此基础上按 `fraction`、`frames` 降序取前 20。

### run/

`run/` 为可选溯源组，布局与 interaction h5 的 `run/` 完全相同（见上文），但字段取值不同：

- `strategy` 固定为 `"water_chain"`，`ff` 为空字符串，`pairing` 为 `"any"`，`mark_redundant` 为 `false`；
- `interactions` 为空数组；`select` 记录 `[--from 选择串, --to 选择串]`；`argv` 记录等价命令；
- `topology` / `trajectory` / `output` / `inputs` 指纹用于 Web `load water_chain.h5` 恢复 3D 输入。

没有 `run/` 组的水链 h5 仍可被 `load_water_chain` 读取并查看帧统计，但 Web 的 `load water_chain.h5` 无法恢复 topology/trajectory，会拒绝载入。

### 与 interaction h5 的区别

| 项 | interaction h5 | water_chain.h5 |
|:-----|:-----|:-----|
| 顶层标识 | `format_version="1.0"` + `n_interactions` | `kind="water_chain"` + `format_version="1.0"` |
| 结果子组 | `interaction_<i>/`（矩阵式） | `query/`、`frames/`、`summary/`、`participation/` |
| 坐标/原子索引 | `groups/atoms` 含 `atom_global_idx` 等 | **没有**；只有残基索引 |
| 读取/导出 | `load_interactions`、`dii export` | `load_water_chain`、Web `/water-chain` |
| `run/` 策略 | 实际 `--ff` / 策略 | `strategy="water_chain"`、`ff=""` |

### 旧 h5 回退

- 读取时校验顶层 `kind` 与 `format_version`；任一不匹配抛 `ValueError`。
- 旧的水链 h5 缺少 `participation/` 时，`load_water_chain` 从 `frames/` 的 canonical path 重建（`participation_from_frames`）；缺少 `path_union_*` 时，`path_union` 回退为 canonical path 本身。
- 水链 h5 无坐标/原子索引，单独文件不能重建结构；3D 需要生成它的 topology 与 trajectory。
- `path_count_capped` 是 Python dataclass / Web payload 的逻辑字段名，h5 中对应 `frames/n_shortest_paths_capped`。
