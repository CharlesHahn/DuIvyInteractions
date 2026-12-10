# dii 命令参考

`dii` 是 DuIvyInteractions 的命令行入口（`pyproject.toml` 的 `[project.scripts]` 注册，指向 `DuIvyInteractions.DII:main`），提供四个子命令：`run`（检测）、`water-chain`（逐帧最短水链）、`web`（本地 Web 界面）与 `export`（导出）。

## 全局用法

```bash
dii [-h] {run,water-chain,web,export} ...
```

`dii --help` 输出即上示用法；`dii run --help`、`dii water-chain --help`、`dii web --help` 与 `dii export --help` 可查看各子命令的完整参数。

## 子命令：run —— 运行相互作用检测

检测指定轨迹中的相互作用，并将结果保存为 HDF5 文件（格式版本 1.0）：

```bash
dii run -t TPR -f XTC -o OUTPUT --ff FF [--interactions LIST] [--strategy STRATEGY]
           [--select SELEXP ...] [--pairing any|between] [--mark-redundant]
```

### 参数

| 参数 | 必填 | 默认 | 说明 |
|:-----|:----|:----|:-----|
| `-t, --tpr` | ✅ | — | GROMACS 拓扑文件（基团鉴定的输入） |
| `-f, --xtc` | ✅ | — | 轨迹文件（MDAnalysis 可读格式，如 xtc） |
| `-o, --output` | ✅ | — | 输出目录（自动创建） |
| `--ff` | ✅ | — | 力场类型，取值 `amber` / `gromos` / `charmm` / `opls`（argparse choices 由 `IDENTIFIER_CLASSES` 注册表生成） |
| `--interactions` | 否 | `all` | 要检测的相互作用类型，逗号分隔（大小写不敏感），如 `hydrogen_bond,pi_stacking` |
| `--strategy` | 否 | `two_pass` | 检测策略：`two_pass` / `per_frame` / `per_tuple` |
| `--select` | 否 | 无 | MDAnalysis 选择串，`action="append", nargs="+"`：可**重复出现**或**单次多值**（如 `--select "segid A" "segid B"`）；每个值定义一个**独立**的原子集合（不合并）。基团须**完整属于**某一个 select 才进入参与池（见下文"用户基团选择与过滤"） |
| `--pairing` | 否 | `any` | 配对规则：`any` = 参与池内全部候选不设配对约束（默认）；`between` = 仅保留两端基团分属不同 select 的候选对（需 ≥2 个 select，否则报错） |
| `--mark-redundant` | 否 | 关 | 标记与 π-π 堆积重叠的疏水对-帧（**只标记、不删除**）。只跑 `hydrophobic` 时会自动补跑 `pi_stacking` 并在输出目录保留其 h5；未请求 `hydrophobic` 或使用 `per_tuple` 时报错 |

`--ff` 四个取值对应的识别器（`DuIvyInteractions/group_identifiers/__init__.py`）：

| 取值 | 识别器 | 覆盖力场 |
|:-----|:-----|:-----|
| `amber` | `AmberFFGroupIdentifier` | Amber 03/94/96/99/99sb/99sb-ildn/GS/14sb 蛋白 + GAFF/GAFF2 配体 |
| `gromos` | `GromosFFGroupIdentifier` | GROMOS 53A6 / 54A7（联合原子力场，配 SPC/SPC-E 水） |
| `charmm` | `CharmmFFGroupIdentifier` | CHARMM36 / C36m（含 CGenFF 配体） |
| `opls` | `OplsFFGroupIdentifier` | OPLS-AA / L |

传入未知 `--ff` 会报错并列出全部可用值；传入未知 `--interactions` 类型会报错退出并列出全部可用类型（`ALL_INTERACTIONS`）；`--select` / `--pairing` 配置错误（语法错误、空 select、select 间重叠、`between` 数量不足、空池）一律以 `error: ...` 形式友好报错退出（见下文"用户基团选择与过滤"与"退出码"）。

### 支持的 8 种相互作用类型

`hydrogen_bond`（氢键）、`pi_stacking`（π-π 堆积）、`salt_bridge`（盐桥）、`hydrophobic`（疏水）、`halogen_bond`（卤键）、`metal_coordination`（金属配位）、`water_bridge`（水桥）、`pi_cation`（π-阳离子）。

- `--interactions` 值先统一转小写、去除首尾空白，再按逗号切分（`DII.py` 的 `main`）。
- `all` 是默认值，等价于"全部 8 类"；**`all` 不得与其他类型混用**，混用时报错 `'all' cannot be mixed with other types`。
- 单类型检测失败（如体系不含金属、无卤素）只打印 `[WARN] <类型> detection failed: <原因>`，不中断其余类型。

### 疏水-芳香重叠标记（--mark-redundant）

芳香环碳同时满足疏水定义，π-π 堆积与疏水可能对同一物理接触重复计数。`--mark-redundant`
在检测后做原子级、逐帧标记，**不删除**任何原始记录：

```bash
# 只跑疏水也安全：自动补跑 pi_stacking，并保留其 h5
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
        --interactions hydrophobic --mark-redundant

# 已显式请求 π-π：直接使用本次结果，不重复补跑
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
        --interactions hydrophobic,pi_stacking --mark-redundant
```

行为：
- 标记写入 `hydrophobic.h5` 的 `flags/redundant_pi_stacking`（bool 矩阵，`flags ⊆ existence`）；
  `dii export -i out/hydrophobic.h5` 的 CSV 增加 `avg_redundant_pi_stacking` 列（活跃帧中 True 的比例）。
- 只跑 `hydrophobic` 时会自动补跑 `pi_stacking`（`[INFO] auto-running ...`），输出目录会多一个
  `pi_stacking.h5`；该文件可保留，也可在标记完成后删除（flags 已内嵌于 hydrophobic.h5）。
- 未请求 `hydrophobic`、或 `--strategy per_tuple` 时直接报错退出；hydro/pi 任一检测失败时
  不写 flags 并报错退出（不会静默成功）。
- 标记只加列，**不删 xvg/xpm 数据**；需要“干净”结果请按 CSV 列自行过滤。
- 不带 `--mark-redundant` 重跑会重新生成 `hydrophobic.h5`，已有 flags 会被清除。
- 标记只在 `dii run` 阶段产生；已有 h5 不能事后补标记，需重新运行。
- `--select` 截断芳香环时，该环不进入 π-π（与显式 π-π 结果一致），相关疏水对不会被标记。

### 用户基团选择与过滤（--select / --pairing）

`--select` 与 `--pairing` 用于限定检测的作用范围：`--select` 定义参与检测的基团**参与池**，`--pairing` 定义候选对的配对规则。选择语法复用 **MDAnalysis Atom selection language**（本项目已依赖 MDAnalysis，不引入新语法）；选择与配对仅作用于基团池与候选对层面，**检测器内部的几何判据与阈值零改动**。核心用法：

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber \
       [--select "SELEXP" ["SELEXP" ...]] [--pairing any|between]
```

- `--select` 为 `action="append", nargs="+"`：可**重复出现**，也可**单次多值**，最终拍平为一列选择串。每个值是一条 MDAnalysis 选择串，定义一个**独立**的原子集合，多个 select **不合并**。以下两种写法等价：

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber --select "segid A" --select "segid B"
dii run -t md.tpr -f md.xtc -o out/ --ff amber --select "segid A" "segid B"
```

- `--pairing` 取 `any`（默认）或 `between`：`any` = 参与池内全部候选不设配对约束；`between` = 仅保留**跨 select** 的候选对（需 ≥2 个 select，否则报错）。

#### 语法速查

`--select` 的值是一条 MDAnalysis 选择语法字符串，常用写法：

| 类别 | 语法 | 示例 |
|:-----|:-----|:-----|
| 属性选择 | `segid` / `resname` / `resid` / `resnum` / `name` / `type` / `moltype` / `index` / `bynum` | `segid seg_0_RBD_pro`、`resname LIG`、`resid 1:30`、`resnum 1 to 5`、`name CA`、`type X`、`moltype M`、`index 0:100`、`bynum 1:100` |
| 标准集 | `protein` / `backbone` / `nucleic` / `nucleicbase` / `nucleicsugar` | `--select "protein"` |
| 布尔组合 | `and` / `or` / `not`、括号分组 | `protein and not (resname ALA or resname LYS)` |
| 通配符 | `*` / `[ ]` / `?` | `GL*`、`GL[YN]`、`?` |
| 几何关键字（第一帧静态求值） | `around` / `byres` / `sphzone` / `point` / `prop` | `around 6 (resname LIG)`、`byres around 6 (resname LIG)`、`sphzone 6 (protein)`、`point X Y Z D`、`prop z > 5` |

> 完整语法与各关键字定义以 MDAnalysis 官方 Atom selection language 文档为准。

#### 语义

**基团保留规则**（参与池的构成）：

- 基团保留 ⇔ 该基团**全部原子**都被**某一个** select 集合完整覆盖（全部原子 ∈ 某个 select）；
- 不接受"仅属多个 select 的并集"、不接受横跨（原子散落于不同 select）的基团；
- 因此**原子级** select（如 `name N` + `name H`）会使基团横跨 → 不保留，属确定规则而非报错；**残基/分子级**选择（`segid` / `resname` / `byres`）不会触发该分支。

**水侧（隐式恒定）**：

- `group_type == "water"` 的桥接水基团**恒属"水侧"**——隐式 select，用户不可关闭、无需选择；水基团始终保留，跳过 select 归属判定；
- 水残基（SOL 等）上识别出的 H_donor/H_acceptor **不属于水侧**，须满足 select 覆盖才保留（防止水残基供体污染参与池）；
- between 配对判定**跳过水侧**。

**配对规则（between）**：

- 仅保留两端基团分属**不同 select** 的候选对；任一端归属为水侧（或未归属）的对被排除；
- 约束位置表固定、不开放给用户：氢键 / π-堆积 / 盐桥 / 疏水 / 卤键 / 金属配位 / π-阳离子 → `(0, 1)`（两端）；水桥 `(donor, water, acceptor)` → `(0, 2)`，水分子中立（不参与配对判定）；
- 分子内分析 = 单个 `--select` + 默认 `any`（不设配对约束），无需额外参数。

**显式选水（方案 A）**：

- 未指定 `--select`（`assignment=None`）时，水残基基团按 `WATER_RESIDUES` 排除（与既有行为完全一致）；
- 显式选中水残基（如 `--select "resname SOL"`）时，被归属到**具体 select（非水侧）**的水残基 H_donor/H_acceptor 基团**豁免** `WATER_RESIDUES` 排除，可参与氢键等检测（如"蛋白 × 水之间的氢键"）。

#### 示例

```bash
# 蛋白-蛋白界面（Amber 真实数据：RBD × KRAS，between）
dii run -t Tests/test_MD_case_amber/md.tpr -f Tests/test_MD_case_amber/md1ns.xtc \
        -o out_rbd/ --ff amber \
        --select "segid seg_0_RBD_pro" --select "segid seg_2_KRAS_pro" --pairing between

# 蛋白-配体界面（CHARMM36 真实数据：SMO 蛋白 × BST 配体，between）
dii run -t Tests/test_MD_case_charmm36/SMO-BST_md_complex.tpr \
        -f Tests/test_MD_case_charmm36/SMO-BST_md_complex.xtc \
        -o out_smo/ --ff charmm \
        --select "protein" --select "resname BST" --pairing between

# 分子内分析（单 select，pairing 默认 any）
dii run -t Tests/test_MD_case_amber/md.tpr -f Tests/test_MD_case_amber/md1ns.xtc \
        -o out_rbd_only/ --ff amber --select "segid seg_0_RBD_pro"
```

通用写法（占位符替换）：蛋白-配体界面 `--select "protein" --select "resname LIG" --pairing between`；三聚体两两界面 `--select "segid A" --select "segid B" --select "segid C" --pairing between`（N 个 select 的两两之间均保留）；配体口袋残基 `--select "byres around 6 (resname LIG)"`；显式选水（蛋白 × 水氢键）`--select "segid seg_0_RBD_pro" --select "resname SOL" --pairing between`。

> **几何选择注意**：`around 6 (resname LIG)` 未加 `byres` 时，接触残基的部分原子可能在圈外，基团因"未完整覆盖"被排除，可能触发空池报错（见下文错误表）；加 `byres` 可保证整残基进入选中集合。

#### 错误信息

选择配置错误一律转换为**友好报错**（`SystemExit`，输出 `error: ...`，不暴露 traceback）：

| 情况 | 输出示例 |
|:-----|:-----|
| select 串语法错误 | `error: select 语法错误: '<串>' → <MDAnalysis原因>` |
| 某 select 匹配 0 原子 | `error: select #N 未选中任何原子` |
| select 间原子重叠 | `error: select #N 与 select #M 原子重叠 (K 个原子)，请用 and not 显式剔除后重试` |
| `between` 且 select 数 < 2 | `error: --pairing between 需要至少 2 个 --select` |
| 参与池内非水基团为 0（选择未命中任何真实化学基团） | `error: 参与池内无可用基团（非水基团 0 个）。若使用了 around/sphzone 几何选择，基团可能因部分原子在圈外被排除，请改用 byres around …` |

空池检查以**非水基团为 0** 为准：水侧桥接水基团恒真保留，因此用户选错（如 `--select "name CA"` 只选到裸原子）时不会因水基团撑满参与池而静默产出空结果。select 间原子重叠**必须由用户手写修正**（如 `protein and not ...`），工具不做自动去重/归属。

#### 限制

- **几何选择是静态近似**：`around` / `sphzone` / `point` / `prop` 按**第一帧坐标**静态求值，非逐帧动态；配体大幅漂移后选中集合不更新。select 求值是唯一的坐标依赖点，第一帧完成后即固定，与"基团鉴定一次、与帧无关"的架构不冲突；
- **显式选水 + 水桥**：water_bridge 中水是桥接体（非端），显式选水时水不做端；若供体/受体两端同属一个 select，则无跨侧候选对 → 空结果（设计语义，非缺陷）；如需水桥分析，使用默认隐式水侧（不显式选水）；
- 复杂自定义配对规则（超出"跨 select"语义）请回落 Python API 的 `tuple_filter`（见{doc}`/reference/api`）。

### 内部流程

1. 用 `GmxTprReader` 读取 tpr，识别器做一次基团鉴定（与帧无关，只做一次）；
2. 用 `mda.Universe(tpr, xtc)` 加载轨迹；水残基名取识别器的 `WATER_RESIDUES`（跨力场正确排除水）；
3. （若指定了 `--select`）先 `u.trajectory[0]` 定位第一帧，把每条选择串求值为独立原子集合（几何选择按第一帧坐标静态求值）；校验语法 / 空 / 两两重叠后，将基团归属到对应的 select（`group_type == "water"` 的桥接水基团恒属水侧），过滤出参与池（见上文"用户基团选择与过滤"）；
4. 对每个类型：按检测器的 `required_group_types` 过滤基团（除水桥外排除水分子；显式归属到具体 select 的水残基基团豁免），`between` 时经 tuple 层谓词只保留跨 select 候选对，逐帧检测，结果保存为 `<output>/<类型>.h5`。

### 输出

每个类型生成一个 h5 文件：`<output>/<interaction_type>.h5`。例如：

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber
# 生成 out/hydrogen_bond.h5, out/pi_stacking.h5, out/salt_bridge.h5,
#      out/hydrophobic.h5, out/halogen_bond.h5, out/metal_coordination.h5,
#      out/water_bridge.h5, out/pi_cation.h5
```

h5 格式版本为 1.0（`io/h5.py` 的 `FORMAT_VERSION`），gzip 压缩，详见{doc}`/reference/data_format`。

### 运行日志

每次 `dii run` 还会向输出目录追加写 `dii-run.log`（append，多次运行共用一个文件）：

- 每次运行先写一段日志头：时间戳、完整命令行、工作目录与 `dii` 版本；
- 运行期间 stdout 与 stderr 同时写入终端和日志文件，包含 `[INFO]` / `[WARN]` / `error:` 等输出；
- 检测失败（如 `ValueError`）时同样落盘 `error: ...`，便于事后排查；
- 日志文件无法创建或写入（如目录只读）时只向 stderr 打印一条 warning，**不会中断检测**；
- `dii-run.log` 不属于 h5 格式，`dii export` 与 Web 数据源载入都会忽略它。

Web 发起的计算同样由 CLI 子进程写出该文件，任务页与类型页可直接下载（见[Web 界面使用指南](web.md)）。

### 策略说明

| 策略 | 机制 | 适用场景 |
|:-----|:-----|:---------|
| `two_pass`（默认） | Pass1 逐帧精确发现活跃基团组（KDTree 预筛 + 精确判据，稀疏存储）→ Pass2 对发现的基团组补全全部帧的指标 | 大体系、长轨迹，性能最优（水桥 KDTree 预筛后 65 h → ~5 s） |
| `per_frame` | 对全部候选基团组逐帧向量化计算，预分配稠密矩阵 | 候选基数极大的类型（如水桥）；长轨迹时预分配矩阵内存占用高 |
| `per_tuple` | 逐候选基团组遍历全部帧并向量化 | 对照实现，处于"可能被舍弃"状态（测试不跑），候选多时极慢 |

## 子命令：water-chain —— 计算最短水链

`water-chain` 是**独立子命令**，不是第 9 类 interaction：`dii run` 仍只检测 8 类相互作用，水链结果写入独立的 `water_chain.h5`，不写入 `<output>/<type>.h5`，也不通过 `dii export` 导出。

```bash
dii water-chain -t TPR -f XTC -o WATER_CHAIN_H5 --from SELEXP --to SELEXP
                  [--max-waters N] [--endpoint-mode contact|hbond]
                  [--hbond-distance A] [--hbond-angle DEG]
                  [--start N] [--stop N] [--stride N]
```

### 参数

| 参数 | 必填 | 默认 | 说明 |
|:-----|:----|:----|:-----|
| `-t, --tpr` | ✅ | — | GROMACS 拓扑文件（提供水分子、显式 H 与键信息） |
| `-f, --xtc` | ✅ | — | 轨迹文件（MDAnalysis 可读格式） |
| `-o, --output` | ✅ | — | 输出水链 h5 的**文件路径**（不是目录；父目录自动创建） |
| `--from` | ✅ | — | 起点端 MDAnalysis 选择串（原子级选择） |
| `--to` | ✅ | — | 终点端 MDAnalysis 选择串（原子级选择） |
| `--max-waters` | 否 | `8` | 一条链允许的最多水分子数（按路径节点计，不含端点；范围 0–1000） |
| `--endpoint-mode` | 否 | `contact` | 端点附着判据：`contact`（重原子接触）或 `hbond`（氢键） |
| `--hbond-distance` | 否 | `2.5` | H···O/A 距离上限（Å）；两种模式下用于水–水边，`hbond` 模式下还用于端点判据 |
| `--hbond-angle` | 否 | `120` | D–H···A 角度下限（度）；两种模式下用于水–水边，`hbond` 模式下还用于端点判据 |
| `--start` | 否 | `0` | 起始帧（绝对帧号，含） |
| `--stop` | 否 | 全部帧 | 结束帧（绝对帧号，**开区间**） |
| `--stride` | 否 | `1` | 帧步长（Web 表单中显示为 `step`） |

### 行为

- 逐帧在“水分子图”上求最短路径：节点是水分子，边是水–水氢键（H···O ≤ `--hbond-distance`、D–H···O ≥ `--hbond-angle`；PBC 下按最小镜像计算）。`W1` 与 `--from` 端点、`Wn` 与 `--to` 端点还须满足端点判据；中间水只要求水–水边。
- 端点判据由 `--endpoint-mode` 决定：
  - `contact`（CLI 默认）：水氧与任一选中端点原子距离 ≤ 4.0 Å 即可作为 `W1`/`Wn`；两端点原子直接 ≤ 4.0 Å 时 `n_waters=0`。4.0 Å 是固定常量，不由 `--hbond-distance` 控制。
  - `hbond`：端点与水分子形成氢键（水作为供体或受体均可；默认 H···O/A ≤ 2.5 Å、D–H···A ≥ 120°）；两端点直接氢键时 `n_waters=0`。需要拓扑中的显式 H 与键信息。
- 端点选择是**原子级**：选中的每个原子都参与端点判据；整残基选择会包含主链 N/O，水链可能经由主链成链。只选疏水侧链且没有供体/受体时（尤其 `hbond` 模式），不会产生 source/sink，逐帧 `n_waters=-1`。
- 端点选择在载入时解析一次；`around`/`sphzone` 等几何关键字按第一帧坐标静态求值（与 `--select` 一致）。
- 同类最短路径有多条时，按 `lexicographic_residue_id` 取 canonical path；`n_shortest_paths` 统计最短路径条数（上限 1,000,000，超过时 `path_count_capped=true`）。水链页的 conserved waters 只统计 canonical path。
- `--start` / `--stop` / `--stride` 的帧号是轨迹的绝对帧号；`--stop` 为开区间上界。

### n_waters 与截断

| 值 | connected | 含义 |
|:--|:--|:--|
| `0` | true | 两端点直接接触/直接氢键，无桥接水 |
| `≥1` | true | 最短路径经过该数量的水 |
| `-1` | false | 未找到路径；需结合 `max_waters_exceeded` 判断 |

- `max_waters_exceeded=true`：水图在无深度限制下仍连通，但最短路径超过 `--max-waters`；应增大上限后重跑，不能当作“真正断开”。
- `max_waters_exceeded=false` 且 `n_waters=-1`：当前判据下没有路径，可能是真断开，也可能是端点选择没有供体/受体（source/sink 为空）。

### 示例

```bash
# contact 模式（CLI 默认）：端点原子 4.0 Å 内的水氧可作为 W1/Wn
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"

# 复现 Web 页面的端点判据（氢键，2.5 Å / 120°）
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100" --endpoint-mode hbond

# 只采样部分帧：start=0、stop=500（开区间）、stride=10
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "protein and resid 10:20" --to "protein and resid 60:70" \
    --start 0 --stop 500 --stride 10
```

`--from` / `--to` 使用 MDAnalysis 选择语法（与 `dii run --select` 相同）。建议用原子级或 `name`/`resname` 限定到具体侧链原子，避免整残基选择把主链 N/O 纳入端点。

### 输出与摘要

- 输出独立格式 `water_chain.h5`（顶层 `kind=water_chain`、`format_version=1.0`），字段见{doc}`/reference/data_format`；它不是 interaction h5，`dii export` 不用于读取它。
- 成功时终端打印一行摘要（帧数、occupancy、mean n_waters、输出路径）以及参与帧数最多的前 5 个水残基（frames/fraction/max_run）。
- 选择为空、选择语法错误、帧范围非法（`start`/`stop`/`stride` 越界）、`max_waters` 超出 0–1000 等，均以 `error: ...` 友好退出。

### CLI 与 Web 的端点模式差异

- CLI 默认 `contact`（4.0 Å 重原子接触）；Web `/water-chain` 固定 `hbond`（H···O ≤ 2.5 Å、D–H···O ≥ 120°）。
- 两者端点定义不同，结果不可直接比较：`contact` 只要求重原子接触，`hbond` 还要求供体/受体与 D–H···A 角度。
- 需要 CLI 与 Web 对齐时，显式加 `--endpoint-mode hbond`，并保持默认 `--hbond-distance 2.5 --hbond-angle 120`。

> 水链不是第 9 类 interaction；`dii run --interactions` 不接受 `water_chain`。

## 子命令：export —— 导出结果

读取 h5 文件，导出为 xvg/xpm/csv，并在终端打印概览：

```bash
dii export -i INPUT -o OUTPUT
```

### 参数

| 参数 | 必填 | 说明 |
|:-----|:----|:-----|
| `-i, --input` | ✅ | h5 文件路径 |
| `-o, --output` | ✅ | 输出目录（自动创建） |

### 行为

- 支持包含多个 Interaction 的 h5（`dii run` 生成的文件每类型一个，符合此场景；`io/h5.py` 的 `load_interactions` 返回 Interaction 列表）。
- 若 h5 中同类型含多个 Interaction，文件名追加序号避免覆盖（如 `salt_bridge_2_count.xvg` 等）。
- 空数据（0 对或 0 帧）打印 `[skip] <类型>: nothing to export (pairs=0, frames=0)` 并跳过该 Interaction。
- h5 缺失或损坏报错：`cannot read h5 file: <路径> (file may be corrupted or missing)`（`SystemExit`）。
- h5 中无任何结果（空列表）报错：`no interaction results in h5: <路径>`（`SystemExit`）。
- h5 含未知类型报错：`unknown interaction type: '<类型>'. Available: ...`（`SystemExit`）。
- 导出的 xvg 仅包含数值指标（字符串指标如 π-堆积的 `pistacking_type` 不导出为 xvg，仅在 type.xpm 中体现）。

### 概览输出

每个被导出的 Interaction 先打印概览（`DII.py` 的 `_print_overview`）：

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

`Pairs` 为该类型基团对数（`Interaction.n_pairs`），`Frames` 为帧数，`Time range` 为首尾帧时间（ps，保留 1 位小数），`Top 5` 按占位率降序（`OVERVIEW_TOP_N = 5`）。

### 输出文件

对每个 Interaction，在输出目录生成：

| 文件 | 内容 |
|:-----|:-----|
| `<类型>_count.xvg` | 每帧活跃相互作用数量（X 轴：时间 ps） |
| `<类型>_<指标>.xvg` | 每个数值指标的时间序列，每列一条曲线（对应一个基团对） |
| `<类型>_existence.xpm` | 存在性热力图（行=pair，列=帧；白=No，蓝=Yes） |
| `<类型>_type.xpm` | 仅 π-堆积：堆积类型图（0=无 / 1=T 型 / 2=平行） |
| `<类型>_summary.csv` | 每对的汇总统计（`pair_label, occupancy, avg_<指标>, std_<指标>`；带 `--mark-redundant` 的 hydrophobic 末尾多 `avg_redundant_pi_stacking`） |

各类型的数值指标（`<类型>_<指标>.xvg` 的文件名由此决定，数据来自各导出器的 `metric_labels`）：

| 类型 | 指标（对应 xvg 文件名） |
|:-----|:-----|
| `hydrogen_bond` | `distance`（D-A 距离）、`angle`（D-H···A 角） |
| `salt_bridge` | `distance`（电荷中心距离） |
| `pi_stacking` | `distance`（环心距离）、`angle`（法向量夹角）、`offset`（偏移） |
| `hydrophobic` | `distance` |
| `halogen_bond` | `distance`（X···A 距离）、`don_angle`（C-X···A 角）、`acc_angle`（X···A-R 角） |
| `metal_coordination` | `distance`（金属-配位原子距离） |
| `water_bridge` | `dist_h_ow`（H···Ow）、`angle_dh_ow`（D-H···Ow 角）、`dist_d_ow`（D···Ow）、`dist_hw_a`（Hw···A）、`angle_ow_hw_a`（Ow-Hw···A 角）、`dist_ow_a`（Ow···A）、`angle_h_ow_a`（供体H–Ow···A 角） |
| `pi_cation` | `distance`（环-电荷距离）、`offset`（偏移） |

文件名不以 Interaction 在 h5 中的序号命名，而以类型名命名——`dii run` 输出的原始 h5 文件名（`<类型>.h5`）与导出文件名（`<类型>_xxx`）一一对应。

## 子命令：web —— 启动本地 Web 界面

在本机启动浏览器界面，浏览 h5 结果并可从 Web 发起 `dii run`：

```bash
dii web [--host HOST] [--port PORT] [--root DIR] [--token TOKEN]
```

### 参数

| 参数 | 必填 | 默认 | 说明 |
|:-----|:----|:----|:-----|
| `--host` | 否 | `127.0.0.1` | 监听地址。默认仅本机可访问；`0.0.0.0` 或具体网卡地址允许局域网访问 |
| `--port` | 否 | `8888` | 起始端口。被占用时自动 +1 顺延，从起始端口起最多尝试 10 个（默认即 `8888`–`8897`）；全部不可用时报错 |
| `--root` | 否 | 见下文 | 把文件浏览、数据源、3D 结构路径与 Web 计算的输入/输出限制在 DIR 内 |
| `--token` | 否 | 空 | 访问 token。非回环绑定时未提供则自动生成；回环绑定也可显式设置 |

### 行为

- **默认只监听 `127.0.0.1`**：默认本地使用无需 token；启动后打印实际 URL，并自动用默认浏览器打开。端口被占用时实际端口可能不是 8888，以终端打印为准。
- **`--root` 默认值**：回环绑定默认不限制浏览；非回环绑定默认限制在启动 Web 服务时的当前工作目录。建议远程/局域网使用时显式传入 `--root`。
- **非回环绑定自动生成 token**：终端打印 `?token=...` 形式的访问地址；首次访问通过 query 校验后写入 HttpOnly cookie，后续请求不必重复携带。也可用 `--token` 指定固定 token。
- **提供的能力**：载入单个 h5 或目录、多数据源、总览/类型页/单对页、pairs × frames 矩阵、帧检查器、聚合表与 CSV、残基热点、Mol\* 3D 视图，以及 `/run` 表单发起后台计算。页面与接口细节见[Web 界面使用指南](web.md)。
- **不提供文件上传**：topology/trajectory/h5 均由服务端按路径读取，路径受 `--root` 约束；目录浏览会跳过隐藏目录并拒绝越界符号链接。
- **Host 校验与安全头**：服务端校验 Host 头（降低 DNS rebinding 风险），并设置常见安全响应头。
- **Windows 保留端口**：若绑定时报 `WinError 10013`，说明该端口被系统保留/排除，换一个端口即可，例如 `dii web --port 9000`。
- 按 `Ctrl+C` 停止服务。已载入的数据源与任务历史保存在进程内，重启后清空。

> `dii web` 只负责启动服务，不接受 `dii run` 的参数；需要固定参数的计算仍可用命令行或 Web 表单。Web 可选依赖通过 `pip install "duivyinteractions[viz]"` 安装。

## 退出码

- `0`：成功
- 非零：参数错误、文件不存在/损坏、未知类型、空结果等，均通过 `SystemExit` 抛出（如 `unknown interaction type: 'xxx'. Available: ...`、`'all' cannot be mixed with other types`、`cannot read h5 file: ...`）。
- `--select` / `--pairing` 相关错误同样非零退出：输出带 `error:` 前缀的友好提示（如 `error: select 语法错误: ...`、`error: select #1 未选中任何原子`、`error: --pairing between 需要至少 2 个 --select`、`error: 参与池内无可用基团（非水基团 0 个）...`），不暴露 traceback。
- `--mark-redundant` 相关错误同样非零退出：未请求 `hydrophobic`（`error: --mark-redundant requires hydrophobic`）、`per_tuple`（`error: --mark-redundant does not support per_tuple`）、或 hydro/pi 检测失败/写回失败（`error: mark-redundant skipped: ...`）。成功标记（包括 0 重叠）退出 0。
- `water-chain` 的选择为空/语法错误、帧范围非法、`max_waters` 越界、h5 写出失败等同样非零退出，错误信息以 `error:` 前缀输出。
- `dii web` 正常通过 `Ctrl+C` 停止；启动失败（如 10 个连续端口均不可用、绑定地址失败）以非零状态退出。

## 下一步

- 每种输出文件的具体格式与解读，见[结果解读](result)。
- 水链的科学语义、端点选择注意与 h5/Web 说明，见[水链分析](water_chain.md)。
- Web 界面的载入、矩阵、3D、热点、水链页与 Web 计算，见[Web 界面使用指南](web.md)。
- 真实数据上的完整运行示例，见[快速上手](quickstart)。
