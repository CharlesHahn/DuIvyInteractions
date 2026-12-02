# AGENTS.md

This file provides guidance to AI coding agents when working with code in this repository.

## 编程哲学（项目规范）

1. **KISS**：函数 ≤ 20 行，类 ≤ 100 行；不做"可能有用"的功能；简单方案优先。
2. **显式优于隐式**：数据流清晰可见；无魔法数字（全部常量）；类型注解必加。
3. **可读性即文档**：docstring 只写"是什么"，不写"为什么"（"为什么"属 doc/ 设计文档）。

## 项目：基于 MD 拓扑力场参数的相互作用判定工具

**输入** GROMACS tpr + xtc；**输出** PLIP 级精细分类的相互作用（π-π 堆积、H 键、盐桥、疏水、π-阳离子、卤键、水桥、金属配位）。

**核心创新**：直接读 tpr 力场原子类型做确定性基团鉴定，不用 OpenBabel（PLIP）/RDKit（ProLIF）重建化学。

### 两段式架构

```
① 基团鉴定（难点）：tpr 原子类型 + 键合图 + 显式 H + 电荷 → 确定性识别基团，只做一次、与帧无关
② 几何判定：逐帧 PLIP 式距离/角度/平面临近判据 → 每帧相互作用列表 → 时间统计
```

### 动机（详见 doc/project_background.md）

PLIP/ProLIF 通过 OpenBabel/RDKit 重建化学（键序/芳香/加氢），丢弃 MD 拓扑化学信息，对 trjconv 导出 PDB 判芳香失败。本项目差异化：**直接读 tpr 类型语义**——这是现有工具无一做到的空白。

## 类型映射关键结论

类型→化学特征的映射来自两条独立证据链（GAFF 命名规则 + rtp 残基反推），已验证 Amber 全家族零冲突。详细论证见 `doc/project_background.md`。

⚠️ **类型名坑**（务必记住）：
- `C` = 主链羰基碳 AND Tyr CZ 芳环碳（双身份，需"环内≥4强芳香邻居"升级）
- `N3`（蛋白正电氨基）vs `n3`（GAFF 中性氨基）——大小写不同义
- `CA` 跨力场不同义（amber=芳香碳，GROMOS=α碳）——必须特征映射表
- N-H 键在 `Constraint:` 段，不在 `Bond:` 段！供体识别必须合并两者

## 基团鉴定可行性矩阵（检测器开发核心参考）

| 相互作用 | 所需基团特征 | tpr 中证据 | 确定性 |
|:----|:----|:----|:----|
| π-π / π-阳 / 卤-π | 芳香环 | 类型 `ca/na/nb/cp/cg` → 图论环检测（SSSR）→ 环内全芳香；可选键序 func=4/5 与平面性交叉验证 | 高 |
| H 键供体 | D–H（D=N/O/S/F） | D–H 键条目显式存在（全原子）＋ q(H)>0 | 100%（零推断） |
| H 键受体 | 孤对可用 | 类型规则表（`o/oh/os/nb/n/f`…）＋ H 计数（`nb` 无 H 必受体）＋ 电荷负验证 | 高 |
| 盐桥 | 形式电荷对 | 蛋白残基名字典（LYS/ARG/ASP/GLU/HIP）；配体靠类型＋H 计数 | 蛋白 100%，配体高 |
| 疏水 | 非极性 C/S/X | 类型集合（`c3/c2`…）＋无极性取代 | 高 |
| 卤键 | σ-hole 卤素 | 卤素类型（`f/cl/br/i`）＋邻接碳区分芳香/烷基卤 | 高 |
| 金属配位 | 金属中心 | 元素/类型＋电荷（本项目 Mg²⁺） | 100% |
| 水桥 | 水分子 | 残基名 SOL/HOH ＋ OW/HW 原子名 | 100% |

## 两个工程难点与对策

1. **力场类型语义映射**：类型名跨力场不同义（GAFF `ca` vs CHARMM `CG2R61` vs OPLS `CA`）。对策：建**特征空间映射**（类型→{杂化, 芳香性, 极性, 带H, 孤对}），基团由特征组合；新力场入库 = 填特征表。已入库：**Amber 家族 / GROMOS 53A6·54A7 / CHARMM36+CGenFF / OPLS-AA**。**边界**：GROMOS 类型粒度粗（`N`/`C` 通吃）→ 靠结构判据（见 `doc/force_field_compatibility_survey.md`）；GROMOS 配体不支持（ATB 参数化，声明过）；非全原子力场无显式 H → 供体/疏水判定受限。
2. **tpr 二进制读取**：MDAnalysis 垫底 → 自研解析 → `gmx dump` 文本兜底（验收基准）。

## 目录结构

```
DuIvyInteraction/
├── DuIvyInteractions/            # 主包
│   ├── core/                     # datas.py(数据类), interfaces.py(ABC), constants.py
│   ├── system_readers/           # gmx_tpr_reader.py, gmx_tpr_dump_reader.py
│   ├── group_identifiers/        # 4 力场识别器（amber/gromos/charmm/opls）+ __init__ 注册表
│   ├── interaction_detectors/    # 8 类型 × 3 策略（*_detector_{per_tuple,per_frame,two_pass}.py）
│   ├── io/                       # h5.py(序列化), interaction_exporter.py + 8 导出子类
│   ├── pipeline.py               # 编排：Reader→Identifier→Selection→Detector→h5
│   ├── selection.py              # 用户基团选择与过滤（--select/--pairing 核心逻辑）
│   ├── redundancy.py             # 疏水-芳香重叠标记（pi_overlap_flags + flags 常量）
│   ├── DII.py                    # 命令行入口（dii run / dii export / dii web）
│   ├── utils/                    # （空，待实现）
│   └── visualizers/              # Web 可视化纯函数层：data.py(聚合/矩阵/热点), figures.py(图表 JSON), structure.py(3D/拓扑导出), __init__.py
├── Tests/                        # 单元测试（unittests/ 含 50 个 test_web_*.py Web 测试）
│   ├── unittests/                # 单元测试用例（含 3 力场真实集成测试）
│   ├── test_MD_case_amber/       # Amber 真实测试数据（KRAS-RBD D927，已追踪）
│   ├── test_MD_case_gromos/      # GROMOS 真实测试数据（53A6 蛋白+6 配体，已追踪）
│   ├── test_MD_case_charmm36/    # CHARMM36 真实测试数据（SMO-BST，已追踪）
│   └── original_draft/           # 早期验证脚本与调研（历史参考，不随包发布）
├── doc/                          # 中文设计文档 + project_background.md(论证归档)
├── docs/  docs_en/               # 文档站点（中/英，ReadTheDocs）
└── dist/                         # PyPI 构建产物（发布用）
```

**架构原则**：单一职责；依赖高层→低层不反向（detectors/identifiers/selection → core）；策略模式可插拔。

**检测器接口**：3 个基类（PerTuple/PerFrame/TwoPass，模板方法模式），`detect()` 接口一致、结果统一为矩阵式 `List[Interaction]`，由 `pipeline.py` 的 `STRATEGY_INDEX` 切换。详见 `core/interfaces.py`。

## 使用

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber     # 检测→h5（--ff 支持 amber/gromos/charmm/opls）
#   --interactions hydrogen_bond,pi_stacking      # 只检部分类型（默认 all=8）
#   --strategy two_pass|per_frame|per_tuple       # 策略（默认 two_pass）
#   --select "segid A" "segid B" --pairing between  # 用户基团选择：只检跨 select 界面（可重复/多值）
#   --mark-redundant                              # 标记与 π-π 重叠的疏水对-帧（只标记不删除）
dii export -i out/salt_bridge.h5 -o out_export/   # 导出 xvg/xpm/csv + 概览（支持多 Interaction h5）

# Web UI（0.2.0，需安装 [viz] 额外依赖）
pip install "duivyinteractions[viz]"
dii web --port 8888              # 可选 --host / --root / --token
```

```python
from DuIvyInteractions.pipeline import Pipeline
Pipeline(ff="amber", strategy="two_pass").run("md.tpr", "md.xtc", "out/", interactions=None)
# 限定参与池/配对：
Pipeline(ff="amber").run("md.tpr", "md.xtc", "out/",
    select=["segid seg_0_RBD_pro", "segid seg_2_KRAS_pro"], pairing="between")
```

## 当前代码状态（2026-11-30）

- ✅ 阶段一：基团鉴定——**4 力场识别器**（amber / gromos / charmm / opls），
  跨力场受体语义统一（`WATER_RESIDUES` 类属性 + 结构判据，见 `doc/acceptor_identification_evidence.md`）
- ✅ 阶段二：相互作用检测（8 类型 × 3 策略，TwoPass 水桥 KDTree 优化 65h→~5s）
- ✅ 阶段三：结果存储与导出（HDF5 序列化 + xvg/xpm/CSV 导出器 + XPM 手动构建修复）
- ✅ 阶段四：命令行（dii run / dii export，多 Interaction 遍历 + 空数据/损坏 h5/0 帧防护 + 索引校验）
- ✅ 阶段五：**用户基团选择与过滤**（`--select` / `--pairing`，CLI + Pipeline，见下）
- ✅ 阶段六：**周期边界（PBC）处理**（2026-10-14，feature/pbc-handling）：全部 8 类相互作用 × `two_pass`/`per_frame` 按最小镜像（MIC）处理——距离 `calc_bonds(box)`、角度 `calc_angles(box)`、聚合坐标（电荷中心/环心）与投影偏移先 MIC 回绕；基类 `run_pass2` 统一模板 + 3 个钩子（`_build_indices_from_sparse`/`_init_metrics`/`_get_box`）消除 8 个 two_pass 的复制；`per_tuple` 未启用 PBC。设计见 `doc/pbc_design.md`
- ✅ 阶段七：**疏水-芳香重叠标记**（TODO #2，2026-11-14，feature/redundancy-marking）：`--mark-redundant` 原子级 × 逐帧标记 `Interaction.flags["redundant_pi_stacking"]`，**只标记不删除**；只跑 hydrophobic 时自动补跑 pi_stacking；h5 可选 `flags/` 组（format 1.0 不变）+ CSV `avg_redundant_pi_stacking` 列；写回原子替换；per_tuple 不支持。设计见 `doc/redundancy_marking_design.md`
- ✅ 阶段八：**Web 可视化（v0.1.0→0.2.0）**：FastAPI + Jinja2 + 原生 JS + Mol\* 5.13.1（随包分发，无 CDN/Node 构建链）；页面（总览 / 类型 / 单对 / 残基热点 / run）；3D 表达（残基级棍棒 + 基团中心连线 + π-堆积 P/T 分色）；页内路由（pjax + 常驻 3D 坞，同一结构内切 pair 不重载轨迹）；h5 `run/` 溯源在类型页展示；文档站点（ReadTheDocs，`docs/` 中文 / `docs_en/` 英文）
- ✅ 真实测试案例：**3 力场**（Amber KRAS-RBD / GROMOS 53A6 / CHARMM36 SMO-BST，8 类相互作用全覆盖）

**H 键受体误判修复（2026-09-30，A1）**：剔除带 H 的非受体 N 类型（普通酰胺/铵/带 H 吡咯/胍基），
保留 Pro N / His 无 H 吡啶 / 中性胺 / 核酸氨基（力场 rtp/rtf + 化学 + 文献锚定，证据清单见
`doc/acceptor_identification_evidence.md`）。

**跨力场水残基处理（2026-10-08）**：`GroupIdentifier.WATER_RESIDUES` 类属性统一入口，
pipeline 与 `_find_metal_binding`/water_bridge 检测器按力场正确排除水（CHARMM TIP3 / OPLS HO4/HO5）。

**用户基团选择与过滤（2026-10-09，--select / --pairing）**：CLI 与 `Pipeline.run()` 新增
`--select`（MDAnalysis 选择语法，可重复/单次多值，各定义独立原子集合）与 `--pairing`
（`any` 默认 / `between` 仅跨 select 对）参数，基于 `tuple_filter` 机制（检测器零改动）。
规则：**基团保留 ⇔ 全部原子完整属于某一个 select**；`group_type=="water"` 桥接水恒属
隐式"水侧"（不可关闭、不参与配对）；select 重叠/空池等歧义一律友好报错（`error: ...`）。
显式选水（如 `--select "resname SOL"`）时水残基 H_donor/H_acceptor 豁免 WATER_RESIDUES
排除，可参与蛋白-水氢键。设计见 `doc/group_selection_design.md`。

**疏水-芳香重叠标记（2026-11-14，--mark-redundant）**：`DuIvyInteractions/redundancy.py`
的 `pi_overlap_flags()` 以原子级 × 逐帧判定疏水对-帧是否落在活跃 π-π 环对内；
`Interaction.flags["redundant_pi_stacking"]` 与 existence 取交集。CLI 只跑 hydrophobic 时
自动补跑 pi_stacking（保留 h5），仅本次 hydro/pi 均成功才以“临时文件 + `os.replace`”原子
写回；未请求 hydrophobic 或使用 per_tuple 直接报错。h5 新增可选 `flags/` 组（format 1.0
不变），CSV 增加 `avg_redundant_pi_stacking` 列；xvg/xpm 不删除/不过滤。two_pass 与
per_frame 基线一致：67 对/749 对-帧（per_frame 2351 对 vs two_pass 2366 对，差异仅来自
候选策略；2026-11-16 裁决移除 per_frame 的同残基聚合——疏水是原子级相互作用，不允许
同残基去重）。设计见 `doc/redundancy_marking_design.md`。

**未实现**（详见 `doc/TODO.md`）：`utils/output.py`、基团识别结果逐个人工核对
（自动核查工具已建，4 力场完成核查，见 `doc/group_identification_review.md`）、
长轨迹 PerFrame 内存优化等。

## 测试约定（2026-09-30）

- **策略一（per_tuple）不跑**：`Tests/unittests/test_*.py`（**无策略后缀** = per_tuple 策略）处于"**可能被舍弃**"状态。跑测试时**跳过**策略一，只跑策略二（`*_per_frame.py`）与策略三（`*_two_pass.py`）。
- 跑"全量测试"用**显式文件列表**（剔除无后缀的 `test_<type>.py`），不要 `pytest Tests/unittests/` 无差别跑。
- per_tuple 与 per_frame/two_pass 共用同一基团集合（Group 由同一 Identifier 产出），基团修复后只需同步 per_frame/two_pass 的断言基线。
- **Web 测试**：显式文件列表为 `Tests/unittests/test_web_*.py`（50 个）+ `test_residue_hotspots.py` + `test_h5_run_meta.py`（共 52 个文件，pytest 收集约 1300 项）。
- **Web 测试环境**：用 `/home/hanyl/.micromamba/envs/mamba/bin/python -m pytest`（该环境有 pytest / MDAnalysis 2.10 / 可读 tpr）；DIP 环境没有 pytest。
- Web 测试是纯服务端 + 静态断言（无浏览器），不要新增需要浏览器的测试；其中 `test_web_load_modal.py` 与 `test_web_structure_race.py` 在 `node` 可用时用 `node -e` 执行前端脚本里的真实函数做校验，`node` 缺失时自动 skip。

## 常用命令

```bash
# tpr dump（⚠️ 必须用 DIP 环境的 gmx，MDsoftware 的 gmx 跑不起来）
/home/hanyl/.micromamba/envs/DIP/bin/gmx dump -s <md.tpr> > dump.txt 2> dump.log

# 启动 Web UI（默认 127.0.0.1:8888，端口占用顺延，自动打开浏览器）
dii web --port 8888

# 全量 Web 测试（纯服务端 + 静态断言，无浏览器）
/home/hanyl/.micromamba/envs/mamba/bin/python -m pytest \
    Tests/unittests/test_web_*.py \
    Tests/unittests/test_residue_hotspots.py \
    Tests/unittests/test_h5_run_meta.py
```
