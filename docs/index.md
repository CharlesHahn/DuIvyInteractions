# DuIvyInteractions 文档

基于 MD 拓扑力场参数的分子间相互作用判定工具。

**核心思路**：直接从 GROMACS tpr 拓扑读取力场原子类型来识别化学基团——基团鉴定基于力场参数本身，而非从坐标重建化学结构。这一做法直接复用 MD 拓扑中的力场类型语义（如 GAFF `ca`、CHARMM `CG2R61`、OPLS `CA` 等），结果**确定**（同一输入必得同一基团集合）且与所用**力场自洽**（化学信息来自模拟力场本身，而非第三方推断）；与依赖 OpenBabel（PLIP）/ RDKit（ProLIF）从坐标重建键序、芳香性与加氢的路线相比，不丢弃 MD 拓扑化学信息，也不引入重建不确定性。

## 特性概览

**多力场支持（4 力场）**：基团识别覆盖 Amber 家族（amber03/94/96/99/99sb/99sb-ildn/GS/14sb + GAFF）、GROMOS 53A6/54A7、CHARMM36/C36m（含 CGenFF）、OPLS-AA/L。识别器由 `IDENTIFIER_CLASSES` 注册表统一管理（`DuIvyInteractions/group_identifiers/__init__.py`），`dii run --ff` 可选 4 力场；水残基名（`WATER_RESIDUES`）按力场区分（Amber SOL/HOH/WAT、GROMOS SOL、CHARMM TIP3、OPLS HO4/HO5），保证水桥/金属配位检测正确排除水。

**8 类相互作用**：氢键、π-π 堆积、盐桥、疏水相互作用、卤键、金属配位、水桥、π-阳离子。每类提供 per_frame 与 two_pass 两种现行检测策略（per_tuple 策略处于待定状态），结果统一为 `List[Interaction]` 并存储为 HDF5。

**水链分析（独立子命令）**：`dii water-chain` 逐帧计算两组原子选择之间的最短水链，输出独立格式的 `water_chain.h5`（`kind=water_chain`，含 `query/`、`frames/`、`summary/`、`participation/` 与可选 `run/`）。它是**独立子命令，不是第 9 类 interaction**——`dii run` 仍只检测上述 8 类；水链 h5 不写坐标/原子索引，也不与 interaction h5 混用。端点可按接触（CLI 默认）或氢键（Web 固定）判定，详见[水链分析](guide/water_chain.md)。

**两段式架构**：

1. **基团鉴定**（与帧无关、只做一次）：tpr 原子类型 + 键合图 + 显式 H + 电荷 → 确定性识别基团（供体/受体/芳香环/带电/疏水/卤素/金属/水）。H 键受体判定经 A1 修复（2026-09-30）：剔除带 H 的非受体 N 类型，证据清单见 `doc/acceptor_identification_evidence.md`。
2. **几何判定**（逐帧）：按距离/角度/平面临近判据 → 每帧相互作用列表 → 时间统计。

**用户自定义基团选择与过滤**：`dii run --select/--pairing` 基于 MDAnalysis 选择语法把分析范围限定到用户指定的基团集合（参与池）与配对规则——`--select` 定义若干独立原子集合，基团须完整属于某一个 select 才保留；`--pairing between` 仅保留跨 select 的候选对（适用于蛋白-蛋白/蛋白-配体界面）；水作为隐式"水侧"恒定可用；语法错误、空选择、select 间重叠等歧义状态一律友好报错。详见[命令参考](guide/command)。

**Web 交互界面（0.3.0）**：`dii web` 在本地浏览器中直接浏览 h5 结果——多数据源并存、类型总览、pairs × frames 矩阵、帧检查器、聚合表/CSV、残基热点，以及基于 Mol\* 的单对 3D 视图（残基级棍棒 + 基团中心连线，支持 P/T 分色）。也可从 `/run` 表单在后台发起 `dii run`，实时查看日志并取消任务；`/water-chain` 页面提供水链的后台计算、逐帧表、conserved waters、长度直方图与 3D 水链，并可用标题栏 `load water_chain.h5` 载入已有水链 h5（`+ load` 面向 interaction h5）。默认只监听 `127.0.0.1`，不提供文件上传。详见[Web 界面使用指南](guide/web.md)。

**真实测试案例（3 力场）**：Amber KRAS–RBD D927（含 GNP/Mg 金属中心）、GROMOS 53A6（130 残基蛋白 + 6 配体 ZIN1–6）、CHARMM36 SMO–BST（Smoothened–β-谷甾醇，Mendeley v94vzbwzf3，含删水复合物与全原子 63055 SOL 水两套 tpr，64 项测试）三套真实 MD 数据均有集成测试覆盖（`Tests/test_MD_case_*` 与 `Tests/unittests/`），8 类相互作用的检测均在真实数据上验证（SMO-BST 体系无卤素/金属中心，此两类以零结果断言覆盖）。

## 快速开始

```bash
dii run -t md.tpr -f md.xtc -o out/ --ff amber      # 检测 → h5（--ff 可选 amber/gromos/charmm/opls）
dii export -i out/hydrogen_bond.h5 -o out_export/  # 导出 xvg/xpm/csv + 概览
dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 \
    --from "resid 1" --to "resid 100"                # 独立子命令：逐帧最短水链 → 独立 h5

pip install "duivyinteractions[viz]"                # Web 可选依赖
dii web                                             # 本地浏览 h5；可在 /run 与 /water-chain 发起计算
```

```{toctree}
:maxdepth: 1
:caption: 使用指南

guide/index
```

```{toctree}
:maxdepth: 1
:caption: 参考手册

reference/index
```

```{toctree}
:maxdepth: 1
:caption: 其他

changelog
```
