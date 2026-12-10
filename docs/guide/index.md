# 使用指南

本部分面向**最终用户**（计算化学与结构生物学研究者）：如何安装、快速上手、使用 `dii` 命令、在 Web 界面中交互查看结果、解读结果。

## 概述

DuIvyInteractions 是一个基于 MD 拓扑力场参数的分子间相互作用判定工具。其核心思路是**直接从 GROMACS tpr 拓扑读取力场原子类型来识别化学基团**，而非像 PLIP/ProLIF 那样从坐标重建化学结构（键序、芳香性、加氢），因此不会丢失 MD 拓扑中已有的化学信息，结果**确定**且与所用**力场自洽**。

当前版本（包版本 0.3.0，`pyproject.toml`）功能要点：

- **两段式架构**：① 基团鉴定——只做一次、与帧无关，从 tpr 的原子类型 + 键合图 + 显式 H + 电荷确定性地识别基团（供体/受体/芳香环/带电/疏水/卤素/金属/水）；② 几何判定——逐帧按距离/角度/平面临近判据判定相互作用，再做时间统计。
- **4 个力场识别器**（`DuIvyInteractions/group_identifiers/__init__.py` 的 `IDENTIFIER_CLASSES` 注册表）：Amber 家族（amber03/94/96/99/99sb/99sb-ildn/GS/14sb 蛋白 + GAFF/GAFF2 配体）、GROMOS 53A6/54A7、CHARMM36/C36m（含 CGenFF）、OPLS-AA/L。`dii run --ff` 的取值（`amber`/`gromos`/`charmm`/`opls`）与之一一对应。
- **8 类相互作用**：氢键、π-π 堆积、盐桥、疏水、卤键、金属配位、水桥、π-阳离子（`pipeline.py` 的 `ALL_INTERACTIONS`）。
- **水链分析（独立子命令）**：`dii water-chain` 逐帧计算两端原子选择之间的最短水链，输出独立格式的 `water_chain.h5`（顶层 `kind=water_chain`，含 `query/`、`frames/`、`summary/`、`participation/` 与可选 `run/`）。它**不是第 9 类 interaction**——`dii run` 仍只检测上述 8 类；端点可按接触（CLI 默认）或氢键（Web 固定）判定，详见[水链分析](water_chain.md)。
- **检测策略**：`two_pass`（默认；两轮遍历 + KDTree 预筛 + 稀疏存储，性能最优）与 `per_frame`（逐帧向量化）为现行策略；`per_tuple`（逐候选组遍历）处于"可能被舍弃"状态，仅作对照参考。
- **用户自定义基团选择与过滤**：`dii run --select/--pairing` 基于 MDAnalysis 选择语法限定参与池与配对规则——基团须完整属于某一个 select 才进入参与池，`--pairing between` 仅保留跨 select 的候选对（蛋白-蛋白/蛋白-配体界面、分子内分析），水恒属隐式"水侧"；歧义/空状态一律友好报错。详见[命令参考](command)。
- **结果存储与导出**：HDF5 序列化（格式版本 1.0，`io/h5.py`）+ xvg/xpm/CSV 导出（`dii export`，与 GROMACS/DuIvyTools 工具链兼容）。
- **Web 交互界面**：`dii web` 在本地浏览器中浏览 h5 结果——多数据源、类型总览、pairs × frames 矩阵、逐帧检查、聚合表/CSV、残基热点，以及基于 Mol\* 的单对 3D 视图（残基级棍棒 + 基团中心连线）；也可从 `/run` 表单在后台发起 `dii run`，实时查看日志并取消任务。`/water-chain` 页面提供水链后台任务、逐帧表、conserved waters、长度直方图与 3D 水链。默认只监听 `127.0.0.1`，不提供文件上传。详见[Web 界面使用指南](web.md)。
- **真实测试案例（3 力场）**：仓库自带 3 套真实 GROMACS 数据——Amber KRAS-RBD D927（116,383 原子，含 GNP/Mg²⁺）、GROMOS 53A6（130 残基蛋白 + 6 配体）、CHARMM36 SMO-BST——配套 `Tests/unittests/` 集成测试覆盖全部 8 类相互作用；OPLS-AA 的基团识别由单测验证（暂未配套真实轨迹数据）。

可靠性说明（当前代码状态，2026-11-30）：

- **H 键受体判定（A1 修复）**：跨力场剔除带 H 的非受体 N 类型（普通酰胺/铵/带 H 吡咯/胍基），保留 Pro N / His 无 H 吡啶 / 中性胺 / 核酸氨基；逐项证据见 `doc/acceptor_identification_evidence.md`。
- **跨力场水排除**：水残基名由 `GroupIdentifier.WATER_RESIDUES` 类属性统一管理（Amber `{SOL,HOH,WAT}`、GROMOS `{SOL}`、CHARMM `{TIP3,HOH,SOL,WAT}`、OPLS `{HOH,HO4,HO5,SOL,WAT}`），水桥/金属配位检测据此正确排除水。
- **周期边界（PBC）处理**：全部 8 类相互作用 × `two_pass`/`per_frame` 策略已按最小镜像（MIC）约定处理周期边界——距离/角度直接 MIC，电荷中心/环心等聚合坐标先回绕再聚合，跨盒近邻（如水桥、氢键跨盒对）正确检测；设计见 `doc/pbc_design.md`。
- **疏水-芳香重叠标记**：`--mark-redundant` 以原子级 × 逐帧标记与 π-π 重叠的疏水对-帧（只标记不删除），h5 可选 `flags/` 组 + CSV 列；设计见 `doc/redundancy_marking_design.md`。
- 已知限制（GROMOS 配体不支持、水桥 per_tuple 旧判据、疏水-芳香默认未删除等）见{doc}`/reference/limitations`。

## 阅读路径

- **安装**：见[安装与环境配置](install)。
- **快速上手**：用真实测试数据跑通完整流程，见[快速上手](quickstart)。
- **命令参考**：`dii run` / `dii water-chain` / `dii web` / `dii export` 的全部参数与行为，见[命令参考](command)。
- **水链分析**：水链的科学语义、端点选择注意、CLI、h5 与 Web 用法，见[水链分析](water_chain.md)。
- **Web 界面**：启动、载入数据、矩阵/3D/热点与 Web 发起计算的完整用法，见[Web 界面使用指南](web.md)。
- **结果解读**：xvg/xpm/csv 每类文件的格式与含义，见[结果解读](result)。

```{toctree}
:maxdepth: 1
:caption: 快速开始

install
quickstart
```

```{toctree}
:maxdepth: 1
:caption: 使用参考

command
water_chain
web
result
```
