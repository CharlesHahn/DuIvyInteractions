# 参考手册

本部分面向**想理解原理与自定义的科研用户**：软件核心概念、力场类型映射、基团识别规则、相互作用判据、数据格式、Python API 与扩展方法等技术细节。

## 当前状态概览

DuIvyInteractions 0.3.0 的参考实现状态如下（与代码——`DuIvyInteractions/`——逐项对应）：

- **两段式架构**：① 基团鉴定——只做一次、与帧无关，从 tpr 原子类型 + 键合图 + 显式 H + 电荷确定性地识别基团；② 几何判定——逐帧按距离/角度/平面临近判据判定 8 类相互作用。详见[核心概念](concepts)、[基团识别规则](group_rules)与[相互作用判据](criteria)。
- **4 力场识别器**：Amber 家族（蛋白 + GAFF/GAFF2）、GROMOS 53A6/54A7、CHARMM36/C36m（含 CGenFF）、OPLS-AA/L，经 `IDENTIFIER_CLASSES` 注册表统一管理；水残基排除用各识别器自带的 `WATER_RESIDUES` 类属性（跨力场正确排除 CHARMM TIP3、OPLS HO4/HO5 等）。详见[力场类型映射](force_field)与[Python API](api)。
- **8 类相互作用 × 3 策略**：`two_pass`（默认，性能最优）/ `per_frame`（现行）/ `per_tuple`（策略一，处于"可能被舍弃"状态）；H 键受体判定已完成 A1 修复（剔除铵/胍基/带 H 吡咯等非受体 N，证据见 `doc/acceptor_identification_evidence.md`）。
- **水链分析（独立子命令）**：`dii water-chain` 逐帧计算两端原子选择之间的最短水链，输出独立格式的 `water_chain.h5`（`kind=water_chain`），不属于 8 类 interaction；Web 提供 `/water-chain` 页面。CLI 默认 `contact`（4.0 Å 重原子接触），Web 固定 `hbond`（H···O ≤ 2.5 Å、D–H···O ≥ 120°）；详见[水链分析](../guide/water_chain.md)与[数据格式](data_format)。
- **存储与导出**：HDF5（格式版本 1.0）无损序列化 + 8 个导出器输出 xvg/xpm/csv；命令行 `dii run` / `dii export`。详见[数据格式](data_format)与[命令参考](../guide/command.md)。
- **Web 界面**：`dii web` 直接读取 h5，提供多数据源总览、pairs × frames 矩阵、帧检查器、聚合表/CSV、残基热点与 Mol\* 单对 3D 视图；`/run` 表单可在后台发起 `dii run`。3D 采用残基级棍棒与基团中心连线，不是原子对级表达；默认只监听回环地址，非回环绑定自动生成 token。详见[Web 界面使用指南](../guide/web.md)。
- **用户基团选择与过滤**：`dii run` 支持 `--select`（MDAnalysis 选择语法，可重复/多值，每个值定义独立原子集合）与 `--pairing`（`any`/`between`，默认 `any`）限定参与池：基团须完整属于某一个 select 才保留，`between` 仅保留跨 select 候选对，显式选水可豁免水排除；几何选择按第一帧静态求值。详见[Python API](api)、[术语表](glossary)与[已知限制](limitations)。
- **真实测试数据**：Amber KRAS-RBD D927、GROMOS 53A6（蛋白 + 6 配体）、CHARMM36 SMO-BST 三套真实 MD 数据（`Tests/test_MD_case_*`），8 类相互作用全覆盖。
- **周期边界（PBC）处理**：全部 8 类相互作用 × `two_pass`/`per_frame` 策略已按最小镜像（MIC）约定处理周期边界（距离、角度、电荷中心/环心聚合坐标与投影偏移），`per_tuple` 策略未启用 PBC。详见[已知限制](limitations)与设计文档 `doc/pbc_design.md`。
- **水桥判据（显式氢）**：`per_frame`/`two_pass` 两侧各判一个氢键（H···A ≤ 2.5 Å、D-H···A ≥ 120°），并保留"水在中间"约束（∠供体H–Ow–受体A ∈ [71°,140°]）与三层配额（每水 ≤2 桥）。详见[判据](criteria)与设计文档 `doc/water_bridge_design.md`。
- **疏水-芳香重叠标记**：`dii run --mark-redundant` 以原子级 × 逐帧标记与 π-π 重叠的疏水对-帧（**只标记不删除**），h5 可选 `flags/` 组 + CSV `avg_redundant_pi_stacking` 列；只跑 hydrophobic 时自动补跑 π-π。详见[命令参考](../guide/command.md)与设计文档 `doc/redundancy_marking_design.md`。
- **范围与限制**：金属配位几何构型未匹配；Web 的 3D 为残基级表达，矩阵默认限制行数（`rows`，默认 200）但仍先构建全部行再切片等，详见[已知限制](limitations)。

```{toctree}
:maxdepth: 1
:caption: 核心概念

concepts
glossary
```

```{toctree}
:maxdepth: 1
:caption: 科学细节

force_field
group_rules
criteria
```

```{toctree}
:maxdepth: 1
:caption: 数据与扩展

data_format
api
extension
```

```{toctree}
:maxdepth: 1
:caption: 范围与限制

limitations
```
