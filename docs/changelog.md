# 变更日志

## v0.3.0（2026-12-09）

### 水链分析

- 新增 `dii water-chain -t md.tpr -f md.xtc -o water_chain.h5 --from <selection> --to <selection>`：逐帧计算两组原子间的最短水链，输出独立 h5；支持 `--max-waters`、氢键距离/角度与端点模式
- Web 新增 `/water-chain` 页面：路径载入或后台任务、逐帧统计、3D 水链、长度直方图、全最短路径与 PBC 显示展开
- 水链 h5 可独立载入与下载，结果与交互分析解耦，不再依赖重新跑轨迹

### 运行日志

- `dii run` 每次运行向输出目录追加写 `dii-run.log`：运行头（时间/命令行/cwd/版本）+ stdout/stderr；失败也记录；日志不可写只警告、不中断检测
- Web 任务页的完整日志优先读取该文件，文件不存在时回退进程内日志

### Web 导出与矩阵行上限

- 单对页新增 CSV（逐帧数据）与 PNG（曲线图）导出
- 类型页新增 `xvg/xpm (zip)`：与 CLI `dii export` 同源的单类型导出包
- 矩阵新增 `rows` 行数上限（默认 200，可选 100/200/500/1000/all）与 `/api/matrix` 的 limit/offset/matched 字段；服务端仍先过滤排序全部行再切片

### Web 交互与工作流

- 总览数据集支持 reload（重解析 h5 并丢弃该数据集旧 3D 结构）
- 任务页支持参数复用（`/run?job=`；失败/取消任务也可复用）
- 热点页类型 chip 可下钻到按残基筛选的类型页；同类型多 h5 歧义时回退纯文本
- Web 下载 CSV 对公式危险前缀（`= + - @`、Tab、CR）加 `'` 前缀
- 目录浏览器：`use this folder` 以路径输入框为准，初始路径取 `--root`；目录列表失败时仍可选用当前路径（不再永久灰色）

### Web 审查修复

- 修复 pjax 换页后结构表单/浏览按钮失效（改为 document 级事件委托）
- 导出增加规模上限（> 2000 万 pair-frame 返回 413）；zip 成员名安全化，metric 名冲突加 `metric_` 前缀
- 矩阵 API 负数 `limit`/`offset` 返回 422

### Web 原生控件与 PNG 修复

- 曲线 PNG 导出改用 Plotly 官方 `downloadImage`，并在 CSP 中放行 `blob:` 图片（修复 `[object Event]`）
- 3D 播放/倍速/截图恢复 Mol* 原生控件/面板，移除自定义按钮与实现
- PNG 错误提示 4 s 自动消失，不再常驻

### 全局审查修复

- 目录浏览器 browse 委托误伤 run 页（限定 `#structureForm`）
- `_structure_mismatch` 相对/绝对路径指纹统一；pair 单快照与帧数一致性
- 多 Interaction h5 热点类型过滤修复
- pair CSV 413 误判、负数 CSV 前缀、job 日志漏行、rows 计数
- pjax CSP 整页升级、data-once onload 登记、异步导航代次、teardown、pair 切换 breadcrumb/frame/legend
- 死代码清理、modal/recent jobs partial 去重

## v0.2.0（2026-11-29）

### Web 可视化

- 新增 `dii web` 本地 Web 界面：多数据源并存、类型总览、pairs×frames 矩阵、单对下钻、帧检查器与 CSV 下载
- 3D 结构视图（Mol\*）：原生轨迹逐帧切换、相互作用残基棍棒显示、基团中心连线与 P/T 分色
- 残基热点分析：数据集级/类型级热点残基、各分子分布柱状图
- Web 发起计算：`dii run` 表单、后台任务、实时日志、取消与任务历史
- h5 新增可选 `run/` 溯源组；类型页 metadata 展示运行参数、输入指纹与等价命令
- 安全加固：token、root 边界、文件浏览白名单、安全响应头
- 打包修复：wheel 纳入 `web/templates`、`web/static` 与 vendored Mol\*/Plotly 资源

## v0.1.0（2026-11-17）

### 2026-11-14

- **疏水-芳香重叠标记（TODO #2）**：`dii run --mark-redundant` 在检测后把与 π-π 堆积重叠的疏水对-帧标记到 `Interaction.flags`（键 `redundant_pi_stacking`），**只标记、不删除**：
  - 原子级 × 逐帧；`flags = overlap & existence`，保证 `flags ⊆ existence`
  - 只跑 `hydrophobic` 时自动补跑 `pi_stacking`（保留其 h5）；已请求 π-π 时不重复补跑
  - 标记写回采用同目录临时文件 + `os.replace` 原子替换；仅本次 hydro/pi 均成功才标记
  - `hydrophobic.h5` 新增可选 `flags/` 组（format 1.0 不变）；`dii export` 的 summary CSV 增加 `avg_redundant_pi_stacking` 列（活跃帧中 True 的比例），xvg/xpm 不过滤
  - 无 `hydrophobic` / `per_tuple` 直接报错；hydro/pi 失败时不写 flags 且非零退出
  - 实测 D927（同残基聚合移除后）：two_pass 2366 对 / 67 对 / 749 对-帧；per_frame 2351 对 / 67 对 / 749 对-帧
  - 设计/审查：`doc/redundancy_marking_design.md`

### 2026-11-16

- **移除疏水同残基去重**（用户裁决：疏水是**原子级**相互作用，同残基去重丢弃真实的原子对接触、影响数据准确性；PLIP `refine_hydrophobic` 规则 2/3 不采用）：
  - 删除 per_frame `_deduplicate`（跨帧全局决策 + "全 key 最优"连锁删除，D927 实测 37% 接触组整组消失）与 per_tuple `_post_process`（死代码）
  - 移除后两策略基线对齐：标记数一致（67 对 / 749 对-帧）；对数残差（2351 vs 2366）仅来自候选策略
  - 测试基线更新：D927 per_frame 705→2351；CHARMM 25→157、GROMOS 16→79（旧值为 1001 帧全局去重的失真结果）

### 2026-11-06

- **水桥判据改为显式氢标准 + 三层配额**（`per_frame` / `two_pass`）：
  - 两侧各判一个氢键（Baker & Hubbard 1984）：供体侧 `H···Ow ≤ 2.5 Å` 且 `D-H···Ow ≥ 120°`；受体侧 `Hw···A ≤ 2.5 Å` 且 `Ow-Hw···A ≥ 120°`
  - 保留"水在中间"约束：`∠(供体H–Ow–受体A) ∈ [71°, 140°]`（PLIP `omega` 语义）
  - 三层配额（逐帧）：每个水 H 最多 1 个受体、每个水 O 最多 2 个供体、每水最多 2 桥
  - 指标改为 `dist_h_ow` / `angle_dh_ow` / `dist_d_ow` / `dist_hw_a` / `angle_ow_hw_a` / `dist_ow_a` / `angle_h_ow_a`（旧 `dist_dw`/`dist_wa`/`theta`/`omega` 停用）
  - `per_tuple` 策略（已不被维护）保留旧 PLIP 判据
  - 设计文档：`doc/water_bridge_design.md`

## v0.0.4（2026-10-14）

### 2026-10-14

- **周期边界（PBC）处理（全部 8 类 × two_pass/per_frame）**：按最小镜像（MIC）约定处理周期边界条件下的相互作用——
  - **距离类**：疏水、金属配位——候选发现改 `capped_distance/self_capped_distance(method='pkdtree', box)`，逐帧距离 `calc_bonds(box)`
  - **距离+角度类**：氢键、水桥——角度 `calc_angles(box)`（氢键 D-H···A 顶点 H；水桥 theta 顶点供体 H、omega 顶点水 O）
  - **距离+角度（R-padding 择优）**：卤键——acc_angle 经 acceptor R-padding 展开-还原 + `calc_angles(box)` + argmin 择优
  - **聚合坐标类**：盐桥（电荷中心）、π-阳离子、π-堆积——原子先以基团第一原子为参考做 MIC 回绕（`minimize_vectors` 展平-回绕-还原）再聚合/算法向量，投影偏移的 t 向量也做 MIC
  - 架构：基类 `run_pass2` 统一模板 + 3 个 protected 钩子（`_build_indices_from_sparse`/`_init_metrics`/`_get_box`），8 个 two_pass 子类仅覆盖钩子（消除约 300 行重复）；`per_tuple` 策略（可能被舍弃）未启用 PBC
  - 设计文档：`doc/pbc_design.md`（含两轮对抗性审查修正：基类 box 传参 TypeError、投影偏移 t 向量 MIC 等）
- **PBC 单测**：`Tests/unittests/test_pbc.py`（30 项）——跨盒距离/角度/聚合回绕、下界、无盒退化、退化构型、三斜盒、未包裹坐标、边界两阶段一致性
- **真实数据验证**：KRAS-RBD（Amber）8 类型 × 2 策略新旧逐 pair 逐帧 existence 对比全部一致（PBC 化未改变非跨盒判定）；对抗性审查确认判定标准（阈值/apply_threshold/metric_names）零改动
- **识别器 H 选择非确定性登记**（对抗性审查发现，`doc/TODO.md` item 18）：含等价氢残基（ARG 胍基 HH21/HH22 等）供体基团的 H 选择受 Python 哈希顺序影响跨运行不完全确定，与 PBC 无关，另案修复

## v0.0.3（2026-10-09）

### 2026-10-09

- **CLI 用户基团选择与过滤**：`dii run` 新增 `--select`（MDAnalysis 选择语法，可重复出现或单次多值，每个值定义一个**独立**的原子集合，不合并）与 `--pairing`（`any`/`between`，默认 `any`；`between` 仅保留跨 select 候选对，需 ≥2 个 select）；基团须**完整属于某 select** 才保留、select 间原子重叠报错、显式选水豁免水排除（方案 A）；`Pipeline.run()` 同步新增 `select`/`pairing` 参数。设计见 `doc/group_selection_design.md`
- **文档同步**：docs/ 与 docs_en/ 中英双站同步该功能（command/quickstart/api/concepts/glossary/limitations/changelog）；`CLAUDE.md` 重命名为 `AGENTS.md`（目录结构、使用示例、阶段五状态同步）；`skills/duivyinteractions-skill/SKILL.md` 能力边界与参数说明对齐（--ff 四力场、--select/--pairing）

## v0.0.2（2026-10-09）

### 2026-10-09

- **CHARMM36 真实测试案例（SMO-BST）**：新增 CHARMM36 真实测试数据（Smoothened–β-谷甾醇复合物，CHARMM36 + CGenFF + SPC/E 水，GROMACS 2018.1，来源 Mendeley v94vzbwzf3，Omar et al. 2020, *Data in Brief*）与 64 项真实数据测试（识别器 28 项 + 策略二/三各 16 项 + 水桥 4 项）；含两套 tpr（删水复合物 / 全原子 63055 个 SOL 水）；真实数据测试覆盖全部 8 类相互作用（SMO-BST 体系无卤素/金属中心，卤键与金属配位以零结果断言覆盖）
- **测试输出 gitignore**：`Tests/interaction_h5data/` 整目录加入 `.gitignore`（测试运行生成的 h5/csv/xpm 等产物，不进入版本库）

### 2026-10-08

- **跨力场水残基处理**：`GroupIdentifier.WATER_RESIDUES` 类属性成为统一入口（amber={SOL,HOH,WAT}、gromos={SOL}、charmm 含 TIP3、opls 含 HO4/HO5）；`_find_water` / `_find_metal_binding` 改用 `self.WATER_RESIDUES`（修复金属配位水漏排）；water_bridge 检测器按 water 组原子集合数据驱动排除水供体/受体（不依赖残基名，跨力场通用）
- **测试约定（策略一不跑）**：per_tuple 策略（无策略后缀的 `test_*.py`）标注"可能被舍弃"；全量测试改用显式文件列表，只跑策略二（`*_per_frame.py`）与策略三（`*_two_pass.py`）

### 2026-10-06 ~ 10-07

- **GROMOS 53A6 真实数据集成测试**：基于 `gromos53a6_md.tpr`（130 残基蛋白 + 6 个配体 ZIN1-6）的识别器 + 策略二/三集成测试；断言基线标注"尚未经人工核验"（除芳香环/带电残基与蛋白序列交叉对照外）
- **GROMOS 真实测试数据**：新增 `Tests/test_MD_case_gromos/`；amber 真实测试目录重命名 `test_MD_case` → `test_MD_case_amber`

### 2026-10-04

- **4 力场识别器可用**：GROMOS 53A6/54A7、CHARMM36/C36m、OPLS-AA/L 基团识别器合入 dev（各含合成 SystemData 单元测试）；`IDENTIFIER_CLASSES` 注册表 amber/gromos/charmm/opls 齐备，`dii run --ff` 可选 4 力场

### 2026-09-30

- **H 键受体误判修复（A1，4 力场）**：剔除带 H 的非受体 N 类型（普通酰胺/铵/带 H 吡咯/胍基），保留 Pro N、His 无 H 吡啶、中性胺、核酸氨基；按力场分别以类型 + H 邻居计数（Amber）、rtf 类型（CHARMM）、类型表（OPLS）、结构判据（GROMOS）实现；逐项判定依据见 `doc/acceptor_identification_evidence.md`
- **三待查项查证落地**：逐一核实 GAFF `n2`（亚胺型 sp2 N，按官方类型表判为受体）、CGenFF `NG*`（按官方 MASS 注释逐项判定留/剔）、核酸糖苷 `N*`（嘌呤 N9 / 嘧啶 N1，连糖 3 键吡咯型 → 剔除非受体）；对抗性审查修正（剔核酸糖苷 `N*`、锁定 CGenFF 配体测试），判定证据见 `doc/acceptor_identification_evidence.md`
- **调研与设计文档**：多力场兼容性调研（GROMOS/CHARMM/OPLS 对应评估）、GROMOS 识别器设计方案、竞品调研系列 + 论文框架 v1

### 2026-09-28

- **英文文档站点**：新增 `docs_en/`（独立 ReadTheDocs 项目）并由 CLI 同步英文化

## v0.0.1（2026-09-19）

### 2026-09-18 ~ 09-19

- **国际化与发布**：CLI 消息英文化 + 双语 README；补齐 PyPI 元数据（许可证 GPL-3.0）并发布 v0.0.1 初版包
- **测试补强**：GmxTprDumpReader / Pipeline / DII CLI 单元测试、h5 加载错误路径、读取器一致性测试
- **中文文档专业化修订**：清除营销话术、补全细节、修正技术准确性问题

### 2026-09-17

- **文档对抗性修订**：新建中文用户文档站点（guide + reference）；优化主 index 目录结构；修复 MyST 内部交叉引用；修正结果解读中疏水/卤键标签格式、h5 字符串 metric 存储机制描述

### 2026-09-16

- **XPM bug 修复**：绕过 DuIvyTools `refresh_by_value_matrix` 重映射，新增 `_build_discrete_xpm` 手动构建 Discrete XPM（value_matrix 即颜色索引，colors/notes 按索引对齐），修复值集合不完整时热力图颜色错位
- **dii export 增强**：遍历全部 Interaction（同类型重复加序号），空数据/0 帧跳过导出，损坏 h5 友好报错，pair_indices 拒绝 bool + 保序去重
- **h5 序列化加固**：metadata 支持 numpy 类型兜底序列化；path 参数类型校验（拒绝 BytesIO/None 垃圾文件）
- **依赖补全**：pyproject 新增 `h5py` / `scipy` / `DuIvyTools`
- **对抗性测试**：新增 XPM 手动构建（9 例）、DII export（4 例）、path 校验（4 例）测试

### 2026-09-14

- **命令行工具**：新增 `dii run`（相互作用检测 + h5 保存）与 `dii export`（导出 xvg/xpm/csv + 概览）
- **Pipeline 编排**：串联 Reader → Identifier → Detector → h5 保存

### 2026-09-05 ~ 09-13

- **结果序列化**：HDF5 无损存储/加载（Interaction/Group/Atom 全量 roundtrip）
- **导出器**：InteractionExporter 基类 + 8 个子类（xvg/xpm/CSV）；CSV 汇总、π堆积类型三值 XPM
- **结果时间序列**：Interaction 增加 times 字段

### 2026-08-12 ~ 09-03

- **相互作用检测**：8 种类型 × 3 策略（PerTuple / PerFrame / TwoPass）全部实现
- **TwoPass 性能优化**：水桥用 KDTree 预筛后耗时从 65h 降至 ~5s
- **目录重构**：`input_readers` → `system_readers`，新增 `io/` 目录

### 2026-08-11（基团识别完成）

- 基团识别模块完成（Amber 力场）
- 从 tpr 到官能团全链路打通（D927 体系验证）
- 类型映射表对 Amber 全家族（amber03/94/96/99/99sb/99sb-ildn/GS/14sb + GAFF）零冲突