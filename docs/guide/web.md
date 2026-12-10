# Web 界面使用指南

`dii web` 是 DuIvyInteractions 0.3.0 提供的本地 Web 界面：在浏览器中浏览已生成的 h5 结果、查看 pairs × frames 矩阵与逐帧明细、在 Mol\* 中检查相互作用结构，也可以直接从 Web 发起一次 `dii run` 计算。它面向单用户、本机优先的使用方式，默认只监听 `127.0.0.1`，**不提供文件上传**，所有输入路径都由运行 Web 服务的机器读取。`/water-chain` 页面进一步提供水链（water chain）的后台计算、逐帧统计与 3D 水链查看（见下文“Water chain 页面”）。

> Web 界面直接读取 h5，不需要先执行 `dii export`。xvg/xpm/csv 导出仍然适合离线绘图与归档；Web 适合交互式排查与展示。

## 安装 Web 依赖

Web 依赖是可选 extra `viz`，不会随基础安装自动装入：

```bash
pip install "duivyinteractions[viz]"
```

从源码安装时：

```bash
pip install -e ".[viz]"
```

`[viz]` 会额外安装 FastAPI、uvicorn、Jinja2 与 httpx。0.3.0 的 wheel 已包含 `web/templates`、`web/static` 以及随包分发的 Mol\* / Plotly 静态资源，因此运行 Web 不需要 Node.js 构建链，也不依赖 CDN。

安装后可先检查子命令：

```bash
dii web --help
```

## 启动与访问

在任意目录执行：

```bash
dii web
```

默认行为：

- 绑定 `127.0.0.1:8888`；
- 若 8888 已被占用，自动尝试 `8889`、`8890`……最多连续尝试 10 个端口（`8888`–`8897`）；全部不可用时报错退出；
- 启动后打印实际访问地址，并自动用默认浏览器打开；
- 按 `Ctrl+C` 停止服务。

终端会打印类似：

```text
[INFO] dii web serving at http://127.0.0.1:8888
[INFO] file access: unrestricted (loopback only)
[INFO] press Ctrl+C to stop
```

### 参数

| 参数 | 默认 | 说明 |
|:-----|:-----|:-----|
| `--host` | `127.0.0.1` | 监听地址。保持默认时只允许本机访问；改为 `0.0.0.0` 或具体网卡地址可让局域网访问，此时会自动生成 token |
| `--port` | `8888` | 起始端口；被占用时自动 +1 顺延，最多尝试 10 个端口 |
| `--token` | 空 | 访问 token。非回环绑定时若未提供则自动生成；回环绑定也可显式设置 |
| `--root` | 见下文 | 限制可浏览、可载入和可作为计算输入的目录范围 |

> 在回环绑定上显式设置 `--token` 时，自动打开的 URL 不会附带 token；请在地址后手动追加 `?token=...`，首次通过后即写入 cookie。

### `--root` 的默认值

- **回环绑定**（默认）：不限制文件浏览；`--root` 可额外收紧范围；
- **非回环绑定**：默认把浏览范围限制在启动 Web 服务时的当前工作目录；建议显式传入 `--root`。

`--root` 同时约束数据源路径、3D 结构的拓扑/轨迹路径，以及 Web 发起计算时的 topology/trajectory/output 路径。它不是操作系统权限的替代品：Web 进程本身能读写的文件，仍取决于运行账户的权限。

### 局域网访问

例如把结果目录限制在某个路径，并允许局域网访问：

```bash
dii web --host 0.0.0.0 --root D:\md\results
```

启动后会打印 token，以及本机回环地址和可用的局域网 URL。首次访问时在 URL 后追加 `?token=...`：

```text
http://192.168.1.20:8888/?token=<生成的 token>
```

token 验证通过后会写入 HttpOnly cookie（`dii_token`），后续页面不必再带 query 参数。token 通过明文 HTTP 传输，**不要直接把服务暴露到不可信网络**；跨机器访问建议使用 SSH 隧道或带 HTTPS 的反向代理。

### Windows 端口被系统保留

Windows 上若端口落在系统保留/排除区间，绑定可能报 `WinError 10013`。此时换一个端口即可：

```bash
dii web --port 9000
```

## 载入数据

### `+ load`

左侧栏的 `+ load` 打开载入弹窗：

- 直接输入或粘贴路径，按 Enter 载入；
- 点击 `browse…` 打开原生目录选择框（本机可用 tkinter 时）；若原生选择框不可用，则使用服务端目录浏览器；
- 服务端目录浏览器以弹窗顶部的路径输入框为准：`use this folder` 采用输入框中的路径；初始路径取 `--root`（未设置时为当前目录 `.`）；目录列表加载失败时仍可用当前路径选定，按钮不会因列表失败而永久置灰；
- 路径可以是单个 `.h5` 文件，也可以是一个目录；目录会载入其中全部 `*.h5`（不递归子目录）；
- 弹窗列出最近使用过的数据源（最多显示 5 条），点击即可重新载入。

一个 h5 文件可以包含多个 Interaction；`dii run` 生成的目录通常每个类型一个 h5，因此载入一个输出目录会得到多张类型卡片。

> `+ load` 面向 **interaction h5**。`water_chain.h5` 是独立格式（不是 Interaction h5），不能通过 `+ load` 浏览；请在 `/water-chain` 页面用标题栏的 `load water_chain.h5` 按钮载入（见下文“Water chain 页面”）。

### 多数据源并存

重复执行 `+ load` 可以同时保留多个数据源。每个数据源在左侧栏和总览页各自成组；类型重名时显示名会自动追加 `@文件名` 与序号，避免覆盖。可以单独移除某个数据源，或使用 `clear all` 清空。

已载入的数据源保存在 Web 服务进程内，不会写回 h5。重启 Web 服务后需要重新载入；最近路径列表会保留。

### `+ run`

左侧栏的 `+ run` 进入计算表单，详见下文“从 Web 发起计算”。

## 总览页

总览页按数据源分组，每个相互作用类型一张卡片，显示：

- 类型名、对数（pairs）与帧数（frames）；
- 占有率（occupancy）分布直方图；
- 该 h5 中存在的 flags 名称（如 `redundant_pi_stacking`）；
- 无数据时显示 `no data`。

点击卡片进入该类型的详情页；分组标题旁的 `hot spots` 进入该数据集的残基热点页。

每个数据集块的标题栏在 `remove` 旁提供 `reload`：重新解析该数据集的 h5 文件列表（`POST /select/reload`），便于重跑后原地刷新；reload 会丢弃该数据集已载入的 3D 结构，旧结构 key 的后续请求返回 409。

## 类型页

类型页依次提供元数据、矩阵、帧检查器、聚合表、热点与分布图。

页面顶部工具栏提供 `CSV (all rows)` 与 `xvg/xpm (zip)`；后者下载与 CLI `dii export` 同源的单类型 xvg/xpm/csv 压缩包（`GET /download/export/<type>`，含 `<type>_count.xvg`、各数值指标的 xvg、`<type>_existence.xpm`、π-堆积的 `<type>_type.xpm` 与 `<type>_summary.csv`）。

### metadata 与 run provenance

metadata 面板显示 h5 路径、类型、pairs/frames、时间范围、指标列表、flags，以及文件大小、修改时间、格式版本和文件内 Interaction 数。

若 h5 由 0.3.0 的 `dii run` 生成，还会显示 `run provenance`：

- 创建时间、`dii` 版本、力场、策略、配对方式、是否标记冗余；
- 本次运行请求的相互作用类型与 `--select` 表达式；
- topology/trajectory/output 路径与工作目录；
- `run/inputs` 记录的输入文件大小与修改时间；
- 可展开的等价命令行。

旧 h5 没有 `run/` 组时显示 `run metadata not recorded (legacy h5)`，其余功能不受影响。字段定义见{doc}`/reference/data_format`。

### pairs × frames 矩阵

- 行是基团对，列是帧；颜色表示该帧是否存在相互作用；
- 悬停单元格显示该 pair 在该帧的指标值（按需请求 `/api/cell/...`）；
- 点击矩阵行/单元格进入单对页；点击底部时间轴列头把帧检查器切到该帧；
- `matrix window` 可输入起止帧，只显示窗口内的列；窗口只影响显示，不改变数据；
- 上方的搜索、最小占有率与排序条件同时作用于矩阵和聚合表；
- `rows` 控制矩阵单次下发的行数上限（默认 200，可选 100/200/500/1000/all），页面以 `GET /type/<name>?rows=N` 渲染；`/api/matrix` 支持 `limit` / `offset`，响应含 `matched` / `offset` / `limit` / `returned`；
- π-堆积矩阵按 P/T 分色（P = 平行，T = T 型），并显示对应图例。

前端画布只绘制可见窗口；矩阵接口按 `rows` 上限切片下发（existence 以连续区段压缩），但仍在服务端先过滤、排序全部 pair 行再切片。pair 数量极大时，减少的只是下发量与前端渲染量，服务端计算量不变。

### 帧检查器

输入帧号或使用 `‹ prev` / `next ›` 切换帧，查看该帧全部活跃 pair 的标签、占有率、各指标值与 flags。单次请求默认最多返回 200 条，可继续 `load more`；点击行可进入对应单对页。

### 聚合表

聚合表列出每个 pair 的 occupancy、数值指标的均值/标准差、字符串指标众数与 flags 比例。支持：

- 按 pair 标签搜索；
- 按 occupancy / label / index 排序；
- 最小占有率过滤；
- 首屏分页与 `load more` 增量加载；
- `CSV (all rows)` 下载当前筛选与排序条件下的全部行。

### 分布与热点

- `active pairs per frame`：逐帧活跃 pair 数；
- `occupancy distribution`：pair 占有率直方图；
- `metric distributions`：仅统计活跃帧的指标 min/mean/max/std 与分布；
- `string metrics`：字符串指标（如 `pistacking_type`）的取值计数；
- `top residues · this type`：该类型下按占有率排序的残基热点与分子分段柱状图。

## 单对页与 3D 结构

点击矩阵、聚合表或帧检查器中的 pair 进入单对页。页面先给出 3D 结构区，随后是 summary、groups、指标曲线与逐帧明细。

曲线 panel 的标题栏提供 `CSV` 与 `PNG`：`CSV` 下载当前 pair 的逐帧数据（`GET /download/pair-csv/<type>/<idx>`，列为 `frame,time_ps,existence,<数值指标...>`，π-堆积额外含 `stacking_type`；原始逐帧、不下采样，NaN 为空），`PNG` 由 Plotly 在浏览器内导出当前曲线图图片。

### 结构来源

3D 视图需要 topology 与 trajectory 两个文件，均由服务端读取，不会从浏览器上传：

- **自动载入**：若 h5 带 `run/` 记录，首次打开 3D 区时会尝试按记录中的路径自动载入；成功时标记来源为 run record；
- **手动载入**：无 `run/` 记录（旧 h5）或自动载入失败时，在 `structure source` 中填写路径，或使用 `browse…` 选择；
- **指纹校验**：自动载入会比较记录的文件大小；文件缺失或大小变化时不自动加载，提示原因并预填路径，需用户确认后手动打开。

拓扑与轨迹应与生成 h5 的输入一致。3D 接口会检查 h5 的全局原子索引是否超出结构原子数，超出时返回对齐错误；它**不校验原子顺序或化学身份**，因此请使用生成 h5 时的原始拓扑/轨迹，不要用同原子数的其他结构代替。

### 3D 表达方式

- 使用随包分发的 Mol\* 渲染；
- 蛋白主链以卡通背景显示，配体/离子以棍棒显示；
- 参与该相互作用的基团以**残基级棍棒**强调，不是原子对虚线；
- 基团之间的虚线连接**基团几何中心**（水桥三组会画两段），并显示 pair 标签/距离；
- 背景中的大量水分子不绘制；只有相互作用本身涉及的基团会被强调，水桥中的桥接水作为基团出现；
- `existence` 向量条按帧显示存在性，π-堆积对同时按 P/T 分色；可用鼠标或左右方向键切换帧。
- 3D 的播放、倍速与截图使用 Mol* 原生控件/面板（视口与右侧 Controls），本页不额外提供自定义按钮。

### 帧切换与页面跳转

- 在同一结构内切帧只更新轨迹的当前帧与测量线，**不重建结构表示，也不重置相机**；
- `previous pair` / `next pair`、矩阵点击、聚合表链接在同一结构内走 pjax：复用已有 Mol\* 实例与轨迹，只更新残基棍棒、测量线与曲线/表格；切换 pair 时会重新取景；
- 若目标 pair 属于另一结构或尚未选择结构，则按结构来源重新载入；
- 单对页也提供 summary、groups（残基/原子/力场类型/电荷）、指标曲线与逐帧表；超长轨迹的曲线会按桶聚合，逐帧表保留精确值。

## 残基热点页

从总览页的 `hot spots` 或类型页的 `top residues` 进入 `/residues`：

- 数据集级：聚合该数据源当前载入的全部类型；类型级：只聚合指定类型；
- 按残基汇总占有率、活跃帧、pairs 数、伙伴数、涉及类型与各类型占比；
- 柱状图按分子（h5 的 `molecule`）分段，颜色表示该残基的主导相互作用类型；
- 支持搜索、排序、是否包含水（默认排除桥接水）；
- `CSV` 下载当前筛选结果。
- 类型 chip 链接到 `/type/<类型>?search=<残基>`；页面已按类型过滤时，残基标签同样链接到该页。同一数据集内同类型存在多个 h5、无法唯一映射时，chip 退化为纯文本，不链到部分数据页。

残基身份直接取自 h5 的 `residue_id` / `residue_name`，不做 PDB 重映射。

## 从 Web 发起计算

`/run` 表单等价于在服务端执行一次 `dii run`：

- topology / trajectory / output：服务端路径，可用 `browse…` 选择；
- force field：`amber` / `gromos` / `charmm` / `opls`；
- strategy：`two_pass` / `per_frame` / `per_tuple`；
- interactions：8 类复选框，默认全选，至少选择一项；
- advanced：`select`（每行一条 MDAnalysis 选择表达式）、`pairing`（`any` / `between`）、`mark redundant`；
- 页面实时预览等价的 `dii run` 命令。

提交后任务在后台运行，进入任务页：

- 每 800 ms 轮询一次日志增量；
- 显示状态、耗时、等价命令与日志尾部；
- 运行中可 `cancel`；取消会先 terminate，宽限后仍不退出则 kill；
- 任务结束后列出输出目录中的 `*.h5`；**需要点击 `open results` 才会把该输出目录载入为当前数据源**，不会自动载入；
- 可下载完整日志（优先读取输出目录的 `dii-run.log`，文件不存在时回退到进程内日志；格式与 CLI 相同）。
- 任务结束后提供 `reuse parameters`（`/run?job=<id>`），等价于用该任务的参数预填 `/run` 表单；完成、失败、取消后均可见，运行中隐藏。

同一时刻只允许一个运行中任务；最近任务保留 5 个，保存在进程内，重启后清空。表单不提供文件上传，所有路径都受 `--root` 约束（未设置时按上文默认范围）。

## Water chain 页面

左侧栏的 `+ water chain` 或地址 `/water-chain` 进入水链页面。它计算两组原子选择之间逐帧的最短水链，结果是一个独立的 `water_chain.h5`；**不是 interaction h5**，也不会出现在总览页的类型卡片中。

> 水链是 `dii water-chain` 独立子命令的功能，不属于 `dii run` 的 8 类相互作用。科学语义与选择注意见[水链分析](water_chain.md)。

### 输入与端点模式

- **topology / trajectory**：服务端路径，可用 `browse…` 选择。
- **from / to selection**：MDAnalysis 选择语法的起点/终点；`pick from 3D` / `pick to 3D` 可在结构视图中点选残基生成选择串。端点是**原子级**的：整残基选择会把主链 N/O 一起纳入，可能通过主链成链。
- **max waters**（默认 8）、**start**、**stop**（开区间）、**step**（即 CLI 的 `--stride`）。
- **端点模式固定为 `hbond`**：按 H···O ≤ 2.5 Å、D–H···O ≥ 120° 判定水–水边与端点附着（端点受体也可为 N/O/S，同一距离/角度阈值）；页面不提供 `contact`。要用 CLI 复现 Web 结果，必须 `--endpoint-mode hbond`（CLI 默认是 `contact`，见[命令参考](command.md)）。

### 后台任务与输出目录

- 提交后创建后台任务，页面每 500 ms 轮询进度（`done / total` 帧），运行中可 `cancel`。
- 任务 id 写入 URL 的 `?task=`；刷新页面或从历史记录返回时恢复轮询/结果，不重新计算。
- **输出目录留空**：结果写到服务端临时目录，页面提供 `download water_chain.h5`。
- **填写输出目录**：固定写到 `<目录>/water_chain.h5`——**固定文件名，覆盖旧文件**（原子替换）；页面显示 `saved to ...`，同时保留下载按钮。

### 结果视图

- **summary**：帧数、mean waters、occupancy、disconnected fraction、truncated fraction、truncated frames，以及 `waters histogram` 迷你长度直方图（水数 0..max waters 的帧数分布）。
- **frames 表**：frame、time (ps)、n_waters、connected、shortest paths、path、max waters exceeded、paths capped；默认最多显示前 200 帧，超出时表下注明。
- **waters per frame**：逐帧 `n_waters` 的 Plotly 折线/散点（`-1` 也照实绘制，便于定位断链帧）。
- **conserved waters**：按 **canonical path** 统计的参与水残基表（water / frames / fraction / max run），按 fraction 与 frames 降序取前 20；等长多路径中的其他水不计入。
- **existence 向量条**：3D 区下方的逐帧条形，`connected` 且未被上限截断的帧高亮；点击条形或按左右方向键切帧。

### 3D 水链

- 使用随包分发的 Mol\*；**播放、倍速、截图与帧切换使用 Mol\* 原生轨迹控件/面板**，页面不提供自定义播放按钮。
- 端点残基以棍棒强调，当前帧 canonical path 的水分子逐个强调；`n_waters=0` 的帧只显示端点，没有水球。
- `canonical path` / `all shortest` 切换：
  - canonical：按 `W1 → … → Wn` 顺序绘制水分子之间的连线；
  - all shortest：显示当前帧所有等长最短路径的水节点并集（去重），**不绘制有顺序的连线**（并集不定义唯一顺序）。旧 h5 缺少 `path_union_*` 时，该模式回退为 canonical path 的水集合。
- **PBC display overlay**：3D 对“端点 + 当前帧路径/并集水”生成显示用 overlay，水分子按最小镜像展开到端点或前一个水附近，使跨周期边界的水链视觉连续。该展开是**显示级**的：不改变 h5 中的残基编号与任何统计，端点本身不做坐标展开。
- 每帧 overlay 由服务端按需生成；切换帧或模式会重新请求。

### 载入已有 water_chain.h5

页面标题栏的 `load water_chain.h5` 按钮直接载入已有水链 h5，**不重算轨迹**：

- 从 h5 的 `run/` 记录恢复 topology 与 trajectory（必须有 `run/topology` 与 `run/trajectory` 且文件可读），再渲染逐帧表、conserved waters 与 3D；
- 缺少 `run/` 记录或路径不可读时返回友好错误；
- 文件选择器支持 h5：服务端文件浏览器按 `kind=h5` 过滤，原生选择框提供 `*.h5` 过滤器（另有 All files）。

> 主界面的 `+ load` 面向 interaction h5；`water_chain.h5` 不是 interaction 格式，会被跳过。请使用本页面的 `load water_chain.h5` 按钮。

## 安全边界

- 默认只绑定 `127.0.0.1`，不对外网开放；
- 非回环绑定自动生成 token；token 通过 query 首次校验后写入 HttpOnly cookie；
- Host 头白名单用于降低 DNS rebinding 风险；响应带常见安全头；
- 按页面下发两套 CSP：普通页 `script-src 'self' 'unsafe-inline'`、`connect-src 'self'`；3D 页额外允许 `'unsafe-eval'`（Mol\* 需 `new Function`），并把 `connect-src` 放宽为 `'self' data:`（WASM 经 data: URL 载入）。两套 `img-src` 均为 `'self' data: blob:`（Plotly 导出 PNG 经 blob URL 载入 SVG）。
- `--root` 限制浏览、数据源、结构和计算路径；目录浏览跳过隐藏目录，并拒绝解析后越界的符号链接；
- 不提供上传、删除或修改 h5 的接口；Web 发起的计算只会在指定 output 目录写出新结果；
- 服务端文件浏览器只列目录与 `*.h5`（结构选择时只列支持的拓扑/轨迹后缀），并有单次条目上限。

## h5 的 `run/` 溯源组

0.3.0 的 `dii run` 会在 h5 顶层写入可选的 `run/` 组，记录 topology/trajectory/output、力场、策略、select/pairing、`--mark-redundant`、创建时间、`dii` 版本、工作目录与等价 argv；`run/inputs` 另存输入文件的 size/mtime 指纹。

该组是可选的：旧 h5 没有它，`load_interactions` 与 `dii export` 的读取行为不变，`format_version` 仍为 `1.0`。Web 的类型页用它展示 provenance，单对页 3D 区用它尝试自动载入。完整字段与兼容性说明见{doc}`/reference/data_format`。

## 已知限制

- **3D 是残基级表达**：相互作用残基以棍棒强调、基团中心之间画线，不提供原子对级虚线或逐原子接触几何；
- **背景水不绘制**：只有参与当前相互作用的基团会显示，水桥的桥接水属于相互作用基团，仍会显示；
- **矩阵行数上限不减少服务端计算**：`rows` 上限（默认 200，可选 100/200/500/1000/all）只降低下发与前端渲染量，服务端仍先过滤、排序全部 pair 行再切片；尚未实现真正的服务端行分页或虚拟滚动；
- **Web 导出在内存中生成完整文件**：单对 CSV 与类型 xvg/xpm zip 都在请求线程内完整构建后返回，未做流式传输；单次导出上限 2000 万 pair-frame（`n_pairs × n_frames`；pair CSV 另按 `n_frames × (数值指标数+3)` 判断），超过返回 413，恰好等于上限允许；zip 内的交互类型/metric 名会安全化，metric 名与 `count` / `existence` / `summary` / `type` 冲突时加 `metric_` 前缀（如 `pi_stacking_metric_count.xvg`）。超大体系仍可能占用大量内存或长时间占用请求线程；
- **CSV 公式注入防护**：Web 下载的 CSV（单对、聚合表、热点与类型 summary）对以 `=`、`+`、`-`、`@`、Tab、CR 开头的字符串单元格前置 `'`；数字不变；
- **3D 载入依赖服务端文件**：topology/trajectory 必须在 Web 进程可读且位于 root 内；自动载入要求 `run/` 记录存在且文件大小未变化；对齐检查只验证原子索引范围，不验证原子顺序/化学身份；
- **3D 首次加载体积**：进入任一单对页的 3D 需下载完整拓扑（大小随体系原子数增长；本仓库 Amber 测试体系的 mmCIF 为 9.6 MB）与轨迹文件（本仓库 Amber 测试体系为 43.7 MB）；当前未做跨会话持久缓存，刷新页面会重新下载；
- **单用户、进程内状态**：数据源、任务与最近任务列表不持久化到数据库；多用户共享同一服务时没有隔离；
- **仅支持 h5 数据源**：Web 不直接读取 xvg/xpm/csv，也不替代 `dii export`。

## 下一步

- 命令与参数的完整说明，见[命令参考](command.md)；
- h5 字段与 `run/` 组，见{doc}`/reference/data_format`；
- 结果文件格式与统计含义，见[结果解读](result.md)；
- 安装与可选依赖，见[安装与环境配置](install.md)。
