# MoonBit PyKrige 项目申报书

## 1. 项目名称

MoonBit PyKrige：忠实移植 `GeoStat-Framework/PyKrige` 数学规范的纯 MoonBit 地统计学、变异函数建模与 2D/3D 普通及泛克里金空间插值库（模块名 `AgNHor/pykrige`）

## 2. 项目简介

MoonBit PyKrige（`AgNHor/pykrige`）是经典 Python 地统计学与空间插值库 **`GeoStat-Framework/PyKrige`（BSD-3-Clause 许可证）** 的 **Clean-Room 纯 MoonBit 1.0 完整移植与工程化交付项目**。项目在零第三方运行时依赖（仅依赖标准库 `moonbitlang/core`）、零 C/Python FFI 的前提下，完整实现了经验半变异函数估计（全向及 2D/3D 方向性，支持经典 **Matheron** 与抗离群点稳健 **Cressie-Hawkins** 估计量）、全部 **6 种 PyKrige 标准理论变异函数模型**（`Linear`、`Power`、`Gaussian`、`Spherical`、`Exponential`、`HoleEffect`）及多起点阻尼 **Levenberg-Marquardt** 加权非线性最小二乘自动拟合、2D 与 3D 几何各向异性变换、**2D/3D 普通克里金（`OrdinaryKriging2D` / `OrdinaryKriging3D`）** 与 **2D/3D 泛克里金（`UniversalKriging2D` / `UniversalKriging3D`）**（支持全局部分主元 LU 预分解、对称 Jacobi Moore-Penrose 伪逆正则化与移动邻域 k-NN 局部求解，以及常数/区域线性/区域二次/自定义函数/完整外部漂移 KED 点与网格估值）、支持纯 MoonBit UTF-8/UTF-16 LE/BE BOM 解码与 RFC-4180 引号字段、物理单位归一化、地理经纬度 CRS 拦截及 1-based 行号诊断的 fail-closed CSV/地学数据表解析器、完整留一交叉验证（LOOCV，含 KED 原生支持）、独立数学完整性审计证书（`KrigingAuditCertificate`）、快照回归比对门禁（`diff`）以及零依赖纯 MoonBit **SVG（含 Marching Squares 等值线）与离线 HTML5 报告可视化**。项目完整支持 JS、Wasm-GC、Native 三个后端，强制校验 **`moonc >= 1.0.0-rc3`**，经独立 Python + NumPy/SciPy 基准求解器与 PyPI 上游 `GeoStat-Framework/PyKrige` 双重交叉验证全部 **14 类**核心场景最大绝对误差仅 **`5.798e-12`**，三后端浮点最大漂移 **`4.441e-16`**。

## 3. 项目方向、通用性与生态复用价值说明

- **方向**：开源基础科学计算库移植 / 通用 2D/3D 空间插值与高斯过程不确定度量化核心引擎 / 工程质量审计与可视化工具链。
- **跨领域通用性与高复用价值（不止步于单一地学细分场景）**：克里金（Kriging）在数学上等价于带各向异性核函数与广义均值漂移的**高斯过程空间回归（Gaussian Process Spatial Regression, GPR）**，能从任意离散 2D/3D 观测点同时重建连续预测场 $z^*(x)$ 与精确后验不确定度方差 $\sigma_K^2(x)$，服务于多类通用工程与开发场景：
  1. **GIS / 测绘与遥感**：数字高程模型（DEM）空洞修补、LiDAR 地面点云网格化与等值线绘制；
  2. **环境、气象与 IoT 传感器网络**：空气质量（PM2.5/臭氧）、温湿度/降水与地下水羽流稀疏监测站的连续热力图与置信区间生成；
  3. **工程 CAE / 代理模型与实验设计（DoE）**：2D/3D 物理仿真参数扫描响应面插值，并直接利用克里金方差 $\sigma_K^2(x)$ 指导自适应加点采样；
  4. **浏览器端零后端 Wasm-GC 科学仪表盘与 CI 回归门禁**：`AgNHor/pykrige` 将稠密线性代数（`LuFactor` / `SymmetricPseudoInv`）、多起点 Levenberg-Marquardt 非线性拟合、2D/3D 空间核求解、UTF-8/UTF-16 严格表解析、LOOCV/审计证书及 Marching Squares SVG/HTML 渲染解耦为可组合的纯 MoonBit 原语，既可被其他 MoonBit 应用直接 `moon add` 复用，也可通过 `js/` CommonJS 与零依赖 Node CLI `tools/pykrige.cjs`（schema `"moonbit.pykrige.v1"`）无缝接入前端应用与自动化数据管线。
- **生态查重与相邻包对比说明（2026-12-28 全量概念核查）**：于 **2026-12-28** 对 `mooncakes.io` 全量 **4,936** 个已发布包及 GitHub `language:MoonBit` 公开仓库按概念与同义词集合 `kriging, variogram, semivariogram, geostat, pykrige, idw, spatial interpolation` 执行系统查重。核查结果：`mooncakes.io` 上命中 **0** 个克里金 / 变异函数 / 地统计学包，GitHub `language:MoonBit` 仓库中同样为 **0** 个。下表明确梳理 `AgNHor/pykrige` 与现有 5 个相邻 Mooncakes 生态包的职责边界与协同衔接场景：

| 相邻 Mooncakes 包（版本） | 现有核心能力 | 与 `AgNHor/pykrige` 的核心差异 | 具体生态协同落地场景 |
| --- | --- | --- | --- |
| `totto2727/geo@0.1.4` | 2D 平面几何原语与拓扑谓词（点/线/多边形、包含/相交判断） | 无地统计学、变异函数估计或克里金空间插值能力 | 用 `totto2727/geo` 裁剪研究区多边形掩膜与边界查询点，再交由 `AgNHor/pykrige` 对区域内网格执行 2D 普通/泛克里金插值与不确定度评估 |
| `wrMamba/moonlas@0.2.2` | LAS 1.1–1.4 激光雷达（LiDAR）点云二进制读写 | 专注点云容器解析，不包含空间方差建模与格网插值引擎 | 作为天然上游数据源：由 `wrMamba/moonlas` 读取稀疏地面点云 `(x, y, z)`，直接送入 `AgNHor/pykrige` 完成 DEM 空洞修补（Void-Filling）与高程误差标准差热力图输出 |
| `moyunijieshi1/moon-flatgeobuf@0.3.0` | FlatGeobuf 高性能矢量地理要素读写 | 专注矢量要素 I/O，不具备地统计空间预测能力 | 从 `moyunijieshi1/moon-flatgeobuf` 读取监测站/钻孔矢量采样点属性表，无缝接入 `AgNHor/pykrige` 生成规则预测格网与 Marching Squares 等值线 SVG |
| `chenliyi-cly/moonhealpix@0.2.2` | 球面 HEALPix 像素化与天体物理标量图映射 | 面向球面等面积像素网格，与平面/3D 笛卡尔空间协方差克里金问题域不同 | 面向地球科学局部工程/矿区/流域 2D/3D 空间插值时采用 `AgNHor/pykrige`，与球面全天图谱工具形成互补 |
| `noweizongqing/numsolve@0.6.0` | 通用常微分方程（ODE）与线性方程组数值求解器 | 无空间变异函数、各向异性变换、克里金 KKT 系统或交叉验证诊断 | `AgNHor/pykrige` 专注领域专用的对称 KKT 预分解、对称 Jacobi 伪逆与地统计无偏/精确性审计闭环 |

## 4. 预期使用场景（3 个端到端可复现案例）

1. **LiDAR / 矢量采样点 DEM 地形空洞修补与物理单位不变性流水线**
   - **为谁解决什么问题**：测绘与 GIS 工程师在浏览器 Wasm-GC 或轻量命令行环境中对离散高程监测点（来源如 `wrMamba/moonlas` 或 `moyunijieshi1/moon-flatgeobuf` 导出的 CSV）执行地形插值时，需要同时获得高程预测表面、空间不确定度分布，以及不同长度单位（`M` / `KM` / `CM` / `FT`）导出文件的一致性保障。
   - **可复现命令与实测输出**：运行 `node tools/pykrige.cjs krige2d --model spherical --nx 12 --ny 12 examples/elevation_2d.csv` 或 `moon run cmd/render_svg --target wasm-gc`，对 25 点地形基准数据集（`examples/elevation_2d.csv`，含 `# UNIT: M`）完成球面变异函数自动拟合与 2D 普通克里金插值；`audit_ok2d` 给出 `certified = true`、`max_weight_sum_err = 7.77e-16`、`max_exact_value_err = 1.42e-14`、`LOOCV R^2 = 0.7809`；同一数据换算为 `# UNIT: KM` / `# UNIT: FT`（含 UTF-8 BOM、**UTF-16 LE/BE BOM**、Excel/QGIS 双引号字段与 CRLF）经纯 MoonBit 字节流解析后插值最大漂移仅 **`2.842e-14`**，且对未投影经纬度 `# CRS: EPSG:4326` 或中段冲突 `# UNIT:` 自动 fail-closed 拦截，同时输出含 Viridis 预测场、6 级 Marching Squares 等值线与不确定度 $\sigma(x,y)$ 双联图的单文件 SVG。
2. **地下水头梯度与各向异性矿体品位的泛克里金建模及 CI 审计门禁**
   - **为谁解决什么问题**：水文地质与矿产勘查团队处理存在强区域漂移（如水力坡度）或方向性矿脉（45° 走向 2.5 倍各向异性）的监测数据时，普通克里金易在边界产生系统偏差，且缺乏自动化质量验收门槛。
   - **可复现命令与实测输出**：运行 `node tools/pykrige.cjs audit --dataset linear_trend_2d --method uk --drift regional_linear --max-rmse 2.0 --min-r2 0.9` 与 `node tools/pykrige.cjs render-html --dataset linear_trend_2d --method uk --out report.html`，`UniversalKriging2D` 在 20 点区域水力梯度基准上将留一交叉验证精度提升至 **`LOOCV RMSE = 0.5220`**、**`R^2 = 0.9934`**、漂移基复现最大误差 **`1.39e-15`**，返回退出码 `0` 并生成零外链离线 HTML5 审计报告；若将门禁收紧至 `--max-rmse 0.0001`，CLI 确定性返回退出码 `3` 并列出具体违规项（`findings`），配合 `node tools/pykrige.cjs diff --tol 1e-9` 实现 CI 快照回归拦截。
3. **三维含水层 / 矿体钻孔体数据插值与跨后端一致性部署**
   - **为谁解决什么问题**：地质建模与环保地下水羽流评估需要在三维空间 `(x, y, z)` 考虑垂向层状各向异性（`scaling_z = 1.8` 或 `2.0`）与大规模钻孔移动邻域 k-NN 加速，并在前端浏览器（Wasm-GC）、Node 服务（JS）与后端批处理（Native）之间保持数值一致。
   - **可复现命令与实测输出**：运行 `node tools/pykrige.cjs krige3d --model spherical --anisotropy-sz 1.8 --nx 3 --ny 3 --nz 2 examples/borehole_3d.csv` 与 `moon run cmd/main --target native`，在 24 点三维钻孔浓度网络上完成各向异性 3D 普通与泛克里金体网格估值，经 `audit_ok3d` 验证 **`max_exact_value_err = 7.11e-15`**、**`LOOCV MSDR = 1.0853`**（接近理想值 `1.0`），与独立 NumPy/SciPy 基准求解器偏差仅 **`3.020e-13`**，JS / Wasm-GC / Native 三后端交叉漂移仅 **`4.441e-16`**。

## 5. 已实现的核心功能、验证结果与非目标边界

### 5.1 规范内核心实现范围（In-Spec Core Scope — 100% 已实现并验证）

- **核心数学与线性代数（`types.mbt`、`linalg.mbt`、`anisotropy.mbt`）**：结构化诊断错误 `KrigingError`、部分主元稠密 LU 预分解（`LuFactor`，单次分解 $O(N^3)$、逐点预测 $O(N^2)$）、实对称循环 Jacobi 特征分解 Moore-Penrose 伪逆（`SymmetricPseudoInv`）、确定性索引破平局 k-NN 选择（`select_k_nearest`）、纯 MoonBit FIPS 180-4 SHA-256 数据指纹、完整 2D/3D 几何各向异性旋转与拉伸变换。
- **经验变异函数与 6 模型自动拟合（`variogram.mbt`）**：2D/3D 全向与方向性（方位角/倾角/容差）滞后分箱，支持 **Matheron** 与 **Cressie-Hawkins** 估计量；忠实实现 `Linear`、`Power`、`Gaussian`（有效变程因子 `4/7`）、`Spherical`、`Exponential`（有效变程因子 `1/3`）、`HoleEffect` 全部 6 种 PyKrige 模型及其解析雅可比矩阵，配套多起点阻尼 **Levenberg-Marquardt** 加权非线性最小二乘自动拟合器。
- **2D/3D 普通与泛克里金求解器（`kriging2d.mbt`、`kriging3d.mbt`）**：`OrdinaryKriging2D`、`UniversalKriging2D`、`OrdinaryKriging3D`、`UniversalKriging3D`，全面覆盖全局 LU / Jacobi 伪逆 / 移动邻域 k-NN（`n_closest_points`）、精确插值（`exact_values=true`）与块金滤波（`exact_values=false`）、多项式漂移（`Constant`、`RegionalLinear`、`RegionalQuadratic`，内部仿射不变坐标居中缩放抵御大 UTM 坐标病态）、自定义函数漂移与完整外部漂移 KED（`predict_point_external` / `predict_points_external` / `execute_grid_external`）。
- **Fail-Closed 解析、LOOCV、审计证书与可视化（`parser.mbt`、`audit.mbt`、`datasets.mbt`、`viz.mbt`）**：纯 MoonBit 严格字节流解码器（`decode_strict_text_bytes`、`parse_table_2d_bytes`、`parse_table_3d_bytes`，原生支持 UTF-8/UTF-8 BOM 与 **UTF-16 LE/BE BOM**，拒绝非法字节、孤立代理项与 NUL 字节）、RFC-4180 Excel/QGIS 双引号字段、CRLF/LF、Fortran `D` 指数与 `# UNIT: M|KM|CM|FT` 物理单位归一化解析器（fail-closed 拒绝未知单位、中段/冲突 `# UNIT:`、未投影经纬度 `# CRS: EPSG:4326`/`WGS84`、未知语义指令、NaN/Inf、列数不匹配及默认拒绝重合点并给出 1-based 行号）；完整 2D/3D LOOCV（原生支持多项式/自定义/外部漂移 KED）、独立 `KrigingAuditCertificate`、快照 `diff` 助手、XML 安全转义 SVG（变异函数图 + 带 Marching Squares 等值线的预测/不确定度双联图）及单文件离线 HTML5 审计报告。
- **可运行示例、外部消费者与 CLI 封装**：4 个可运行 `cmd/*` 程序（`cmd/main`、`cmd/audit_suite`、`cmd/render_svg`、`cmd/render_html`）、独立外部消费者模块 `examples/public_consumer/`（覆盖 UTF-16 LE BOM 解析 + OK2D/UK2D/OK3D/KED2D 审计）、`js/` CJS 导出以及零依赖 Node CLI `tools/pykrige.cjs`（覆盖 `variogram`（含 2D/3D 方向性 `--azimuth`/`--dip`）、`krige2d`、`krige3d`、`loocv`、`audit`、`diff`、`render-svg`、`render-html`）。

### 5.2 实测验证结果

- **编译器与三后端测试（debug + `--release`）**：`tools/check-moonc-version.py` 强制校验 **`moonc >= 1.0.0-rc3`**（已于最新官方 **`moonc v1.0.0-rc3+59b6157b9`** 实测全绿）、`moon fmt --check`、冻结 `.mbti` 校验（`rc3` 首行 `// Generated file, DON'T EDIT IT`）、`moon check --target all --deny-warn` 全绿；**39 项** MoonBit 测试（含 5 项白盒不变式测试 `invariants_wbtest.mbt`、6 项变异函数测试 `variogram_test.mbt`、7 项 2D/3D 克里金测试 `kriging_2d_3d_test.mbt`、8 项解析/UTF-16/KED/审计/可视化测试 `parser_audit_viz_test.mbt`、7 项深度一致性与边界测试 `conformance_test.mbt` 及 6 项 `README.mbt.md` 可执行文档测试）在 `js` / `wasm-gc` / `native` 三后端 debug 与 **`--release`** 双模式 `--deny-warn` 全部 **39 / 39 通过**。
- **独立 Python + NumPy/SciPy 与上游 PyKrige 双重基准验证（`verification/verify_oracle.py` & `verification/verify_pykrige.py`）**：覆盖全部 **14 类** `cmd/audit_suite` 场景（6 种变异函数模型、2D/3D 非精确块金滤波、2D/3D 各向异性、2D/3D k-NN 与 Jacobi 伪逆、2D/3D 线性及二次泛克里金、2D/3D 外部漂移 KED 及 LOOCV、Matheron 与 Cressie-Hawkins 及 3D 方向性经验变异函数、UTF-8/UTF-16 LE BOM 跨 `M`/`KM`/`FT` 物理单位不变性），整体最大绝对误差 **`5.798e-12`**（6 种标准模型 **`9.021e-17` ~ `4.441e-16`**，2D/3D KED **`1.563e-13`**，3D 非精确/伪逆/UTF-16 **`2.061e-13`**），JS / Wasm-GC / Native 三后端最大漂移 **`4.441e-16`**；`.github/workflows/ci.yml` 同时直连 PyPI 上游 `GeoStat-Framework/PyKrige` 执行全部 2D/3D OK/UK/KED/k-NN/pinv 逐项交叉验证。
- **发布归档法律隔离、CLI 契约与外部消费者门禁**：`.moonignore` 严格剔除 `verification/` 与 `.github/`，`moon package --list` + `tools/ci-package.py` 验证真包与 OSI Apache-2.0 `LICENSE` SHA-256 并拒绝全部 **10 项对抗变异包**（含 `verification/` 泄漏拦截）；`tools/ci-consumers.py` 通过 **32 项** Node CLI 真实子进程契约测试（含 UTF-16 LE BOM + Excel 引号 CSV、地理经纬度 CRS 与中段 `# UNIT:` 拦截、3D `--dip` 方向性变异函数）；`tools/ci-public-consumer.py` 在隔离 `moon work` 工作区跨 `js` / `wasm-gc` / `native` 三后端验证 `examples/public_consumer/`（含 UTF-16 LE BOM 与 KED 审计）结果一致。
- **Release 实测性能（`tools/bench_perf.py`，`moonc v1.0.0-rc3` 下 14 场景全量 `cmd/audit_suite`，5 次运行中位数）**：Native **`46.32 ms`**、Wasm-GC **`145.08 ms`**、JS **`413.90 ms`**。

### 5.3 规范外非目标边界（Out-of-Spec Non-Goals）

以下能力属于 PyKrige 核心笛卡尔地统计插值算法之外的外部生态扩展或宿主框架封装，明确列为本项目范围之外（与 §2/§3 核心目标无任何冲突）：
- Python `scikit-learn` 估算器包装层（`Krige` / `RegressionKriging` 机器学习外挂）与 Cython C 加速扩展；
- `GSTools` 外部协方差库插件桥接与大圆球面地理坐标投影库（推荐下游结合投影/球面生态包先转换至工程平面坐标后调用本库）；
- 交互式桌面 GIS 图形界面编辑器、GPU/CUDA 并行核函数或栅格 GeoTIFF 压缩编码器。

## 6. 项目原创性说明

核心变异函数数学公式（6 种理论模型参数化、2D/3D 各向异性坐标变换、普通/泛克里金 KKT 系统、`exact_values` 语义与伪逆正则化）以 Clean-Room 方式忠实对照 `GeoStat-Framework/PyKrige` 的公开数学规范与经典地统计学文献（Matheron 1963、Cressie & Hawkins 1980、Kitanidis 1997）从零用纯 MoonBit 编写，未拷贝任何上游 Python/Cython 源码。在此之上，部分主元 LU 预分解、实对称循环 Jacobi 特征分解伪逆、解析雅可比多起点 Levenberg-Marquardt 拟合器、仿射不变多项式漂移缩放、带物理单位归一化与 1-based 行号诊断的 fail-closed CSV 解析器、FIPS 180-4 SHA-256 审计证书、Marching Squares 等值线 SVG 与单文件离线 HTML5 报告生成器、Node.js CLI 契约套件及独立 NumPy/SciPy 验证体系均为本项目纯原创工程实现。

## 7. 依赖与开源合规说明

- **运行时依赖**：零第三方运行时依赖（仅依赖 MoonBit 标准库 `moonbitlang/core`），零 C/Python FFI。
- **上游参考、非背书声明与许可归属**：数学规范与 API 约定参考自 `GeoStat-Framework/PyKrige`（`https://github.com/GeoStat-Framework/PyKrige`，`BSD-3-Clause` 许可证，`Copyright (c) 2015-2024, PyKrige Developers`）。上游 `main/LICENSE` 原文及符合 BSD-3-Clause 第 3 条的独立非背书声明（明确声明本项目为独立洁净室实现，与 GeoStat-Framework 及 PyKrige Developers 无隶属或背书关系）均已逐字保留于仓库 `NOTICE` 与 `SOURCES.md`，并由 CI 持续校验。
- **三级基准数据与素材溯源（详见 `SOURCES.md`）**：
  - Tier 1 原创合成（Apache-2.0）：`synthetic_elevation_2d`（`examples/elevation_2d.csv`）、`synthetic_anisotropic_vein_2d`、`synthetic_linear_trend_2d`、`synthetic_subsurface_3d`（`examples/borehole_3d.csv`）均为本项目解析数学函数生成的原创测试数据集；
  - Tier 2 公有领域法规与色带依据：纯 MoonBit SHA-256 实现依据美国联邦标准 NIST FIPS PUB 180-4（17 U.S.C. § 105 公有领域）；`viz.mbt` 中 Viridis / Magma 风格 5 锚点色带参考 Matplotlib 公有领域配色规范（CC0 1.0 Universal）；
  - Tier 3 文献事实数值重编码：`pykrige_doc_example_2d` 源自上游 PyKrige 官方案例（`https://github.com/GeoStat-Framework/PyKrige/blob/main/examples/00_ordinary.py`，BSD-3-Clause）中的 5 点 `(x, y, z)` 公开测试数值元组，用于 1:1 交叉核验。仓库未拷贝任何第三方受版权保护实测数据集。
- **离线独立对照工具**：`verification/verify_oracle.py`（Python 3 + NumPy/SciPy）与 `verification/verify_pykrige.py`（可选对照上游 `pykrige`）通过 `.moonignore` 严格隔离于离线验证目录与 GitHub Actions CI，并由 `tools/verify-package.py` 与 `tools/ci-package.py` 持续校验确保未链接、未拷贝、亦绝不随 MoonBit 包归档分发。
- **本项目许可证**：`Apache-2.0`（根目录 `LICENSE` 通过脚本安装 OSI 官方 11,358 字节 LF 原文，`.gitattributes` 锁定 `LICENSE text eol=lf`，SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`，由 `tools/verify-package.py` 与 `verification/verify_oracle.py` 持续校验）。

## 8. GitHub 仓库、Mooncakes 包与提交记录

- **目标仓库**：`https://github.com/AgNHor/moonbit-pykrige`
- **Mooncakes 在线包**：`AgNHor/pykrige@0.2.2` 已正式发布上线（`https://mooncakes.io/docs/AgNHor/pykrige`，HTTP 200，可直接通过 `moon add AgNHor/pykrige@0.2.2` 安装；发布归档通过 `.moonignore` 严格剔除 `verification/`、`.github/`、`_build/`、`target/` 与 `.mooncakes/`，并经 `moon package --list`、10 项对抗变异归档门禁及三后端 `examples/public_consumer/` 独立消费验证）。
- **提交记录与 CI 绿灯证据**：`main` 分支按架构与验证阶段分步规范提交（**20 个逻辑清晰提交**，工作区洁净、无构建产物污染），GitHub Actions 工作流（`.github/workflows/ci.yml`）在远端 `HEAD` 上全绿通过（**Run `52773048034`**，`https://github.com/AgNHor/moonbit-pykrige/actions/runs/52773048034`），完整覆盖 **`moonc >= 1.0.0-rc3`**、`moon fmt --check`、`.mbti` 接口冻结、三后端 debug 与 **`--release`** `--deny-warn` 测试（39/39）与 Release 构建、`tools/bench_perf.py` 三后端性能基准、`moon package` 10 变异门禁、32 项 CLI 契约测试、三后端独立消费者测试以及 NumPy/SciPy + 上游 PyKrige 双重离线交叉验证。
