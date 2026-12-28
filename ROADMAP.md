# rmsh ROADMAP — 开源网格产品能力补全计划

> v1 · 2026-10-12 · 状态：charter 生效
> 配套调研：pro 仓 `docs/rmsh-meshing-landscape-20261012.md`（同类产品全景与缺口依据）。

## 0. 产品定位与依赖宪章

**定位**：rmsh 是一个**开源 mesh 组件产品**——格式层（meshio 形态）
+ 可嵌入剖分算法组件（MeshGems 形态）。v1 **不做** GUI、求解器、
正面 hex-dominant 战争。

**依赖宪章（硬约束）**：rmsh 只允许依赖
1. `std`；
2. rmsh 自家 crate（`rmsh-model/geo/io/algo/...`）；
3. 通用开源基础库（数学/序列化/日志等，不含任何 CAD 内核）。

**rmsh 与 CAD 内核解耦**：核心 crate（`model/geo/io/algo/cli`）不依赖
任何 CAD 内核，网格数据模型（`Mesh`/`Node`/`Element`/`ElementType`/
`partition`）由 `rmsh-model` 自有。需要几何时，由可选的**内核集成 crate**
实现两个接缝：把内核几何细分为 `rmsh_model::Mesh`（`mesh_from_triangles`）
以及实现 `GeometrySource`（最近点/法向/曲率）。本工作空间随附的默认集成是
`rmsh-springrep`（基于开源 springrep 精确 B-rep 内核）；其他内核可按同样
两个接缝自行接入。分层裁定（布尔不进 rmsh、曲率/特征查询挂 trait、
边界层与尺寸场框架自长）见调研文档 §C。

## 1. 商业基准线（"达到商业产品"的可验收定义）

对标组件形态的商业底线（MeshGems 组件能力 + Gmsh 开源基线）：

| 域 | 验收能力 |
|---|---|
| I/O | MSH v2/v4 **ASCII + 二进制**；Gmsh 全元素类型号含 2–3 阶高阶单元；Physical groups / 周期链接 / 分区语义完整往返；VTK/VTU 互操作 |
| 2D | 曲率自适应三角化、特征保持（尖角/短边捕捉）、三角→四边重组、2D 边界层 |
| 3D | 水密表面→四面体（鲁棒、多材料界面吻合）、3D 边界层（prism 增长+碰撞收缩）、体积优化器（swap/collapse/sliver） |
| 自适应 | 尺寸场框架（曲率/距离/数学源、合成、限梯度、背景网格）+ a posteriori 循环接口 |
| 质量 | 优化后硬门：min dihedral ≥ 5°、p95 radius-edge ≤ 2.0、sliver 占比 ≤ 0.1%（按场景族钉入 corpus） |
| 工程 | rayon 并行、Python 绑定、CLI、文档、golden corpus + 公开基准跑分 |

## 2. 阶段计划

### P0 — 地基与宪章（进行中）
- [x] msh 读写归属裁定：pro 侧门面退役（pro 仓 `620205eaa`）
- [x] renderer/viewer 退役（`27d0f9f`，Rule 4 删除；py 移出构建留作 P6 种子）
- [x] algo 内嵌测试 STEP 债清偿（`27d0f9f`，改 msh 夹具 + 解析器节点数守卫真缺陷修复）
- [x] 全测试面绿：`cargo test --workspace` 127/0/1（`27d0f9f`）
- 验收：零编译债、零跳测

### P1 — I/O 对齐 meshio 基线
- [x] MSH v2/v4 **二进制**读写（`7d89357`：v2 分块契约 + v4.1 头 ASCII/载荷二进制 + 端序魔数校验，LE-only 大端点名拒）
- [x] 高阶单元（2–3 阶全类型号）读写（`a5dbb6c`：70 id 全表实证钉死——本地 Gmsh 4.14 块头逐族探针，任务书 10 处错误被实证推翻；Unknown 往返 + 计数守卫收紧）
- [x] Physical groups / 周期语义（`a5dbb6c`：$Periodic 四路径全接线，布局按真 Gmsh 夹具钉死；分区（$Partitioned）延后单列）
- 验收：**Gmsh 互操作往返——已达成**（本地 Gmsh 4.14 闭环：rmsh 读真夹具逐字段精确；Gmsh 读 16 个 rmsh 产物零错、计数精确；百万节点规模压测待跑）

### P2 — 几何接口与自适应地基（依赖倒置首卡）
- [x] `GeometrySource` trait（`ce2fcac`：closest_hit + principal_curvatures v1 面；特征尺寸随特征捕捉卡）
- [x] 内核侧适配（集成 crate）实现 trait + **曲面细分桥收编**
  （✅ 2026-10-14 收编落地：P2a 裁定的桥 = 适配器的实际落点，
  `GeometrySource` 适配器与闭合曲面→体网格桥内聚在集成 crate；
  消费者只依赖 trait 与桥，不碰内核类型）
  > **2026-12-26 内核解耦更新**：共享网格模型回归 `rmsh-model` 自有，
  > 移除 `rmsh-bridge`；新增 `rmsh-springrep` 作为默认内核集成，
  > 实现 `GeometrySource`、曲面细分→`Mesh` 与 `volume_mesh_from_surface`。
  > 依赖方向：核心 crate ← 内核集成（内核集成依赖核心，核心不依赖内核）。
- [x] 尺寸场框架（`b023d45`：SizeField trait + 均匀/解析/曲率/距离四源 + Min/Max 合成 + 背景格点限梯度——26 邻域真欧氏 GS 传播、无变化早退即 Bellman 不动点；带孔板验收数字全钉：孔缘 factor·r 精确、过渡带 0.8 fp 精确、梯度超调实测最差 0.82 < 1.05 钉容差）
- [x] 曲率场 + 距离场两个几何派生源（消费 GeometrySource）
- 验收：**达成**——带孔板曲率自适应场景字段级 corpus 钉（P3 把场接入 Frontal-Delaunay 即网格级自适应）；裁剪分类器单列独立卡

### P3 — 2D 商业线（✅ 关闭，2026-10-13 质量尾卡）
- [x] Frontal-Delaunay 曲率自适应接尺寸场（P3a 卡：`with_size_field` 场驱动前缘 + corpus 钉）
- [x] 特征保持（`e2d03f8`，见上行）
- [x] 三角→四边重组（Blossom 式）+ quad paving 收口（quad_recombine 11 测 + quad_paving_2d 8 测，3 todo 已清）
- [x] 2D 边界层（boundary_layer_2d 12 测）
- ✅ 验收达成（2026-10-13 质量尾卡）：三角化根因修复（精确谓词 + Lawson 增量构造 + CDT 域分类加固）翻 concave 精确面积测试并顺带关闭边界锚定平单元尾——两条例行 Gmsh 4.14 CLI 实测以 **×1.15 相对线**收口（uniform p95 0.7058 vs Gmsh 0.7032、graded 0.7582 vs 0.6840，条 0.8086/0.7866）；corpus 孔环场离散化处方被探针驳回（7-gon 环 p95 0.758→0.818 反而恶化，5-gon 保留，证据入档）；新回归守卫：谓词模块 5 单测（精确共圆/大偏移）

### P4 — 3D 商业线
- [x] 水密预检与修复提示（`d0a1bbd`：geo/watertight.rs 942 行——六类缺陷全结构化[孔洞环/非流形/绕向/重复/退化/Möller 自交+邻接豁免] + 每类 hint；已知坏 L 形 0.4 钉共面重叠汤）
- [x] 多材料/分区界面吻合 v1（`c1ca476`：多材料分类 + 腔体减除——射线奇偶级联[Grazing 降级 + winding fallback]、闭合/定向/AABB 拒绝全点名、体积簿记面散度 1e-9）
- [x] **多材料 v2 一致性剖分（2026-10-13）**：凸腔体界面真吻合——kernel tet 按腔面平面递归闭式切割（1+3 角 tet + 棱柱 3-tet / 2+2 双楔各 3-tet，随机 200 平面守恒钉），单网格全材料打标签、界面三角形两侧 bit 一致（同边同插值一次计算 + 量化焊点 + 坐标哈希符号扰动一致切割）、体积恒等式转精确（1e-9，跨骑归零）；**实测覆盖率门**（<98% 任意腔 → 诚实回退 v1 跨骑路径，刀刃退化带[腔面掠过 kernel 顶点/边]入档）；两项 v1 限制收紧：面穿刺 enclosure（tri-tri 边贯穿双向 + 节点在面拒绝，U 形非凸外壳夹具）+ 真面不相交 disjointness（任意接触拒绝，取代 touching-boxes 廉查）；一般腔体（非凸/交切）= TetGen 约束边/面翻转恢复路线（H. Si, ACM TOMS 2015，概念级 clean-room），长期卡
  测试：嵌套立方体（双材料精确体积 0.578125/0.421875 + 界面 99% 带钉）、fully-nested 双材料、退化带回退钉、穿刺/接触拒绝、区域体积恒等 1e-9；workspace 350/0/3
- [x] 3D 边界层（`4ac10f8`：prism 增长 + 射线净空碰撞帽 v1——CCW 规范化/面积加权法向角点对角线精确钉/棱柱正体积 3-四面体分解钉/总体积守恒；Gmsh fan/cross 角点延后 P4 邻接）
- [x] 体积优化器补完（`06db6e2`：mesh_optimize 302 → mod 1540 + tests 707/25 测——度量族[最小二面角/radius-edge 纠正 √6/4/sliver/缩放雅可比/长宽比] + 塌缩[链接条件+模拟合并]/2-3 翻转[穿刺有效+元组改进或滑移放宽]/3-2 双星形有效[总体积不变量抓到 union 增长]/黄金分割重定位[Gmsh 式]；box 最小二面角 5.6→20.6、滑叶 0.033→0；p95≤2.0 未达（6.1，角对角纺锤残余——**已裁定，见下行**）+ tet_mesh 潜伏 3-2 无穿刺校验缺陷记卡）
- [x] **纺锤决策收口（P3 质量尾卡，2026-10-13）：按族换门基线**——探针实证 18/74 个 r/e>3 四面体全部锚定在输入表面契约冻结的角对角面长边上（最差 10.17 跨 (0,0,0)-(1,1,0) 面对角线），对 quad 表面有界盒体是结构性残余，union 保持局部操作集（塌缩/2-3/3-2/重定位）原理上不可达；box 族基线钉 6.107±0.05（其余宪章门全过：min dihedral 20.6≥5°、滑叶 0）；多翻转（4-4/5-6 复合）与退火记为长期路径（mesh_optimize 模块文档 "corner-diagonal spindle family" 节，与 HXT 全量并行插入同款诚实入档模式），v1 不排期
- [x] HXT 并行化（rayon）（`819718b`：图着色[6 色 box 实测钉]节点独立 + rayon 并行评估/串行升序确定性提交[任意线程数 bit-identical 钉] + 并行质量度量[to_bits 等价串行] + num_threads 生效 + 线程观测仪器化[强制 4 线程 size==4 钉]；box p95 并行反超串行 13%；全量并行插入[Hilbert/CAS]入档长期路径）
- [x] **3D 质量卡 + 确定性收口 + 场查询索引（2026-10-14，`0a4a28a`/`42081e3`/`8d8bdfe`）**：
  (a) **休眠优化器接线**——delaunay_3d 的 optimize_local_face_flips 簇接入 refine
  末尾收敛臂（预算 4T+64），cube 族硬门距离收敛：p95 20.6→8.9、sliver
  3.3%→2.6%（同机 stash A/B；hxt 种子漂移 21.944→21.752；stretched/slender
  逐位不动 = 边界锁定纺锤残余，距 2.0 的剩余差距按上行纺锤裁定属结构性）；
  **分裂间退火臂被探针否定**（翻转进主循环使 p95 爆到 ~461——局部贪心翻转
  误导 worst-tet 选择，负结果入档接线注释，先测后改再证一次）；tet_mesh flip
  机制按 Rule 4 退役（唯一生产调用点被替代；穿刺门几何钉迁 mesh_optimize、
  2-3/3-2 体积不变量测试移植 delaunay_3d，回归网保全）；corpus_cube_gate 与
  mesher3d cube 基线按新实测收紧（min_dihedral>5°、p95≤10、sliver<3.5%）
  (b) **Hxt3D"跨二进制漂移"缺陷结案 = 输入混淆伪影**——19.777 vs 21.944 是
  两个不同夹具（hxt 测试 box_surface 底面内向 vs corpus 外向；19.777063
  与 parity 文档值逐位吻合即指纹）；5 进程 × 4 夹具连接+坐标 digest 全逐位
  一致，跨进程确定性实证；corpus 精确金值钉放开到全部三网格器（计数
  76/76/73 精确 + 质量 1e-6 钉，三连跑稳定）；hxt 着色盒钉 6→7 随种子重钉
  (c) **AdaptiveSizeField size_at 网格索引（性能 Fix C）**——均匀 xy 分桶 +
  环形扩张精确最近邻（rank tie-break 保持线性扫描语义），自适应步 12.29s→
  9.17s 同机 A/B（1.34x；场查询占比实测小于 perf 卡预估，剩余大头在
  mesher 构建——记录待下钻）；差分测试 432 查询逐位一致，全部金值不变
  (d) corpus_benchmark **release 档存档**（i7-13700/24 核：sharp_front 1.75s、
  uniform 62.4ms 等，入 benchmark 文件头）；workspace 395/0/1（+1 差分测试）
- 验收：fTetWild benchmark 子集成功率 ≥ 95%；质量门全过线；边界层案例零碰撞

### P5 — 高阶与重网格（✅ 关闭，2026-10-13）
- [x] 高阶弯曲单元（模型层 20 个 2-3 阶语义变体 + 规范双向 Gmsh id 映射
  `to_gmsh_type_id`/`from_gmsh_type_id`；io 读侧语义变体往返四 flavor、写侧
  节点数守卫泛化到全部有表类型；algo `high_order.rs` 弯曲单元机构——17 个正则
  族的参考布局全部真 Gmsh 4.14 探针实证（transfinite/extrude 单元素 + 逐角点
  仿射反推，产物 D:/tmp/rmsh-p5），等参映射 = 截断幂重心格点基（单纯形）×
  1D Lagrange 乘积（张量族）× serendip 单项式集数值构造（quad8/12、hex20、
  prism15、tri9——tri9 是不完备单纯形，直接乘积公式不构成基，单项式集 =
  Gmsh 自己的 gmshGenerateMonomialsTriangle serendip 集）；`.valid` = 采样
  有符号雅可比度量（线=弦向投影、面=角点法向投影面积、体=行列式且相对
  角点标架符号——真网格存在整体反向元）> 0；几何误差钉：90° 弧 Line3
  1.078e-2 ≤ 1.5e-2、Line4 2.727e-3 ≤ 4e-3、直线弦 2.929e-1（27 倍差），
  四分之一圆柱 Tri6 同钉；金字塔三型 io 完整；弯曲映射 ✅ 2026-10-14 补齐（rmsh charter-v1 5312fe7）：
  17 正则族 → 20 族——Pyramid13/14/30 以坍缩 Bergot 生成集（L_i·L_j·
  (1-w)^max·Jacobi，Gmsh validIJ 规则）反演布局得 nodal 基 = Gmsh
  pyramidalBasis 同构造；**多项式首案被探针驳回**（完全金字塔空间非
  多项式，Vandermonde 奇异）→ 忠实移植 Bergot 层级形式；.valid 采样
  格修正为逐高坍缩截面 [h/2,1-h/2]²（原 [0,1-h] 网格越界采样）；探针
  夹具 = 三型逐字真 Gmsh 元素（P13 为 pyr13b 重探——旧 geo
  Recombine3DAll=1 只产六面体）；圆柱几何误差实测 4.8e-2 钉 6e-2）。**收尾：最后 3 个忽略项清零（2026-10-13）**
  ——两例 Gmsh CLI 验收钉（uniform/graded ×1.15）转默认流程实跑
  [Gmsh 4.14 缺席时诚实失败，不再 #[ignore]；实测复现
  0.7058/0.7032、0.7582/0.6840]，traits.rs 的 rust,ignore 文档示例
  转正为真 doctest；workspace **375/0/0**）附带修复：v4.1 写侧缺 `$Entities`（元素块引用
  未声明实体，Gmsh 元素读侧拒读而节点读侧会自建——真实缺陷，交叉验证探针
  抓到），ASCII/二进制双路补齐 + Gmsh-exact 布局钉 + 四 flavor 零错互操作）
- [x] MMG 式各向异性重网格补完（`0d56204`：Metric3::intersect 同时约化载波基逐方向 max[Gmsh mostaniso 形，对角平均回退被证据驳回] + collapse_edge_3d[度量空间门 + P4a 序有效性门 + 点名拒绝] + coarsen_pass 接线 + 12/12 测）
- 验收：高阶 corpus 场景 + 重网格 metric 收敛

### P6 — 产品化（2026-10-13 排期裁定更新）
- [x] **benchmark harness**（✅ 2026-12-26）：`xtask` + `cargo xtask bench`，
  复用 `rmsh_algo::corpus` 场景；rmsh 各算法 + 外部工具适配器
  （gmsh 已验证，tetgen/mmg/netgen 发现即跳过）；产出 JSON/CSV/Markdown
  到 `target/bench/`，并提供可选 baseline 回归门禁（`--gate`）。
  见 `benchmarks/README.md`。
- [x] CLI（convert / refine / quality 三动词起步）——早已建成
  （crates/cli，rmsh bin 26 测全绿），勾账补正 2026-10-13
- [x] **Python 绑定**（✅ 2026-10-13，gmsh 迁移路径重建）：用户裁定
  保留旧 py 的 **gmsh API 兼容层定位**（`import gmsh` → `import rmsh`
  即迁移），在当前架构上重建后端——旧 5059 行单文件（gmsh 仿制 +
  旧 BRep/viewer 债）按 Rule 4 整体退役，新后端 = 模块化
  （state/occ/mesh_api/model_api/io_api）+ 默认内核集成 `rmsh-springrep`：
  occ 基元（box/sphere/cylinder/cone/torus/rectangle/disk）→ springrep
  基本体；cut/fuse/intersect → springrep 布尔；translate/rotate/dilate/mirror
  → springrep 刚体/仿射变换；synchronize → 内核曲面细分（welded
  Triangle3 + element→entity 记账）；generate(3) → CentroidStarMesher3D；
  getNodes/getElements → gmsh 数据布局（类型号 = P5 语义变体经
  to_gmsh_type_id 原生映射）；STEP 读写 → springrep step；物理组/选项表/
  logger。诚实省略：gui/plugin（宪章禁域）、fragment/addVolume/extrude/
  revolve/fillet/chamfer/setOrder>1/optimize/refine/recombine
  （NotImplementedError 带原因）。
  e2e：init→建模→布尔（解析体积 1.86596 钉）→变换→同步→体积网格
  →getNodes/getElements→msh 往返→STEP 导出重导入→2D 三角→选项/logger。
  workspace 375/0/0（py 0 测 + e2e 脚本，运行方式见 e2e.py 头注）
- [x] **$Partitioned 分区语义**（✅ 2026-10-13，用户裁定需要）：模型层
  `PartitionInfo`（num_partitions + 分区实体[dim/tag/parent/partitions/
  bbox/physical/bounding] + ghost 实体 + ghost 单元）serde 保留；io 读侧
  `$PartitionedEntities`/`$GhostElements` ASCII token 流 + 二进制双路
  解析、写侧按保留记录重发（分区节位于自生成 $Entities 后、
  $GhostElements 位于 $Elements 后——真 Gmsh 写序）。布局权威 =
  GModelIO_MSH4.cpp 分区读/写臂 + 本机 Gmsh 4.14 METIS 真夹具
  （3 分区 box，testdata/partitioned_cube_v4a/v4b.msh）：**实证纠偏两处**
  ——顶点记录无 bounding 数量字段（dim>0 才有），bounding 全维度 =
  数量 + 带符号单值（二进制并非源码 facade 的 (tag,orientation) 对，
  实证优先）；顶点 parentDim 可为 1/2（分区边界点挂在曲线/面上）。
  交叉验证：ASCII/二进制真夹具字段精确解析（67 实体/3 分区/654 ghost
  cells）+ 双 flavor 四向往返字段精确 + py 透传（open→write v4）+
  Gmsh 4.14 读回零错误。v2 保真线：MSH 2.2 无分区节（Gmsh 自身按
  分分区文件拆分），v2 写侧丢弃分区数据已钉。验收 = 分区网格互操作
  闭环 ✅
- [x] **VTK/VTU 互操作**（✅ 2026-10-13，归属裁定：放 rmsh）：新
  crates/io/src/vtk.rs——legacy VTK (.vtk ASCII) 与 VTU (inline ascii
  DataArray) 双读双写；cell 类型映射 = Gmsh 空间 ↔ VTK id + 节点序
  置换，置换表钉生态参考（meshio _vtk_common/gmsh common——ParaView
  生态同款表）：仅 5 类换序（tetra10 末两位对调、hex20/hex27、
  wedge15、pyramid13），wedge6 带法向翻转 [0,2,1,3,5,4]，读侧置换 =
  写侧置换的程序化求逆（不手抄）；无 VTK 对应的类型（三阶三角/四边、
  Tet20、Hex64、Pyramid14、Triangle9、Quad12/16）读写两侧按名拒绝；
  物理组以 `physical` 整数 cell scalar 双向携带。交叉验证：meshio
  （生态解析器）读 rmsh 写的 .vtu/.vtk 零错、计数一致（492 tetra +
  495 triangle + 249 points，融合球盒 e2e 网格）。v1 保真线：仅
  ASCII flavor（legacy binary / appended base64 记为后续），三阶类
  VTK 规范本身无对应。验收 = ParaView 可读（meshio 生态解析等价
  验证）+ 高阶单元类型正确 ✅
- [x] **a posteriori 自适应循环接口**（用户裁定推进）：误差估计 ←
  网格/解反馈 → 尺寸场更新的迭代闭环 trait 面（消费 P2b 尺寸场框架）
  （✅ 2026-10-14 闭环，`d931643`）：闭环面 = crates/algo/src/adaptive.rs
  的 ErrorEstimator trait + GradientRecovery（ZZ 梯度恢复：P1 常梯度 →
  面积加权节点恢复 → η_K = h_K·sqrt(mean|∇rec−∇K|²)，线性场精确归零钉）
  + AdaptiveSizeField（h_new = h_old·tol/η clamp [h_min,h_max]，节点值取
  incident 单元 min，按 id 排序确定性保留，nearest-node 传递）+
  AdaptiveLoop2D（clamp 范围必须随 MeshParams 进 mesher——否则
  with_size(h_max) 把细化地板抬到 h_max/10）。**收口根因** = build_index
  必须按 id 排序后 enumerate：raw keys().enumerate() 走 HashMap 内部序，
  与驱动的 dense sorted 解数组错位 → 解被打散、指标全域变噪声、尺寸场
  全域塌到 h_min、下一网格种子爆炸（70 → 32,939，O(N²) 磨盘小时级）；
  排序修复后 5/0 绿（h_min 0.05 / tol 0.1 / max_steps 3 预算）。契约注记
  入模块文档：ZZ 指标在尖锐前沿先升后降属预期——循环契约 = 特征带
  几何集中（带内三角数增长、带内均尺寸 < 远场一半）而非指标单调；
  全局 max 带边界锚定噪声（P3 教训）；debug 性能线 = 循环步是全量
  重网格，几千三角形单步数十秒（mesher 既有 O(N²) 结构，性能卡另立）。
  workspace 391/0/0（+5）。
- [x] **golden corpus + 公开基准跑分**（用户裁定推进）：
  （✅ 2026-10-14 闭环，`a264e00`）：crates/algo/src/corpus.rs = 统一
  语料源——命名场景族（plate-with-hole uniform + graded 曲率场
  [RimGeometrySource 生产化]、L 形凹域走 CDT、单位立方体 ×3 个 3D
  网格器、nested-cubes 多材料、尖锐前沿自适应循环）+ 质量统计
  （TriQualityStats / TetQualityStats，后者自 mesher3d 回归定义
  生产化）+ QualityGate（ROADMAP §1 优化后硬门 5°/2.0/0.1%，诚实
  规则 = 未达硬门的族钉实测基线并打印差距，不假绿）。tests/corpus.rs
  = 金值钉（确定性三角数 1155/95/44、解析面积精确——plate 的洞是
  正五边形，面积恒等式 = 100−(5/2)sin(2π/5)；L 形 3.0 精确；
  nested-cubes 体积 1e-9；质量带按实测余量收紧；graded 局部性
  rim/far = 0.644 < 0.75 门——激进的 ×0.5 契约留在 adaptive_loop 的
  sharp-front 钉）。tests/corpus_benchmark.rs = 公开跑分入口
  （#[ignore]，--ignored --nocapture 显式运行）：每族 3 次取最优
  墙钟 + 质量表，文档钉明「输出确定、时间机器相关」。
  **顺路修复**：corpus 初版 cross3 中间分量 typo（a[0]*b[1] 误为
  a[0]*b[2]）——法向 corrupt 使全部四面体二面角失真（0.000000 min /
  21/60 "slivers"，而同 bit 网格（连接 digest d248863f34230235 两
  二进制钉同）回归夹具报 5.625°/2/60）。**Hxt3D 漂移线索已结案**
  （输入混淆伪影，见 P4 质量卡）。workspace 397/0/1（+6 corpus；
  +1 ignore = 跑分入口按设计）。
- [x] 文档站 + 发布准备——**已落地**（2026-12-27/28：crate 元数据、
  LICENSE/CHANGELOG、rustfmt、CI 测试/fmt/clippy 门禁、cargo-audit，
  tag 触发的 crates.io / PyPI wheel / GitHub Release 流水线，以及
  mdBook 文档站与 Pages 构建）。clippy 暂为 advisory，待清 ~70 条 lint 债；
  Pages 已于 2026-12-28 启用并部署到
  https://rust-msh.github.io/rmsh/ （部署由 Actions 变量
  `PAGES_ENABLED=true` 门控）。
- 验收：绑定 e2e、分区与 VTK/VTU 互操作、基准公开、文档完整、
  发布流水线就位（实际发布需 crates.io / PyPI secret）

## 3. 里程碑依赖

P0 → P1 → P2 →（P3、P4 可并行，均依赖 P2 的尺寸场）→ P5 → P6。
P6 的 CLI/文档可与 P3/P4 并行滚动。

## 4. 风险与明示不做

- **hex-dominant**：不做（Cubit 级护城河；重组路线的 quad 已覆盖最近需求）。
- **GUI**：不做（组件形态）。
- **解算器**：不做。
- 工程纪律：C 盘常年满——rmsh 构建一律 `CARGO_TARGET_DIR=D:/tmp/rmsh-target`。
- CAD 内核在快速演进（布尔/位置合成等 wave 波动）：rmsh 消费面只钉
  两个接缝（`GeometrySource` 与曲面细分→`Mesh`）与格式语义，不钉内核
  内部行为。
