# 算法

`rmsh-algo` 提供 2D/3D 网格生成与优化。Gmsh 的算法编号只作为对照参考，不表示逐行移植。

## 2D

| 模块 | 对应 Gmsh 算法 | 用途 | 状态 |
|---|---|---|---|
| `triangulate2d` | — | 多边形（含洞）三角化、点集三角化 | 可用 |
| `frontal_delaunay_2d` | 6 Frontal-Delaunay | 推进波前 + Delaunay 插入 | 可用，基准使用 |
| `mesh_adapt_2d` | 1 MeshAdapt | 局部边分裂/折叠/交换 | 主入口可用；`split_edge` / `collapse_edge` 辅助函数仍是 `todo!()` |
| `bamg_2d` | 7 BAMG | 各向异性度量与尺寸场 | 度量框架可用；`Metric2::intersect` 仍是 `todo!()` |
| `cdt_2d` | — | 约束 Delaunay 三角化 | 内部基础设施 |
| `mesh_quality_2d` | — | relocation + swap 质量优化 | 内部基础设施 |
| `quad_paving_2d` | 9/11 Quad | 四边形 paving | 可用 |
| `quad_recombine` | — | 三角形对配对重组成四边形 | 可用 |
| `planar_meshing` | — | 平面域网格 | 内部使用 |

2D 的对外入口是 `Mesher2D` 实现：

- `FrontalDelaunay2D`：基准里的 `rmsh-frontal-delaunay-2d`
- `MeshAdapt2D`：通过 `mesh_domain_triangles` 生成初始三角化
- `mesh_polygon` / `triangulate2d`：多边形与点集三角化

## 3D

| 模块 | 对应 Gmsh 算法 | 用途 | 状态 |
|---|---|---|---|
| `tetrahedralize3d` | — | 闭合曲面质心星四面体化 | 兜底，稳定 |
| `delaunay_3d` | 1 Delaunay | 半径边细化 + 质量门 | 产品路径，基准使用 |
| `frontal_3d` | 4 Frontal | 推进波前四面体化 | 产品路径，基准使用 |
| `hxt_3d` | 10 HXT | Hilbert 排序 + 并行四面体化 | 产品路径，基准使用 |
| `delaunay_refine` | TetGen 风格 | 约束 Delaunay 候选（边界细分、Bowyer–Watson 边插入、修复队列、Lawson 翻转、平滑） | 产品路径内部 |
| `mmg_remesh` | 7 MMG3D | 重网格 | 可用；基准里的 `mmg` 行是外部 mmg3d，不是这个模块 |
| `multi_material` / `multi_material_v2` | — | 多材料一致剖分 | 可用 |
| `boundary_layer_2d` / `boundary_layer_3d` | — | 边界层网格 | 可用 |
| `high_order` | — | 高阶单元（Bergot 等） | 可用 |

## 质量门与“产品路径”

`Delaunay3D` 默认参数：

- `max_radius_edge_ratio = 2.0`
- `min_dihedral_angle_deg = 5.0`
- `quality_gate = false`

基准和实际产品路径使用 `Delaunay3D::with_quality_gate()`。开启后：

1. 先用质心星得到稳定 seed，再做半径边细化；如果细化结果的质量分数低于 seed，就保留 seed。
2. 运行 TetGen 风格约束 Delaunay 候选。
3. 候选通过硬门（**最小二面角 ≥ 5°、p95 半径边比 ≤ 2.0、sliver 比例 ≤ 0.1%**）而 legacy 不通过时，选候选；两者都通过或都不通过时，选质量分数更高的一个。质量分数定义为 `min_dihedral - 2·p95_radius_edge - 100·sliver_fraction`。

因此“raw”变体（`rmsh-delaunay-3d-raw` 等）是关闭质量门的纯算法输出，在密集弯曲边界上质量会很差；与外部工具对比时用的是产品路径。

代价也在这里：候选要跑完约束 Delaunay 和两轮质量统计，所以产品路径在小网格上明显慢于 raw。基准报告里把两者都列出来，避免用 raw 的计时冒充产品计时。

## 质量指标

- **最小二面角**：所有四面体二面角的最小值，越大越好。
- **p95 半径边比**：外接球半径 / 最短边长度的第 95 百分位，越小越好。
- **sliver 比例**：满足 sliver 判据的四面体占比（当前定义见 `corpus::tet_quality_stats`）。
- **体积误差**：网格包围体积与解析体积的相对误差。

## 尺寸场

`size_field` 提供与内核无关的尺寸场组合：

- `UniformField`：均匀
- `CurvatureField`：由 `GeometrySource::principal_curvatures` 推导
- `DistanceField`：到几何/背景网格的距离
- 解析闭包字段
- `ComposedField`（min / max / 乘积等组合）
- `GradientLimitedField`：梯度限制，保证相邻区域尺寸平滑过渡

尺寸场是后续自适应网格的尺寸来源；目前基准使用均匀目标尺寸。

## 已知的不完整处

- `frontal_3d.rs` 的内部 `Front3D` 辅助结构有三个 `todo!()`（`from_surface`、`pop_worst`、`update`）；`Frontal3D` 的 `Mesher3D` 主路径不经过它们。
- `bamg_2d.rs` 的 `Metric2::intersect` 未实现。
- `mesh_adapt_2d.rs` 的 `split_edge` / `collapse_edge` 未实现。
- HXT raw 在 h=0.2 的 `sphere_cube` 上会产生一个零体积四面体（见[已知限制](limitations.md)）。

这些 `todo!()` 都是可调用路径之外的骨架，不影响当前基准使用的产品路径；但也不应当作已完成的功能。
