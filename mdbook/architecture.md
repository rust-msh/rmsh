# 架构

rmsh 是一个 Cargo workspace，按“数据模型 → 几何/IO → 算法 → 集成”的方向分层。依赖方向始终指向 rmsh 核心，内核集成在最外层。

```
rmsh-model         网格数据模型（无内核）
   ▲   ▲   ▲
   │   │   └── rmsh-algo     算法、尺寸场、曲面→体网格桥接（无内核）
   │   └────── rmsh-io       MSH / VTK 读写（无内核）
   └────────── rmsh-geo      几何处理与拓扑分类（无内核）
                 │
                 ├── rmsh-cli       convert / refine / quality（无内核）
                 └── rmsh-springrep springrep 内核集成
                          │
                     rmsh-py   Python 扩展
```

## Crate 职责

### `rmsh-model`

纯数据模型：

- `Mesh`、`Node`、`Element`、`ElementType`
- `GModel` 与几何实体：`GVertex`（0D）、`GEdge`（1D）、`GFace`（2D）、`GRegion`（3D）
- 拓扑查询与分区辅助

`Mesh` 是算法和 IO 之间唯一的网格表示，不包含任何内核类型。

### `rmsh-geo`

建立在 `rmsh-model` 上的几何算法：水密性审计（孔洞、非流形边、朝向、重复、退化、自交）、拓扑分类、曲面提取与三角化。`rmsh quality` 的水密性判定就来自这里。

### `rmsh-io`

- Gmsh MSH v2.2 / v4.1，ASCII 与二进制，读写双向
- VTK legacy / VTU 读写
- 单元类型号使用 Gmsh MSH 编号（`ElementType::from_gmsh_type_id`）

STEP 不在 `rmsh-io` 中：STEP 需要 CAD 内核，走内核集成（`rmsh-springrep` 的 `step` 模块）。

### `rmsh-algo`

网格生成与优化：

- 2D：`FrontalDelaunay2D`、`MeshAdapt2D`、BAMG 度量框架、`mesh_polygon` / `triangulate2d`、四边形重组、平面网格
- 3D：`Delaunay3D`（含 TetGen 风格候选）、`Frontal3D`、`Hxt3D`、质心星兜底、`tetrahedralize_closed_surface`
- 优化：Laplacian 平滑、`MeshQualityOptimizer`、2D 质量优化、曲面细化与投影平滑
- 尺寸场：均匀 / 曲率 / 距离 / 解析闭包、min-max 组合、梯度限制
- 多材料与边界层

`GeometrySource` 和 `volume_mesh_from_surface` 是这个 crate 对内核暴露的两个接缝，见[内核集成](kernel-integration.md)。

### `rmsh-cli`

三个内核无关的动词：

- `convert`：MSH 版本/编码转换
- `refine`：优化 Tetrahedron4 网格并打印前后质量
- `quality`：水密性审计 + 质量统计

参数解析是手写的（不依赖 clap），以保持依赖 charter：std + rmsh 自有 crate。

### `rmsh-springrep`

默认内核集成：

- `primitives`：box / sphere / cylinder / cone / torus / 多边形 / 矩形 / 磁盘 / 点 / 线 / 圆弧 / 样条
- `boolean`：cut / fuse / intersect / fragment
- `transform`：translate / rotate / dilate / mirror
- `measure`：质量属性
- `step`：STEP 导入/导出
- `mesh`：`surface_mesh`（细分到 `Mesh`）与 `volume_mesh`（直接出体网格）
- `surface_remesh`：逐面参数域重网格
- `geometry_source`：把 springrep 实现为 `GeometrySource`

### `rmsh-py`

PyO3 扩展模块 `rmsh._rmsh`，Python 侧由 `python/rmsh/__init__.py` 组织成 Gmsh 风格的命名空间树。详见 [Python 绑定](python.md)。

## 数据模型：0D–3D 对应关系

rmsh 保持几何实体与网格实体之间的维度对应：

| 维度 | 几何实体 | 网格实体 | 节点数 |
|---:|---|---|---:|
| 0 | `GVertex` | `Point1` / `Node` | 1 |
| 1 | `GEdge` | `Line2` | 2 |
| 2 | `GFace` | `Triangle3` / `Quad4` | 3–4 |
| 3 | `GRegion` | `Tet4` / `Hex8` / `Prism6` / `Pyr5` | 4–8 |

`GEdge` 持有有序节点序列，`GFace` 持有包围它的边和面片节点序列；这套结构让“几何真值”和“网格离散”可以分开演进。

## 两个数学库

核心 crate 有一个有意的分工：

- `rmsh-model` / `rmsh-geo` 使用 `nalgebra`
- `rmsh-algo` 的 `GeometrySource` 使用 `glam::DVec3`

原因是查询层要与内核集成的坐标类型直接对接（springrep 用 glam），适配器不需要在两种数学类型之间转换；`rmsh-model` 和 `rmsh-geo` 则保持原有数学栈不动。这不是历史遗留，而是 `geometry_source.rs` 模块文档里明确记录的决定。

## 下一步

- [内核集成](kernel-integration.md)
- [算法](algorithms.md)
