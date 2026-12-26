# 3D 网格质量交接

更新时间：2026-12-26
当前 `main`：`d01e196`
状态：工作区干净；`cargo check --workspace` 0 warning；`cargo test --workspace` 全绿。

## 1. 当前架构

- **内核无关核心**：`crates/model`（网格数据模型）、`geo`、`io`、`algo`、`cli`。
- **默认内核集成**：`crates/springrep`（springrep 2.6.1；`Solid = springrep::topo::Brep`）。
- **benchmark**：`xtask`（`cargo xtask bench` / `cargo xtask-release bench`），报告在 `target/bench/`，baseline 在 `benchmarks/`。
- 两个内核接缝：`rmsh_algo::GeometrySource`（最近点/法向/曲率）与 `surface_remesh` / `volume_mesh_from_surface`。

## 2. 本轮已完成

1. **benchmark harness**：复用 `rmsh_algo::corpus`；JSON/CSV/Markdown；baseline 门禁；gmsh 适配器（已验证），tetgen/mmg/netgen 适配器（工具未安装，发现即跳过）。
2. **边界细化**：`rmsh_algo::refine_faces` / `refine_faces_with` / `smooth_surface`。
3. **三种球面策略**：`crates/springrep/src/sphere_patches.rs`（CubeSphere / BandCaps / EquatorSplit / Auto），全部闭合、体积正确。
4. **Delaunay 质量门**（根因修复）：`Delaunay3D::with_quality_gate()`；`volume_mesh_from_surface` 与 benchmark 启用。
5. **Frontal3D / HXT 质量门**：同样 opt-in，benchmark 启用；优化器在 benchmark 也有门。
6. **参考对齐**：Gmsh `meshGEdge→meshGFace→meshGFaceOptimize→meshGRegion`；`FrontalDelaunay2D` 内部已跑 Gmsh 式 relocate+swap；CGAL `Mesh_3`（保护球/exuder）、Netgen 局部 chart、TetGen PLC 作为后续参考。

## 3. 关键发现

- **3D sliver 的根因不是曲面，而是 `refine_bad_tetrahedra`**：原始 centroid-star seed 质量很高（refined cube 45°/p95 1.12/0 sliver），细化在密集边界上会返回远更差的网格。
- **质量门效果**（release）：
  - `cube_remeshed`：28–36 tet，min_dih **35.3–54.7°**，p95 **0.866**，0 sliver（gmsh 同尺寸 33.6°/1.25）。
  - `sphere_cube`：564 tet，min_dih **24.1°**，p95 **4.97**，0 sliver（修复前 0.003°/2466）。
- **剩余 sphere p95 是结构性的**：细化 seed 反而更差（h=0.4: 4.97；0.2: 9.62；0.1: 18.77）；优化器无法修复边界冻结的 fan tet；3D 边界层体积守恒失败。
- 结论：要闭合 sphere p95，需要**真正的 Delaunay 细化 / sliver exudation**，不是继续调曲面或优化器。

## 4. 下一步：sliver exudation / Delaunay refinement

**目标**：`sphere_cube` p95 从 4.97 降到 ~1.25（gmsh 量级），同时 0 sliver、体积误差 <2%，且 cube 不回退。

**参考**：
- Sliver Exudation：Cheng, Dey, Edelsbrunner, Facello, Teng, *JACM* 47(5), 2000（加权 Delaunay / regular triangulation，移动权重不改边界）。
- CGAL `Mesh_3`：保护球 + restricted Delaunay + ODT/Lloyd/perturb/exude。
- Shewchuk Delaunay refinement（外接圆心插入 + 终止条件）。
- TetGen `-q`（radius-edge/dihedral）与 `-O`（优化）。

**建议实现路线（按风险从低到高）**：
1. **边界保护 pass**：在 `volume_mesh_from_surface` 的 `check_closed_shell` 与 `Delaunay3D` 之间，加入“边界边中点/短边”的合并或保护，避免生成 fan sliver；保持现有质量门作为回退。
2. **真正的 Delaunay 细化**：替换/重写 `CentroidStarMesher3D + refine_bad_tetrahedra`，按 radius-edge 插入外接圆心，带保护球与终止条件；保留质量门。
3. **加权 Delaunay exudation**：在 1/2 之后，对残余 sliver 做权重优化（CGAL exuder 思路）。

**验收**：
- `cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3`：p95 ≤ 2.0，sliver = 0，体积误差 <2%。
- `cube_remeshed` 不回退（min_dih ≥ 35°，p95 ≤ 0.87）。
- `cargo test --workspace` 全绿。

**风险**：步骤 2/3 需要动 `CentroidStarMesher3D` / `refine_bad_tetrahedra` 的核心，工作量大于前几轮；务必保留质量门与现有 corpus pin（默认路径不变）。

## 5. 关键文件

- `crates/algo/src/delaunay_3d.rs`：质量门 `quality_score` / `with_quality_gate`。
- `crates/algo/src/tetrahedralize3d.rs`：`CentroidStarMesher3D` / `tetrahedralize_closed_surface`。
- `crates/algo/src/volume.rs`：`volume_mesh_from_surface` / `_refined`。
- `crates/algo/src/surface_refine.rs`、`surface_smooth.rs`：边界细化/平滑。
- `crates/springrep/src/surface_remesh.rs`、`sphere_patches.rs`：逐面重网格 + 球面策略。
- `xtask/src/bench/`：harness（case/runner/metrics/report/baseline/tools）。
- `benchmarks/README.md`：case 表、实测、结论。

## 6. 常用命令

```sh
cargo check --workspace
cargo test --workspace
cargo xtask bench --list
cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3
cargo xtask-release bench --update-baseline
cargo xtask-release bench --gate
```

## 7. 已知问题 / 未验证

- `sphere_cube` p95 4.97 vs gmsh 1.25（本报告的核心待办）。
- 质量门返回较粗的 seed；要“更多单元 + 高质量”必须靠 exudation/refinement。
- 3D 边界层 `insert_boundary_layers_3d` 在 cube-sphere 上体积守恒失败（未采用）。
- tetgen/mmg/netgen benchmark 适配器按文档实现但未验证（工具未安装）。
- 前端/后端 Python 绑定尚未暴露新的重网格/质量门能力。
