# 3D 网格质量交接

更新时间：2026-12-26（第二轮）
当前 `main`：`7dd62cb`（`8e1993b` → `7dd62cb`）
状态：`cargo test --workspace` 全绿（475 passed / 0 failed）；`cargo check -p rmsh-algo` 通过（`delaunay_refine` 尚未接线，故有 dead-code 警告）。

## 1. 目标（不变）

`sphere_cube` p95 半径-边比 4.97 → ~1.25（gmsh 量级）、0 sliver、体积误差 < 2%，且 `cube_remeshed` 不回退（min_dih ≥ 35°、p95 ≤ 0.87）。保留质量门与 corpus pin，默认路径不动，`cargo test --workspace` 全绿。

## 2. 已完成

### 2.1 新模块 `crates/algo/src/delaunay_refine/`（TetGen 移植，未接线）

| 文件 | 内容 |
|---|---|
| `boundary.rs` | 输入面网格 → 边界模型；封闭/流形/一致定向校验；**TetGen `mergefacets`**：恰好共面的相邻三角形合并为"平面片"（`patches`），其共享边**不作为段** |
| `recover.rs` | 边界恢复：段（`flipnm` 2-3/3-2/**4-4 flat**、link level 1→30、`checkflipeligibility`、`fullsearch`、段 Steiner 分裂）→ 面（单曲面片翻转恢复；平面片由复形自身的共面面覆盖 + 面积自检）→ `carveholes` |
| `refine.rs` | 半径-边比细化：`checktet4split`/`split_tetrahedron` 的可见性、段/面侵蚀、insertion radius 守卫；`repairbadtets` 质心兜底 |
| `optimize.rs` | `improve_mesh`：严格减小最大二面角的翻转（link 1→3）、Steiner 微扰（`add_steinerpt_to_remove_edge` + `move_vertex_to_improve`）、边塌缩（`collapse_edge_to_improve`，**两端都是输入顶点的边永不塌缩**） |
| `tests.rs` | 4 个端到端测试（立方体、2×2/3×3 共面栅格立方体、icosphere）：体积与边界面积精确保持、输入节点 id 保留、每阶段 `verify()` 通过 |

### 2.2 依赖的内核部件

- `crates/algo/src/exact_int.rs` + `predicates.rs`：`orient3d` / `insphere` / `orient2d_sign`（自适应精确 + 1024 位整数回退）。
- `crates/algo/src/tet_complex.rs` + `tet_complex/tests.rs`：复形内核（精确 Bowyer–Watson 插入 + 约束面 + 空腔剪枝、2-3 / 3-2 / **4-4 flat** 翻转、`insert_avoiding_edges`、`collapse_onto`、`move_vertex`、`flip23`/`flip32`/`flip44`、`verify`）。
- `crates/algo/src/intersect.rs`：精确的 线段–三角形 / 线段–线段 分类（TetGen `tri_edge_test` 的角色）。

### 2.3 实测（q = 1.2，`probe_cdt` 临时入口，未提交）

| 用例 | legacy | 新网格器 |
|---|---|---|
| sphere_cube h=0.4 p95 | 4.965 | **1.325** |
| sphere_cube h=0.4 体积误差 | 3.0%* | **0.000%** |
| sphere_cube h=0.4 min_dih / sliver | 24.10° / 0 | 4.60° / 0.137% |
| sphere_cube h=0.3 p95 | — | 1.355（tets 4263） |
| cube_remeshed p95 | 0.866 | 1.121（min_dih 5.28° vs 35.26°） |

\* h=0.4 的 3.0% 是**输入壳体的弦高差**（球被三角化后的多面体与真球之差），任何体积网格器都无法达到 <2%；h=0.3 时为 −1.62%。**需要用户决策**：放宽该门限，还是把基准尺寸改为 h=0.3。

## 3. 下一步（唯一的"达到同等水平"缺口）

**细化阶段的边界二等分**（TetGen 默认 `insertpoint` 的 `rejflag=3`，非 `-Y` 语义）：

- 现在：`refine.rs::admissible` 在"点侵蚀段/面"时返回 `None`，`insert_for` 静默拒绝 → 边界层内的坏四面体永远得不到改进（残余 sliver 全在此）。
- 要改成：`admissible` 返回可携带的拒绝原因（`Segment(a,b)` / `Facet([u32;3])`），`insert_for` 触发：
  1. `recover.rs::split_segment`（取中点插入 + `replace_segment` 更新段/面）；或
  2. `recover.rs::split_facet`（过外心投影点插入 + 面一分为三）；
  然后重试该四面体（TetGen `repairbadtets` 的 ENCSUBSUBFACE/ENCSEGMENT 分支）。
- 注意：`split_segment` / `split_facet` 已存在且经过测试（4 个端到端测试覆盖）；只需暴露并复用。
- 实现后应重测：sphere_cube h=0.4 的 p95 ≤ 1.25、sliver = 0；cube_remeshed 的 min_dih 仍应 ≥ 35°（否则门会保持 legacy，作为回归保护）。

## 4. 之后

1. **Step 5 接线**：在 `Delaunay3D::mesh_3d` 的 `with_quality_gate()` 路径里把新网格器作为候选；legacy 的 `best` 计算保持字节一致（默认路径不变）。接线后删掉 dead-code 警告。
2. **验收**：`cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3`；更新本文件与 `benchmarks/README.md`。
3. **提交前清理**：删除 `target/scratch/ref/tetgen/`（下载的参考源码，勿提交）、`xtask/examples/`（若仍有临时探针）、`dbg_recover` 的 env 打印可保留（默认无输出）。

## 5. 重要环境事实

- 网络：直连 DNS 失败；用本地代理 `http://127.0.0.1:7890`（`curl -x ...`）。
- 参考 TetGen 已用 clang++ 编译：`target/scratch/tgbuild/tetgen_ref`；输入样例在 `target/scratch/tginput/`（`.poly` 格式：`#facets markers` 后每面一行 `<#polygons> <#holes> <marker>`，再一行 `<#verts> <v...>`，最后一行洞数 0）。
- 参考实测：同一 sphere_cube 输入（h=0.4）TetGen **846 段 / 564 面 0 缺失**，恢复阶段切了 68 条段 → 证明"允许切边界"是必需的。
- `python` 不可用；长输出重定向到 `target/scratch/*.log` 并配合 `timeout`。
