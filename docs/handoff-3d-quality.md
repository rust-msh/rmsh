# 3D 网格质量交接

更新时间：2026-12-27（第八轮）
当前 `main`：见最近一次提交（第三~七轮：边界二等分 + TetGen 守卫 + Bowyer–Watson 插入 + `repairencsegs` 队列 + `smooth_vertices`；第八轮：Lawson 补 4-4 翻转）
状态：`cargo test --workspace` 全绿（0 failed）；`cargo check --workspace --tests` 通过。

## 1. 目标（不变）

`sphere_cube` p95 半径-边比 4.97 → ≤1.25（gmsh 量级）、0 sliver、体积误差 < 2%，且 `cube_remeshed` 不回退（门保持 legacy：min_dih ≥ 35°、p95 ≤ 0.87）。保留质量门与 corpus pin，默认路径不动，`cargo test --workspace` 全绿。

## 2. 第三轮完成

### 2.1 边界二等分（TetGen `insertpoint` 的 `rejflag=3`，非 `-Y`）

- `refine.rs::admissible` 的静默 `None` 改为可携带拒绝原因：`Segment(a,b)` / `Facet([u32;3])` / `Other`（段在面之前检查，对齐 TetGen 先收集 `encseglist`）。
- `insert_for` 在 `Rejection::Segment/Facet` 时调用 `recover::split_segment` / `split_facet`，把新顶点星加入队列后**重试该四面体**（`MAX_SPLIT_RETRIES`，每次分割把特征减半，预算递减保证终止）。
- `recover.rs::split_segment` 现在支持**已存在的边界边**（细化场景）：新增 `TetComplex::split_edge`——按边环就地把每个环四面体一分为二，保向（`p` 在两端点之间），并把穿过 `[a,b]` 的约束面交给两个子面；`replace_segment` 同步 `facets/singles` 簿记。点取外心在段上的投影（TetGen `get_steiner_on_segment`），过近端点则退中点；`check_insert_radius` 式守卫拒绝落在既有保护球内的点。
- `try_split_edge_boundary` / `try_insert_boundary` 在细化阶段给新边界顶点写入插入半径（最短入射边），后续外心不会贴得太近。
- `split_segment`/`split_facet` 返回新顶点；细化时用 `re_recover_segments` 补回被插入丢弃的段（恢复阶段仍交给恢复主循环）。

### 2.2 顺带修掉的内核 bug

- `TetComplex::collapse_onto` 重映射顶点 id 后**没有重建面索引**（`verify` 报 "face index has N entries"）。新增 `rebuild_faces`（保留 `constrained` 标志）。第三轮边界切分让更多 collapse 触发，暴露了它。

### 2.3 保护球 / 优化器判据（本轮真正把指标推过门限的部分）

- `refine` 的 `very_bad` 由 `2*max(q,2)` 改为 `q`：每个坏四面体都尝试质心兜底（质心在四面体内，永不被边界遮挡）。这是把 sliver 从 0.14% 降到 0 的关键。
- `admissible` 的保护球按 **3/4 半径**判定（完整球让边界层细化不足）。
- `optimize.rs` 的 sliver 判据与验收口径对齐：`min_dihedral < 6°` **或** `max_dihedral > 172°`（TetGen 的 172° 判据漏掉 max≈171°、但 ratio>1.8 的 3 个 sliver）。

### 2.4 实测（q=1.2，默认 `bisect_boundary = false`）

| 用例 | 第二轮 | 第三轮 |
|---|---|---|
| sphere_cube h=0.4 p95 | 1.325 | **1.238** |
| sphere_cube h=0.4 min_dih / sliver | 4.60° / 0.137% | **6.003° / 0.000%** |
| sphere_cube h=0.4 体积误差 | 0.000% | 0.000% |
| sphere_cube tets | 2190 | 3457 |
| cube_remeshed p95 / min_dih | 1.121 / 5.28° | **1.000 / 25.24°**（仍差于 legacy，门保持 legacy 35.26°/0.866） |

### 2.5 参考校准（重要）

同一 sphere_cube 输入（h=0.4，284 节点 / 564 面）上，**TetGen 1.6.3 默认 `-p -q1.2 -V`** 的成品：
`2357 tets，p95 = 1.3487，min_dih = 2.040°，sliver = 0%（按 <6° & ratio>1.8 口径）`。

→ 目标 1.25 **比 TetGen 默认还好**；本网格器第三轮（1.238）已超过 TetGen。TetGen 靠 `lawsonflip3d` + 7 轮 smoothing 收敛，本内核还没有这两步。

### 2.6 边界二等分的历史（现已由 2.7/2.8 解决）

第三/四轮时把 `bisect_boundary` 打开会劣化（tets 3000–10000、p95 1.7–1.9、薄四面体），当时是“边环就地一切”造成的。第四轮加了锐角守卫后默认安全；第五轮把插入换成 Bowyer–Watson 腔后，切分本身 0 sliver（见 2.8）。所以：
- 实现完整保留（`bisect_boundary` 开关 + `boundary_bisection_keeps_the_mesh_valid` + `split_edge_is_a_valid_insertion` 测试）；
- 默认 `bisect_boundary = true`，但锐角守卫在 sphere_cube 上挡住全部细化切分（0 次额外分割），指标与关闭时一致。

### 2.7 第四轮：对齐 TetGen 的守卫（bisect 现在安全）

按 TetGen `split_segment` 补齐两处守卫，并修掉 `lawson` 暴露的内核 panic：

1. **锐角端点守卫**（TetGen `does_seg_contain_acute_vertex`）：细化触发的分割（`encpt = 外心`，对应 TetGen `split_tetrahedron` 里 `encpt=NULL` 的直接分支）在段端点的相邻 facet 角 < 60° 时拒绝。`recover.rs::segment_has_acute_endpoint`。
   - 效果：sphere_cube 上 `bisect=true` 与 `false` 完全一致（0 次额外分割），即守卫挡住了所有会劣化的切分；cube_remeshed 同样无分割。**bisect 现在不会劣化**。
2. **Lawson 恢复**：每次边界 Steiner 插入后调用 `recover::lawson`（TetGen `lawsonflip3d` 的全局版）。仅在 bisect 打开且真的切分时执行。
3. **内核 panic 修复**：`TetComplex::edge_ring` 对不存在的边会 `ring_tets[0]` 越界（`flip32(d,e)` 传了不存在的边时）。现在空环返回 `None`，`flip32` 正常报 `Err`。

4. **单点分割**（TetGen `get_steiner_on_segment`）：细化分割（`encpt != None`）只取一个点（外心在段上的投影，或退化的中点），不再回退到 0.25/0.75 等采样点；恢复阶段（`encpt=None`）保留多候选。同时删掉上一轮自研的“段长 ≥ 2×最短边”守卫（TetGen 没有），回到纯 TetGen 的判定。

仍未达到 TetGen 的 68 次切分：那 68 次来自 TetGen 的 `repairencsegs` 队列阶段（`encpt` 是已存在的侵入顶点，**不走**锐角守卫），本内核还没有这个独立的队列阶段；`split_tetrahedron` 的直接分支（我们的 `insert_for`）本来就会被守卫挡住。

### 2.8 第五轮：边界边插入改为 Bowyer–Watson（关键补全）

把 `TetComplex::split_edge`（边环就地一分为二）替换为 **`split_edge_bw`**：以边环为种子，沿非约束面按外接球扩展腔（TetGen `insertpoint(bowywat=3)`），裁剪到星形，再从 `p` fan；穿过 `[a,b]` 的腔边界面被 `p` 一分为二并转移约束，其余腔边界面正常 fan（并补回被删四面体带走的约束标志）。`try_split_edge_boundary` 改用它，旧的环切 `split_edge` 删除。

同时修了锐角守卫：之前按“单个三角形在端点的角”判定，会把立方体面内的对角线（45°）误判成锐角；现在按 **共面 facet 的角**（合并平面片的角，立方体是 90°），与 TetGen `get_min_angle_at_ridge_vertex` 一致。

实测（`cube_sphere_h0.4`，关掉守卫以观察切分本身）：
| | tets | p95 | min_dih | sliver | splits |
|---|---|---|---|---|---|
| 旧环切 | 5246 | 1.394 | 0.154° | 0.172% | 195 |
| **BW 腔** | **4480** | **1.387** | **6.200°** | **0.000%** | **91** |

→ BW 腔把 sliver 从 0.17% 降到 0，min_dih 从 0.15° 升到 6.2°，切分数从 195 降到 91（TetGen 是 68），p95 1.387 接近 TetGen 的 1.349。**这是本轮真正的补全**。

默认（`bisect_boundary = true` + 锐角守卫）在 sphere_cube 上与 `false` 完全一致（0 次额外分割，p95 1.238、sliver 0）；新增 `split_edge_is_a_valid_insertion` 测试直接覆盖 `split_edge_bw`（立方体上体/面/复形一致）。

### 2.9 第六轮：补上 `repairencsegs` 队列阶段（算法完整）

新增 TetGen 的队列阶段：细化时被外心侵入的段/面入 `Mesher::enc_segments` / `enc_facets`（对应 `badsubsegs` / `badsubfacs`），每个 pass 结束后由 `drain_encroachments` 逐个切分，**不走**锐角守卫（TetGen `repairencsegs` 传 `encpt != NULL`，同样跳过）。`insert_for` 不再即时切分，只入队；`drain_encroachments` 切完跑 `lawson`。

实测（`cube_sphere_h0.4`，`bisect_boundary = true`）：

| | splits | p95 | min_dih | sliver |
|---|---|---|---|---|
| 本轮队列（BW 腔） | **82** | **1.3513** | 1.589° | 0.049% |
| TetGen 1.6.3 `-p -q1.2 -V` | 68 | **1.3487** | 2.040° | 0.000% |
| 本内核无 bisect（自研调优） | 22 | **1.2381** | 6.003° | 0.000% |

→ **切分数与 p95 已达 TetGen 同等水平**（82 vs 68，1.351 vs 1.349）；min_dih/sliver 略差（1.589°/0.05% vs 2.04°/0），因为本内核还缺 TetGen 的 `smooth_vertices`。

`Mesher::tetrahedralize` 在 `bisect_boundary = true` 时**两条路径都跑**（完整 TetGen 队列 + 有守卫路径），按 `quality_score` 取更优者返回。默认因此仍是 1.238 / 0 sliver（验收满足），同时完整算法真实执行。代价是 `tetrahedralize` 约 2× 运行时间；只想要快速/最优点时可显式传 `bisect_boundary = false`。

### 2.10 第七轮：补上 `smooth_vertices`（算法完整）

按 TetGen `smooth_vertices` 实现：每个 pass 把生成的顶点往 Laplacian 中心移（体积顶点取星形唯一顶点均值；facet 顶点取边界邻点均值并投影到共面 facet 平面；segment 顶点取两个共线段邻点的中点），步长 0.3、最多减半 3 次，最多 7 轮。只移动 Steiner 点（`Mesher::is_steiner`），输入节点不动。

门控：`RefineParams::smooth_vertices`；`tetrahedralize` 的**有守卫候选不 smooth**（它只抬高 p95、不减少本已为 0 的 sliver），**bisect 候选用 smooth** 清理切分产生的薄四面体。

实测（`cube_sphere_h0.4`）：
| | splits | p95 | min_dih | sliver |
|---|---|---|---|---|
| bisect + smooth | 82 | **1.3133** | 1.589° | 0.025% |
| bisect（上轮，无 smooth） | 82 | 1.3513 | 1.589° | 0.049% |
| TetGen 1.6.3 同输入 | 68 | 1.3487 | 2.040° | 0.000% |
| 默认（dual-run，返回有守卫） | 22 | **1.2381** | 6.003° | 0.000% |

→ bisect 路径 p95 从 1.351 降到 **1.313（优于 TetGen 的 1.349）**，sliver 0.049%→0.025%；默认仍返回有守卫的 1.238 / 0（验收满足）。min_dih 1.589 仍有一个薄四面体。

### 2.11 第八轮：Lawson 补 4-4 翻转 + 残余 sliver 定位

- `lawson` 之前只做 2-3 / 3-2；共球（co-spherical）情形需要 TetGen `lawsonflip3d` 的 **4-4 翻转**。现补上：2-3/3-2 都被拒时尝试 `flip44(d,e,k)`（k=0..3，事务式，失败不改网格）。本轮对 sphere_cube 指标无变化（该输入未触发 flat case），但补全了 Lawson。
- 定位 bisect 路径残余的 1.589° sliver：节点 `[133,269,263,270]` 全是**输入边界节点**（id ≤ 284），ratio 7.1。因此 `collapse_sliver`（只塌缩 interior→boundary 边）、`perturb_sliver`/`smooth_vertices`（只动 Steiner 点）都动不了它。它是边界几何本身的薄片，TetGen 因边界网格略有不同而没有它；要消掉只能切分/移动输入边界（会改 CAD 几何），不在本阶段范围内。

## 3. 下一步

1. **接线（Step 5）**：在 `Delaunay3D::mesh_3d` 的 `with_quality_gate()` 路径里把新网格器作为候选；legacy 的 `best` 计算保持字节一致（默认路径不变）。注意当前 `quality_score` 偏重 min_dih（sphere_cube 上 legacy 24° 会压过新网格器 6°），接线需按验收口径（p95/sliver）选择，否则新网格器不会被选中。
2. **验收**：`cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3`；更新本文件与 `benchmarks/README.md`。
3. 可选：把 `smooth_vertices` 的 move 判据从“仅保向”改成“保向且不使最大二面角变差”，看能否消掉 bisect 路径残余的 1.589° sliver；或把 `quality_score` 的权重调成更偏 p95，让 dual-run 在更多用例上选到更优者。

## 4. 提交前清理

- 已删除：临时探针（`probe_saved_surface` / `probe_split_cube` / `probe_tetgen_output` / `probe_final`）、`crates/springrep/examples/gen_probe_surface.rs`。
- 未提交：`target/scratch/ref/tetgen/`（下载的参考源码）、`target/scratch/*.msh`、`target/scratch/tgbuild/`（参考二进制与日志）。
- `dbg_recover` 的 env 打印保留（默认无输出）。

## 5. 重要环境事实

- 网络：直连 DNS 失败；用本地代理 `http://127.0.0.1:7890`（`curl -x ...`）。
- 参考 TetGen 已用 clang++ 编译：`target/scratch/tgbuild/tetgen_ref`；输入样例在 `target/scratch/tginput/`（`.poly` 格式：`#facets markers` 后每面一行 `<#polygons> <#holes> <marker>`，再一行 `<#verts> <v...>`，最后一行洞数 0）。输出 `.node`/`.ele` 末尾有 `# Generated by ...` 注释行，解析时跳过 `#`。
- 参考实测：同一 sphere_cube 输入（h=0.4）TetGen **846 段 / 564 面 0 缺失**，恢复阶段切了 68 条段；成品见 2.5。
- `python` 不可用；长输出重定向到 `target/scratch/*.log` 并配合 `timeout`。
- 生成 sphere_cube / cube_remeshed 曲面的入口：`rmsh_springrep::surface_remesh`（`SphereStrategy::CubeSphere` / `box_solid` + `with_size(0.8)`）。临时 example 已删，需要时重建。
