# 已知限制

这一页记录当前版本的真实边界。性能和质量数字是 2026-12-27 的 release 运行结果，会随机器和版本变化；以 [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md) 为准。

## 性能

- **TetGen 风格候选是热点**：`sphere_cube` 上，质量门开启的产品路径比 raw Delaunay 慢很多；raw 只要 6.7 ms，候选路径（边界细分、Bowyer–Watson 边插入、修复队列、Lawson 翻转、平滑）加两轮质量统计是主要成本。
- **与 TetGen 的差距**：在边界一致、质量可比的 `sphere_cube` 上，rmsh 目前比 TetGen 慢约 27×；逐元素差距约 18×。
- **小用例的端到端比值主要是进程启动**：Gmsh 约 105 ms，TetGen / MMG / Netgen / Triangle 约 29 ms。小于约 2000 个元素的用例会标记为 `startup-dominated`。
- **缩放**：多面体 `cube_h` 上线性稳定；弯曲 `sphere_cube` 在 h=0.2 时候选未过硬门，门保留 legacy 网格，但仍支付候选时间。

## 质量

- **bracket 的 p95**：genus-1 通孔保持，体积误差 0.32%，0 sliver；边界平滑后 p95 1.887，接近 TetGen 的 1.919，但仍高于硬门目标。
- **h=0.2 的边界 sliver**：`sphere_cube` 的候选在 1980 面边界上出现最小二面角 1.748° 的四面体（两个输入边界节点 + 一个边界 Steiner + 一个内部 Steiner）。只移动边界 Steiner 约到 1.86°；需要边界 Steiner 折叠/移除，或明确接受字节级边界 sliver 的门策略。
- **HXT raw 的退化四面体**：h=0.2 时存在零体积四面体 `[1027, 992, 1026, 1028]`。产品路径的质量门会避开它，但 raw 变体仍暴露该问题。
- **弯曲边界的输入前端**：Netgen 的 STL 前端在同样 `maxh` 下欠分辨（约 11% 体积误差；基准里用 0.5× 目标尺寸校准到 4–5.9%）。MMG 的输入是粗的 rmsh 体网格，不是边界匹配输入。

## 算法完整度

以下 `todo!()` 是可调用路径之外的骨架，但仍是未完成功能：

- `frontal_3d.rs`：内部 `Front3D` 的 `from_surface` / `pop_worst` / `update`
- `bamg_2d.rs`：`Metric2::intersect`
- `mesh_adapt_2d.rs`：`split_edge` / `collapse_edge`

`MeshAdapt2D` 和 `Bamg2D` 的主入口可用，但不要假设这些辅助路径已经实现。`delaunay_3d.rs` 顶部的 “Not yet implemented — skeleton only” 注释是历史遗留，模块实际有完整实现；以代码和基准为准。

## 功能边界

- **格式**：MSH v2.2 / v4.1（ASCII 与二进制）、VTK legacy / VTU。STEP 只通过内核集成（springrep）读写，`rmsh-io` 本身不解析 STEP。
- **没有 GUI / viewer**：产品 charter 明确排除。
- **没有求解器**：rmsh 只做网格生成与优化，不承担 FEM/CFD 求解。
- **没有 hex-dominant**：四边形/重组存在，但不做 Cubit 级六面体主导网格。
- **Python**：没有 `gui.*`、`plugin.*`、`model.geo.*`；未接线的函数抛 `NotImplementedError`；`addCone` 只支持整锥。
- **命令行**：只有 `convert` / `refine` / `quality`；没有 `mesh` 动词（从曲面直接生成体网格目前走库 API 或 Python）。

## 基准覆盖

- 默认矩阵主要是单一 h=0.4/0.5 点；缩放需要显式 `--size`，且 h=0.1 要等 h=0.2 候选修复后再补。
- 外部工具版本固定在 Gmsh 4.14.0、TetGen 1.6.3、MMG 5.8.0、Netgen 6.2.2608、Triangle（2005 源码，32 位构建）；换版本需要重新校准。
- 外部工具的构建目前以 Windows/MSVC 为主；没有在 CI 里容器化，换机器需要按 benchmarks README 重新构建。
- fTetWild 没有 Windows release，需要 CGAL/Eigen 构建，暂未纳入。

## 发布状态

0.1.0 的 crates.io / PyPI 发布流程和 CI 已就位，但需要仓库 secret（`CARGO_REGISTRY_TOKEN`、`PYPI_API_TOKEN`）才能实际发布。文档站已启用并部署到 <https://rust-msh.github.io/rmsh/>；部署 job 仍由 Actions 变量 `PAGES_ENABLED=true` 门控，首次启用需要仓库管理员完成（GITHUB_TOKEN 无法自行创建 Pages 站点）。

## 报告问题

发现问题时，尽量给出：

- 复现命令（用例、`--size`、`--reps`）
- 输入网格或几何的最小复现
- 质量统计（最小二面角、p95 半径边比、sliver 比例）
- 外部工具版本（如果涉及对比）

基准的 JSON/CSV/Markdown 报告都包含测量值和元数据，直接附在 issue 里最有用。
