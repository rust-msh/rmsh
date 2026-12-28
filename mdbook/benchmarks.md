# 基准测试

基准 harness 在 `xtask/src/bench`，用统一适配器驱动 rmsh 和 Gmsh、TetGen、MMG、Netgen、Triangle。完整表格、机器环境和逐项分析在仓库的 [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md)，这里说明方法学和结论边界。

## 运行

```sh
cargo xtask bench --list          # 用例 + 探测到的外部工具
cargo xtask bench                 # debug，快速冒烟
cargo xtask-release bench         # release，有意义的计时
cargo xtask-release bench --reps 5 --out D:/tmp/bench
cargo xtask-release bench --case sphere_cube --tool tetgen
cargo xtask-release bench --size 0.2   # 覆盖所有用例的目标尺寸
```

报告输出到 `target/bench/`：`bench-report.json`、`bench-report.csv`、`bench-report.md`。

## 用例

| id | 维度 | 目标尺寸 | 期望度量 |
|---|---:|---:|---|
| `plate_with_hole` | 2 | 0.5 | 面积 `100 - π` |
| `l_shape` | 2 | 0.4 | 面积 `3` |
| `cube` | 3 | 0.4 | 体积 `1` |
| `cube_h` | 3 | 0.4 | 体积 `1`（边界按 h 采样） |
| `bracket` | 3 | 0.2 | 体积 `1 - π·0.2²`（盒子减通孔） |
| `sphere` | 3 | 0.4 | 体积 `4π/3` |
| `cube_remeshed` | 3 | 0.4 | 体积 `1` |
| `sphere_cube` | 3 | 0.4 | 体积 `4π/3` |
| `sphere_band` | 3 | 0.4 | 体积 `4π/3` |
| `sphere_equator` | 3 | 0.4 | 体积 `4π/3` |

多面体几何复用 `rmsh_algo::corpus`；球体走默认内核集成，显示细分后再把面心投影回精确球面。`*_remeshed` 用例使用 `rmsh_springrep::surface_remesh`（逐面参数域重网格，共享边只采样一次）。

边界分辨率本身会影响结果，所以报告单独记录每个 3D 用例的边界节点/面数和构建时间。`cube` / `cube_remeshed` 故意很粗（24 / 36 个边界三角形），只做质量对照；`cube_h` 是按 h 采样的版本（62 节点 / 120 面），才是公平的多面体计时对照。

## 实现

rmsh：

- `rmsh-frontal-delaunay-2d`、`rmsh-mesh-polygon`：2D
- `rmsh-delaunay-3d-raw`、`rmsh-frontal-3d-raw`、`rmsh-hxt-3d-raw`：关闭质量门的纯算法输出
- `rmsh-delaunay-3d`、`rmsh-frontal-3d`、`rmsh-hxt-3d`：产品路径（质量门开启）

外部工具：

- Gmsh 4.14.0：Delaunay、Frontal、HXT 三种算法
- TetGen 1.6.3：PLC 输入，`-pq1.414 -o1`
- MMG 5.8.0：以粗的质量门控 rmsh 体网格为输入做重网格
- Netgen 6.2.2608：`nglib` 批处理驱动，STL 输入
- Triangle：2D PSLG，`-pq30` 与最大面积约束

外部工具的构建步骤和已知注意事项见 [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md)。

## 指标

- 时间：`--reps` 次的最小值与中位数（默认 3 次）
- 单元数
- 最小二面角 / 二维最小角
- p95 半径边比
- sliver 比例
- 体积/面积误差
- 边界构建时间（单独记录，不计入网格时间）

元素数和质量是确定性的；只有时间是机器相关的。

## 测量方法

- **边界构建不计入运行时间**：3D 用例在计时区外构建一次闭合曲面，再把同一个 `Mesh` 交给所有 rmsh 算法和基于 PLC 的外部工具。构建成本单独报告。
- **外部进程启动时间单独测量**：harness 对每个外部工具做三次空载调用，记录最小固定成本，并报告原始墙钟、启动、净网格时间和端到端比值。
- **输入前端不同**：TetGen 和 Netgen 拿到的闭合曲面与 rmsh 填充的相同（PLC/STL）；Gmsh 拿到解析 CAD 原始体；MMG 输入是粗的 rmsh 体网格。Netgen 的 STL 前端和 MMG 的重网格输入是读结果时要记住的两个 caveat。
- **启动主导的用例会标记**：当对方网格时间不到总时间的 5% 时，减启动已经低于噪声，报告会打印 `startup-dominated`，而不是给出虚假加速比。
- **不归一化元素数**：不同前端对边界采样不同，输出更多单元不会因此获得“额外工作”的信用；报告同时给出两边的元素数。
- **产品路径 vs raw 算法**：head-to-head 用产品路径；raw 变体列在 Runs 表里作参考。raw 在弯曲输入上的质量差很多，拿它的计时和“质量网格”对手比会误导。
- **缩放**：`--size <LEN>` 覆盖所有用例的目标尺寸并重建边界，用于时间/质量随 N 的曲线。

## 基线门

```sh
cargo xtask-release bench --update-baseline   # 写 benchmarks/baseline.json
cargo xtask-release bench --gate              # 回归时退出码 1
cargo xtask-release bench --gate --quality-only   # 跨机器，只看质量
```

门限：时间回归超过 `--time-tol`（默认 1.25×）、最小角低于 0.9×、最小二面角下降超过 1°、p95 半径边比超过 `--quality-tol`（默认 1.10×）、sliver 比例超过 `1.5× + 1e-3`。`--strict` 还会让基线中缺失的用例失败。

提交的基线是用 `--tool rmsh` 生成的（只含 rmsh 实现，不含外部工具），所以 `.github/workflows/bench.yml` 可以在没有外部 mesher 的 Ubuntu runner 上直接跑。CI 用 `--quality-only` 和 `--reps 1`：元素数和质量跨机器可比，墙钟时间不可比。PR 门禁只跑快速子集（`cube_h`、`cube_remeshed`、`plate_with_hole`、`l_shape`）；弯曲/bracket 用例在 2 核 runner 上太慢，留给每周的 `external-tools` 和 Docker 任务，这两个任务用 `--verbose` 并上传完整报告。每周的 `external-tools` 是发行版 `gmsh`/`tetgen` 在三个快速用例上的 smoke；完整的五工具矩阵由 `bench-docker.yml` 用固定版本镜像跑。`mmg`、`netgen`、`triangle` 在发行版任务里缺失时 harness 会跳过。

### Docker 工具链

`benchmarks/docker/Dockerfile` 在 Ubuntu 24.04 + Rust 上固定五个外部工具（Gmsh 4.14.0、TetGen 1.6.3、MMG 5.8.0、Netgen 6.2.2608、Triangle 2005/32 位），由 `.github/workflows/bench-docker.yml` 每周或手动构建。运行：

```sh
docker build -f benchmarks/docker/Dockerfile -t rmsh-bench .
mkdir -p bench-out
docker run --rm -v "$PWD:/rmsh" -w /rmsh -v "$PWD/bench-out:/out" \
  -e CARGO_TARGET_DIR=/tmp/rmsh-target rmsh-bench \
  cargo xtask-release bench --reps 3 --out /out
```

仓库在运行时挂载，所以测的是当前检出的代码，不是镜像里的快照。

## 结论（2026-12-27，release，reps 3）

机器：Windows 10、x86-64、24 逻辑核、rustc 1.99.1。完整表在仓库文档；以下是边界清楚的要点。

1. **重网格球体用例上质量已不是瓶颈**：质量门在 `sphere_cube` / `sphere_band` / `sphere_equator` 上匹配或优于 TetGen，在 `cube_remeshed` 上优于 TetGen、Gmsh、MMG 和 Netgen。
2. **速度是瓶颈**：在唯一“边界与对手一致且有可测对手时间”的弯曲用例上，`sphere_cube` 对 TetGen 在同等质量下慢 27×；raw Delaunay 只要 6.7 ms，时间主要花在 TetGen 风格候选路径和两轮质量统计上。
3. **粗立方体用例只做质量对照**：`cube` / `cube_remeshed` 只有 24–36 个边界三角形，逐元素比较没有意义。`cube_h` 才是公平对照：rmsh 174 个四面体、p95 1.121、7.3 ms，与 gmsh-frontal、Netgen 的 p95 有竞争力，但逐元素速度慢于 TetGen/gmsh。
4. **小用例由进程启动主导**：Gmsh 约 105 ms，TetGen / MMG / Netgen / Triangle 约 29 ms；小用例的端到端比值主要测的是启动，不是网格。
5. **完成适配器后画面更清楚**：TetGen 仍是弯曲几何的速度/质量参考；Gmsh 的 CAD 路径最快但边界更粗；Triangle 快但 2D 质量更低；MMG 是重网格器，门控输入消除了弯曲 sliver，但比 rmsh 慢得多（包含输入构建）；Netgen 的 STL 路径快，但在同样 `maxh` 下欠分辨（11% 体积误差），这一行是前端 caveat 而不是质量胜利。
6. **缩放问题特定于弯曲边界**：在边界匹配的多面体 `cube_h` 上，rmsh 线性且稳定（174→883 四面体，7.3→37.6 ms，p95 1.121→1.097，最小二面角 7.74→7.00°）。在 `sphere_cube` h=0.2 上候选未过硬门（最小二面角 1.748°），门保留 legacy 网格（p95 9.624）但仍支付了候选的 7.3 s。下一个阻塞点是候选在密集弯曲边界上的最小二面角行为，而不是 h=0.4 的计时。

## 后续

- 改进 bracket 的 p95（genus-1 孔保持，体积误差 0.32%，0 sliver，边界平滑后 p95 1.887，接近 TetGen 的 1.919）
- 修复 h=0.2 `sphere_cube` 的 1.748° 边界 sliver（需要边界 Steiner 折叠/移除）
- 修复 h=0.2 的 HXT raw 退化四面体
- 剖析 `sphere_cube` 上的 TetGen 风格候选（细化队列、`lawsonflip3d`、`smooth_vertices`），缩小 18× 的逐元素差距
- 等 h=0.2 候选修好后补 h=0.1 缩放点
- 改进 Netgen 的 STL 前端标定（目前是 0.5× 目标尺寸）
- 可选：为 2D 使用边界匹配的 MMG2D 输入
- 如果 Windows 构建可用，再加 fTetWild（当前没有 Windows release，需要 CGAL/Eigen）

这些是基准和算法层面的已知工作，不是文档省略；详见 [已知限制](limitations.md)。
