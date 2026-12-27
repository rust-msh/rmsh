# 简介

rmsh 是一个用 Rust 编写的网格生成与优化框架，核心设计目标是**不依赖任何 CAD 内核**。

核心 crate（`rmsh-model`、`rmsh-geo`、`rmsh-io`、`rmsh-algo`、`rmsh-cli`）不包含任何内核代码。需要处理真实几何时，使用者通过一个内核集成 crate 接入；本仓库自带 `rmsh-springrep`，它基于 [springrep](https://github.com/springcraft-ai/springrep) 精确 B-rep 内核。

当前版本是 **0.1.0（alpha）**，许可证为 MIT。

## 组件

| crate | 职责 | 依赖内核 |
|---|---|---|
| `rmsh-model` | 网格数据模型（`Mesh` / `Node` / `Element` / `GModel`） | 否 |
| `rmsh-geo` | 几何处理与拓扑分类 | 否 |
| `rmsh-io` | Gmsh MSH v2.2 / v4.1（ASCII 与二进制）、VTK 读写 | 否 |
| `rmsh-algo` | 2D/3D 网格生成、优化、尺寸场、曲面→体网格桥接 | 否 |
| `rmsh-cli` | 命令行工具 `rmsh` | 否 |
| `rmsh-py` | Python 绑定（PyO3），对外名字为 `rmsh` | 是（springrep） |
| `rmsh-springrep` | springrep 内核集成（可选，默认集成） | 是（springrep） |

## 设计原则

1. **内核独立**：网格算法只通过 `GeometrySource` 和“闭合曲面 → 体网格”桥接访问几何真值；内核集成 crate 依赖 rmsh，而不是反过来。
2. **Gmsh 兼容**：Python API 的命名空间和方法名模仿 Gmsh（`rmsh.model.occ.addBox`、`rmsh.model.mesh.generate`），MSH 单元类型号使用 Gmsh 的编号。
3. **诚实报告**：质量门槛、基准方法和已知缺陷都写进文档和基准报告，不用未经验证的性能或质量数字。

## 状态一览

已经可用：

- Gmsh MSH 读写（v2.2/v4.1，ASCII/二进制）、VTK 读写
- 2D：Frontal-Delaunay、MeshAdapt、BAMG 度量框架、多边形三角化、四边形重组
- 3D：Delaunay（含 TetGen 风格候选）、Frontal、HXT、质心星兜底
- 网格优化：Laplacian 平滑、质量优化、曲面细化/平滑
- 尺寸场框架、多材料剖分、边界层
- Python 绑定与 `convert` / `refine` / `quality` 三个 CLI 动词
- 与 Gmsh、TetGen、MMG、Netgen、Triangle 的统一基准

还在推进的（详见[已知限制](limitations.md)）：弯曲边界上的 p95 质量、h=0.2 的边界 sliver、HXT raw 的退化四面体、部分算法骨架中的 `todo!()`。

## 下一步

- [快速开始](getting-started.md)
- [架构](architecture.md)
- [算法](algorithms.md)
