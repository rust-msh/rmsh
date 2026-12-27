# 快速开始

## 环境要求

- Rust **1.85** 或更高（workspace 声明 `rust-version = "1.85"`）
- Python **3.9+**（仅 Python 绑定需要）
- [maturin](https://maturin.rs)（仅本地构建 Python 包需要）
- 外部网格工具可选：Gmsh、TetGen、MMG、Netgen、Triangle（基准测试用）

## Rust

0.1.0 发布后可以直接从 crates.io 添加依赖：

```sh
cargo add rmsh-model rmsh-geo rmsh-io rmsh-algo
# 需要处理 CAD 几何时再加入默认内核集成
cargo add rmsh-springrep
```

在本仓库内开发时用 path 依赖即可：

```toml
[dependencies]
rmsh-model = { path = "../crates/model" }
rmsh-io = { path = "../crates/io" }
rmsh-algo = { path = "../crates/algo" }
rmsh-springrep = { path = "../crates/springrep" }
```

### 建一个网格并写出 MSH

```rust
use rmsh_model::{Element, ElementType, Mesh, Node};
use rmsh_io::save_msh_v4_to_path;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut mesh = Mesh::new();
    mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
    mesh.add_node(Node::new(2, 1.0, 0.0, 0.0));
    mesh.add_node(Node::new(3, 0.0, 1.0, 0.0));
    mesh.add_element(Element::new(1, ElementType::Triangle3, vec![1, 2, 3]));

    save_msh_v4_to_path(Path::new("triangle.msh"), &mesh)?;
    Ok(())
}
```

### 用默认内核从实体生成体网格

```rust
use rmsh_algo::MeshParams;
use rmsh_springrep::{primitives, volume_mesh};
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // 1x1x1 的盒子
    let solid = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])?;

    // 目标边长约 0.2；内部会先精确细分曲面，再走
    // rmsh_algo::volume_mesh_from_surface
    let mesh = volume_mesh(&solid, &MeshParams::with_size(0.2))?;

    rmsh_io::save_msh_v4_to_path(Path::new("box.msh"), &mesh)?;
    Ok(())
}
```

`volume_mesh` 会先用 `surface_mesh` 把 springrep 实体细分到闭合曲面，再调用内核无关的体网格桥接。自己的内核按同样的方式接入即可，见[内核集成](kernel-integration.md)。

## Python

```sh
pip install rmsh
```

```python
import rmsh

rmsh.initialize()
rmsh.model.add("demo")

rmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
rmsh.model.occ.synchronize()

rmsh.model.mesh.generate(3)
rmsh.write("demo.msh")
rmsh.finalize()
```

API 与 Gmsh 对应：把 `import gmsh` 换成 `import rmsh`，命名空间和方法名基本保持不变。细节见 [Python 绑定](python.md)。

## 命令行

```sh
# 检查水密性与质量
rmsh quality mesh.msh

# 优化四面体质量，并打印优化前后统计
rmsh refine coarse.msh refined.msh --passes 3

# 在 MSH 格式之间转换
rmsh convert in.msh out.msh --v4 --ascii
```

详见[命令行](cli.md)。

## 基准测试

```sh
cargo xtask bench --list          # 列出用例和探测到的外部工具
cargo xtask-release bench         # 有意义的 release 计时
```

基准涉及 Gmsh / TetGen / MMG / Netgen / Triangle，工具和测量方法见[基准测试](benchmarks.md)。

## 本项目内构建

```sh
cargo test --workspace --exclude rmsh-py
cargo fmt --all -- --check
cargo check -p rmsh-py
```

按 ROADMAP 的约定，本机构建使用 `CARGO_TARGET_DIR=D:/tmp/rmsh-target`，避免占满 C 盘。
