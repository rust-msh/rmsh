# Getting started

## Requirements

- Rust **1.85** or newer (the workspace declares `rust-version = "1.85"`)
- Python **3.9+** (Python bindings only)
- [maturin](https://maturin.rs) (only for building the Python package locally)
- Optional external meshers: Gmsh, TetGen, MMG, Netgen, Triangle (benchmarks)

## Rust

Once 0.1.0 is published, add the crates from crates.io:

```sh
cargo add rmsh-model rmsh-geo rmsh-io rmsh-algo
# add the default kernel integration when you need CAD geometry
cargo add rmsh-springrep
```

Inside this repository, use path dependencies:

```toml
[dependencies]
rmsh-model = { path = "../crates/model" }
rmsh-io = { path = "../crates/io" }
rmsh-algo = { path = "../crates/algo" }
rmsh-springrep = { path = "../crates/springrep" }
```

### Build a mesh and write MSH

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

### Generate a volume mesh from a solid with the default kernel

```rust
use rmsh_algo::MeshParams;
use rmsh_springrep::{primitives, volume_mesh};
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A 1x1x1 box
    let solid = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])?;

    // Target edge length about 0.2; this refines the exact surface first,
    // then calls rmsh_algo::volume_mesh_from_surface.
    let mesh = volume_mesh(&solid, &MeshParams::with_size(0.2))?;

    rmsh_io::save_msh_v4_to_path(Path::new("box.msh"), &mesh)?;
    Ok(())
}
```

`volume_mesh` first tessellates the springrep solid into a closed surface with `surface_mesh`, then calls the kernel-independent volume bridge. Your own kernel plugs in the same way; see [Kernel integration](kernel-integration.md).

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

The API mirrors Gmsh: replace `import gmsh` with `import rmsh` and the namespace and method names stay essentially the same. See [Python bindings](python.md) for details.

## Command line

```sh
# check watertightness and quality
rmsh quality mesh.msh

# optimize tetrahedral quality and print before/after stats
rmsh refine coarse.msh refined.msh --passes 3

# convert between MSH formats
rmsh convert in.msh out.msh --v4 --ascii
```

See [Command line](cli.md).

## Benchmarks

```sh
cargo xtask bench --list          # cases and discovered external tools
cargo xtask-release bench         # meaningful release timings
```

The benchmark drives Gmsh / TetGen / MMG / Netgen / Triangle; see [Benchmarks](benchmarks.md) for the tools and the measurement method.

## Building in this repository

```sh
cargo test --workspace --exclude rmsh-py
cargo fmt --all -- --check
cargo check -p rmsh-py
```

Following the ROADMAP convention, local builds use `CARGO_TARGET_DIR=D:/tmp/rmsh-target` to avoid filling the C: drive.
