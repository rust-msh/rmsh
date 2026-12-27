# rmsh

[![CI](https://github.com/rust-msh/rmsh/actions/workflows/ci.yml/badge.svg)](https://github.com/rust-msh/rmsh/actions/workflows/ci.yml)
[![Audit](https://github.com/rust-msh/rmsh/actions/workflows/audit.yml/badge.svg)](https://github.com/rust-msh/rmsh/actions/workflows/audit.yml)
[![Docs](https://github.com/rust-msh/rmsh/actions/workflows/docs.yml/badge.svg)](https://github.com/rust-msh/rmsh/actions/workflows/docs.yml)
[![crates.io](https://img.shields.io/crates/v/rmsh-algo)](https://crates.io/crates/rmsh-algo)

A Rust mesh generation and optimization framework, independent of any CAD
kernel.

The core crates (`model`, `geo`, `io`, `algo`, `cli`) know nothing about a CAD
kernel. A consumer opts into geometry by depending on a kernel integration
crate; this workspace ships one, [`rmsh-springrep`](crates/springrep), built on
the [springrep](https://github.com/springcraft-ai/springrep) exact B-rep
kernel.

## Features

- 2D/3D mesh generation (Delaunay, frontal, paving)
- Mesh optimization (Laplacian smoothing, quality optimization)
- Kernel-independent meshing seams: a `GeometrySource` trait (closest point,
  normal, curvature) and a closed-surface → volume-mesh bridge
- STEP and Gmsh MSH file I/O (STEP through the kernel integration)
- Kernel integration via `rmsh-springrep` (primitives, booleans, transforms,
  mass properties, tessellation)
- Python bindings (PyO3) over the default kernel integration

## Project Structure

```
rmsh/
├── crates/
│   ├── model/       # Mesh data model (Mesh, Node, Element, GModel) — kernel-independent
│   ├── geo/         # Geometry processing & topology classification
│   ├── io/          # File I/O (Gmsh MSH v2/v4, VTK)
│   ├── algo/        # Mesh generation & optimization algorithms, GeometrySource, surface→volume bridge
│   ├── springrep/   # springrep kernel integration (optional default)
│   ├── cli/         # Command-line interface (kernel-independent)
│   └── py/          # Python bindings (over rmsh-springrep)
└── testdata/
```

## Documentation

The mdBook source lives in [`mdbook/`](mdbook) and is published at
<https://rust-msh.github.io/rmsh/>. Build it locally with:

```sh
mdbook build
```

## Kernel integration

The mesh product never names a CAD kernel. To mesh real geometry, a consumer
implements the kernel seams in an integration crate:

- tessellate the kernel's geometry into an `rmsh_model::Mesh` (see
  `rmsh_model::mesh_from_triangles`), then call
  `rmsh_algo::volume_mesh_from_surface` to fill a closed shell;
- optionally implement `rmsh_algo::GeometrySource` for closest-point, normal
  and curvature queries.

`rmsh-springrep` is the reference implementation of both seams. A user with a
different kernel can write the same two adapters and keep the rest of rmsh
unchanged.

## Run tests

```sh
cargo test --workspace
```

## Benchmarks

```sh
cargo xtask bench --list          # cases + discovered external tools
cargo xtask-release bench         # release timings + quality, reports in target/bench/
```

The harness also drives external meshers (Gmsh, TetGen, MMG, Netgen, Triangle)
through a common adapter. See [benchmarks/README.md](benchmarks/README.md) for
the case matrix, report formats and the optional baseline gate.

## Python bindings

The bindings bind against `rmsh-springrep` as the default kernel.

```sh
cd crates/py
maturin develop
python -c "import rmsh; rmsh.initialize()"
```

## Releasing

CI runs `cargo test` on Linux and Windows, a rustfmt check, and an advisory
clippy pass on every push and PR. Pushing a `v*` tag runs the release workflow:
the six crates are published to crates.io in dependency order, abi3 wheels are
built and uploaded to PyPI for Linux/Windows/macOS, and a GitHub Release is
created. Set the `CARGO_REGISTRY_TOKEN` and `PYPI_API_TOKEN` repository secrets
before the first tag.

## License

MIT. See [LICENSE](LICENSE).
