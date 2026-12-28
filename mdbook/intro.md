# Introduction

rmsh is a Rust mesh generation and optimization framework whose core design goal is to **not depend on any CAD kernel**.

The core crates (`rmsh-model`, `rmsh-geo`, `rmsh-io`, `rmsh-algo`, `rmsh-cli`) contain no kernel code. When real geometry is needed, a consumer plugs in through a kernel integration crate; this repository ships `rmsh-springrep`, built on the [springrep](https://github.com/springcraft-ai/springrep) exact B-rep kernel.

The current version is **0.1.0 (alpha)** and the license is MIT.

## Components

| crate | responsibility | kernel-dependent |
|---|---|---|
| `rmsh-model` | Mesh data model (`Mesh` / `Node` / `Element` / `GModel`) | no |
| `rmsh-geo` | Geometry processing and topology classification | no |
| `rmsh-io` | Gmsh MSH v2.2 / v4.1 (ASCII and binary), VTK I/O | no |
| `rmsh-algo` | 2D/3D mesh generation, optimization, size fields, surface→volume bridge | no |
| `rmsh-cli` | Command-line tool `rmsh` | no |
| `rmsh-py` | Python bindings (PyO3), published as `rmsh` | yes (springrep) |
| `rmsh-springrep` | springrep kernel integration (optional, default) | yes (springrep) |

## Design principles

1. **Kernel independence**: mesh algorithms access geometry truth only through `GeometrySource` and the closed-surface → volume-mesh bridge; kernel integrations depend on rmsh, never the other way around.
2. **Gmsh compatibility**: the Python API mirrors Gmsh's namespace and method names (`rmsh.model.occ.addBox`, `rmsh.model.mesh.generate`), and MSH element type numbers use Gmsh's numbering.
3. **Honest reporting**: quality gates, benchmark methodology and known defects are documented and reported; no unverified performance or quality numbers.

## Status

Available today:

- Gmsh MSH I/O (v2.2/v4.1, ASCII/binary) and VTK I/O
- 2D: Frontal-Delaunay, MeshAdapt, BAMG metric framework, polygon triangulation, quad recombination
- 3D: Delaunay (with a TetGen-style candidate), Frontal, HXT, centroid-star fallback
- Mesh optimization: Laplacian smoothing, quality optimization, surface refinement/smoothing
- Size-field framework, multi-material carving, boundary layers
- Python bindings and the `convert` / `refine` / `quality` CLI verbs
- A unified benchmark against Gmsh, TetGen, MMG, Netgen and Triangle

Still in progress (see [Known limitations](limitations.md)): p95 quality on curved boundaries, the h=0.2 boundary sliver, the HXT-raw degenerate tetrahedron, and the `todo!()` sites in a few algorithm skeletons.

## Next

- [Getting started](getting-started.md)
- [Architecture](architecture.md)
- [Algorithms](algorithms.md)
