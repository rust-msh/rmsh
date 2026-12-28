# Architecture

rmsh is a Cargo workspace layered in the direction **data model → geometry/I/O → algorithms → integration**. Dependency edges always point at the rmsh core; kernel integration sits at the outermost layer.

```
rmsh-model          mesh data model (no kernel)
   ▲   ▲   ▲
   │   │   └── rmsh-algo      algorithms, size fields, surface→volume bridge (no kernel)
   │   └────── rmsh-io       MSH / VTK I/O (no kernel)
   └────────── rmsh-geo       geometry processing and topology classification (no kernel)
                 │
                 ├── rmsh-cli       convert / refine / quality (no kernel)
                 └── rmsh-springrep springrep kernel integration
                          │
                     rmsh-py   Python extension
```

## Crate responsibilities

### `rmsh-model`

Pure data model:

- `Mesh`, `Node`, `Element`, `ElementType`
- `GModel` and geometric entities: `GVertex` (0D), `GEdge` (1D), `GFace` (2D), `GRegion` (3D)
- topology queries and partitioning helpers

`Mesh` is the only mesh representation shared by algorithms and I/O and contains no kernel types.

### `rmsh-geo`

Geometry algorithms on top of `rmsh-model`: watertightness audit (holes, non-manifold edges, orientation, duplicates, degenerates, self-intersections), topology classification, surface extraction and triangulation. The `rmsh quality` verdict comes from here.

### `rmsh-io`

- Gmsh MSH v2.2 / v4.1, ASCII and binary, both directions
- VTK legacy / VTU read and write
- element type numbers use Gmsh MSH numbering (`ElementType::from_gmsh_type_id`)

STEP is not in `rmsh-io`: STEP needs a CAD kernel and goes through the integration (`rmsh-springrep`'s `step` module).

### `rmsh-algo`

Mesh generation and optimization:

- 2D: `FrontalDelaunay2D`, `MeshAdapt2D`, the BAMG metric framework, `mesh_polygon` / `triangulate2d`, quad recombination, planar meshing
- 3D: `Delaunay3D` (with a TetGen-style candidate), `Frontal3D`, `Hxt3D`, centroid-star fallback, `tetrahedralize_closed_surface`
- optimization: Laplacian smoothing, `MeshQualityOptimizer`, 2D quality optimization, surface refinement and projected smoothing
- size fields: uniform / curvature / distance / analytic closure, min-max composition, gradient limiting
- multi-material and boundary layers

`GeometrySource` and `volume_mesh_from_surface` are the two seams this crate exposes to a kernel; see [Kernel integration](kernel-integration.md).

### `rmsh-cli`

Three kernel-independent verbs:

- `convert`: MSH version/encoding conversion
- `refine`: optimize Tetrahedron4 meshes and print before/after quality
- `quality`: watertightness audit plus quality statistics

Argument parsing is hand-written (no clap) to keep the dependency charter: std plus rmsh-owned crates only.

### `rmsh-springrep`

The default kernel integration:

- `primitives`: box / sphere / cylinder / cone / torus / polygon / rectangle / disk / point / line / arc / spline
- `boolean`: cut / fuse / intersect / fragment
- `transform`: translate / rotate / dilate / mirror
- `measure`: mass properties
- `step`: STEP import/export
- `mesh`: `surface_mesh` (tessellate to `Mesh`) and `volume_mesh` (volume mesh directly)
- `surface_remesh`: per-face parametric remeshing
- `geometry_source`: implements `GeometrySource` for springrep

### `rmsh-py`

The PyO3 extension module `rmsh._rmsh`; the Python side is organized into a Gmsh-shaped namespace tree by `python/rmsh/__init__.py`. See [Python bindings](python.md).

## Data model: 0D–3D correspondence

rmsh keeps a dimensional correspondence between geometric and mesh entities:

| dim | geometric entity | mesh entity | nodes |
|---:|---|---|---:|
| 0 | `GVertex` | `Point1` / `Node` | 1 |
| 1 | `GEdge` | `Line2` | 2 |
| 2 | `GFace` | `Triangle3` / `Quad4` | 3–4 |
| 3 | `GRegion` | `Tet4` / `Hex8` / `Prism6` / `Pyr5` | 4–8 |

`GEdge` holds an ordered node sequence; `GFace` holds its bounding edges and face node polygons. This keeps "geometry truth" and "mesh discretization" separately evolvable.

## Two math libraries

The core crates have a deliberate split:

- `rmsh-model` / `rmsh-geo` use `nalgebra`
- `rmsh-algo`'s `GeometrySource` uses `glam::DVec3`

The query layer must connect directly to the kernel integration's coordinate type (springrep uses glam), so adapters convert nothing. `rmsh-model` and `rmsh-geo` keep their existing math stack. This is a recorded decision in the `geometry_source.rs` module docs, not an accident.

## Next

- [Kernel integration](kernel-integration.md)
- [Algorithms](algorithms.md)
