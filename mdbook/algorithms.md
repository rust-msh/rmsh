# Algorithms

`rmsh-algo` provides 2D/3D mesh generation and optimization. Gmsh algorithm numbers are references only; this is not a line-by-line port.

## 2D

| module | Gmsh algorithm | purpose | status |
|---|---|---|---|
| `triangulate2d` | — | polygon (with holes) and point-set triangulation | usable |
| `frontal_delaunay_2d` | 6 Frontal-Delaunay | advancing front + Delaunay insertion | usable; used by the benchmark |
| `mesh_adapt_2d` | 1 MeshAdapt | local edge split/collapse/swap | main entry usable; `split_edge` / `collapse_edge` helpers are still `todo!()` |
| `bamg_2d` | 7 BAMG | anisotropic metrics and size fields | metric framework usable; `Metric2::intersect` is still `todo!()` |
| `cdt_2d` | — | constrained Delaunay triangulation | internal infrastructure |
| `mesh_quality_2d` | — | relocation + swap quality optimization | internal infrastructure |
| `quad_paving_2d` | 9/11 Quad | quad paving | usable |
| `quad_recombine` | — | triangle-pair recombination into quads | usable |
| `planar_meshing` | — | planar-domain meshing | internal use |

The public 2D entries are the `Mesher2D` implementations:

- `FrontalDelaunay2D`: the benchmark's `rmsh-frontal-delaunay-2d`
- `MeshAdapt2D`: builds an initial triangulation through `mesh_domain_triangles`
- `mesh_polygon` / `triangulate2d`: polygon and point-set triangulation

## 3D

| module | Gmsh algorithm | purpose | status |
|---|---|---|---|
| `tetrahedralize3d` | — | centroid-star tetrahedralization of a closed surface | fallback, stable |
| `delaunay_3d` | 1 Delaunay | radius-edge refinement + quality gate | product path, benchmark |
| `frontal_3d` | 4 Frontal | advancing-front tetrahedralization | product path, benchmark |
| `hxt_3d` | 10 HXT | Hilbert ordering + parallel tetrahedralization | product path, benchmark |
| `delaunay_refine` | TetGen-style | constrained Delaunay candidate (boundary bisection, Bowyer–Watson edge insertion, repair queue, Lawson flips, smoothing) | internal to the product path |
| `mmg_remesh` | 7 MMG3D | remeshing | usable; the benchmark's `mmg` row is the external mmg3d, not this module |
| `multi_material` / `multi_material_v2` | — | conforming multi-material carving | usable |
| `boundary_layer_2d` / `boundary_layer_3d` | — | boundary-layer meshes | usable |
| `high_order` | — | high-order elements (Bergot et al.) | usable |

## Quality gate and the "product path"

`Delaunay3D` defaults:

- `max_radius_edge_ratio = 2.0`
- `min_dihedral_angle_deg = 5.0`
- `quality_gate = false`

The benchmark and real product path use `Delaunay3D::with_quality_gate()`. When enabled:

1. Seed with a stable centroid-star mesh, then run radius-edge refinement; if the refined quality score is below the seed's, keep the seed.
2. Run the TetGen-style constrained Delaunay candidate.
3. If the candidate passes the hard gate (**minimum dihedral ≥ 5°, p95 radius-edge ≤ 2.0, sliver fraction ≤ 0.1%**) while the legacy mesh does not, take the candidate; if both pass or both fail, take the higher quality score. The score is `min_dihedral - 2·p95_radius_edge - 100·sliver_fraction`.

The "raw" variants (`rmsh-delaunay-3d-raw` etc.) are the pure algorithm output with the gate off; their quality is poor on dense curved boundaries. Comparisons against external tools use the product path.

The cost is here too: the candidate runs the constrained Delaunay and two quality evaluations, so the product path is much slower than raw on small meshes. The benchmark reports both, so raw timings are never presented as product timings.

## Quality metrics

- **Minimum dihedral**: the minimum over all tetrahedra; higher is better.
- **p95 radius-edge**: the 95th percentile of circumradius / shortest edge; lower is better.
- **Sliver fraction**: the fraction of tetrahedra meeting the sliver criterion (see `corpus::tet_quality_stats`).
- **Volume error**: relative error of the enclosed volume against the analytic volume.

## Size fields

`size_field` provides kernel-independent size-field composition:

- `UniformField`
- `CurvatureField`: derived from `GeometrySource::principal_curvatures`
- `DistanceField`: distance to geometry or a background mesh
- analytic closure fields
- `ComposedField` (min / max / product and similar)
- `GradientLimitedField`: gradient limiting for smooth transitions

Size fields are the sizing source for future adaptive meshing; the benchmark currently uses uniform target sizes.

## Known incompleteness

- `frontal_3d.rs` has three `todo!()` sites in the internal `Front3D` helper (`from_surface`, `pop_worst`, `update`); `Frontal3D`'s `Mesher3D` path does not go through them.
- `bamg_2d.rs`: `Metric2::intersect` is unimplemented.
- `mesh_adapt_2d.rs`: `split_edge` / `collapse_edge` are unimplemented.
- HXT raw produces a zero-volume tetrahedron on `sphere_cube` at h=0.2 (see [Known limitations](limitations.md)).

These `todo!()` sites are skeletons outside the callable paths and do not affect the current benchmark's product path; they must not be treated as finished features.
