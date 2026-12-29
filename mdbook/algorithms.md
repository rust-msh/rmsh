# Algorithms

`rmsh-algo` provides 2D/3D mesh generation and optimization. Gmsh algorithm numbers are references only; this is not a line-by-line port.

## 2D

| module | Gmsh algorithm | purpose | status |
|---|---|---|---|
| `triangulate2d` | — | polygon (with holes) and point-set triangulation | usable |
| `frontal_delaunay_2d` | 6 Frontal-Delaunay | advancing front + Delaunay insertion | usable; used by the benchmark |
| `mesh_adapt_2d` | 1 MeshAdapt | local edge split/collapse/swap | usable |
| `bamg_2d` | 7 BAMG | anisotropic metrics | usable |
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
| `frontal_3d` | 4 Frontal | worst-first Delaunay refinement | product path, benchmark |
| `hxt_3d` | 10 HXT | parallel point insertion at the element size + parallel quality optimization | product path, benchmark |
| `delaunay_refine` | TetGen-style | constrained Delaunay candidate (boundary bisection, Bowyer–Watson edge insertion, repair queue, Lawson flips, smoothing) | internal to the product path |
| `mmg_remesh` | 7 MMG3D | remeshing | usable; the benchmark's `mmg` row is the external mmg3d, not this module |
| `multi_material` / `multi_material_v2` | — | conforming multi-material carving | usable |
| `boundary_layer_2d` / `boundary_layer_3d` | — | boundary-layer meshes | usable |
| `high_order` | — | high-order elements (Bergot et al.) | usable |

## Quality gate and the "product path"

`Delaunay3D` defaults:

- `max_radius_edge_ratio = 2.0`
- `quality_gate = false`

The benchmark and real product path use `Delaunay3D::with_quality_gate()`. When enabled:

1. Seed with a stable centroid-star mesh, then run radius-edge refinement; if the refined quality score is below the seed's, keep the seed. A seed whose tetrahedra overlap (the centroid does not see the whole boundary, or there are voids) is not used.
2. Run the TetGen-style constrained Delaunay candidate.
3. If the candidate passes the hard gate (**minimum dihedral ≥ 5°, p95 radius-edge ≤ 2.0, sliver fraction ≤ 0.1%**) while the legacy mesh does not, take the candidate; if both pass or both fail, take the higher quality score. The score is `min_dihedral - 2·p95_radius_edge - 100·sliver_fraction`.

`volume_mesh_from_surface`, the entry point for solids, uses `Hxt3D::with_quality_gate()`:

1. Move the surface nodes by a tiny random amount, so that no four are coplanar and no five co-spherical. They return to their place after the optimization. Recover the boundary with the constrained Delaunay mesher and remove the outside. Where a new point does not see all of its cavity, the tetrahedra in the way join the cavity.
2. Insert the points of a body-centred cubic lattice of the element size, then circumcentres where tetrahedra are still too large or badly shaped. The insertion is parallel and gives the same mesh for every number of threads.
3. Run the parallel volume optimizer, which inserts a node where a dihedral angle below 25° is left, and once more if the result misses the bounds of step 4.
4. If the smallest dihedral angle is below 15°, or the p95 radius-edge ratio or the sliver fraction misses the hard gate, also build the `Delaunay3D` mesh above, optimize it, and take the better of the two. That mesh is used directly when step 1 or 2 fails, or when `optimize_passes` is 0.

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

- `LaplacianSmooth` implements the uniform weighting only; the cotangent and Taubin variants return `NotImplemented`.
- HXT raw produces a zero-volume tetrahedron on `sphere_cube` at h=0.2 (see [Known limitations](limitations.md)).
