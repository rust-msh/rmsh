# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Conforming meshes of solids that touch: `rmsh_springrep::fragment` cuts
  overlapping solids into pieces with matching faces, and `mesh_parts` meshes
  them with shared nodes and triangles on the contacts. In Python,
  `occ.fragment` is available and `mesh.generate` uses it.
- Benchmark tool `gmsh-pdel3d`: the parallel Delaunay mesher of Gmsh 5.
- CI (`.github/workflows/ci.yml`): `cargo test` on Ubuntu and Windows,
  a blocking clippy gate, a rustfmt check, and a Python wheel + e2e job.
- Dependency audit workflow (`.github/workflows/audit.yml`).
- Tag-driven release workflow (`.github/workflows/release.yml`): crates.io in
  dependency order, abi3 wheels on PyPI for Linux/Windows/macOS, and a GitHub
  Release.
- mdBook documentation site (`mdbook/`, `book.toml`), deployed at
  <https://rust-msh.github.io/rmsh/> by `.github/workflows/docs.yml`.
- `benchmarks/baseline.json` (rmsh implementations only) and a `Bench`
  workflow (`.github/workflows/bench.yml`) that gates quality on every
  PR/push over a fast case subset (`--quality-only`, so cross-machine wall
  time is ignored) and runs the full matrix on a weekly schedule.
- `benchmarks/docker/Dockerfile`: pinned Gmsh 5.0.0, TetGen 1.6.3,
  MMG 5.8.0, Netgen 6.2.2608 and Triangle 2005/32-bit on Ubuntu 24.04,
  built and run by `bench-docker.yml` on a weekly schedule or manually.
  The first full run exercised all five adapters on all ten cases.
- CI now builds the Python wheel and runs `crates/py/tests/e2e.py` on
  Ubuntu and Windows, not just a compile check.

### Removed

- `tet_mesh::Tet::neighbors` and `TetMesh::build_neighbors`: the optimizer no
  longer uses a neighbour table.
- Public options that did nothing or could not work:
  `Delaunay3D::min_dihedral_angle_deg` and `use_off_center_insertion`,
  `Frontal3D::node_reuse_factor`, `Hxt3D::hilbert_order` and
  `conflict_buffer_size`, `OptimizeConfig::node_insertion`,
  `Bamg2D::max_passes` and `convergence_threshold`,
  `MeshAdapt2D::split_ratio` and `collapse_ratio`,
  `QuadPaving2D::cross_field_iterations`, and the panicking
  `Metric2::intersect`.
- `mmg_remesh::remesh_surface`, the cross-field helpers of `quad_paving_2d`
  (tested, but used by no mesher), and the `RMSH_DEBUG_REFINEMENT` log.

### Fixed

- Solids with an inner void were meshed as if they were full, with overlapping
  tetrahedra in the void. The constrained Delaunay mesher now leaves voids
  empty and fills separate solids separately, and the quality gate no longer
  returns a centroid-star mesh whose tetrahedra overlap: when no mesher
  succeeds, the result is an error.
- Python: the option names `Mesh.CharacteristicLengthMin` and `Max` were
  accepted but had no effect.
- The main Python example scripts run again, and CI runs them.
- `RemeshOptions::with_size` made the curvature sizing depend on the units of
  the model: a torus got 474 triangles or 43946 depending on its scale. The
  default is now 0.5 radians per element, about 12 around a circle.
- Python: tetrahedra and triangles shared element tags, which put volumes in
  the wrong physical groups.
- `boundary_layer_2d` gave different meshes from run to run, because the
  direction of the boundary loop followed the hash order, and silently filled
  the holes of a mesh; holes are now refused.
- 3-D boundary recovery: `flip23` tested the side faces with the wrong local
  index and refused most valid flips, and the Lawson pass flipped the wrong
  edges. Curved boundaries are now recovered by flips alone, so the input
  triangulation is kept where Steiner points used to re-triangulate it.
- Boundary faces kept losing their constraint after the exterior was carved
  away, which let the refinement change the domain volume. The candidate
  mesher now checks that the volume is unchanged and that no flat
  tetrahedron is left.
- Splitting a slanted boundary facet left the facet whole with a zero-volume
  tetrahedron behind it (hidden, because the statistics skip such elements).
- The volume optimizer compared the radius-edge tie-break the wrong way
  round, could collapse a boundary edge after re-orienting the input, let a
  collapse undo the angle gained by relocation, and rejected sound
  tetrahedra with edges around `1e-5` as degenerate.
- The sphere strategies and the centroid star numbered nodes and summed
  coordinates in hash order; meshes are now identical from run to run.

### Changed

- `volume_mesh_from_surface` and `Hxt3D::with_quality_gate()` respect the element
  size inside the domain, not only on its boundary: a lattice of points and,
  next to the boundary, circumcentres are inserted in parallel, with the same
  result for every number of threads. Elements used to grow to about twice the
  size, so meshes now have more of them. Over 54 meshes of a box, a ball and a
  torus the smallest angle is 1.7 degrees better on average, but not in each. The
  former mesher remains the fallback, and serves
  `MeshParams::optimize_passes = 0`.
- The volume optimizer keeps one table of the tetrahedra around each node
  instead of rebuilding it in every pass, and colours nodes without building an
  adjacency list. Flips and edge removals are evaluated in parallel and carried
  out in a fixed order, so the result does not depend on the threads. Meshes
  differ slightly.
- Filling a volume takes less than half the time, after a study of Gmsh 5: points
  are inserted along a space-filling curve in blocks that do not touch each
  other, the vertices of the boundary go through the same code, the optimizer
  remembers the quality of each tetrahedron and where the mesh changed since each
  pass last looked, and planar faces are matched in parallel. A cube with
  76 thousand surface triangles is filled with 1.8 million tetrahedra in 1.1 s
  on 8 threads, against 4.6 s before. Meshes differ, with the same quality on
  average over 54 meshes. On the small `bracket` and `sphere` benchmarks the
  smallest angle varies by several degrees with the order of the points; over
  120 orders its average is up to 0.4 degrees lower since overtaken flips are
  planned again in parallel.
- The volume optimizer flips around tetrahedra with angles between 30 and 40
  degrees only next to worse ones, or when there are none; its time drops by a
  fifth, with about the same quality over 174 meshes.
- The volume optimizer measures tetrahedra eight at a time and keeps their
  quality up to date while it moves nodes, instead of computing it again. The
  meshes are the same.
- `Hxt3D::with_quality_gate`, and with it `volume_mesh_from_surface`, inserts a
  node where a dihedral angle below 25 degrees is left after the optimization, at
  most one for 200 tetrahedra. On 60 meshes of a torus the smallest angle rises
  from 5.9 to 23.0 degrees. Such meshes no longer need a second attempt.
- Some spheres got less than half the tetrahedra, in up to four times the time, as
  the default mesher gave up: over a tetrahedron without a volume, or over long
  tetrahedra that the recovery of the boundary left inside. As in Gmsh 5, the
  surface nodes are now off their place by a tiny amount until the mesh is
  optimized, and new points replace the tetrahedra that hide their cavity.
  Structured surfaces of curved solids, where this happened too, are meshed more
  than ten times faster.
- Volume meshing takes about half the time to read the surface and to recover
  it in the tetrahedra. The meshes are the same.
- `volume_mesh_from_surface` optimizes a poor mesh once more before it tries
  the former mesher.
- `HxtParallelOptimizeStats::colors_used` is the most colours that a relocation
  sweep needed; only the nodes that a sweep evaluates are coloured.
- The constrained Delaunay mesher scales to fine meshes. A planar face with
  many triangles took quadratic time to match with the mesh, tetrahedra now
  store their neighbours instead of looking them up in a map of all faces, and
  each point is located from a nearby vertex. Before optimization, a cube with
  76 thousand surface triangles takes 4.8 s instead of 35.5 s. Meshes of parts
  with planar faces differ slightly where points are co-spherical.
- `surface_remesh` meshes open sheets at the requested size instead of falling
  back to the display tessellation.
- Python: `mesh.generate(2)` meshes surfaces at the requested size,
  `initialize()` starts an unnamed model as Gmsh does, `addTorus` takes Gmsh's
  arguments as well as the older ones with an axis, and `Mesh.MeshSizeFactor`
  is supported.
- Python `mesh.generate(3)` meshes every solid at the requested size: it
  remeshes the surface, then fills it with the default volume mesher. It used
  to connect the display tessellation to one interior point, which made
  elements as long as the model and closed up holes. Without a size the target
  is a tenth of the model diagonal; `synchronize()` is no longer required.
- `volume_mesh_from_surface`, and with it the solid meshing of
  `rmsh-springrep`, runs the parallel volume optimizer
  after the quality-gated Delaunay mesher. The smallest dihedral angle goes
  from 6 to 21-31 degrees on the solids tested, with the boundary unchanged.
  `MeshParams::optimize_passes = 0` turns it off.
- The volume optimizer is about twice as fast: edge and face tables are
  sorted arrays instead of maps, and flips are tried on poor tetrahedra only
  (an angle below 40 degrees or a radius-edge ratio above 2). Meshes differ
  slightly; the worst angle of the `sphere` benchmark drops from 15.8 to 13.3
  degrees with HXT and rises from 8.3 to 13.3 with Delaunay.
- Planar faces with a fine rim (a small hole, the end of a thin cylinder) are
  graded from the rim inwards, as in Gmsh, instead of meeting it with needles:
  the smallest angle of a block with a small hole goes from 7 to 34 degrees,
  and the ends of thin cylinders no longer force the fallback to the display
  tessellation. Applies to `FrontalDelaunay2D::with_fixed_boundary`.
- `HxtParallelOptimizeStats` holds the serial `OptimizeStats` in `ops`;
  `MeshAdapt2D::default()` equals `new()` (it ran no passes before).
- `MmgRemesh3D` coarsens with the edge collapse of the volume optimizer
  instead of its own quadratic one; its meshes differ slightly.
- Raw `Delaunay3D` meshes of some curved surfaces differ slightly: all
  splitting steps now break ties by the same rule. Quality-gated meshes are
  unchanged.
- `surface_remesh` works on solids with curved faces. Cylinders, cones, tori
  and boolean results used to fall back to the display tessellation, because
  faces were meshed in raw `(u, v)` and re-split their shared boundary. Cones
  are now unrolled, sphere patches projected stereographically, other faces
  scaled to length, and the boundary is kept
  (`FrontalDelaunay2D::with_fixed_boundary`).
- Curved faces left with angles below 30 degrees are remeshed on the surface
  (split, collapse, flip, smooth, after Botsch and Kobbelt): a block joined
  with a ball goes from 5.6 to 29 degrees.
- The flips after the legacy 3-D refinement re-evaluate only what the last
  flip touched, with the same result: a torus of 34,000 tetrahedra takes 0.9 s
  instead of 9.
- The 2-D point triangulation repairs its neighbour links after every change;
  about half were wrong, which made large faces up to ten times slower.
- Both volume optimizers remove interior edges with rings of four to seven
  tetrahedra (Klincsek's dynamic program), not only by the 3-2 flip, and
  leave nodes alone whose tetrahedra all have angles of 30 degrees or more.
  Worst angles rise on most cases (bracket 16.5 to 22.6 degrees) and the
  remeshed spheres optimize faster.
- The `BandCaps` and `EquatorSplit` sphere surfaces no longer crowd nodes at
  the poles: the band ends at 45 degrees and the caps are meshed in a
  conformal plane. The smallest surface angle at size 0.1 rises from 5.7 to
  34 degrees with a quarter fewer triangles, and the volume mesh has no
  slivers.
- With the quality gate `Delaunay3D` prefers a finer mesh over one whose
  edges exceed twice the element size, even when the coarse one has better
  angles.
- `Delaunay3D` no longer hangs on some fine surfaces (a sphere at
  `element_size` 0.07): two local flips could undo each other until the pass
  budget ran out. With the quality gate its two candidates now run in
  parallel.
- 3-D boundary recovery follows a stuck segment through the whole mesh
  instead of circling in the star of its first end point; one fine sphere
  meshes 2.8 times faster.
- The volume optimizer relocates a node only for a relative quality gain of
  0.3% and skips nodes whose neighbourhood did not move; volume, dihedral
  angles and circumradius share one kernel. The optimized curved cases take
  another 1.4 to 5 times less, at about the same quality.
- 3-D meshing is faster: on the benchmark matrix the quality-gated Delaunay
  path takes 1/2 to 1/17 of the time on the curved cases and the optimizer
  path 1/2 to 1/6 (boundary recovery without restarts, one recovery shared
  by two candidates that run in parallel, a double-double stage before the
  exact in-sphere test, and an incidence index instead of whole-mesh scans).
- All project documentation (mdBook, benchmark README, roadmap and the
  historical design/handoff notes) is now English.
- Clippy is a blocking CI gate. The workspace cleared its ~100 lib/bin
  warnings; the four numeric-code style lints (range loops, explicit
  counters, composite types, high arity) are documented as policy-allowed
  in the workspace `Cargo.toml`.
- Repository automation: every crate now carries publishable metadata
  (description, repository, keywords, categories, readme) and the workspace
  inherits a shared license/repository block. Internal path
  dependencies now declare the version `cargo publish` records.
- The workspace is rustfmt-clean; `cargo fmt --all` is enforced by CI.

### Fixed

- Relaxed the HXT parallel-pool test to pin the requested pool size and log
  the observed worker count. The former `>= 2` assertion failed on a 2-core
  CI runner and measured scheduling rather than correctness.
- Upgraded `pyo3` from 0.23.5 to 0.29, clearing the two advisories CI's
  `cargo audit` reported: RUSTSEC-2025-0020 (`PyString::from_object` buffer
  overflow) and RUSTSEC-2026-0177 (missing `Sync` bound on
  `PyCFunction::new_closure`).

## [0.1.0] - 2026-12-27

### Added

- Kernel-independent mesh model (`rmsh-model`), geometry helpers
  (`rmsh-geo`), Gmsh MSH / VTK I/O (`rmsh-io`), and meshing algorithms
  (`rmsh-algo`: Delaunay 3D, frontal 3D, HXT 3D, 2D CDT, smoothing).
- Kernel integration (`rmsh-springrep`) built on the springrep exact B-rep
  kernel: primitives, booleans, transforms, STEP, surface and volume meshing.
- Command-line interface (`rmsh-cli`): `convert`, `refine`, `quality`.
- Python bindings (`rmsh-py`) with a Gmsh-shaped API.
- Benchmark harness (`cargo xtask bench`) comparing rmsh against Gmsh,
  TetGen, MMG, Netgen and Triangle across shared cases, with startup
  measurement, boundary-build exclusion and head-to-head pairing.

[Unreleased]: https://github.com/rust-msh/rmsh/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/rust-msh/rmsh/releases/tag/v0.1.0
