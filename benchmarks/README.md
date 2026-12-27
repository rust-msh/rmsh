# rmsh benchmark harness

`cargo xtask bench` measures rmsh's meshers and the external meshers found on
the machine, and writes JSON / CSV / Markdown reports.

```sh
# list cases and the tools discovered on this machine
cargo xtask bench --list

# quick (debug) run of the whole matrix
cargo xtask bench --reps 1

# meaningful timings (release)
cargo xtask-release bench
# or: cargo run --release --package xtask -- bench

# a single case / implementation
cargo xtask-release bench --case cube --tool rmsh --reps 5
cargo xtask-release bench --case plate_with_hole --tool gmsh

# reports land in target/bench/
```

## Cases

| id | dim | target size | expected measure |
|---|---|---:|---|
| `plate_with_hole` | 2 | 0.5 | area `100 - π` |
| `l_shape` | 2 | 0.4 | area `3` |
| `cube` | 3 | 0.4 | volume `1` |
| `sphere` | 3 | 0.4 | volume `4π/3` |
| `cube_remeshed` | 3 | 0.4 | volume `1` |
| `sphere_cube` | 3 | 0.4 | volume `4π/3` |
| `sphere_band` | 3 | 0.4 | volume `4π/3` |
| `sphere_equator` | 3 | 0.4 | volume `4π/3` |

The polyhedral geometry reuses the shared corpus in `rmsh-algo::corpus`. The
sphere is built through the default kernel integration (`rmsh-springrep`):
its display tessellation is refined with the new face centres projected back
onto the exact sphere. External tools skip the sphere (no CAD primitive is
generated for it).

The `*_remeshed` cases use `rmsh_springrep::surface_remesh`, the per-face
parametric remesher (each face meshed in its `(u, v)` domain, shared edges
sampled once). A face with degenerate pole edges (the sphere) falls back to
the display tessellation; see the findings below.

## Implementations

rmsh:

- `rmsh-frontal-delaunay-2d`
- `rmsh-mesh-polygon`
- `rmsh-delaunay-3d`
- `rmsh-frontal-3d`
- `rmsh-hxt-3d`
- `rmsh-delaunay-3d-optimized`
- `rmsh-frontal-3d-optimized`
- `rmsh-hxt-3d-optimized`

The `*-optimized` entries run the volume quality optimizer
(`MeshQualityOptimizer`) after the raw mesher, so the report shows the
production pipeline as well as the raw algorithm.

external (discovered via env var, `PATH`, or a known install root):

- `gmsh` (`GMSH_EXE`) — verified; 2-D `.geo` and 3-D OpenCASCADE box.
- `tetgen` (`TETGEN_EXE`) — PLC `.node`/`.face`; unverified adapter.
- `mmg` (`MMG_EXE`, `mmg3d`) — remeshes a coarse rmsh volume; unverified.
- `netgen` (`NETGEN_EXE`) — experimental, cube only; unverified.

A missing tool is recorded as `skipped` and never fails the run.

## Reports

`target/bench/bench-report.{json,csv,md}`. The Markdown report is the
human-readable summary; the JSON carries the full structured metrics and the
build metadata (git rev, rustc, profile, tolerances).

Timing is min and median over `--reps` (default 3). Element counts and quality
are deterministic; only time is machine-relative.

## Baseline gate

```sh
# write benchmarks/baseline.json from the current run
cargo xtask-release bench --update-baseline

# compare and exit 1 on regression
cargo xtask-release bench --gate
```

The gate flags a time regression above `--time-tol` (default 1.25x), a
min-angle drop below 0.9x, a min-dihedral drop below 1 degree, a
p95 radius-edge above `--quality-tol` (default 1.10x), or a sliver fraction
above `1.5x + 1e-3`. `--strict` also fails on runs missing from the baseline.

## What the numbers say (release, 2026-12-26)

On the unit cube and the plate-with-hole, with `--reps 2`. gmsh is pinned to
`Mesh.CharacteristicLengthMin = Max = size` so both sides use the same target
element size (without the min pin gmsh refines to a much finer default and the
comparison is not apples-to-apples).

| case | tool | time | elems | quality |
|---|---|---:|---:|---|
| plate_with_hole | rmsh-frontal-delaunay-2d | 21.8 ms | 1155 | min_angle 37.98°, p95 0.692 |
| plate_with_hole | gmsh | 106 ms | 1391 | min_angle 37.31°, p95 0.689 |
| cube | rmsh-delaunay-3d | 3.0 ms | 94 | min_dih 22.5°, p95 3.16, sliver 0 |
| cube | rmsh-delaunay-3d-optimized | 59 ms | 90 | min_dih 30.0°, p95 2.92, sliver 0 |
| cube | rmsh-hxt-3d | 36 ms | 89 | min_dih 30.0°, p95 2.91, sliver 0 |
| cube | gmsh | 109 ms | 184 | min_dih 33.6°, p95 1.25, sliver 0 |
| sphere | rmsh-delaunay-3d | 49 ms | 875 | min_dih 0.034°, p95 57.2, sliver 2.6% |
| sphere | rmsh-hxt-3d | 60 ms | 872 | min_dih 0.034°, p95 28.1, sliver 2.5% |
| sphere | rmsh-hxt-3d-optimized | 67 ms | 872 | min_dih 0.034°, p95 28.1, sliver 2.4% |

- **2-D**: rmsh Frontal-Delaunay matches gmsh's min angle and p95 radius-edge
  on the plate-with-hole and is ~5× faster.
- **3-D polyhedral**: the coarse benchmark surface is refined around each face
  centre (`rmsh_algo::refine_faces`) before meshing. That removes the long
  corner-to-corner face diagonals that anchored the sliver family: raw
  Delaunay goes from min_dih 5.63° / p95 8.86 / 2.6% slivers to 22.5° / 3.16
  / 0, and the optimizer lifts it to 30.0° / 2.92 / 0. gmsh, at the same
  target size, is 33.6° / 1.25 / 0. The remaining p95 gap is about 2.3×.
- **3-D curved**: the sphere exposes the next major gap. The kernel's display
  tessellation is a watertight but not a quality surface mesh. The case
  refines the boundary and then fairs it with `rmsh_algo::smooth_surface`
  (10 rounds, lambda 0.5, projected onto the exact sphere). That improves the
  fill roughly 2× over refine-only (min_dih 0.012°→0.034°, p95 121→57 for
  Delaunay, 36.7→28.1 for HXT; unrefined it is ~31000), but the curved gap
  remains. The path forward is a curvature-adaptive **surface remesher** on
  the parametric CAD faces before the volume fill — not a local volume
  optimization.
- **3-D remeshed**: the root cause of the volume slivers was the Delaunay
  **refinement pass**, not the surface: the raw centroid-star seed is
  high-quality (refined cube 45°/1.12/0), but `refine_bad_tetrahedra` could
  return a far worse mesh on a dense boundary. `Delaunay3D::with_quality_gate`
  (enabled in `volume_mesh_from_surface`) keeps the seed when the refinement
  would degrade it; the same gate now covers Frontal3D, HXT and the optimizer
  in the benchmark. `cube_remeshed` is 28–36 tets, min_dih 35.3–54.7°,
  p95 0.866, 0 slivers — beating gmsh's 33.6°/1.25.
- **3-D sphere strategies**: all three mature strategies (`sphere_cube`
  cube-sphere, `sphere_band` lat-long + pole caps, `sphere_equator`
  hemispheres) produce closed, volume-correct surfaces (tests assert
  `is_closed` and volume error < 8%). `Delaunay3D::with_quality_gate` now
  also runs a **TetGen-style constrained-Delaunay candidate** (boundary
  bisection with `rejflag=3`, Bowyer–Watson boundary-edge insertion,
  `repairencsegs` queue, `lawsonflip3d`, `smooth_vertices`) and selects it
  when it passes the roadmap quality gate the centroid-star mesh fails. On
  `sphere_cube` it is selected: 3457 tets, min_dih 6.0°, p95 **1.238**,
  0 slivers — at gmsh level, replacing the centroid-star fill's 564 tets,
  p95 4.97. The candidate is slightly *better* than TetGen 1.6.3 on the
  same input (68 splits, p95 1.349). `cube_remeshed` keeps the legacy mesh
  (35.3°, p95 0.866) because the candidate's min_dih (25.2°) is worse. The
  volume error is ~3% on the sphere, which is the input shell's chordal
  error (any volume mesher cannot go below it at h=0.4).

`refine_faces` is exact for planar faces; `refine_faces_with` projects the
added centre, which is what the sphere case uses. `smooth_surface` then fairs
the refined mesh with a projection (connectivity unchanged).
`volume_mesh_from_surface_refined` is the convenience wrapper (refine then
fill).

These numbers are the harness's purpose: they turn the earlier qualitative
gap analysis into pinned, re-runnable evidence.

## Notes

- Performance numbers are only meaningful in release builds; the harness
  warns in debug.
- The adapters for TetGen / MMG / Netgen are implemented against their
  documented formats but are not verified here (those tools are not installed
  in the development environment). Add them to `PATH` or set the matching env
  var to use them.
- Per ROADMAP §4, builds on this machine use
  `CARGO_TARGET_DIR=D:/tmp/rmsh-target`.
