# Known limitations

This page records the real boundaries of the current version. Performance and quality numbers are from the 2026-12-27 release run and vary with machine and version; the authoritative source is [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md).

## Performance

- **The TetGen-style candidate is the hotspot**: on `sphere_cube` the gated product path is much slower than raw Delaunay; raw is 6.7 ms, while the candidate path (boundary bisection, Bowyer–Watson edge insertion, repair queue, Lawson flips, smoothing) plus two quality evaluations dominates.
- **The gap to TetGen**: on boundary-identical, quality-comparable `sphere_cube`, rmsh is about 27x slower than TetGen; the per-element gap is about 18x.
- **Small cases are startup-dominated**: Gmsh is about 105 ms and TetGen / MMG / Netgen / Triangle about 29 ms; cases below about 2000 elements are marked `startup-dominated`.
- **Scaling**: `cube_h` is linear and stable; on curved `sphere_cube` at h=0.2 the candidate fails the hard gate, the gate keeps the legacy mesh, but the candidate time is still paid.

## Quality

- **bracket p95**: the genus-1 through-hole is preserved, volume error 0.32%, 0 slivers; after boundary smoothing p95 is 1.887, close to TetGen's 1.919 but still above the hard-gate target.
- **h=0.2 boundary sliver**: on `sphere_cube`'s 1980-face boundary the candidate has a tetrahedron with minimum dihedral 1.748° (two input boundary nodes + one boundary Steiner + one interior Steiner). Moving the boundary Steiner only reaches about 1.86°; the fix needs a boundary-Steiner collapse/removal, or an explicit gate policy that accepts byte-level boundary slivers.
- **HXT-raw degenerate tetrahedron**: at h=0.2 there is a zero-volume tetrahedron `[1027, 992, 1026, 1028]`. The product path's quality gate avoids it, but the raw variant still exposes it.
- **Curved-boundary input front ends**: Netgen's STL front end under-resolves at the same `maxh` (about 11% volume error; the benchmark calibrates with 0.5x the target size to 4–5.9%). MMG's input is a coarse rmsh volume, not a boundary-matched one.

## Algorithm completeness

The following `todo!()` sites are skeletons outside the callable paths but are still unfinished features:

- `frontal_3d.rs`: `Front3D::from_surface` / `pop_worst` / `update`
- `bamg_2d.rs`: `Metric2::intersect`
- `mesh_adapt_2d.rs`: `split_edge` / `collapse_edge`

`MeshAdapt2D` and `Bamg2D` main entries are usable, but do not assume those helper paths are implemented. The "Not yet implemented — skeleton only" comment at the top of `delaunay_3d.rs` is historical; the module actually has a complete implementation. Trust the code and the benchmark.

## Feature boundaries

- **Formats**: MSH v2.2 / v4.1 (ASCII and binary), VTK legacy / VTU. STEP is only read/written through the kernel integration (springrep); `rmsh-io` does not parse STEP.
- **No GUI / viewer**: explicitly excluded by the product charter.
- **No solver**: rmsh only generates and optimizes meshes.
- **No hex-dominant**: quads/recombination exist, but there is no Cubit-level hex-dominant meshing.
- **Python**: no `gui.*`, `plugin.*`, `model.geo.*`; unimplemented functions raise `NotImplementedError`; `addCone` supports full cones only.
- **Command line**: only `convert` / `refine` / `quality`; there is no `mesh` verb (surface-to-volume goes through the library API or Python).

## Benchmark coverage

- The default matrix is mostly a single h=0.4/0.5 point; scaling needs explicit `--size`, and h=0.1 waits until the h=0.2 candidate is fixed.
- External tools are pinned to Gmsh 4.14.0, TetGen 1.6.3, MMG 5.8.0, Netgen 6.2.2608 and Triangle (2005 source, 32-bit build); changing versions requires recalibration.
- External tool builds are currently Windows/MSVC-centric; the pinned Docker image covers Linux, but other machines must rebuild following the benchmarks README.
- fTetWild has no Windows release and needs CGAL/Eigen; it is not included.

## Release status

The 0.1.0 crates.io / PyPI release pipeline and CI are in place, but actual publishing needs the repository secrets `CARGO_REGISTRY_TOKEN` and `PYPI_API_TOKEN`. The docs site is deployed at <https://rust-msh.github.io/rmsh/>; deployment remains gated by the Actions variable `PAGES_ENABLED=true`, and the first enablement needed a repository administrator (GITHUB_TOKEN cannot create the Pages site itself).

## Reporting issues

Include:

- the reproduction command (case, `--size`, `--reps`)
- a minimal mesh or geometry
- quality stats (minimum dihedral, p95 radius-edge, sliver fraction)
- external tool versions (for comparisons)

The benchmark JSON/CSV/Markdown reports contain the measured values and metadata; attaching them to an issue is the most useful.
