# Benchmarks

The benchmark harness lives in `xtask/src/bench` and drives rmsh and Gmsh, TetGen, MMG, Netgen and Triangle through a common adapter. The full tables, machine context and per-item analysis are in [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md); this page covers methodology and the boundaries of the conclusions.

## Running

```sh
cargo xtask bench --list          # cases + discovered external tools
cargo xtask bench                 # debug, quick smoke
cargo xtask-release bench         # meaningful release timings
cargo xtask-release bench --reps 5 --out D:/tmp/bench
cargo xtask-release bench --case sphere_cube --tool tetgen
cargo xtask-release bench --size 0.2   # override every case's target size
```

Reports land in `target/bench/`: `bench-report.json`, `bench-report.csv`, `bench-report.md`.

## Cases

| id | dim | target size | expected measure |
|---|---:|---:|---|
| `plate_with_hole` | 2 | 0.5 | area `100 - π` |
| `l_shape` | 2 | 0.4 | area `3` |
| `cube` | 3 | 0.4 | volume `1` |
| `cube_h` | 3 | 0.4 | volume `1` (boundary sampled at h) |
| `bracket` | 3 | 0.2 | volume `1 - π·0.2²` (box minus a through-hole) |
| `sphere` | 3 | 0.4 | volume `4π/3` |
| `cube_remeshed` | 3 | 0.4 | volume `1` |
| `sphere_cube` | 3 | 0.4 | volume `4π/3` |
| `sphere_band` | 3 | 0.4 | volume `4π/3` |
| `sphere_equator` | 3 | 0.4 | volume `4π/3` |

Polyhedral geometry reuses `rmsh_algo::corpus`; the sphere goes through the default kernel integration (display tessellation, then face centres projected back onto the exact sphere). The `*_remeshed` cases use `rmsh_springrep::surface_remesh` (per-face parametric remeshing, shared edges sampled once).

Boundary resolution matters, so the report records each 3D case's boundary node/face counts and build time separately. `cube` / `cube_remeshed` are deliberately coarse (24 / 36 boundary triangles) and are quality-only; `cube_h` is sampled at h (62 nodes / 120 faces) and is the fair polyhedral timing comparison.

## Implementations

rmsh:

- `rmsh-frontal-delaunay-2d`, `rmsh-mesh-polygon`: 2D
- `rmsh-delaunay-3d-raw`, `rmsh-frontal-3d-raw`, `rmsh-hxt-3d-raw`: raw algorithms with the quality gate off
- `rmsh-delaunay-3d`, `rmsh-frontal-3d`, `rmsh-hxt-3d`: product paths with the gate on

External tools:

- Gmsh 5.0.0: Delaunay, Frontal, HXT and parallel Delaunay (`pdel3d`) variants
- TetGen 1.6.3: PLC input, `-pq1.414 -o1`
- MMG 5.8.0: remeshes a coarse quality-gated rmsh volume
- Netgen 6.2.2608: `nglib` batch driver, STL input
- Triangle: 2D PSLG, `-pq30` with a max-area constraint

Build steps and caveats are in [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md).

## Metrics

- Time: minimum and median over `--reps` (default 3)
- Element count
- Minimum dihedral / 2D minimum angle
- p95 radius-edge
- Sliver fraction
- Volume/area error
- Boundary build time (recorded separately, excluded from meshing time)

Element counts and quality are deterministic; only time is machine-relative.

## Measurement method

- **Boundary build is excluded from run times**: 3D cases build the closed surface once outside the timed region and pass the same `Mesh` to every rmsh mesher and every PLC-based external tool. Build cost is reported separately.
- **External startup is measured**: a trivial invocation of each external tool is run three times; the minimum fixed cost is reported alongside raw wall time, startup, net meshing time and the end-to-end ratio.
- **Input front ends differ**: TetGen and Netgen receive the same closed surface rmsh fills (PLC/STL); Gmsh receives the analytic CAD primitive; MMG remeshes a coarse gated rmsh volume. Netgen's STL front end and MMG's input are caveats to keep in mind.
- **Startup-dominated runs are flagged**: when the peer's meshing is less than 5% of its run, subtracting startup is below the noise; the report prints `startup-dominated` instead of a spurious speedup.
- **Element counts are not normalized away**: different front ends sample the boundary differently; a tool that emits more elements is not credited with the extra work.
- **Product path vs raw algorithm**: head-to-head uses the product paths; raw variants are listed for reference. Raw quality on curved inputs is far worse, so timing it against a quality-meshing competitor would be misleading.
- **Scaling**: `--size <LEN>` overrides every case's target size and rebuilds the boundaries.

## Baseline gate

```sh
cargo xtask-release bench --update-baseline   # write benchmarks/baseline.json
cargo xtask-release bench --gate              # exit 1 on regression
cargo xtask-release bench --gate --quality-only   # cross-machine, quality only
```

Thresholds: time regression above `--time-tol` (default 1.25x), min-angle below 0.9x, min-dihedral drop above 1 degree, p95 radius-edge above `--quality-tol` (default 1.10x), or sliver fraction above `1.5x + 1e-3`. `--strict` also fails on runs missing from the baseline.

The committed baseline is generated with `--tool rmsh` (only rmsh implementations, no external tools), so `.github/workflows/bench.yml` can run on a fresh Ubuntu runner without external meshers. CI uses `--quality-only` and `--reps 1`: element counts and quality are comparable across machines, wall time is not. The PR gate runs a fast subset (`cube_h`, `cube_remeshed`, `plate_with_hole`, `l_shape`); curved/bracket cases are slow on the 2-core runner and run in the weekly `external-tools` and Docker jobs, which use `--verbose` and upload the full report. The weekly `external-tools` job is a distro Gmsh/TetGen smoke on three fast cases; the full five-tool matrix runs in `bench-docker.yml` with the pinned image. MMG, Netgen and Triangle are skipped when absent from the distro job.

### Docker toolchain

`benchmarks/docker/Dockerfile` pins all five external meshers (Gmsh 5.0.0, TetGen 1.6.3, MMG 5.8.0, Netgen 6.2.2608, Triangle 2005/32-bit) on Ubuntu 24.04 with a Rust toolchain. `.github/workflows/bench-docker.yml` builds it weekly or on manual dispatch. To run it locally:

```sh
docker build -f benchmarks/docker/Dockerfile -t rmsh-bench .
mkdir -p bench-out
docker run --rm -v "$PWD:/rmsh" -w /rmsh -v "$PWD/bench-out:/out" \
  -e CARGO_TARGET_DIR=/tmp/rmsh-target rmsh-bench \
  cargo xtask-release bench --reps 3 --out /out
```

The repository is mounted at run time, so the image measures the checked-out code, not a snapshot.

## Conclusions (2026-12-27, release, reps 3)

Machine: Windows 10, x86-64, 24 logical cores, rustc 1.99.1. The full table is in the repository docs; these are the bounded takeaways.

1. **Quality is no longer the blocker on the remeshed sphere cases**: the gate matches or beats TetGen on `sphere_cube` / `sphere_band` / `sphere_equator`, and beats TetGen, Gmsh, MMG and Netgen on `cube_remeshed`.
2. **Speed is.** On the one boundary-identical curved case with a measurable peer time (`sphere_cube` vs TetGen), rmsh is 27x slower at equal quality; the raw Delaunay is 6.7 ms, so the time is in the TetGen-style candidate and the two quality evaluations.
3. **The coarse cube cases are quality-only; `cube_h` is the timing case.** `cube_h` is the fair polyhedral comparison: rmsh 174 tets, p95 1.121, 7.3 ms, competitive with gmsh-frontal and Netgen on p95, slower per element than TetGen/gmsh.
4. **External startup dominates small cases**: Gmsh ~105 ms, TetGen/MMG/Netgen/Triangle ~29 ms; small end-to-end ratios mostly measure process startup.
5. **The completed adapters sharpen the picture**: TetGen remains the speed/quality reference on curved geometry; Gmsh is the fastest CAD path but its boundary is coarser; Triangle is fast but lower-quality in 2D; MMG is a remesher and much slower with the gated input; Netgen's STL path is fast but under-resolved at the same `maxh` (11% volume error).
6. **The scaling problem is specific to the curved boundary**: `cube_h` scales linearly (174→883 tets, 7.3→37.6 ms, p95 1.121→1.097, min dihedral 7.74→7.00°). On `sphere_cube` at h=0.2 the candidate fails the hard gate (min dihedral 1.748°) and the gate keeps the legacy mesh (p95 9.624) while still paying for the candidate (7.3 s).

## Follow-ups

- Improve the bracket's p95 (genus-1 hole preserved, 0.32% volume error, 0 slivers, p95 1.887 after boundary smoothing, close to TetGen's 1.919)
- Fix the 1.748° boundary sliver on `sphere_cube` at h=0.2 (boundary Steiner collapse/removal)
- Fix the HXT-raw degenerate tetrahedron at h=0.2
- Profile the TetGen-style candidate on `sphere_cube` (refinement queue, `lawsonflip3d`, `smooth_vertices`) to close the 18x per-element gap
- Add h=0.1 scaling points once the h=0.2 candidate is fixed
- Improve Netgen's STL front-end calibration (currently 0.5x target size)
- Optionally use a boundary-matched input or `mmg2d` for the 2D remesher row
- Add fTetWild if a Windows build becomes available

These are known algorithm/benchmark work, not omissions; see [Known limitations](limitations.md).
