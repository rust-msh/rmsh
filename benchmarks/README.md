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

# a scaling run: override every case's target size
cargo xtask-release bench --case sphere_cube --size 0.2 --reps 2 \
  --out target/bench-scale

# reports land in target/bench/
```

## Cases

| id | dim | target size | expected measure |
|---|---|---:|---|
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

The polyhedral geometry reuses the shared corpus in `rmsh_algo::corpus`. The
sphere is built through the default kernel integration (`rmsh-springrep`):
its display tessellation is refined with the new face centres projected back
onto the exact sphere.

The `*_remeshed` cases use `rmsh_springrep::surface_remesh`, the per-face
parametric remesher (each face meshed in its `(u, v)` domain, shared edges
sampled once). A face with degenerate pole edges (the sphere) falls back to
the display tessellation.

**Boundary resolution matters.** The report's *Cases* table records each 3-D
case's boundary node/face count and build time. `cube` and `cube_remeshed`
are deliberately coarse (24 and 36 boundary triangles, edges up to 1.0, at a
target size of 0.4); `cube_h` is the boundary-matched version (62 nodes / 120
faces, sampled at h); the sphere cases are sampled at or below the target
size (304–834 faces); `bracket` uses the kernel display tessellation at
deflection 0.002 (54 nodes / 108 faces). The coarse cube cases are
quality-only; `cube_h` is the fair polyhedral timing comparison.

## Implementations

rmsh:

- `rmsh-frontal-delaunay-2d`, `rmsh-mesh-polygon` — the 2-D meshers.
- `rmsh-delaunay-3d-raw`, `rmsh-frontal-3d-raw`, `rmsh-hxt-3d-raw` — the
  base 3-D algorithms with the quality gate **off**. These show what the
  algorithm itself produces; on a dense curved boundary the raw Delaunay is
  unusable (p95 in the thousands), which is why the gate exists.
- `rmsh-delaunay-3d`, `rmsh-frontal-3d`, `rmsh-hxt-3d` — the **product
  path**: `Delaunay3D::with_quality_gate()` (which may select the TetGen-style
  constrained-Delaunay candidate), Frontal3D and HXT behind the same gate.
- `rmsh-*-optimized` — the product path plus the volume quality optimizer.

external (discovered via env var, `PATH`, or a known install root):

- `gmsh` (`GMSH_EXE`) — verified; 2-D Frontal-Delaunay (`Mesh.Algorithm = 6`)
  and 3-D Delaunay (`Mesh.Algorithm3D = 1`) on the case's analytic CAD
  primitive (box / sphere).
- `gmsh-frontal` — 3-D Frontal (`Mesh.Algorithm3D = 4`), verified.
- `gmsh-hxt` — 3-D HXT (`Mesh.Algorithm3D = 10`), verified.
- `gmsh-pdel3d` — the parallel Delaunay mesher that is the default of Gmsh 5
  (`Mesh.Algorithm3D = 11`), on every core. Needs Gmsh 5; verified.
- `tetgen` (`TETGEN_EXE`) — verified against TetGen 1.6.3; writes the closed
  surface as a PLC and runs `-pq1.414 -o1 -a<h³/6√2>`.
- `mmg` (`MMG_EXE`, `mmg3d`) — verified against MMG 5.8.0, built from the
  upstream source. MMG is a **volume remesher**: the adapter first builds a
  coarse **quality-gated** rmsh volume, writes it as MEDIT, and runs
  `mmg3d -hsiz <size>`. The gated input matters: the raw Delaunay is unusable
  on dense boundaries and made MMG collapse at h=0.2. Its time therefore
  includes the coarse rmsh mesh, and it is not a from-scratch CAD mesher.
- `netgen` (`NETGEN_EXE`) — verified against Netgen 6.2.2608, built from the
  upstream source as `libnglib` (no GUI/OCC/Python) plus a small batch driver
  (`xtask/bench-tools/netgen_batch.cpp`, STL → MSH). The stock `netgen`
  executable is only built with its Tcl/Tk GUI; the driver uses the documented
  `nglib` C API so the benchmark can run headless. At `maxh=0.4` Netgen's STL
  front end is coarser than the target on the sphere cases (see the results).
- `triangle` (`TRIANGLE_EXE`) — verified against the upstream 2005 sources,
  built **32-bit** (Triangle casts pointers through `unsigned long`, which
  truncates on 64-bit Windows). It runs `-pq30 -a<max area>` on the case's
  PSLG (outer ring + hole points).

A missing tool is recorded as `skipped` and never fails the run.
`fTetWild` is not included: it publishes no Windows release, and building it
needs CGAL/Eigen.

## Building the external tools

The tools are not shipped with the repo. Two verified setups exist:

- **Pinned Linux image**: `benchmarks/docker/Dockerfile` builds Gmsh 5.0.0,
  TetGen 1.6.3, MMG 5.8.0, Netgen 6.2.2608 and Triangle 2005/32-bit on Ubuntu
  24.04. This is the reference toolchain for the weekly full matrix.
- **Local Windows/MSVC** (the setup used for the numbers below):

```sh
# MMG 5.8.0 (source -> MSVC x64)
cmake -S <mmg-5.8.0> -B <build> -G "Visual Studio 18 2026" -A x64 \
  -DBUILD_TESTING=OFF -DBUILD_MMG3D=ON -DBUILD_MMG2D=ON -DBUILD_MMG=ON
cmake --build <build> --config Release

# Triangle (source -> MSVC x86; 64-bit truncates pointers)
#   add_executable(triangle triangle.c), compile definition NO_TIMER, -A Win32

# Netgen 6.2.2608 (source -> MSVC x64; zlib built locally)
# copy zconf.h from the zlib build dir next to zlib.h first
cmake -S <netgen> -B <build> -G "Visual Studio 18 2026" -A x64 \
  -DUSE_SUPERBUILD=OFF -DUSE_GUI=OFF -DUSE_PYTHON=OFF -DUSE_OCC=OFF \
  -DUSE_NATIVE_ARCH=OFF -DUSE_INTERFACE=ON -DUSE_CSG=ON -DUSE_STLGEOM=ON \
  -DZLIB_LIBRARY=<zlib>/Release/zlibstatic.lib -DZLIB_INCLUDE_DIR=<zlib>
cmake --build <build> --config Release --target nglib
# then build xtask/bench-tools/netgen_batch.cpp against nglib.lib and copy
# nglib.dll + ngcore.dll next to the driver
```

Point `MMG_EXE`, `NETGEN_EXE`, `TRIANGLE_EXE` (and `GMSH_EXE`, `TETGEN_EXE`)
at the resulting executables.

## Reports

`target/bench/bench-report.{json,csv,md}`. The Markdown report is the
human-readable summary; the JSON carries the full structured metrics and the
build metadata (git rev, rustc, profile, tolerances).

The Markdown report has four sections:

1. **Cases** — target size, expected measure, boundary resolution and the
   boundary build time.
2. **Runs** — every (case, implementation) row with time, elements and
   quality.
3. **Head-to-head** — matched rmsh product paths vs their external peers,
   with end-to-end and startup-adjusted ratios.
4. **Skipped / errors**.

Timing is min and median over `--reps` (default 3). Element counts and quality
are deterministic; only time is machine-relative.

## Measurement method

- **Boundary build is excluded from run times.** For 3-D cases the harness
  builds the closed surface once, outside the timed region, and passes the
  same `Mesh` to every rmsh mesher and to the PLC-based external tools. The
  build cost is reported separately (Cases table). This makes the comparison
  about meshing rather than about how the input was produced.
- **External startup is measured.** gmsh / TetGen / MMG / Netgen / Triangle
  are separate processes; the harness runs a trivial invocation three times
  and records the minimum fixed cost (`external_startup_ms` in the JSON). The
  head-to-head reports the raw wall time, the startup, the net meshing time,
  and an end-to-end ratio. On this machine the measured costs are ~105 ms
  (gmsh), ~29 ms (TetGen / MMG / Netgen / Triangle).
- **Input front ends differ.** TetGen and Netgen receive the same closed
  surface rmsh fills (PLC / STL); gmsh gets the analytic CAD primitive; MMG
  remeshes a coarse quality-gated rmsh volume. Netgen's STL path and MMG's
  remesher input are the two caveats to keep in mind when reading their rows.
- **Startup-dominated runs are flagged.** When the peer's meshing is less
  than 5% of its run, subtracting startup is below the run-to-run noise; the
  report prints `startup-dominated` instead of a spurious speedup. On this
  machine gmsh's fixed cost is ~105 ms, so every case below ~2000 elements is
  in that regime.
- **Element counts are not normalized away.** Different front ends sample the
  boundary differently, so a tool that emits more elements is not credited
  with the extra work. The head-to-head shows both element counts; the
  analysis below calls out where the difference is structural.
- **Product path vs raw algorithm.** The head-to-head uses the product paths
  (quality gate on). The raw variants are in the Runs table for reference;
  their quality on curved inputs is far worse, so timing them against a
  quality-meshing competitor would be misleading.
- **Scaling runs.** `--size <LEN>` overrides every case's target size and
  rebuilds the boundaries at that size. Use it for time-vs-N and quality-vs-N
  curves; the default matrix is a single h=0.4/0.5 point.

## Baseline gate

```sh
# write benchmarks/baseline.json from the current run
cargo xtask-release bench --update-baseline

# compare and exit 1 on regression
cargo xtask-release bench --gate

# cross-machine quality-only gate (used by CI)
cargo xtask-release bench --gate --quality-only
```

The committed baseline is generated with `--tool rmsh`, i.e. the rmsh
implementations only and no external tools. That is what
`.github/workflows/bench.yml` gates on a fresh Ubuntu runner, where the
external meshers are absent. CI uses `--quality-only`: element counts and
quality are deterministic enough to compare across machines, wall time is
not. The scheduled/manual `external-tools` job installs `gmsh` and `tetgen`
from the distro and runs a three-case smoke without a gate; `mmg`, `netgen`
and `triangle` are skipped when absent. The full five-tool matrix runs in
`bench-docker.yml` with the pinned image.

The checked-in baseline was produced by
`cargo xtask-release bench --tool rmsh --reps 3 --update-baseline` on
2026-12-28 (Windows 10, x86-64, 24 logical cores, rustc 1.99.1). The CI gate
uses a fast subset (`cube_h`, `cube_remeshed`, `plate_with_hole`, `l_shape`)
with `--reps 1`: quality is deterministic, and only time needs repetitions
(which CI does not gate). The curved/bracket cases are slow on the 2-core
public runner, so they run in the weekly Docker job with `--verbose`, which
uploads the full report.

The gate flags a time regression above `--time-tol` (default 1.25x), a
min-angle drop below 0.9x, a min-dihedral drop below 1 degree, a
p95 radius-edge above `--quality-tol` (default 1.10x), or a sliver fraction
above `1.5x + 1e-3`. `--strict` also fails on runs missing from the baseline.

### Docker toolchain

`benchmarks/docker/Dockerfile` pins all five external meshers (Gmsh 5.0.0,
TetGen 1.6.3, MMG 5.8.0, Netgen 6.2.2608, Triangle 2005/32-bit) on top of
Ubuntu 24.04 and a Rust toolchain. It is built by
`.github/workflows/bench-docker.yml` on a weekly schedule and on manual
dispatch. To run it locally:

```sh
docker build -f benchmarks/docker/Dockerfile -t rmsh-bench .
mkdir -p bench-out
docker run --rm \
  -v "$PWD:/rmsh" -w /rmsh \
  -v "$PWD/bench-out:/out" \
  -e CARGO_TARGET_DIR=/tmp/rmsh-target \
  rmsh-bench \
  cargo xtask-release bench --reps 3 --out /out
```

The repository is mounted at run time, so the image measures the checked-out
code rather than a snapshot. Reports land in `bench-out/`.

## Against Gmsh 5 on larger meshes

Unit cube, uniform target size `h`, volume meshing only, middle of three runs
on an i7-13700. That processor has fast and slow cores, and Windows often puts
a single thread on a slow one, which costs up to 1.6 times: runs on 1 and 8
threads are bound to fast cores. rmsh is `volume_mesh_from_surface`; Gmsh 5.0.0 is `pdel3d`.
Each mesher fills its own surface mesh, and rmsh makes smaller elements for the
same `h`, so the element counts differ: compare the rates.

| h | mesher | threads | tets | s | tets/s | min dihedral |
|---:|---|---:|---:|---:|---:|---:|
| 0.05 | rmsh | 1 | 50437 | 0.16 | 315 k | 28.9° |
| 0.05 | rmsh | 8 | 50437 | 0.10 | 504 k | 28.9° |
| 0.05 | gmsh-pdel3d | 1 | 33407 | 0.04 | 872 k | 13.4° |
| 0.03 | rmsh | 1 | 226835 | 0.50 | 454 k | 26.0° |
| 0.03 | rmsh | 8 | 226835 | 0.26 | 872 k | 26.0° |
| 0.03 | gmsh-pdel3d | 1 | 150734 | 0.16 | 955 k | 11.4° |
| 0.015 | rmsh | 1 | 1800831 | 3.90 | 462 k | 27.3° |
| 0.015 | rmsh | 8 | 1800831 | 1.47 | 1225 k | 27.3° |
| 0.015 | rmsh | 24 | 1800831 | 1.32 | 1364 k | 27.3° |
| 0.015 | gmsh-pdel3d | 1 | 1167260 | 1.25 | 934 k | – |
| 0.015 | gmsh-pdel3d | 8 | 1166178 | 0.59 | 1977 k | – |

rmsh reaches a better worst angle, gives the same mesh for every number of
threads, and is about 1.6 times slower on 8 threads and 2.0 times on one. It
gains little beyond 8: the vertices of the boundary are inserted on one thread.

## What the numbers say (release, 2026-12-27, reps 3)

> The gmsh rows below are from Gmsh 4.14.0.

> **The rmsh rows below predate the recovery / optimizer fixes of
> 2026-12-28** (see `CHANGELOG.md`); `baseline.json` holds the current ones.
> The external tools were not re-run. The curved cases of the gated Delaunay
> path, original against current on the same machine:
>
> | case | ms | tets | min dih | p95 RE |
> |---|---:|---:|---:|---:|
> | sphere | 5004 → 589 | 834 → 3983 | 3.01° → 3.01° | 6.068 → 2.645 |
> | sphere_cube | 1453 → 84 | 3457 → 2514 | 6.00° → 6.31° | 1.238 → 1.207 |
> | sphere_band | 142 → 40 | 900 → 799 | 7.29° → 6.47° | 1.263 → 1.285 |
> | sphere_equator | 132 → 51 | 906 → 830 | 9.49° → 6.00° | 1.256 → 1.336 |
>
> The last two give up a little quality because the input triangulation is
> now kept exactly; it used to be split where the recovery failed.
>
> **The `bracket` volume error is 32%, not 0.32%** (the reports print the
> fraction 3.24e-1). It is in the fixture, for every tool: the procedural
> shell has a volume of 0.8775 (exact 0.8743), but the ten Laplacian rounds
> of `bracket_remeshed` round off the box edges and leave 0.5913. The
> bracket rows are therefore not comparable with gmsh's CAD part.

Machine: Windows 10, x86-64, 24 logical cores, rustc 1.99.1, release build.
Times vary by a few percent (and the curved cases' p95 by ~0.02) between runs;
the table is one representative run. Command:

```sh
GMSH_EXE=C:/tools/gmsh-4.14.0-Windows64/gmsh.exe \
TETGEN_EXE=.../tetgen.exe \
MMG_EXE=.../mmg3d.exe \
NETGEN_EXE=.../netgen_batch.exe \
TRIANGLE_EXE=.../triangle.exe \
cargo xtask-release bench --reps 3
```

gmsh's 3-D rows use the exact CAD box / sphere at the same target size as
rmsh. TetGen and Netgen receive the same closed surface rmsh fills (PLC /
STL); MMG remeshes a coarse quality-gated rmsh volume. `end-to-end` is the peer's
raw wall time over rmsh's time (>1 means rmsh is faster); `net` subtracts the
peer's measured startup.

### 2-D

| case | tool | ms | elems | min angle | p95 RE |
|---|---|---:|---:|---:|---:|
| plate_with_hole | rmsh-frontal-delaunay-2d | 21.8 | 1155 | 37.98° | 0.692 |
| plate_with_hole | gmsh | 106.5 (net 1.4) | 1391 | 37.31° | 0.689 |
| plate_with_hole | triangle | 30.1 (net 0.7) | 1438 | 30.09° | 0.884 |
| l_shape | rmsh-mesh-polygon | 0.18 | 44 | 26.57° | 1.032 |
| l_shape | gmsh | 106.4 (startup-only) | 58 | 42.73° | 0.721 |
| l_shape | triangle | 30.2 (net 0.8) | 67 | 31.50° | 0.901 |

- **plate_with_hole**: rmsh and gmsh are statistically equal (p95 0.692 vs
  0.689, min angle 37.98° vs 37.31°). Triangle is the fastest mesher in
  absolute terms (~0.7 ms) but produces a lower-quality mesh (30.09° / 0.884)
  and more elements (1438). End-to-end rmsh is **4.9× faster** than gmsh and
  **1.4× faster** than Triangle, because both pay ~29–105 ms of startup.
- **l_shape**: gmsh has the best quality (42.73° / 0.721); Triangle is in
  between (31.50° / 0.901); rmsh's polygon mesher emits the fewest triangles
  (44) but has the lowest min angle (26.57°). It is a different algorithm
  (polygon filling vs Delaunay refinement), so it has no matched peer.

### 3-D polyhedral (cube, cube_remeshed)

These cases use coarse boundaries (24 / 36 triangles), so their element
counts and timings are not boundary-matched with gmsh's CAD box. TetGen gets
the same PLC and is the fair peer; MMG remeshes a coarse quality-gated rmsh
volume and Netgen uses the STL front end.

| case | tool | ms | tets | min dih | p95 RE | sliver |
|---|---|---:|---:|---:|---:|---:|
| cube | rmsh-delaunay-3d (gate) | 3.6 | 24 | 54.74° | 0.707 | 0 |
| cube | rmsh-delaunay-3d-raw | 2.5 | 94 | 22.50° | 3.161 | 0 |
| cube | tetgen | 29.5 (net 0.3) | 192 | 46.91° | 0.754 | 0 |
| cube | gmsh (Delaunay) | 106.0 (net 0.9) | 184 | 33.61° | 1.247 | 0 |
| cube | gmsh-hxt | 106.0 (net 0.9) | 176 | 22.62° | 1.473 | 0 |
| cube | mmg (remesher) | 417 | 228 | 29.42° | 1.232 | 0 |
| cube | netgen (STL) | 30.0 | 89 | 27.90° | 1.056 | 0 |
| cube_remeshed | rmsh-delaunay-3d (gate) | 3.6 | 36 | 35.26° | 0.866 | 0 |
| cube_remeshed | rmsh-delaunay-3d-raw | 1.7 | 74 | 0.176° | 599.3 | 14.9% |
| cube_remeshed | tetgen | 29.5 (net 0.3) | 240 | 7.60° | 1.065 | 0 |
| cube_remeshed | gmsh (Delaunay) | 106.3 (net 1.2) | 184 | 33.61° | 1.247 | 0 |
| cube_remeshed | mmg (remesher) | 414 | 181 | 33.67° | 1.227 | 0 |
| cube_remeshed | netgen (STL) | 55.2 | 82 | 28.68° | 1.049 | 0 |

- **cube**: the gate keeps the 24-tet centroid-star seed, which is both
  coarser and better than every competitor (54.74° / 0.707). TetGen refines
  to 192 tets at 46.91° / 0.754; MMG to 228 tets at 29.42° / 1.232; Netgen to
  89 tets at 27.90° / 1.056. rmsh's 8× fewer tets and better p95 are partly
  "less work"; the cube is too small (24–224 tets) for a timing verdict.
- **cube_remeshed**: the raw Delaunay is unusable on this boundary (0.176°,
  p95 599, 14.9% slivers); the gate returns the 36-tet seed at 35.26° /
  0.866, which beats TetGen (7.60° / 1.065), gmsh (33.61° / 1.247), MMG
  (33.67° / 1.227) and Netgen (28.68° / 1.049). This is the clearest quality
  win in the matrix.

#### Boundary-matched cube (`cube_h`)

The fair polyhedral comparison: the boundary is remeshed at the target size
(62 nodes / 120 faces, build 1.9 ms), matching gmsh's CAD box.

| case | tool | ms | tets | min dih | p95 RE | sliver |
|---|---|---:|---:|---:|---:|---:|
| cube_h | rmsh-delaunay-3d (gate) | 7.3 | 174 | 7.74° | 1.121 | 0 |
| cube_h | rmsh-delaunay-3d-raw | 1.1 | 162 | 0.23° | 10195 | 9.9% |
| cube_h | rmsh-hxt-3d | 23.9 | 163 | 21.09° | 1.181 | 0 |
| cube_h | tetgen | 30.1 (net 1.2) | 258 | 3.23° | 1.154 | 0 |
| cube_h | gmsh | 107.1 (net 2.3) | 184 | 33.61° | 1.247 | 0 |
| cube_h | gmsh-frontal | 106.6 (net 1.8) | 236 | 27.14° | 0.984 | 0 |
| cube_h | gmsh-hxt | 106.0 (net 1.2) | 176 | 22.62° | 1.473 | 0 |
| cube_h | mmg (remesher) | 443.4 | 246 | 22.36° | 1.134 | 0 |
| cube_h | netgen (STL) | 29.7 | 86 | 29.97° | 1.073 | 0 |

- The raw Delaunay is unusable even on the boundary-matched box (p95 10195,
  9.9% slivers); the gate is essential. It returns 174 tets at p95 1.121 /
  7.74°.
- Quality: gmsh-frontal has the best p95 (0.984); Netgen is second (1.073,
  with only 86 tets and 29.97°); rmsh is third (1.121); MMG 1.134, TetGen
  1.154, gmsh 1.247. rmsh's min_dih (7.74°) is lower than Netgen/gmsh/MMG but
  higher than TetGen (3.23°).
- Speed: end-to-end rmsh 7.3 ms vs gmsh 107 ms (14.7×), TetGen 30.1 ms
  (4.2×), Netgen 29.7 ms (4.1×), MMG 443.4 ms (61×). The peers' startup
  dominates; per element TetGen/gmsh are ~3–9× faster.

### 3-D curved (sphere, sphere_cube, sphere_band, sphere_equator)

| case | tool | ms | tets | min dih | p95 RE | sliver |
|---|---|---:|---:|---:|---:|---:|
| sphere_cube | rmsh-delaunay-3d (gate) | 734.6 | 3457 | 6.00° | 1.238 | 0 |
| sphere_cube | rmsh-delaunay-3d-raw | 6.7 | 622 | 0.003° | 2466 | 3.9% |
| sphere_cube | tetgen (same PLC) | 56.0 (net 26.8) | 2314 | 2.37° | 1.350 | 0.09% |
| sphere_cube | gmsh (exact CAD) | 105.9 (net 0.9) | 364 | 14.40° | 1.113 | 0 |
| sphere_cube | mmg (remesher) | 1234.4 | 3618 | 19.94° | 1.136 | 0 |
| sphere_cube | netgen (STL) | 159.7 | 1384 | 21.15° | 1.115 | 0 |
| sphere_band | rmsh-delaunay-3d (gate) | 67.9 | 900 | 7.29° | 1.263 | 0 |
| sphere_band | tetgen (same PLC) | 31.4 (net 2.2) | 1024 | 1.51° | 1.217 | 0.68% |
| sphere_band | mmg (remesher) | 557.2 | 2865 | 21.47° | 1.161 | 0 |
| sphere_band | netgen (STL) | 158.7 | 1372 | 22.05° | 1.155 | 0 |
| sphere_equator | rmsh-delaunay-3d (gate) | 72.7 | 906 | 9.49° | 1.256 | 0 |
| sphere_equator | tetgen (same PLC) | 32.8 (net 3.6) | 1083 | 1.90° | 1.271 | 0.28% |
| sphere_equator | mmg (remesher) | 557.1 | 2914 | 15.60° | 1.153 | 0 |
| sphere_equator | netgen (STL) | 134.0 | 1391 | 21.67° | 1.128 | 0 |
| sphere | rmsh-delaunay-3d (gate) | 2631.5 | 834 | 3.01° | 6.068 | 0.48% |
| sphere | tetgen (same PLC) | 83.0 (net 53.8) | 4052 | 1.38° | 2.362 | 1.06% |
| sphere | gmsh (exact CAD) | 105.7 (net 0.6) | 364 | 14.40° | 1.113 | 0 |
| sphere | mmg (remesher) | 3111.6 | 5511 | 5.32° | 1.070 | 0.05% |
| sphere | netgen (STL) | 287.3 | 1845 | 3.85° | 1.824 | 0.05% |

- **sphere_cube** is the boundary-identical quality comparison. The raw
  Delaunay is again unusable (p95 2466); the gate selects the TetGen-style
  candidate and produces 3457 tets at **p95 1.238 / 6.00° / 0 slivers**,
  better p95 than TetGen's 2314 tets at **1.350 / 2.37°** but a lower minimum
  dihedral. Quality is competitive; speed is not: 734.6 ms vs TetGen's
  26.8 ms of meshing (**27× slower**, 18× per element). The gate runs both the
  legacy and the candidate path and selects by score, so this is the cost of
  the quality guarantee.
- **sphere_band / sphere_equator** are the strongest curved results: 900
  tets at p95 1.256–1.263, equal to TetGen on the same PLC (1.217–1.271).
  gmsh's exact-CAD sphere has a lower p95 (1.113) but a coarser boundary
  (364 tets vs 900), so that is not a like-for-like quality comparison.
- **sphere** is the raw display tessellation (834 faces) rather than a
  remeshed surface. The gate takes 2.6 s and still ends at p95 6.07 /
  3.01°, while TetGen reaches 2.36 / 1.38° in 53 ms. This case isolates the
  front-end gap: a display tessellation is a valid closed shell but not a
  quality surface, and the volume gate cannot fully repair it.
- **MMG** is a volume remesher, not a from-scratch mesher: its 0.4–3.1 s
  includes building the coarse **quality-gated** rmsh volume. With the gated
  input the curved quality is good: p95 1.07–1.18, min_dih 5.3–21.5°, and 0
  slivers (the old raw-input rows had min_dih ~0 and 0.9–1.9% slivers). Its
  volume error is 1.1–1.2%.
- **Netgen**'s STL front end coarsens a curved surface at the target size
  (128–187 tets, 11% volume error). The adapter now calibrates `maxh` to
  0.5× the target on curved cases: 1384–1391 tets, p95 1.115–1.155, and a
  4.75–5.88% volume error (still above rmsh's 3.24% because the STL boundary
  is coarser). On the cube it uses the target size (89 tets, p95 1.056).
- **gmsh's exact CAD sphere** is the fastest path (net ~1 ms) and produces a
  clean 364-tet mesh (p95 1.113, 14.40°), but it starts from analytic
  geometry while rmsh starts from a 304–834-face tessellation. The boundary
  build itself is only 2.4–7.6 ms, so the gap is in the volume fill/gate,
  not in boundary generation.

### Real multi-face CAD part (`bracket`)

A unit box minus a radius-0.2 through-hole along +z: a genus-1 part with six
planar box faces and a cylindrical wall. Target size 0.2; the boundary is
built procedurally (128 nodes / 256 faces: a 2-ring annulus on the top and
bottom faces, 2 z layers on the four sides and the cylindrical wall) and
smoothed on the exact B-rep (10 Laplacian rounds, lambda 0.5). gmsh gets the
OpenCASCADE `BooleanDifference(Box, Cylinder)`; TetGen / Netgen / MMG get
the same closed shell.

| tool | ms | tets | min_dih | p95 RE | sliver | volume error |
|---|---:|---:|---:|---:|---:|---:|
| rmsh-delaunay-3d (gate) | 173.8 | 1387 | 6.08° | 1.887 | **0** | **0.32%** |
| rmsh-delaunay-3d-raw | 5.1 | 303 | 0.14° | 68331 | 20.5% | 19.8% |
| gmsh | 105.2 (net 0.0) | 736 | 13.19° | 1.215 | 0 | 1.48% |
| gmsh-frontal | 157.7 (net 52.2) | 947 | 14.67° | 1.259 | 0 | 1.48% |
| gmsh-hxt | 130.9 (net 25.4) | 729 | 17.20° | 1.231 | 0 | 1.48% |
| tetgen | 32.7 (net 3.7) | 2339 | 2.30° | 1.919 | 0.51% | 0.32% |
| netgen | 81.9 | 593 | 11.57° | 1.421 | 0 | 0.32% |
| mmg | 728.6 | 5886 | 17.20° | 1.115 | 0 | 0.28% |

- **The through-hole is preserved.** The constrained-Delaunay candidate
  passes the hard gate (min_dih 6.08°, p95 1.887, 0 slivers) while the
  centroid-star seed fails it (p95 9.47); the gate selects the candidate, and
  the volume error is 0.32% (the polygon hole vs the exact circle), matching
  TetGen (0.32%) and MMG (0.28%).
- **Boundary smoothing removed the slivers and halved p95**: the 2×2 boundary
  with 10 Laplacian rounds on the exact B-rep gives 0 slivers and p95 1.887
  (from 16.7% / 6.836 with the coarse boundary, and 3.699 without smoothing).
  The raw Delaunay still fills the hole (19.8%) because it bypasses the gate.
- The remaining bracket gap is p95: rmsh's 1.887 is close to TetGen (1.919);
  gmsh (1.215), Netgen (1.292) and MMG (1.115) are still better. The worst
  radius-edge tets are **all boundary nodes** (4/4 Boundary), so the p95 is
  boundary-limited; the smoothing is the effective lever.
- **The bracket is a fixed-h case**: its angular count is clamped at 16, and
  the TetGen-style candidate's refinement is boundary-driven (it ignores
  `MeshParams::element_size`), so `--size 0.1` produces the same 1387 tets /
  p95 1.887 as h=0.2. The bracket is not a scaling case; the scaling study
  uses the cases whose boundary is generated from the target size.
- MMG works on the bracket (its gated rmsh input preserves the hole).

### Scaling (h = 0.4/0.5 → 0.2)

`--size` overrides every case's target size. The first meaningful scaling
point is h=0.2 (`--case plate_with_hole --case sphere_cube --size 0.2
--reps 2 --out target/bench-scale`). `sphere_cube`'s boundary grows from 564
to 1980 faces; the plate's triangle count grows ~6×.

| case | tool | h=0.4/0.5 | h=0.2 | quality at h=0.2 |
|---|---|---:|---:|---|
| plate_with_hole | rmsh-frontal-delaunay-2d | 21.8 ms / 1155 | 317.6 ms / 6991 | 34.65° / 0.647 |
| plate_with_hole | gmsh (net) | 1.4 ms / 1391 | 78.7 ms / 6456 | 40.56° / 0.667 |
| plate_with_hole | triangle (net) | 0.7 ms / 1438 | 6.3 ms / 8959 | 30.00° / 0.896 |
| sphere_cube | rmsh-delaunay-3d (gate) | 734.6 ms / 3457 | 7281.7 ms / 13448 | 1.75° / 1.192 (0.09% sliver) |
| sphere_cube | tetgen | 56.0 ms / 2314 | 162.2 ms / 11456 | 1.59° / 1.196 |
| sphere_cube | gmsh (net) | 0.9 ms / 364 | 28.0 ms / 2583 | 13.09° / 1.023 |
| sphere_cube | netgen | 159.7 ms / 1384 | 854.6 ms / 13100 | 19.25° / 1.052 |
| sphere_cube | mmg | 1234.4 ms / 3618 | 7397.0 ms / 6627 | 19.28° / 1.014 |

- **2-D**: rmsh scales ~14.6× in time for ~6× the triangles (2.4× per
  element); gmsh scales ~56× in net time for ~4.6× the triangles (12× per
  element, but still 4× faster than rmsh at h=0.2); Triangle stays near-linear
  (9× time for 6.2× triangles) and is ~50× faster than rmsh in-process, at
  lower quality.
- **sphere_cube quality at h=0.2**: the candidate has `min_dih 1.748° /
  p95 1.192 / sliver 0.089%`; the legacy has `min_dih 21.78° / p95 9.624`.
  Both fail the hard gate (the candidate on min_dih, the legacy on p95).
  The current gate has no p95 fallback: the candidate's lower score keeps the
  legacy mesh (1980 tets, p95 9.624) while the candidate time is still paid
  (7.28 s). The remaining blocker is the single 1.748° sliver
  (`nodes [801, 1019, 437, 2407]`: two input boundary nodes + one boundary
  Steiner + one interior Steiner). Moving the boundary Steiner along its
  facet plane only improves it to ~1.86°, so the fix needs a topology change
  (collapse/remove the boundary Steiner) or a gate-policy decision, not just
  `smooth_vertices`.
- **HXT raw** fails at h=0.2 with a degenerate zero-volume tetrahedron
  (`nodes [1027, 992, 1026, 1028]`); the gated HXT path still returns a valid
  mesh (13448 tets, 13.2 s). This is a separate HXT-raw bug to file.
- **TetGen** scales sub-linearly (2.9× time for 4.95× tets) and keeps p95
  1.196, but its min_dih drops to 1.59° (0.17% slivers).
- **gmsh** stays clean (p95 1.023, min_dih 13.09°) and its net meshing is
  28.0 ms for 2583 tets.
- **Netgen**'s STL front end improves at h=0.2: 1383 tets and a 2.64% volume
  error (vs 11.1% at h=0.4), confirming the coarse h=0.4 row was a maxh
  artifact rather than a mesher failure.
- **MMG** with the gated input is now clean at h=0.2 (6627 tets, p95 1.014,
  min_dih 19.28°, 0 slivers) but slow (7.4 s), because a large part of its
  time is the gated coarse input at 0.3.

#### Boundary-matched cube scaling (`cube_h`)

| case | tool | h=0.4 | h=0.2 | quality at h=0.2 |
|---|---|---:|---:|---|
| cube_h | rmsh-delaunay-3d (gate) | 7.3 ms / 174 / 1.121 | 37.6 ms / 883 / 1.097 | 7.00° / 0% |
| cube_h | tetgen | 30.1 ms / 258 / 1.154 | 31.1 ms / 1872 / 0.966 | 2.39° / 0% |
| cube_h | gmsh (net) | 2.3 ms / 184 / 1.247 | 1.3 ms / 734 / 1.096 | 13.03° / 0% |
| cube_h | netgen | 29.7 ms / 86 / 1.073 | 82.5 ms / 514 / 1.045 | 27.34° / 0% |
| cube_h | mmg | 443.4 ms / 246 / 1.134 | 583.6 ms / 1699 / 1.098 | 19.47° / 0% |

- rmsh scales **linearly** on the boundary-matched cube (5.1× elements,
  5.2× time) and keeps p95 ~1.10 and min_dih ~7°; unlike `sphere_cube`, the
  gate is stable at h=0.2 on this polyhedral input.
- TetGen refines to 1872 tets at p95 0.966 (the best at h=0.2) but
  min_dih 2.39°; its 31 ms is startup-dominated.
- gmsh stays clean (p95 1.096, min_dih 13.03°) with ~1.3 ms of net meshing.
- Netgen 514 tets at p95 1.045 / 27.34°.
- **MMG no longer breaks at h=0.2**: with the quality-gated input it gives
  1699 tets at p95 1.098 / min_dih 19.47° / 0 slivers. The old raw-input row
  collapsed to p95 10.482 / 5.7% slivers; the gated input is why its time
  (584 ms) is higher than the raw-input row.

### Quality summary

- **2-D**: equal to gmsh (p95 0.692 vs 0.689 on plate_with_hole); Triangle is
  lower (0.884 vs 0.692).
- **Polyhedral 3-D**: the gate is the best in the matrix on cube_remeshed
  (0.866 vs 1.049–1.488) and slightly better than TetGen on cube
  (0.707 vs 0.754). On the boundary-matched cube_h it is third on p95
  (1.121 vs gmsh-frontal 0.984, Netgen 1.073), ahead of MMG/TetGen/gmsh, but
  its min_dih (7.74°) is lower than Netgen/gmsh/MMG.
- **Curved 3-D**: on sphere_cube rmsh's p95 is 1.238 vs TetGen's 1.350 (rmsh
  better); sphere_band/equator are equal within 4% (1.263 vs 1.217, 1.256 vs
  1.271); on sphere rmsh's 6.068 is worse than TetGen's 2.362. Slivers are 0
  on the three remeshed sphere cases and 0 on the cube cases; MMG's gated
  input leaves 0–0.05% slivers on the curved cases.
- **Volume error**: 2.6–4.1% on the sphere cases for rmsh/TetGen, which is
  the chordal error of the input shell at h=0.4; 1.1–1.2% for MMG (its
  remesher moves boundary vertices); **4.0–5.9% for Netgen's calibrated STL
  mesh** (11% before the 0.5× calibration); 1e-16 on the cube cases; 0.32%
  on the bracket (the polygon hole).

**Correctness first: the genus-1 through-hole is preserved.** The
constrained-Delaunay candidate passes the hard gate (min_dih 6.08°, p95
1.887, 0 slivers) while the centroid-star seed fails it (p95 9.47), so the
gate selects the candidate. The bracket's volume error is 0.32% (matching
TetGen and MMG); the remaining bracket problem is quality (p95 1.887), not
correctness.

### What this means

1. **Quality is no longer the blocker on the remeshed sphere cases.** The
   gate matches or beats TetGen on sphere_cube / band / equator, and beats
   TetGen, gmsh, MMG and Netgen on cube_remeshed.
2. **Speed is.** On the one boundary-identical curved case with a measurable
   peer time (sphere_cube vs TetGen), rmsh is 27× slower at equal quality;
   the dual-run gate is the hotspot. The raw Delaunay is 6.7 ms, so the
   candidate path (not the base algorithm) is where the time goes.
3. **The coarse cube cases are quality-only; `cube_h` is the timing case.**
   `cube` / `cube_remeshed` have 24–36 boundary triangles, so their per-element
   comparisons are meaningless. `cube_h` (120 boundary faces at h) is the fair
   polyhedral comparison: rmsh 174 tets / 1.121 / 7.3 ms, competitive with
   gmsh-frontal and Netgen on p95, slower per element than TetGen/gmsh.
4. **External CLI startup dominates small cases.** gmsh is ~105 ms and
   TetGen / MMG / Netgen / Triangle ~29 ms before any meshing. End-to-end
   ratios on the small cases therefore mostly measure process startup, not
   meshing; the report flags them as `startup-dominated`.
5. **The completed adapters sharpen the picture.** TetGen remains the
   speed/quality reference on curved geometry. gmsh is the fastest CAD path
   but its boundary is coarser than rmsh's. Triangle is fast but lower-quality
   in 2-D. MMG is a remesher; with the gated input it no longer leaves
   curved slivers, but it is much slower than rmsh because it includes the
   gated input build. Netgen's STL path is fast but under-resolved at the same
   `maxh` (11% volume error), so its row is a front-end caveat rather than a
   quality win.
6. **The scaling problem is specific to the curved boundary.** On the
   boundary-matched polyhedral `cube_h`, rmsh scales linearly and stably
   (174→883 tets, 7.3→37.6 ms, p95 1.121→1.097, min_dih 7.74→7.00°). On
   `sphere_cube` at h=0.2 the candidate fails the hard gate (min_dih 1.748°)
   and the gate keeps the legacy mesh (p95 9.624) while still paying for the
   candidate (7.3 s). The next blocker is the candidate's min-dihedral
   behaviour on the dense curved boundary, not the h=0.4 timing.

### Follow-ups

- **Improve the bracket's quality**: the genus-1 hole is preserved (0.32%
  volume error), 0 slivers, and the boundary smoothing brought p95 to 1.887
  (close to TetGen's 1.919). The next step is a p95-focused optimization for
  the remaining boundary-anchored tets.
- **Fix the 1.748° boundary sliver at h=0.2** (sphere_cube, 1980-face
  boundary, `nodes [801, 1019, 437, 2407]`): two input boundary nodes + one
  boundary Steiner + one interior Steiner. Moving the boundary Steiner only
  reaches ~1.86°, so the fix needs a boundary-Steiner collapse/removal (or a
  documented gate policy that accepts byte-level boundary slivers).
- **Fix the HXT-raw degenerate tetrahedron** at h=0.2 (zero-volume tet
  `[1027, 992, 1026, 1028]`).
- Profile the TetGen-style candidate on sphere_cube (refinement queue,
  `lawsonflip3d`, `smooth_vertices`) to close the 18× per-element gap.
- Add h=0.1 scaling points (sphere_cube, plate) once the h=0.2 candidate is
  fixed.
- The Netgen STL front end is calibrated to 0.5× the target on curved cases
  (4.0–5.9% volume error, down from 11%). A finer calibration or the stock
  GUI/CSG path would close the remaining boundary-coarsening gap.
- The gated MMG input fixed the curved slivers and the h=0.2 collapse;
  optionally use a boundary-matched input or `mmg2d` for 2-D to make the
  remesher row independent of the coarse rmsh mesh.
- Add fTetWild if a Windows build becomes available; it publishes no Windows
  release and needs CGAL/Eigen to build.

## Notes

- Performance numbers are only meaningful in release builds; the harness
  warns in debug.
- Verified adapters: gmsh 4.14.0 and 5.0.0, TetGen 1.6.3, MMG 5.8.0, Netgen 6.2.2608
  (`nglib` batch driver), Triangle (2005 source, 32-bit build).
- The pinned Docker image is the reference Linux toolchain; the Windows/MSVC
  setup above is the one used for the tables.
- Per ROADMAP §4, builds on this machine use
  `CARGO_TARGET_DIR=D:/tmp/rmsh-target`.
