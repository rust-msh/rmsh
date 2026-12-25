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

The geometry reuses the shared corpus in `rmsh-algo::corpus`, so the
benchmark measures the same families the unit tests pin.

## Implementations

rmsh:

- `rmsh-frontal-delaunay-2d`
- `rmsh-mesh-polygon`
- `rmsh-delaunay-3d`
- `rmsh-frontal-3d`
- `rmsh-hxt-3d`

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

## Notes

- Performance numbers are only meaningful in release builds; the harness
  warns in debug.
- The adapters for TetGen / MMG / Netgen are implemented against their
  documented formats but are not verified here (those tools are not installed
  in the development environment). Add them to `PATH` or set the matching env
  var to use them.
- Per ROADMAP §4, builds on this machine use
  `CARGO_TARGET_DIR=D:/tmp/rmsh-target`.
