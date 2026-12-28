# Command line

`rmsh-cli` provides the `rmsh` binary. It is kernel-independent and has three verbs: `convert`, `refine`, `quality`. Argument parsing is hand-written (no clap) to keep the dependency charter.

## Install

```sh
cargo install rmsh-cli
```

Or build in this repository:

```sh
cargo build --release -p rmsh-cli
# binary at <target>/release/rmsh(.exe)
```

## Top-level help

```text
rmsh - mesh toolchain CLI (convert / refine / quality)

Usage:
  rmsh convert <in> <out> [--v2|--v4] [--ascii|--binary]
  rmsh refine <in> <out> [--passes N] [--min S] [--max S] [--size S] [--v2|--v4] [--ascii|--binary]
  rmsh quality <in>

Commands:
  convert  Convert a mesh between MSH formats (v2/v4, ASCII/binary)
  refine   Optimize tetrahedral mesh quality and print before/after stats
  quality  Audit watertightness and print mesh quality stats

Options:
  -h, --help     Print help
  -V, --version  Print version
```

## `convert`

```text
rmsh convert <in> <out> [--v2|--v4] [--ascii|--binary]
```

Reads MSH v2/v4, ASCII or binary (auto-detected from the payload) and writes according to the flags. The default output is **MSH v4.1 ASCII**. Version and encoding are never inferred from the output filename: `.msh` carries neither.

Examples:

```sh
rmsh convert in.msh out.msh --v4 --ascii
rmsh convert in.msh out_v2.msh --v2 --binary
```

## `refine`

```text
rmsh refine <in> <out> [--passes N] [--min S] [--max S] [--size S] [--v2|--v4] [--ascii|--binary]
```

Runs `rmsh-algo`'s `MeshQualityOptimizer` (edge collapse, 2-3/3-2 flips, quality-gated relocation) over the input's `Tetrahedron4` elements, writes the optimized mesh, and prints before/after quality stats to stdout:

```text
Quality stats (before)
  min_dihedral_deg : <f64, 6 decimals>
  p95_radius_edge  : <f64, 6 decimals>
  sliver_fraction  : <f64, 6 decimals>
  tet_count        : <integer>
```

Options:

- `--passes N`: optimization rounds, default 3; `0` skips optimization
- `--min S`: collapse threshold / minimum size, default automatic (0.5x mean edge)
- `--max S`: maximum element size, default automatic
- `--size S`: target size; fills unset `--min` with `S/10` and `--max` with `2S`
- `--v2/--v4`, `--ascii/--binary`: output flavor, default MSH v4.1 ASCII

## `quality`

```text
rmsh quality <in>
```

Reads MSH v2/v4 (ASCII/binary auto-detected), runs `rmsh-geo`'s watertightness audit (holes, non-manifold edges, orientation, duplicates, degenerates, self-intersections) and tetrahedral quality stats. It prints the verdict, per-defect counts, one actionable hint per defect and the quality table.

The exit code is the signal:

- `0`: watertight
- `1`: **not** watertight (script-friendly)
- `2`: usage error
- `3`: read/parse error

## Exit codes

| verb | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| `convert` | success | — | usage error | read/write/parse error |
| `refine` | success | — | usage error | read/write/parse/optimizer error |
| `quality` | watertight | not watertight | usage error | read/parse error |

## Examples

```sh
# quick check
rmsh quality mesh.msh || echo "mesh is not watertight"

# optimize and convert the flavor
rmsh refine coarse.msh refined.msh --passes 5 --size 0.2 --v4 --binary
```

`refine` and `quality` use the same tetrahedral quality definitions (minimum dihedral, p95 radius-edge, sliver fraction) as the [benchmarks](benchmarks.md).
