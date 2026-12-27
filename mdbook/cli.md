# 命令行

`rmsh-cli` 提供二进制 `rmsh`，内核无关，只有三个动词：`convert`、`refine`、`quality`。参数解析是手写的（不依赖 clap），保持依赖 charter。

## 安装

```sh
cargo install rmsh-cli
```

或者在本仓库内构建：

```sh
cargo build --release -p rmsh-cli
# 二进制在 <target>/release/rmsh(.exe)
```

## 顶层帮助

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

读取 MSH v2/v4、ASCII 或二进制（从内容自动识别），按标志写出。默认输出 **MSH v4.1 ASCII**。版本和编码不会从输出文件名推断：`.msh` 本身不携带这两个信息。

示例：

```sh
rmsh convert in.msh out.msh --v4 --ascii
rmsh convert in.msh out_v2.msh --v2 --binary
```

## `refine`

```text
rmsh refine <in> <out> [--passes N] [--min S] [--max S] [--size S] [--v2|--v4] [--ascii|--binary]
```

对输入中的 `Tetrahedron4` 运行 `rmsh-algo` 的 `MeshQualityOptimizer`（边折叠、2-3/3-2 翻转、质量门控的 relocation），写出优化后的网格，并在 stdout 打印优化前后质量表：

```text
Quality stats (before)
  min_dihedral_deg : <f64, 6 decimals>
  p95_radius_edge  : <f64, 6 decimals>
  sliver_fraction  : <f64, 6 decimals>
  tet_count        : <integer>
```

参数：

- `--passes N`：优化轮数，默认 3；`0` 跳过优化
- `--min S`：折叠阈值/最小尺寸，默认自动（平均边长的 0.5 倍）
- `--max S`：最大单元尺寸，默认自动
- `--size S`：目标尺寸；未显式给出时填充 `--min S/10` 和 `--max 2S`
- `--v2/--v4`、`--ascii/--binary`：输出格式，默认 MSH v4.1 ASCII

## `quality`

```text
rmsh quality <in>
```

读取 MSH v2/v4（ASCII/二进制自动识别），运行 `rmsh-geo` 的水密性审计（孔洞、非流形边、朝向、重复、退化、自交）和四面体质量统计。输出判定、每类缺陷计数、每条缺陷的可操作提示和质量表。

退出码本身就是信号：

- `0`：网格水密
- `1`：网格**不**水密（便于脚本判断）
- `2`：用法错误
- `3`：读取/解析错误

## 退出码

| 动词 | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| `convert` | 成功 | — | 用法错误 | 读/写/解析错误 |
| `refine` | 成功 | — | 用法错误 | 读/写/解析/优化错误 |
| `quality` | 水密 | 不水密 | 用法错误 | 读/解析错误 |

## 示例

```sh
# 快速检查一个网格
rmsh quality mesh.msh || echo "mesh is not watertight"

# 优化并转换格式
rmsh refine coarse.msh refined.msh --passes 5 --size 0.2 --v4 --binary
```

`refine` 和 `quality` 的质量统计使用同一套四面体质量定义（最小二面角、p95 半径边比、sliver 比例），与[基准测试](benchmarks.md)一致。
