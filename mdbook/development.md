# 开发与发布

## 仓库结构

```text
rmsh/
├── crates/
│   ├── model/       网格数据模型
│   ├── geo/         几何处理与拓扑分类
│   ├── io/          MSH / VTK 读写
│   ├── algo/        网格算法与尺寸场
│   ├── springrep/   springrep 内核集成
│   ├── cli/         命令行 rmsh
│   └── py/          Python 绑定
├── xtask/           仓库自动化（bench、发布辅助）
├── mdbook/          本文档的源文件
├── benchmarks/      基准说明与基线
└── docs/            历史设计与交接文档
```

## 常用命令

```sh
cargo test --workspace --exclude rmsh-py   # CI 的测试集合
cargo check -p rmsh-py                     # Python 扩展编译检查
cargo fmt --all -- --check                 # CI 强制
cargo clippy --workspace --exclude rmsh-py --all-targets -- -D warnings
```

按 ROADMAP 的约定，本机构建一律使用：

```sh
CARGO_TARGET_DIR=D:/tmp/rmsh-target
```

这样不会占满 C 盘。`cargo xtask` 是 `cargo run --package xtask --` 的别名（见 `.cargo/config.toml`）。

## 基准

```sh
cargo xtask bench --list
cargo xtask-release bench
```

外部工具的构建和路径在 [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md)；adapter 通过环境变量或 PATH 发现工具（例如 `TETGEN_EXE`、`NETGEN_EXE`）。

## CI

`.github/workflows/` 下六个 workflow：

- `ci.yml`：Ubuntu + Windows 的 `cargo test`，`cargo check -p rmsh-py`，rustfmt 门禁，clippy 目前为 **advisory**（`continue-on-error`）。clippy 现有约 70 条警告，主要是算法层死代码和风格 lint；清完后再改成阻塞。
- `audit.yml`：依赖变更和每日 `cargo audit`。`Cargo.lock` 有意不入库，workflow 里用 `cargo generate-lockfile` 生成后再审计。
- `release.yml`：tag 触发的发布流水线。
- `docs.yml`：mdBook 构建，main 推送时部署到 GitHub Pages。
- `bench.yml`：每个 PR/推送跑 rmsh 快速子集并做质量门禁（`--quality-only --reps 1`），每周/手动用发行版 `gmsh`、`tetgen` 跑快速 smoke；报告作为 artifact 上传。
- `bench-docker.yml`：手动/每周构建固定版本的五工具 Docker 镜像并跑完整矩阵（已验证 gmsh 4.14.0 / TetGen 1.6.3 / MMG 5.8.0 / Netgen 6.2.2608 / Triangle 2005）；见 `benchmarks/docker/Dockerfile`。

## 发布

1. 更新 `CHANGELOG.md` 的 `[Unreleased]`，确定版本号。
2. 确认所有 crate 的 `version` 一致（workspace 继承）。
3. 推送 `v*` tag：

```sh
git tag v0.1.0
git push origin v0.1.0
```

发布流程：

1. `verify`：跑测试。
2. `crates`：按依赖顺序发布 `rmsh-model` → `rmsh-geo` → `rmsh-io` → `rmsh-algo` → `rmsh-springrep` → `rmsh-cli`。内部 path 依赖都带 `version`，所以 `cargo publish` 能记录正确的依赖版本。
3. `python`：在 Ubuntu / Windows / macOS (x86_64 + arm64) 构建 abi3 wheel 并上传 PyPI。
4. `release`：用 `generate_release_notes` 创建 GitHub Release。

需要在仓库 Settings → Secrets and variables → Actions 里配置：

- `CARGO_REGISTRY_TOKEN`：有发布权限的 crates.io token
- `PYPI_API_TOKEN`：作用域为 `rmsh` 项目的 PyPI token

`rmsh-py` 的 `publish = false`，不会发到 crates.io。

## 代码约定

- workspace edition 是 2024；`rmsh-model` 和 `rmsh-io` 保持 2021，避免无收益的 edition 迁移风险。
- 新 crate 加入 workspace 时，同时加入 `default-members`（除非明确不想在默认构建里）。
- 内核相关代码只能出现在 `rmsh-springrep`、`rmsh-py`、`xtask` 这类集成/工具 crate；`model` / `geo` / `io` / `algo` / `cli` 保持内核无关。
- 公开算法入口实现 `Mesher2D` / `Mesher3D` / `MeshOptimizer` trait。
- 新算法如果还没有可用的完整路径，用 `todo!()` 明确标出，不要静默返回错误结果；但不要把 `todo!()` 留在公开的产品路径上。

## 文档

```sh
# 本地预览（需要 mdbook）
mdbook serve
# 构建到 target/mdbook
mdbook build
```

源文件在 `mdbook/`，`book.toml` 在仓库根目录。CI 在 PR 上只构建，不部署；main 推送时先构建。首次启用需要把仓库 Settings → Pages → Build and deployment → Source 设为 **GitHub Actions**，然后新建 Actions variable `PAGES_ENABLED=true`（Settings → Secrets and variables → Actions → Variables）；`docs.yml` 的 deploy job 只在变量为 `true` 时执行。GITHUB_TOKEN 不能自行创建 Pages 站点，所以这一步需要仓库管理员手动完成。

## 变更记录

见根目录 [CHANGELOG.md](https://github.com/rust-msh/rmsh/blob/main/CHANGELOG.md)；路线和验收标准见 [ROADMAP.md](https://github.com/rust-msh/rmsh/blob/main/ROADMAP.md)。
