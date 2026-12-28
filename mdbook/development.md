# Development and release

## Repository layout

```text
rmsh/
├── crates/
│   ├── model/       mesh data model
│   ├── geo/         geometry processing and topology classification
│   ├── io/          MSH / VTK I/O
│   ├── algo/        meshing algorithms and size fields
│   ├── springrep/   springrep kernel integration
│   ├── cli/         command-line rmsh
│   └── py/          Python bindings
├── xtask/           repository automation (bench, release helpers)
├── mdbook/          the source of this documentation
├── benchmarks/      benchmark documentation and baseline
└── docs/            historical design and handoff notes
```

## Common commands

```sh
cargo test --workspace --exclude rmsh-py   # the CI test set
cargo check -p rmsh-py                     # Python extension compile check
cargo fmt --all -- --check                 # enforced by CI
cargo clippy --workspace --exclude rmsh-py -- -D warnings
```

Following the ROADMAP convention, local builds always use:

```sh
CARGO_TARGET_DIR=D:/tmp/rmsh-target
```

so they do not fill the C: drive. `cargo xtask` is an alias for `cargo run --package xtask --` (see `.cargo/config.toml`).

## Benchmarks

```sh
cargo xtask bench --list
cargo xtask-release bench
```

External tool builds and paths are in [benchmarks/README.md](https://github.com/rust-msh/rmsh/blob/main/benchmarks/README.md); adapters discover tools through environment variables or `PATH` (for example `TETGEN_EXE`, `NETGEN_EXE`).

## CI

There are six workflows under `.github/workflows/`:

- `ci.yml`: Ubuntu + Windows `cargo test`, `cargo check -p rmsh-py`, a wheel + `e2e.py` job, a rustfmt gate, and a blocking clippy gate. The workspace `Cargo.toml` documents the four numeric-code style lints that are policy-allowed (range loops, explicit counters, composite types, high arity); everything else is denied.
- `audit.yml`: dependency changes and a daily `cargo audit`. `Cargo.lock` is intentionally untracked; the workflow runs `cargo generate-lockfile` before auditing.
- `release.yml`: the tag-driven release pipeline.
- `docs.yml`: builds mdBook; deploys to GitHub Pages on main (or manual dispatch) when `PAGES_ENABLED=true`.
- `bench.yml`: runs the fast rmsh subset on every PR/push and gates quality (`--quality-only --reps 1`); weekly/manual runs a distro `gmsh`/`tetgen` smoke. Reports are uploaded as artifacts.
- `bench-docker.yml`: weekly/manual build of the pinned five-tool image and the full matrix; see `benchmarks/docker/Dockerfile`.

## Release

1. Update `[Unreleased]` in `CHANGELOG.md` and settle the version.
2. Confirm all crates share the same `version` (inherited from the workspace).
3. Push a `v*` tag:

```sh
git tag v0.1.0
git push origin v0.1.0
```

Pipeline:

1. `verify`: run the tests.
2. `crates`: publish `rmsh-model` → `rmsh-geo` → `rmsh-io` → `rmsh-algo` → `rmsh-springrep` → `rmsh-cli` in dependency order. Internal path dependencies carry a `version`, so `cargo publish` records the correct dependency versions.
3. `python`: build abi3 wheels on Ubuntu / Windows / macOS (x86_64 + arm64) and upload them to PyPI.
4. `release`: create a GitHub Release with `generate_release_notes`.

Set these repository secrets under Settings → Secrets and variables → Actions:

- `CARGO_REGISTRY_TOKEN`: a crates.io token with publish rights
- `PYPI_API_TOKEN`: a PyPI token scoped to the `rmsh` project

`rmsh-py` has `publish = false` and is not sent to crates.io.

## Code conventions

- The workspace edition is 2024; `rmsh-model` and `rmsh-io` stay on 2021 to avoid a pointless edition migration.
- When adding a crate to the workspace, add it to `default-members` too unless you deliberately want it out of the default build.
- Kernel-dependent code may only appear in integration/tool crates (`rmsh-springrep`, `rmsh-py`, `xtask`); `model` / `geo` / `io` / `algo` / `cli` stay kernel-independent.
- Public algorithm entries implement `Mesher2D` / `Mesher3D` / `MeshOptimizer`.
- An unfinished algorithm path should use `todo!()` explicitly; never leave a `todo!()` on a public product path.

## Documentation

```sh
# local preview (requires mdbook)
mdbook serve
# build into target/mdbook
mdbook build
```

The source is in `mdbook/`; `book.toml` is at the repository root. CI builds on PRs without deploying; main pushes build and deploy. Pages is enabled with the GitHub Actions source and the site is at <https://rust-msh.github.io/rmsh/>; the deploy job is gated by the Actions variable `PAGES_ENABLED=true`.

## Changelog

See [CHANGELOG.md](https://github.com/rust-msh/rmsh/blob/main/CHANGELOG.md); roadmap and acceptance criteria are in [ROADMAP.md](https://github.com/rust-msh/rmsh/blob/main/ROADMAP.md).
