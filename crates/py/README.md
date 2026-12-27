# rmsh (Python bindings)

Python bindings for [rmsh](https://github.com/rust-msh/rmsh), a kernel-independent
mesh generation and optimization framework written in Rust.

The API deliberately mirrors [Gmsh](https://gmsh.info): replace `gmsh.` with
`rmsh.` and most of the modeling and meshing calls keep their names and
argument layout.

## Install

```sh
pip install rmsh
```

## Quick start

```python
import rmsh

rmsh.initialize()
rmsh.model.add("demo")

rmsh.model.occ.add_box(0, 0, 0, 1, 1, 1)
rmsh.model.occ.synchronize()

rmsh.model.mesh.generate(3)
rmsh.write("demo.msh")
rmsh.finalize()
```

## Scope

The bindings cover the gmsh-shaped modeling and meshing surface backed by the
`springrep` exact B-rep kernel integration: primitives, booleans, transforms,
STEP import/export, surface and volume meshing, and the `getNodes` /
`getElements` data layout with Gmsh MSH element type numbers.

See the repository for the full example set under `crates/py/examples/`.
