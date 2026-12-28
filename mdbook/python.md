# Python bindings

`rmsh-py` is a PyO3 extension. The Python package is named `rmsh` and the native module is `rmsh._rmsh`. The Python-side `crates/py/python/rmsh/__init__.py` organizes the native functions into a Gmsh-shaped namespace.

## Install

After publication:

```sh
pip install rmsh
```

For local development:

```sh
cd crates/py
maturin develop --release
python -c "import rmsh; print(rmsh.__version__)"
```

`maturin develop` needs the current Python environment; the build is abi3 (Python 3.9+).

## API layout

Mirrors Gmsh: replace `import gmsh` with `import rmsh`.

```text
rmsh
├── initialize / finalize / clear
├── open / merge / write
├── model
│   ├── add / remove / getCurrent / setCurrent
│   ├── getDimension / getEntities / getEntitiesInBoundingBox
│   ├── getBoundingBox / getEntityName / setEntityName
│   ├── addPhysicalGroup / getPhysicalGroups
│   ├── setPhysicalName / getPhysicalName
│   ├── occ.*    CAD construction (primitives, booleans, transforms, STEP, synchronize)
│   └── mesh.*   meshing and queries
├── option.setNumber / getNumber / setString / getString / setColor / getColor
└── logger.start / stop / get
```

## Quick example

```python
import rmsh

rmsh.initialize()
rmsh.model.add("demo")

rmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
rmsh.model.occ.synchronize()

rmsh.model.mesh.generate(3)
rmsh.write("demo.msh")
rmsh.finalize()
```

A part with a through-hole:

```python
import rmsh

rmsh.initialize()
rmsh.model.add("bracket")

box = rmsh.model.occ.addBox(0, 0, 0, 1, 1, 0.5)
hole = rmsh.model.occ.addCylinder(0.5, 0.5, -0.1, 0, 0, 1, 0.15)
rmsh.model.occ.cut([(3, box)], [(3, hole)])
rmsh.model.occ.synchronize()

rmsh.model.mesh.generate(3)
rmsh.write("bracket.msh")
rmsh.finalize()
```

## `model.occ`

Primitives:

- `addBox(x, y, z, dx, dy, dz)`
- `addSphere(x, y, z, r)`
- `addCylinder(x, y, z, dx, dy, dz, r)`
- `addCone(x, y, z, dx, dy, dz, r1, r2)`
- `addTorus(x, y, z, r1, r2)`, or with an axis `addTorus(x, y, z, dx, dy, dz, r1, r2)`
- `addRectangle(x, y, z, dx, dy)`
- `addDisk(xc, yc, zc, rx, ry)`
- `addPoint(x, y, z, meshSize)`
- `addLine(startTag, endTag)`
- `addCircleArc(startTag, centerTag, endTag)`
- `addSpline(pointTags)`
- `addCurveLoop(curveTags)`
- `addPlaneSurface(wireTags)`
- `addSurfaceLoop(surfaceTags)`
- `addVolume(shellTags)`

Booleans and modifications:

- `cut` / `fuse` / `intersect` / `fragment`
  - `fragment` works on solids; an input that is not cut keeps its tag
- `copy` / `remove`
- `translate` / `rotate` / `dilate` / `mirror`
- `extrude` / `revolve` / `fillet` / `chamfer` / `healShapes`

Import/export and synchronization:

- `importShapes(fileName, highestDimOnly=True, format="")`
- `synchronize()`
- `getMass(tag)` / `getProperties(tag)`

## `model.mesh`

- `setSize(dimTags, size)`
- `generate(dim)`: 2 meshes the surfaces of every shape at the target size; 3 also fills the solids with optimized tetrahedra. The size is the smaller of `setSize` and `Mesh.MeshSizeMax`, or a tenth of the model diagonal when neither is set, times `Mesh.MeshSizeFactor`. Solids that touch are meshed separately, each with nodes of its own, unless they come from `occ.fragment`: those share the nodes and triangles of their contacts. Parts that meet only along an edge or at a point do not share nodes.
- `setOrder(order)`
- `getNodes(dim=-1, tag=-1, includeBoundary=False, returnParametricCoord=False)`
- `getElements(dim=-1, tag=-1)`
- `clear(dimTags=())`
- `optimize(method="", force=False, niter=1, dimTags=())`
- `refine()`
- `recombine(dim=2, tag=-1, angle=45.0)`

`getElements` returns `{elementType: [nodeTags...]}` where `elementType` is the Gmsh MSH type id (`Tri3 = 2`, `Tet4 = 4`). `getNodes` returns Gmsh's `(nodeTags, coord, parametricCoord)` layout.

## Differences from Gmsh

- No `gui.*` and no `plugin.*`: the rmsh product charter excludes a GUI/viewer.
- No `model.geo.*` (Gmsh's built-in CAD kernel): build geometry through `model.occ.*`.
- Functions without a backend raise `NotImplementedError` with the reason instead of silently returning.
- `Mesh.Algorithm` and `Mesh.Algorithm3D` are accepted but do not select a mesher.
- `addCone` supports full cones only; a partial angle raises `NotImplementedError`.
- Options and logging are thin wrappers with Gmsh names; not every Gmsh option has backend semantics, and unimplemented options are not pretended to work.

## Tests

The binding acceptance test is `crates/py/tests/e2e.py`, covering primitives, booleans, STEP, surface/volume meshing, and the `getNodes`/`getElements` layout. CI builds the wheel and runs it on Ubuntu and Windows; run it locally with:

```sh
maturin build --manifest-path crates/py/Cargo.toml --release --out target/wheels
python -m pip install --force-reinstall --no-deps --no-index --find-links target/wheels rmsh
python crates/py/tests/e2e.py
```
