# Python 绑定

`rmsh-py` 是 PyO3 扩展，Python 包名为 `rmsh`，原生模块是 `rmsh._rmsh`。Python 侧的 `crates/py/python/rmsh/__init__.py` 把原生函数组织成 Gmsh 风格的命名空间。

## 安装

发布后：

```sh
pip install rmsh
```

本地开发：

```sh
cd crates/py
maturin develop --release
python -c "import rmsh; print(rmsh.__version__)"
```

`maturin develop` 需要当前 Python 环境；构建配置是 abi3（Python 3.9+）。

## API 布局

与 Gmsh 对应：把 `import gmsh` 换成 `import rmsh`。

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
│   ├── occ.*    CAD 建模（primitives、布尔、变换、STEP、同步）
│   └── mesh.*   网格生成与查询
├── option.setNumber / getNumber / setString / getString / setColor / getColor
└── logger.start / stop / get
```

## 快速示例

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

带孔零件：

```python
import rmsh

rmsh.initialize()
rmsh.model.add("bracket")

box = rmsh.model.occ.addBox(0, 0, 0, 1, 1, 0.5)
hole = rmsh.model.occ.addCylinder(0.5, 0.5, -0.1, 0, 0, 1, 0.15)
rmsh.model.occ.cut([(3, box)], [(3, hole)])
rmsh.model.occ.synchronize()

rmsh.model.mesh.generate(3)
rmsh.model.mesh.optimize()
rmsh.write("bracket.msh")
rmsh.finalize()
```

## `model.occ`

原始几何：

- `addBox(x, y, z, dx, dy, dz)`
- `addSphere(x, y, z, r)`
- `addCylinder(x, y, z, dx, dy, dz, r)`
- `addCone(x, y, z, dx, dy, dz, r1, r2)`
- `addTorus(...)`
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

布尔与修改：

- `cut` / `fuse` / `intersect` / `fragment`
- `copy` / `remove`
- `translate` / `rotate` / `dilate` / `mirror`
- `extrude` / `revolve` / `fillet` / `chamfer` / `healShapes`

导入导出与同步：

- `importShapes(fileName, highestDimOnly=True, format="")`
- `synchronize()`
- `getMass(tag)` / `getProperties(tag)`

## `model.mesh`

- `setSize(dimTags, size)`
- `generate(dim)`：2 或 3
- `setOrder(order)`
- `getNodes(dim=-1, tag=-1, includeBoundary=False, returnParametricCoord=False)`
- `getElements(dim=-1, tag=-1)`
- `clear(dimTags=())`
- `optimize(method="", force=False, niter=1, dimTags=())`
- `refine()`
- `recombine(dim=2, tag=-1, angle=45.0)`

`getElements` 返回 `{elementType: [nodeTags...]}`，`elementType` 是 Gmsh MSH 类型号（`Tri3 = 2`、`Tet4 = 4`）。`getNodes` 返回 Gmsh 的 `(nodeTags, coord, parametricCoord)` 布局。

## 与 Gmsh 的差异

- 没有 `gui.*` 和 `plugin.*`：rmsh 产品 charter 不包含 GUI/viewer。
- 没有 `model.geo.*`（Gmsh 内置 CAD 内核）：建模走 `model.occ.*`。
- 尚未接线的函数会抛出 `NotImplementedError`，并给出原因，不会静默返回。
- `addCone` 只支持整锥；部分角度会抛 `NotImplementedError`。
- 选项和日志是 gmsh 命名的薄封装；不是所有 gmsh 选项名都有后端语义，未实现的选项不会被假装生效。

## 测试

绑定验收在 `crates/py/tests/e2e.py`，覆盖 primitives、布尔、STEP、曲面/体网格和 `getNodes`/`getElements` 布局。CI 只检查扩展能编译；行为测试在发布流程或本地运行：

```sh
cargo build -p rmsh-py
# 把 <target>/debug/rmsh_py.dll（Linux 为 .so）复制为 crates/py/python/rmsh/_rmsh.pyd
python crates/py/tests/e2e.py
```
