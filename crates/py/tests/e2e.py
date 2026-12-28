# P6 Python-bindings acceptance: the gmsh-to-rmsh migration spine.
#
# The rmsh Python API deliberately mirrors the gmsh API (replace `gmsh.`
# with `rmsh.`). This script pins the end-to-end contract on the CURRENT
# rmsh + springrep reality: OCC-style primitives, the real boolean kernel,
# STEP import/export, surface + volume meshing, and the gmsh-shaped
# getNodes/getElements data layout (element type numbers are the gmsh
# MSH type ids - Tet4 = 4, Tri3 = 2).
#
# Run (repo root, D-drive target):
#   cargo build -p rmsh-py
#   cp <target>/debug/rmsh_py.dll crates/py/python/rmsh/_rmsh.pyd
#   uv run --no-project python crates/py/tests/e2e.py

import math
import os
import sys
import tempfile

import rmsh

OUT = tempfile.mkdtemp(prefix="rmsh-py-e2e-")


def approx(a, b, tol):
    assert abs(a - b) <= tol, f"{a} vs {b} (tol {tol})"


def tet_volume(t):
    a, b, c = ([t[i][d] - t[0][d] for d in range(3)] for i in (1, 2, 3))
    return abs(
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    ) / 6.0


def main():
    assert rmsh.initialize() is None

    # ── the unnamed initial model, sized 2-D mesh ────────────────────
    assert rmsh.model.getCurrent() == ""
    rmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 2.0, 1.0)
    counts = []
    for factor in (1.0, 0.5):
        rmsh.option.setNumber("Mesh.CharacteristicLengthMax", 0.2)
        rmsh.option.setNumber("Mesh.MeshSizeFactor", factor)
        rmsh.model.mesh.generate(2)
        counts.append(len(rmsh.model.mesh.getElements(2)[1][0]))
    approx(rmsh.option.getNumber("Mesh.MeshSizeMax"), 0.2, 0.0)
    torus = rmsh.model.occ.addTorus(9.0, 0.0, 0.0, 2.0, 0.5)
    approx(rmsh.model.occ.getMass(torus), 2.0 * math.pi**2 * 2.0 * 0.25, 1e-6)
    assert counts[0] > 60 and 3 < counts[1] / counts[0] < 5, counts
    rmsh.option.restoreDefaults()

    # ── model lifecycle ──────────────────────────────────────────────
    rmsh.model.add("e2e")
    assert rmsh.model.getCurrent() == "e2e"

    # ── OCC primitives + real boolean ────────────────────────────────
    box = rmsh.model.occ.addBox(0, 0, 0, 2.0, 1.0, 1.0)
    sph = rmsh.model.occ.addSphere(2.0, 0.5, 0.5, 0.4)
    assert box > 0 and sph > 0 and sph != box

    out, mapping = rmsh.model.occ.cut([(3, box)], [(3, sph)])
    assert out, "cut must produce a result solid"
    assert out[0][0] == 3
    solid = out[0][1]

    # analytic check: the sphere sits ON the x=2 face, so the notch is a
    # half-sphere: V = 2*1*1 - (2/3)*pi*r^3
    expect = 2.0 - (2.0 / 3.0) * math.pi * 0.4**3
    mass = rmsh.model.occ.getMass(solid)
    approx(mass, expect, 1e-2)

    props = rmsh.model.occ.getProperties(solid)
    approx(props[0], expect, 1e-2)

    # transforms
    rmsh.model.occ.translate([(3, solid)], 0.0, 0.0, 5.0)
    rmsh.model.occ.rotate([(3, solid)], 0.0, 0.0, 5.0, 0.0, 0.0, 1.0, math.pi / 2.0)
    rmsh.model.occ.translate([(3, solid)], 0.0, 0.0, -5.0)
    approx(rmsh.model.occ.getMass(solid), expect, 1e-2)

    # ── synchronize + volume mesh ────────────────────────────────────
    rmsh.model.occ.synchronize()

    rmsh.model.mesh.setSize([(3, solid)], 0.25)
    rmsh.model.mesh.generate(3)

    node_tags, coords, _ = rmsh.model.mesh.getNodes()
    assert len(node_tags) > 50, f"too few nodes: {len(node_tags)}"
    assert len(coords) == 3 * len(node_tags)
    # the mesh must agree with the model bounding box (the transforms moved
    # the solid, so the box is read back rather than hard-coded; the kernel
    # box carries its OCCT-style conservative gap ~1e-7, hence 1e-5)
    bb = rmsh.model.getBoundingBox()
    xs = coords[0::3]
    ys = coords[1::3]
    zs = coords[2::3]
    approx(min(xs), bb[0], 1e-5)
    approx(max(xs), bb[3], 1e-5)
    approx(min(ys), bb[1], 1e-5)
    approx(max(ys), bb[4], 1e-5)
    approx(min(zs), bb[2], 1e-5)
    approx(max(zs), bb[5], 1e-5)

    types, etags, ntags = rmsh.model.mesh.getElements(3)
    assert 4 in types, f"expected gmsh Tet4 (4) among {types}"
    assert len(etags[types.index(4)]) > 20

    # the tetrahedra fill the solid and are well shaped
    by_tag = {t: coords[3 * i : 3 * i + 3] for i, t in enumerate(node_tags)}
    tets = ntags[types.index(4)]
    tets = [[by_tag[n] for n in tets[i : i + 4]] for i in range(0, len(tets), 4)]
    approx(sum(tet_volume(t) for t in tets), expect, 2e-2)
    longest = max(math.dist(p, q) for t in tets for p in t for q in t)
    assert longest < 4 * 0.25, f"an edge is {longest} long at size 0.25"

    # surface elements exist too
    stypes, _, _ = rmsh.model.mesh.getElements(2)
    assert 2 in stypes, f"expected gmsh Tri3 (2) among {stypes}"

    # ── msh write / read-back through the same API ───────────────────
    msh_path = os.path.join(OUT, "e2e_rt.msh")  # stem != "e2e": open() creates its own model
    rmsh.write(msh_path)
    assert os.path.getsize(msh_path) > 1000

    rmsh.model.add("reader")
    rmsh.open(msh_path)
    types2, etags2, _ = rmsh.model.mesh.getElements(3)
    assert 4 in types2, "msh round trip must preserve the volume mesh"
    n2, c2, _ = rmsh.model.mesh.getNodes()
    assert len(n2) == len(node_tags), "node count must survive the round trip"
    rmsh.model.remove()

    # ── STEP export / re-import ──────────────────────────────────────
    rmsh.model.setCurrent("e2e")
    step_path = os.path.join(OUT, "e2e.step")
    rmsh.write(step_path)
    assert os.path.getsize(step_path) > 500

    imported = rmsh.model.occ.importShapes(step_path)
    assert imported and imported[0][0] == 3, "STEP must re-import as a solid"
    # The exported file carries the notch face exactly; the kernel
    # integration's STEP reader reconstructs the trimmed spherical face, so
    # the re-imported mass is the exact box-minus-half-sphere volume.
    mass_i = rmsh.model.occ.getMass(imported[0][1])
    approx(mass_i, expect, 1e-2)
    bb_i = rmsh.model.getBoundingBox(3, imported[0][1])
    for a, b in zip(bb_i, rmsh.model.getBoundingBox(3, solid)):
        approx(a, b, 1e-5)

    # ── 2-D path: rectangle -> tri mesh ──────────────────────────────
    rect = rmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 2.0, 1.0)
    rmsh.model.occ.synchronize()
    rmsh.model.mesh.generate(2)
    rect_types, _, _ = rmsh.model.mesh.getElements(2)
    assert 2 in rect_types, f"2-D generate must produce Tri3: {rect_types}"

    # ── two solids, physical groups, a default size, a mesh without CAD ─
    rmsh.model.add("two")
    first = rmsh.model.occ.addBox(0, 0, 0, 1.0, 1.0, 1.0)
    second = rmsh.model.occ.addBox(3, 0, 0, 1.0, 1.0, 1.0)
    group = rmsh.model.addPhysicalGroup(3, [second])
    rmsh.model.setPhysicalName(3, group, "second")
    rmsh.model.mesh.generate(3)
    all_tags = [t for tags in rmsh.model.mesh.getElements()[1] for t in tags]
    assert len(all_tags) == len(set(all_tags)), "element tags must be unique"
    n_two = len(rmsh.model.mesh.getElements(3)[1][0])
    assert first != second and n_two > 100
    two_path = os.path.join(OUT, "two_rt.msh")
    rmsh.write(two_path)
    with open(two_path) as f:
        text = f.read()
    assert '"second"' in text
    lines = text.split("$Elements\n")[1].splitlines()[1:]
    rows = [line.split() for line in lines if len(line.split()) > 4]
    tagged = sum(1 for r in rows if r[1] == "4" and r[3] == str(group))
    assert 0 < tagged < n_two, f"{tagged} of {n_two} tetrahedra are in the group"
    rmsh.model.remove()

    rmsh.model.add("refill")
    rmsh.open(msh_path)
    rmsh.model.mesh.setSize([], 0.25)
    before = len(rmsh.model.mesh.getElements(2)[1][0])
    rmsh.model.mesh.generate(3)
    assert len(rmsh.model.mesh.getElements(2)[1][0]) == before
    assert len(rmsh.model.mesh.getElements(3)[1][0]) > 100
    rmsh.model.setCurrent("e2e")

    # ── fragment: solids that touch share the nodes of their contact ──
    rmsh.model.add("fragment")
    left = rmsh.model.occ.addBox(0, 0, 0, 1.0, 1.0, 1.0)
    right = rmsh.model.occ.addBox(1, 0, 0, 1.0, 1.0, 1.0)
    out, mapping = rmsh.model.occ.fragment([(3, left)], [(3, right)])
    assert out == [(3, left), (3, right)], out
    assert mapping == [[(3, left)], [(3, right)]], mapping
    rod = rmsh.model.occ.addCylinder(0.5, 0.5, 0.25, 0, 0, 0.5, 0.2)
    out, mapping = rmsh.model.occ.fragment([(3, left)], [(3, rod)])
    assert len(out) == 2 and len(mapping[0]) == 2 and len(mapping[1]) == 1, mapping
    pieces = [t for _, t in rmsh.model.getEntities(3)]
    assert len(pieces) == 3 and right in pieces
    approx(sum(rmsh.model.occ.getMass(t) for t in pieces), 2.0, 1e-6)
    rmsh.model.mesh.setSize([], 0.25)
    rmsh.model.mesh.generate(3)
    node_tags, coords, _ = rmsh.model.mesh.getNodes()
    points = [tuple(coords[3 * i : 3 * i + 3]) for i in range(len(node_tags))]
    assert len(points) == len(set(points)), "a contact has two sets of nodes"
    by_tag = dict(zip(node_tags, points))
    tets = rmsh.model.mesh.getElements(3)[2][0]
    tets = [tets[i : i + 4] for i in range(0, len(tets), 4)]
    approx(sum(tet_volume([by_tag[n] for n in t]) for t in tets), 2.0, 1e-9)
    uses = {}
    for t in tets:
        for skip in range(4):
            face = tuple(sorted(n for i, n in enumerate(t) if i != skip))
            uses[face] = uses.get(face, 0) + 1
    assert all(
        any(all(abs(by_tag[n][d] - side) < 1e-9 for n in face) for d, side in
            [(0, 0.0), (0, 2.0), (1, 0.0), (1, 1.0), (2, 0.0), (2, 1.0)])
        for face, count in uses.items() if count == 1
    ), "a face inside the assembly has no neighbour"
    rmsh.model.remove()
    rmsh.model.setCurrent("e2e")

    # ── options surface ──────────────────────────────────────────────
    rmsh.option.setNumber("Mesh.MeshSizeMax", 0.3)
    approx(rmsh.option.getNumber("Mesh.MeshSizeMax"), 0.3, 1e-12)
    rmsh.option.restoreDefaults()

    # ── logger ───────────────────────────────────────────────────────
    rmsh.logger.start()
    rmsh.logger.stop()
    logs = rmsh.logger.get()
    assert isinstance(logs, list)

    assert rmsh.finalize() is None
    print("E2E OK")


if __name__ == "__main__":
    sys.exit(main())
