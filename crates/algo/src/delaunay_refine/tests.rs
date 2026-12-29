//! End-to-end tests of the candidate mesher: boundary recovery on planar
//! grids (exactly coplanar facets and diagonals), volume preservation,
//! boundary node ids kept, and refinement on a closed curved surface.

use std::collections::HashMap;

use super::boundary::Boundary;
use super::*;
use crate::hxt_3d::Hxt3D;
use crate::traits::{MeshParams, Mesher3D};
use rmsh_model::{Element, ElementType, Mesh, Node};

/// The unit cube surface (8 nodes, 12 triangles).
fn cube_surface() -> Mesh {
    let mut mesh = Mesh::new();
    for k in 0..8u64 {
        let p = [
            if k & 1 != 0 { 1.0 } else { 0.0 },
            if k & 2 != 0 { 1.0 } else { 0.0 },
            if k & 4 != 0 { 1.0 } else { 0.0 },
        ];
        mesh.add_node(Node::new(k + 1, p[0], p[1], p[2]));
    }
    let tris: [[u64; 3]; 12] = [
        [0, 2, 1],
        [2, 3, 1],
        [4, 5, 6],
        [5, 7, 6],
        [0, 6, 2],
        [0, 4, 6],
        [1, 3, 7],
        [1, 7, 5],
        [0, 1, 5],
        [0, 5, 4],
        [2, 7, 3],
        [2, 6, 7],
    ];
    for (k, t) in tris.iter().enumerate() {
        mesh.add_element(Element::new(
            k as u64 + 1,
            ElementType::Triangle3,
            vec![t[0] + 1, t[1] + 1, t[2] + 1],
        ));
    }
    mesh
}

/// The node of a grid point, created on first use.
fn grid_node(
    mesh: &mut Mesh,
    key: [u32; 3],
    n: usize,
    index: &mut HashMap<[u32; 3], u64>,
    next_id: &mut u64,
) -> u64 {
    if let Some(&id) = index.get(&key) {
        return id;
    }
    *next_id += 1;
    let p = [
        key[0] as f64 / n as f64,
        key[1] as f64 / n as f64,
        key[2] as f64 / n as f64,
    ];
    mesh.add_node(Node::new(*next_id, p[0], p[1], p[2]));
    index.insert(key, *next_id);
    *next_id
}

/// The unit cube with every face split into `n x n` squares (two triangles
/// each): exactly coplanar facets, diagonals and grid points.
fn gridded_cube_surface(n: usize) -> Mesh {
    let mut mesh = Mesh::new();
    let mut index: HashMap<[u32; 3], u64> = HashMap::new();
    let mut next_id = 0u64;
    let mut tri_id = 0u64;
    for axis in 0..3 {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        for side in 0..2 {
            for i in 0..n {
                for j in 0..n {
                    let corner = |d: [usize; 2]| -> [u32; 3] {
                        let mut key = [0u32; 3];
                        key[axis] = side as u32 * n as u32;
                        key[b] = (i + d[0]) as u32;
                        key[c] = (j + d[1]) as u32;
                        key
                    };
                    let coords = [
                        corner([0, 0]),
                        corner([1, 0]),
                        corner([1, 1]),
                        corner([0, 1]),
                    ];
                    let ids: Vec<u64> = coords
                        .iter()
                        .map(|&k| grid_node(&mut mesh, k, n, &mut index, &mut next_id))
                        .collect();
                    // outward: the natural order points along +axis
                    let poly = if side == 1 {
                        [ids[0], ids[1], ids[2], ids[3]]
                    } else {
                        [ids[0], ids[3], ids[2], ids[1]]
                    };
                    for tri in [[poly[0], poly[1], poly[2]], [poly[0], poly[2], poly[3]]] {
                        tri_id += 1;
                        mesh.add_element(Element::new(
                            tri_id,
                            ElementType::Triangle3,
                            tri.to_vec(),
                        ));
                    }
                }
            }
        }
    }
    mesh
}

/// An icosphere (`level` subdivisions of the icosahedron, radius 1).
fn icosphere(level: usize) -> Mesh {
    let (phi, inv) = (
        1.6180339887498949f64,
        1.0 / (1.0f64 + 1.6180339887498949f64 * 1.6180339887498949f64 + 1.0f64).sqrt(),
    );
    let mut verts: Vec<[f64; 3]> = vec![
        [-1.0, phi, 0.0],
        [1.0, phi, 0.0],
        [-1.0, -phi, 0.0],
        [1.0, -phi, 0.0],
        [0.0, -1.0, phi],
        [0.0, 1.0, phi],
        [0.0, -1.0, -phi],
        [0.0, 1.0, -phi],
        [phi, 0.0, -1.0],
        [phi, 0.0, 1.0],
        [-phi, 0.0, -1.0],
        [-phi, 0.0, 1.0],
    ]
    .iter()
    .map(|p| [p[0] * inv, p[1] * inv, p[2] * inv])
    .collect();
    let mut tris: Vec<[usize; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    for _ in 0..level {
        let mut mid: HashMap<(usize, usize), usize> = HashMap::new();
        let mut next = Vec::new();
        for t in &tris {
            let mut m = [0usize; 3];
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let key = (a.min(b), a.max(b));
                m[k] = *mid.entry(key).or_insert_with(|| {
                    let p = [
                        verts[a][0] + verts[b][0],
                        verts[a][1] + verts[b][1],
                        verts[a][2] + verts[b][2],
                    ];
                    let l = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                    verts.push([p[0] / l, p[1] / l, p[2] / l]);
                    verts.len() - 1
                });
            }
            next.push([t[0], m[0], m[2]]);
            next.push([t[1], m[1], m[0]]);
            next.push([t[2], m[2], m[1]]);
            next.push([m[0], m[1], m[2]]);
        }
        tris = next;
    }
    let mut mesh = Mesh::new();
    for (k, p) in verts.iter().enumerate() {
        mesh.add_node(Node::new(k as u64 + 1, p[0], p[1], p[2]));
    }
    for (k, t) in tris.iter().enumerate() {
        mesh.add_element(Element::new(
            k as u64 + 1,
            ElementType::Triangle3,
            vec![t[0] as u64 + 1, t[1] as u64 + 1, t[2] as u64 + 1],
        ));
    }
    mesh
}

fn volume6(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let p = [a[0] - d[0], a[1] - d[1], a[2] - d[2]];
    let q = [b[0] - d[0], b[1] - d[1], b[2] - d[2]];
    let r = [c[0] - d[0], c[1] - d[1], c[2] - d[2]];
    p[0] * (q[1] * r[2] - q[2] * r[1])
        + p[1] * (q[2] * r[0] - q[0] * r[2])
        + p[2] * (q[0] * r[1] - q[1] * r[0])
}

fn node_pos(mesh: &Mesh, id: u64) -> [f64; 3] {
    let n = mesh.nodes.get(&id).expect("node");
    [n.position.x, n.position.y, n.position.z]
}

/// The signed volume of the triangulated surface (positive when outward).
fn surface_volume(mesh: &Mesh) -> f64 {
    let mut v = 0.0;
    for e in &mesh.elements {
        if e.etype == ElementType::Triangle3 {
            let a = node_pos(mesh, e.node_ids[0]);
            let b = node_pos(mesh, e.node_ids[1]);
            let c = node_pos(mesh, e.node_ids[2]);
            v += volume6(a, b, c, [0.0; 3]);
        }
    }
    v / 6.0
}

/// The volume of the tetrahedral mesh (absolute values).
fn tet_volume(mesh: &Mesh) -> f64 {
    let mut v = 0.0;
    for e in &mesh.elements {
        if e.etype == ElementType::Tetrahedron4 {
            let p = [
                node_pos(mesh, e.node_ids[0]),
                node_pos(mesh, e.node_ids[1]),
                node_pos(mesh, e.node_ids[2]),
                node_pos(mesh, e.node_ids[3]),
            ];
            v += volume6(p[0], p[1], p[2], p[3]).abs() / 6.0;
        }
    }
    v
}

/// The area of the closed boundary of a tetrahedral mesh: the faces
/// belonging to exactly one tetrahedron. Coplanar input regions may be
/// re-triangulated, so the area — not the input triangles — is the
/// invariant that must be preserved.
fn boundary_area(mesh: &Mesh) -> f64 {
    let mut count: std::collections::HashMap<[u64; 3], usize> = std::collections::HashMap::new();
    for e in &mesh.elements {
        if e.etype != ElementType::Tetrahedron4 {
            continue;
        }
        for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)] {
            let mut k = [e.node_ids[a], e.node_ids[b], e.node_ids[c]];
            k.sort_unstable();
            *count.entry(k).or_default() += 1;
        }
    }
    let mut area = 0.0;
    for (k, n) in count {
        if n != 1 {
            continue;
        }
        let p = [
            node_pos(mesh, k[0]),
            node_pos(mesh, k[1]),
            node_pos(mesh, k[2]),
        ];
        let u = [p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]];
        let v = [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]];
        let c = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        area += 0.5 * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    }
    area
}

/// The area of the input triangulated surface.
fn surface_area(mesh: &Mesh) -> f64 {
    let mut area = 0.0;
    for e in &mesh.elements {
        if e.etype != ElementType::Triangle3 {
            continue;
        }
        let p = [
            node_pos(mesh, e.node_ids[0]),
            node_pos(mesh, e.node_ids[1]),
            node_pos(mesh, e.node_ids[2]),
        ];
        let u = [p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]];
        let v = [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]];
        let c = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        area += 0.5 * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    }
    area
}

#[test]
fn cube_surface_is_recovered_exactly() {
    let surface = cube_surface();
    let expected = surface_volume(&surface);
    assert!(
        (expected - 1.0).abs() < 1e-12,
        "the cube surface must be outward"
    );
    let (mesh, stats) =
        Mesher::tetrahedralize(&surface, &RefineParams::default()).expect("the pipeline runs");
    assert!(!mesh.elements.is_empty());
    assert!(
        (tet_volume(&mesh) - 1.0).abs() < 1e-9,
        "the volume is preserved"
    );
    assert!(
        (boundary_area(&mesh) - surface_area(&surface)).abs() < 1e-9,
        "the boundary area is preserved"
    );
    // every input node id is kept
    for id in surface.nodes.keys() {
        assert!(
            mesh.nodes.contains_key(id),
            "boundary node {id} was dropped"
        );
    }
    assert_eq!(stats.boundary_vertices, 8);
    println!(
        "cube: tets={} flips={} ins={}",
        mesh.elements.len(),
        stats.flips,
        stats.interior_vertices
    );
}

#[test]
fn gridded_cube_surface_recovers_the_planar_regions() {
    for n in [2usize, 3] {
        let surface = gridded_cube_surface(n);
        let (mesh, stats) =
            Mesher::tetrahedralize(&surface, &RefineParams::default()).expect("the pipeline runs");
        assert!(
            (tet_volume(&mesh) - 1.0).abs() < 1e-9,
            "the volume is preserved (n = {n})"
        );
        assert!(
            (boundary_area(&mesh) - 6.0).abs() < 1e-9,
            "the six unit faces are the boundary (n = {n})"
        );
        for id in surface.nodes.keys() {
            assert!(
                mesh.nodes.contains_key(id),
                "boundary node {id} was dropped"
            );
        }
        println!(
            "grid {n}: surface tris={}, tets={}, flips={}, seg splits={}, facet splits={}",
            surface.elements.len(),
            mesh.elements.len(),
            stats.flips,
            stats.segment_splits,
            stats.facet_splits
        );
    }
}

#[test]
fn icosphere_is_recovered_and_refined() {
    let surface = icosphere(1);
    let mut expected = surface_volume(&surface);
    if expected < 0.0 {
        expected = -expected;
    }
    let (mesh, stats) =
        Mesher::tetrahedralize(&surface, &RefineParams::default()).expect("the pipeline runs");
    assert!(
        (tet_volume(&mesh) - expected).abs() < 1e-9 * expected.max(1.0),
        "the volume is preserved"
    );
    assert!(
        (boundary_area(&mesh) - surface_area(&surface)).abs() < 1e-9,
        "the curved boundary is recovered exactly"
    );
    for id in surface.nodes.keys() {
        assert!(
            mesh.nodes.contains_key(id),
            "boundary node {id} was dropped"
        );
    }
    // the radius-edge target holds almost everywhere
    let mut ratios: Vec<f64> = mesh
        .elements
        .iter()
        .filter(|e| e.etype == ElementType::Tetrahedron4)
        .map(|e| {
            let p = [
                node_pos(&mesh, e.node_ids[0]),
                node_pos(&mesh, e.node_ids[1]),
                node_pos(&mesh, e.node_ids[2]),
                node_pos(&mesh, e.node_ids[3]),
            ];
            crate::tet_complex::tet_quality(p).radius_edge()
        })
        .collect();
    ratios.sort_by(|a, b| a.total_cmp(b));
    let p95 = ratios[(ratios.len() as f64 * 0.95) as usize];
    println!(
        "icosphere: surface tris={}, tets={}, interior={}, rejected={}, p95={p95:.3}, flips={}, sliver repairs={}",
        surface.elements.len(),
        mesh.elements.len(),
        stats.interior_vertices,
        stats.rejected_insertions,
        stats.flips,
        stats.slivers_repaired
    );
    assert!(
        p95 < 2.0,
        "refinement must bring the p95 radius-edge ratio down: {p95}"
    );
}

/// The pipeline leaves a topologically consistent complex (Euler
/// characteristic, stars, face index, orientations).
#[test]
fn stages_keep_the_complex_consistent() {
    for surface in [cube_surface(), gridded_cube_surface(2), icosphere(1)] {
        let boundary = boundary::Boundary::from_mesh(&surface).expect("a valid boundary");
        let mut m = Mesher::new(boundary).expect("the initial complex");
        recover::recover_boundary(&mut m).expect("recovery");
        assert_eq!(missing(&m), 0, "every facet exists after recovery");
        recover::carve(&mut m).expect("carving");
        m.cx.verify().expect("a consistent complex after carving");
        refine::refine(&mut m, &RefineParams::default()).expect("refinement");
        m.cx.verify()
            .expect("a consistent complex after refinement");
        optimize::optimize(&mut m, &RefineParams::default()).expect("optimization");
        m.cx.verify()
            .expect("a consistent complex after optimization");
        let mesh = m.to_mesh().expect("the mesh");
        assert!((tet_volume(&mesh) - surface_volume(&surface).abs()).abs() < 1e-9);
    }
}

/// The number of curved facets that are not faces of the complex.
fn missing(m: &Mesher) -> usize {
    m.singles.iter().filter(|f| !m.face_exists(**f)).count()
}

/// The boundary-bisection refinement (TetGen's `rejflag = 3`) keeps the
/// volume, the boundary area and the complex consistent.
#[test]
fn boundary_bisection_keeps_the_mesh_valid() {
    for surface in [cube_surface(), gridded_cube_surface(2), icosphere(1)] {
        let params = RefineParams {
            bisect_boundary: true,
            ..RefineParams::default()
        };
        let boundary = boundary::Boundary::from_mesh(&surface).expect("a valid boundary");
        let mut m = Mesher::new(boundary).expect("the initial complex");
        recover::recover_boundary(&mut m).expect("recovery");
        recover::carve(&mut m).expect("carving");
        refine::refine(&mut m, &params).expect("refinement");
        m.cx.verify().expect("a consistent complex after bisection");
        optimize::optimize(&mut m, &params).expect("optimization");
        m.cx.verify()
            .expect("a consistent complex after optimization");
        let mesh = m.to_mesh().expect("the mesh");
        assert!(
            (tet_volume(&mesh) - surface_volume(&surface).abs()).abs() < 1e-9,
            "the volume is preserved"
        );
        assert!(
            (boundary_area(&mesh) - surface_area(&surface)).abs() < 1e-9,
            "the boundary area is preserved"
        );
    }
}

/// The Bowyer–Watson boundary-edge insertion (`plan_split`) bisects a
/// segment in place, keeps the complex consistent and preserves the volume
/// and the boundary.
#[test]
fn split_edge_is_a_valid_insertion() {
    for surface in [cube_surface(), gridded_cube_surface(2)] {
        let boundary = boundary::Boundary::from_mesh(&surface).expect("a valid boundary");
        let mut m = Mesher::new(boundary).expect("the initial complex");
        recover::recover_boundary(&mut m).expect("recovery");
        recover::carve(&mut m).expect("carving");
        m.cx.verify().expect("consistent after carving");
        let seg = m
            .segments
            .iter()
            .copied()
            .find(|&[a, b]| m.cx.has_edge(a, b));
        let Some([a, b]) = seg else {
            continue;
        };
        let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
        let mid = [
            (pa[0] + pb[0]) * 0.5,
            (pa[1] + pb[1]) * 0.5,
            (pa[2] + pb[2]) * 0.5,
        ];
        let v = recover::split_segment(&mut m, a, b, Some(mid), true).expect("the split succeeds");
        assert!(
            m.cx.has_edge(a, v) && m.cx.has_edge(v, b),
            "the segment is bisected"
        );
        m.cx.verify().expect("consistent after the split");
        let mesh = m.to_mesh().expect("the mesh");
        assert!(
            (tet_volume(&mesh) - surface_volume(&surface).abs()).abs() < 1e-9,
            "the volume is preserved"
        );
        assert!(
            (boundary_area(&mesh) - surface_area(&surface)).abs() < 1e-9,
            "the boundary is preserved"
        );
    }
}

/// A recovered and carved icosphere: every facet is slanted, so the points
/// computed on them are off their planes by a rounding.
fn carved_icosphere(level: usize) -> Mesher {
    let boundary = boundary::Boundary::from_mesh(&icosphere(level)).expect("a valid boundary");
    let mut m = Mesher::new(boundary).expect("the initial complex");
    recover::recover_boundary(&mut m).expect("recovery");
    recover::carve(&mut m).expect("carving");
    m
}

/// Every face with a single tetrahedron is a constrained boundary face.
fn assert_boundary_is_constrained(m: &Mesher, when: &str) {
    for t in m.cx.alive_tets() {
        for i in 0..4 {
            if m.cx.face_neighbor(t, i).is_none() {
                assert!(
                    m.cx.face_constrained(t, i),
                    "a boundary face lost its constraint {when}"
                );
            }
        }
    }
}

/// Splitting a slanted facet replaces it by its three parts. Leaving it to
/// the predicates kept the facet and put a flat tetrahedron behind it.
#[test]
fn a_slanted_facet_is_split_without_a_flat_tetrahedron() {
    let mut m = carved_icosphere(1);
    let facets = m.singles.clone();
    let mut splits = 0;
    for f in facets {
        let Some(v) = recover::split_facet(&mut m, f) else {
            continue;
        };
        splits += 1;
        assert!(!m.face_exists(f), "the split facet is gone");
        for k in 0..3 {
            let part = face_key([f[k], f[(k + 1) % 3], v]);
            assert!(m.cx.has_face(part) && m.cx.is_constrained(part));
        }
    }
    assert!(splits > 20, "only {splits} facets were split");
    m.cx.verify().expect("consistent after the splits");
    // (the symmetric interior has flat tetrahedra of its own, but none may
    // lie along the boundary)
    for t in m.cx.alive_tets().filter(|&t| m.is_flat(t)) {
        assert!(
            (0..4).all(|i| m.cx.face_neighbor(t, i).is_some()),
            "a flat tetrahedron lies along the boundary"
        );
    }
    assert_boundary_is_constrained(&m, "in a facet split");
}

/// The boundary stays protected through every stage, so neither the volume
/// nor the shape of a curved domain drifts.
#[test]
fn a_curved_boundary_stays_constrained_through_every_stage() {
    let mut m = carved_icosphere(2);
    let volume = m.volume();
    assert_boundary_is_constrained(&m, "in the carving");
    let params = RefineParams {
        bisect_boundary: true,
        ..RefineParams::default()
    };
    refine::refine(&mut m, &params).expect("refinement");
    assert_boundary_is_constrained(&m, "in the refinement");
    assert!((m.volume() - volume).abs() < 1e-12 * volume);
    optimize::optimize(&mut m, &params).expect("optimization");
    assert_boundary_is_constrained(&m, "in the optimization");
    assert!((m.volume() - volume).abs() < 1e-12 * volume);
}

/// Restoring the Delaunay property by flips ends, and ends Delaunay when
/// nothing is constrained.
#[test]
fn lawson_flips_restore_the_delaunay_property() {
    let boundary = boundary::Boundary::from_mesh(&icosphere(2)).expect("a valid boundary");
    let mut m = Mesher::new(boundary).expect("the initial complex");
    m.cx.verify_delaunay().expect("Delaunay after insertion");
    // disturb it: every flip that is geometrically possible, once
    let mut disturbed = 0;
    for t in m.cx.alive_tets().collect::<Vec<_>>() {
        if m.cx.is_alive(t) && m.cx.flip23(t, 0).is_ok() {
            disturbed += 1;
        }
    }
    assert!(disturbed > 10, "only {disturbed} flips were possible");
    let count = |m: &Mesher| {
        let mut open = 0;
        for t in m.cx.alive_tets() {
            for i in 0..4 {
                let Some(nb) = m.cx.face_neighbor(t, i) else {
                    continue;
                };
                let face = m.cx.face(t, i);
                let apex = m.cx.vertices_of(nb).into_iter().find(|v| !face.contains(v));
                let [a, b, c, d] = m.cx.points(t);
                let e = m.cx.pos(apex.expect("an apex"));
                open += usize::from(crate::predicates::insphere(a, b, c, d, e) == Some(1));
            }
        }
        open
    };
    let before = count(&m);
    recover::lawson(&mut m);
    m.cx.verify().expect("consistent after the flips");
    let after = count(&m);
    assert!(
        after * 10 <= before,
        "locally non-Delaunay faces: {before} -> {after}"
    );
}

/// The volume optimizer keeps the domain and does not trade away the worst
/// angle: a collapse may not undo what the relocations gained.
#[test]
fn optimizing_a_curved_mesh_keeps_the_volume_and_the_worst_angle() {
    use crate::mesh_optimize::{MeshQualityOptimizer, mesh_quality_stats};
    use crate::traits::{MeshOptimizer, OptimizeParams};
    let surface = icosphere(1);
    let (mut mesh, _) =
        Mesher::tetrahedralize(&surface, &RefineParams::default()).expect("the pipeline runs");
    let before = mesh_quality_stats(&mesh);
    MeshQualityOptimizer::new()
        .optimize(&mut mesh, &OptimizeParams::default())
        .expect("the optimizer runs");
    let after = mesh_quality_stats(&mesh);
    assert!((tet_volume(&mesh) - surface_volume(&surface).abs()).abs() < 1e-9);
    assert!(after.min_dihedral_deg >= before.min_dihedral_deg);
    assert!(after.sliver_fraction <= before.sliver_fraction);
}

/// A facet queued twice is split once: the second entry names a facet that
/// is gone, and inserting its centre again put a second vertex a rounding
/// away from the first.
#[test]
fn a_facet_queued_twice_is_split_once() {
    let mut m = carved_icosphere(1);
    m.refining = true;
    let f = m.singles[0];
    let p = m.cx.pos(f[0]);
    m.enc_facets = vec![(f, p), (f, p)];
    let vertices = m.cx.verts.len();
    assert!(refine::drain_encroachments(&mut m, &mut 10));
    assert_eq!(m.cx.verts.len(), vertices + 1);
    assert_boundary_is_constrained(&m, "in the repeated split");
}

/// The mesh filled at the element size: the domain, without a long edge, and
/// the same on one thread and on several.
#[test]
fn filling_reaches_the_size_on_any_number_of_threads() {
    for (surface, h) in [(gridded_cube_surface(8), 0.125), (icosphere(3), 0.15)] {
        let fill = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("a pool")
                .install(|| Mesher::fill(&surface, h).expect("the domain is filled"))
                .0
                .to_mesh()
        };
        let mesh = fill(1);
        assert!((tet_volume(&mesh) - surface_volume(&surface).abs()).abs() < 1e-9);
        let point = |id: &u64| {
            let p = mesh.nodes[id].position;
            [p.x, p.y, p.z]
        };
        for e in &mesh.elements {
            for (i, a) in e.node_ids.iter().enumerate() {
                for b in &e.node_ids[i + 1..] {
                    let length = dist(point(a), point(b));
                    assert!(length < 2.5 * h, "an edge of {} h", length / h);
                }
            }
        }
        let other = fill(4);
        let tets = |m: &Mesh| -> Vec<_> { m.elements.iter().map(|e| e.node_ids.clone()).collect() };
        assert!(tets(&mesh) == tets(&other), "the threads change the mesh");
        assert!(
            mesh.nodes
                .iter()
                .all(|(id, n)| other.nodes[id].position == n.position)
        );
    }
}

#[test]
fn filling_refuses_a_size_that_needs_too_many_elements() {
    let error = Mesher::fill(&cube_surface(), 1.0e-5).expect_err("10^15 elements");
    assert!(error.contains("nodes"), "{error}");
}

/// The nodes of the sides are co-circular, those of a planar face coplanar: the
/// flat tetrahedra between them must neither stay nor leave a hole.
#[test]
fn structured_surfaces_are_filled_without_losing_volume() {
    let mut ball = gridded_cube_surface(6);
    for node in ball.nodes.values_mut() {
        let d = node.position.coords.map(|x| x - 0.5);
        node.position.coords = d / (2.0 * d.norm());
    }
    let mut plate = gridded_cube_surface(8);
    for node in plate.nodes.values_mut() {
        node.position.z *= 0.06;
    }
    // new nodes may get the ids of nodes that are not on the surface
    let last = ball.nodes.keys().copied().max().expect("nodes");
    for id in last + 1..last + 200 {
        ball.add_node(Node::new(id, 9.0, 9.0, 9.0));
    }
    let mesher = Hxt3D::new().with_quality_gate();
    for (surface, h) in [(ball, 0.16), (plate, 0.125)] {
        let mesh = mesher
            .mesh_3d(&surface, &MeshParams::with_size(h))
            .expect("a mesh");
        let (volume, expected) = (tet_volume(&mesh), surface_volume(&surface));
        assert!(
            (volume / expected - 1.0).abs() < 1e-9,
            "{volume} {expected}"
        );
        let nodes = surface.nodes.iter().filter(|(_, n)| n.position.x < 9.0);
        assert!(
            nodes
                .into_iter()
                .all(|(id, n)| mesh.nodes[id].position == n.position)
        );
    }
}

/// The walls of a void point into it.
#[test]
fn the_boundary_is_oriented_out_of_the_domain() {
    let mut surface = cube_surface();
    let (nodes, elements) = (surface.nodes.len() as u64, surface.elements.len() as u64);
    let inner = cube_surface();
    for node in inner.nodes.values() {
        let p = node.position.coords.map(|x| 0.25 + 0.5 * x);
        surface.add_node(Node::new(100 * nodes + node.id, p[0], p[1], p[2]));
    }
    for e in &inner.elements {
        let ids = e.node_ids.iter().map(|id| 100 * nodes + id).collect();
        surface.add_element(Element::new(100 * elements + e.id, e.etype, ids));
    }
    let b = Boundary::from_mesh(&surface).expect("two closed surfaces");
    let volume: f64 = (b.tris.iter())
        .map(|t| t.map(|v| b.points[v as usize]))
        .map(|[p, q, r]| volume6([0.0; 3], p, q, r) / 6.0)
        .sum();
    assert!((volume.abs() - 0.875).abs() < 1e-12, "{volume}");
}
