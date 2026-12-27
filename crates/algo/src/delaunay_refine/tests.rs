//! End-to-end tests of the candidate mesher: boundary recovery on planar
//! grids (exactly coplanar facets and diagonals), volume preservation,
//! boundary node ids kept, and refinement on a closed curved surface.

use std::collections::{HashMap, HashSet};

use super::*;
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

/// Sorted node-id triples of every face of the tetrahedral mesh.
fn tet_faces(mesh: &Mesh) -> HashSet<[u64; 3]> {
    let mut set = HashSet::new();
    for e in &mesh.elements {
        if e.etype != ElementType::Tetrahedron4 {
            continue;
        }
        for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)] {
            let mut k = [e.node_ids[a], e.node_ids[b], e.node_ids[c]];
            k.sort_unstable();
            set.insert(k);
        }
    }
    set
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

/// The Bowyer–Watson boundary-edge insertion (`split_edge_bw`) bisects a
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
