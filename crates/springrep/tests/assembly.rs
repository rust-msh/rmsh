//! Conforming meshes of solids that touch.

use std::collections::HashMap;

use rmsh_algo::{MeshParams, inspect_volume_mesh};
use rmsh_model::{ElementType, Mesh};
use rmsh_springrep::{
    PartsMesh, RemeshOptions, Solid, boolean, fragment, measure, mesh_parts, primitives,
};

const SIZE: f64 = 0.2;

fn mesh(parts: &[&Solid]) -> PartsMesh {
    let params = MeshParams::with_size(SIZE);
    mesh_parts(parts, &RemeshOptions::with_size(SIZE), Some(&params)).unwrap()
}

fn cube(origin: [f64; 3], size: [f64; 3]) -> Solid {
    primitives::box_solid(origin, size).unwrap()
}

/// The tetrahedra of one part.
fn part(m: &PartsMesh, k: usize) -> Mesh {
    let mut out = Mesh::new();
    out.nodes = m.mesh.nodes.clone();
    for (e, &p) in m.mesh.elements.iter().zip(&m.part_of) {
        if p == k && e.etype == ElementType::Tetrahedron4 {
            out.add_element(e.clone());
        }
    }
    out
}

/// Every triangle bounds the tetrahedra on its sides and no other face is free.
/// Returns the area shared by two parts.
fn check(m: &PartsMesh, parts: usize) -> f64 {
    let mut faces: HashMap<Vec<u64>, Vec<usize>> = HashMap::new();
    let mut triangles = Vec::new();
    for (e, &p) in m.mesh.elements.iter().zip(&m.part_of) {
        if e.etype == ElementType::Triangle3 {
            triangles.push(e.node_ids.to_vec());
            continue;
        }
        for skip in 0..4 {
            let mut f: Vec<u64> = (0..4)
                .filter(|&k| k != skip)
                .map(|k| e.node_ids[k])
                .collect();
            f.sort_unstable();
            faces.entry(f).or_default().push(p);
        }
    }
    let mut boundary = 0;
    let mut shared = 0.0;
    for t in &triangles {
        let mut key = t.clone();
        key.sort_unstable();
        let sides = &faces[&key];
        if sides.len() == 2 {
            assert_ne!(sides[0], sides[1]);
            let [a, b, c] = [0, 1, 2].map(|k| m.mesh.nodes[&t[k]].position);
            shared += (b - a).cross(&(c - a)).norm() / 2.0;
        } else {
            boundary += 1;
        }
    }
    assert_eq!(faces.values().filter(|s| s.len() == 1).count(), boundary);
    let across = faces.values().filter(|s| s.len() == 2 && s[0] != s[1]);
    assert_eq!(across.count(), triangles.len() - boundary);
    for k in 0..parts {
        let report = inspect_volume_mesh(&part(m, k));
        assert!(report.min_dihedral_deg > 10.0, "part {k}: {report:?}");
    }
    shared
}

#[test]
fn boxes_that_touch_over_part_of_a_face_share_it() {
    let (a, b) = (cube([0.0; 3], [1.0; 3]), cube([1.0, 0.5, 0.5], [1.0; 3]));
    let m = mesh(&[&a, &b]);
    assert!((check(&m, 2) - 0.25).abs() < 1e-9);
    for k in 0..2 {
        assert!((inspect_volume_mesh(&part(&m, k)).volume - 1.0).abs() < 1e-9);
    }
}

#[test]
fn four_boxes_around_an_edge_share_all_faces() {
    let boxes = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]];
    let boxes = boxes.map(|[x, y]| cube([x, y, 0.0], [1.0; 3]));
    let m = mesh(&boxes.each_ref());
    assert!((check(&m, 4) - 4.0).abs() < 1e-9);
    // the edge all four share has one set of nodes
    let on_axis = m.mesh.nodes.values().map(|n| n.position);
    let mut heights: Vec<f64> = on_axis
        .filter(|p| p.x == 1.0 && p.y == 1.0)
        .map(|p| p.z)
        .collect();
    let count = heights.len();
    heights.sort_by(f64::total_cmp);
    heights.dedup();
    assert!(count > 2 && heights.len() == count, "{heights:?}");
}

#[test]
fn a_ball_and_a_rod_share_their_curved_contacts() {
    let block = cube([0.0; 3], [1.0; 3]);
    let ball = primitives::sphere([0.5; 3], 0.3).unwrap();
    let rod = primitives::cylinder([0.5, 0.5, 0.0], [0.0, 0.0, 1.0], 0.25).unwrap();
    for (inner, area) in [
        (ball, 4.0 * std::f64::consts::PI * 0.09),
        (rod, 2.0 * std::f64::consts::PI * 0.25),
    ] {
        let hollow = boolean::difference(&block, &inner).unwrap();
        let m = mesh(&[&hollow, &inner]);
        let shared = check(&m, 2);
        assert!((shared / area - 1.0).abs() < 0.05, "{shared} of {area}");
        // no gap: the parts fill the block
        let volume: f64 = (0..2)
            .map(|k| inspect_volume_mesh(&part(&m, k)).volume)
            .sum();
        assert!((volume - 1.0).abs() < 1e-9, "{volume}");
    }
}

#[test]
fn fragment_splits_overlapping_solids() {
    let (a, b) = (cube([0.0; 3], [1.0; 3]), cube([0.5, 0.0, 0.0], [1.0; 3]));
    let out = fragment(&[&a, &b]).unwrap();
    assert_eq!(out.sources, [vec![0], vec![0, 1], vec![1]]);
    for piece in &out.pieces {
        assert!((measure::volume(piece).abs() - 0.5).abs() < 1e-9);
    }
    let m = mesh(&out.pieces.iter().collect::<Vec<_>>());
    assert!((check(&m, 3) - 2.0).abs() < 1e-9);
}

#[test]
fn fragment_separates_the_ends_a_slab_cuts_off() {
    let rod = primitives::cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 2.0], 0.3).unwrap();
    let slab = cube([-1.0, -1.0, -0.25], [2.0, 2.0, 0.5]);
    let out = fragment(&[&rod, &slab]).unwrap();
    assert_eq!(out.sources, [vec![0], vec![0], vec![0, 1], vec![1]]);
    let m = mesh(&out.pieces.iter().collect::<Vec<_>>());
    check(&m, 4);
}

#[test]
fn overlapping_parts_are_refused() {
    let (a, b) = (cube([0.0; 3], [1.0; 3]), cube([0.5, 0.0, 0.0], [1.0; 3]));
    assert!(mesh_parts(&[&a, &b], &RemeshOptions::with_size(SIZE), None).is_err());
}
