//! Boundary-face refinement for volume meshing.
//!
//! A Delaunay fill of a coarse surface is dominated by the longest boundary
//! edges: a face's corner-to-corner diagonal becomes an edge of the fill, and
//! the flat tetrahedra anchored on it are exactly the sliver/spindle family a
//! union-preserving local optimizer cannot remove (the boundary edges are
//! frozen). Splitting each face around its centroid keeps every existing node
//! on the boundary — the domain is unchanged — while replacing that diagonal
//! with shorter centre-to-corner edges.

use rmsh_model::{Element, ElementType, Mesh, Node};

/// Split every face of `mesh` into triangles around its centroid.
///
/// One node is added per face (the average of its corner coordinates) and the
/// face is re-triangulated as a fan from that centre. The original nodes and
/// their coordinates are preserved, so the boundary geometry is unchanged for
/// planar faces; for a curved face the centre is the corner average, not a
/// projection onto the surface.
///
/// The result is still a closed manifold shell when the input is: each
/// original edge stays shared by exactly the two triangles of its two faces.
pub fn refine_faces(mesh: &Mesh) -> Mesh {
    refine_faces_with(mesh, |point| point)
}

/// Split every face around a projected centroid.
///
/// As [`refine_faces`], but the new face centre is `project(corner_average)`.
/// For a curved surface `project` should return the nearest surface point
/// (for example through a `GeometrySource`), so the added node stays on the
/// geometry instead of the chordal average.
pub fn refine_faces_with(mesh: &Mesh, project: impl Fn([f64; 3]) -> [f64; 3]) -> Mesh {
    let mut out = Mesh::new();
    for node in mesh.nodes.values() {
        out.add_node(node.clone());
    }

    let mut next_node = mesh.nodes.keys().copied().max().unwrap_or(0) + 1;
    let mut next_element = 1_u64;
    for element in &mesh.elements {
        let ids = &element.node_ids;
        if ids.len() < 3 {
            out.add_element(element.clone());
            next_element += 1;
            continue;
        }
        let mut centre = [0.0_f64; 3];
        for id in ids {
            let node = mesh.nodes.get(id).expect("element references a node");
            centre[0] += node.position.x;
            centre[1] += node.position.y;
            centre[2] += node.position.z;
        }
        let corners = ids.len() as f64;
        let centre = project([
            centre[0] / corners,
            centre[1] / corners,
            centre[2] / corners,
        ]);
        out.add_node(Node::new(next_node, centre[0], centre[1], centre[2]));
        let centre_id = next_node;
        next_node += 1;
        for i in 0..ids.len() {
            let a = ids[i];
            let b = ids[(i + 1) % ids.len()];
            out.add_element(Element::new(
                next_element,
                ElementType::Triangle3,
                vec![a, b, centre_id],
            ));
            next_element += 1;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    fn unit_cube_surface() -> Mesh {
        crate::corpus::box_surface([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
    }

    /// A closed shell: every undirected edge is shared by exactly two
    /// triangles.
    fn assert_closed(mesh: &Mesh) {
        let mut edges: HashMap<(u64, u64), u32> = HashMap::new();
        for element in &mesh.elements {
            let ids = &element.node_ids;
            for k in 0..ids.len() {
                let a = ids[k];
                let b = ids[(k + 1) % ids.len()];
                let key = if a < b { (a, b) } else { (b, a) };
                *edges.entry(key).or_insert(0) += 1;
            }
        }
        assert!(edges.values().all(|&count| count == 2));
    }

    fn max_edge_length(mesh: &Mesh) -> f64 {
        let mut max = 0.0_f64;
        for element in &mesh.elements {
            let ids = &element.node_ids;
            for k in 0..ids.len() {
                let a = &mesh.nodes[&ids[k]].position;
                let b = &mesh.nodes[&ids[(k + 1) % ids.len()]].position;
                let d = ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt();
                max = max.max(d);
            }
        }
        max
    }

    #[test]
    fn refinement_adds_one_centre_per_face_and_keeps_the_shell_closed() {
        let coarse = unit_cube_surface();
        assert_eq!(coarse.nodes.len(), 8);
        assert_eq!(coarse.elements.len(), 6);
        let fine = refine_faces(&coarse);
        assert_eq!(fine.nodes.len(), 14, "8 corners + 6 face centres");
        assert_eq!(fine.elements.len(), 24, "6 quads x 4 triangles");
        assert!(
            fine.elements
                .iter()
                .all(|e| e.etype == ElementType::Triangle3)
        );
        assert_closed(&fine);
    }

    #[test]
    fn refinement_preserves_the_corner_nodes() {
        let coarse = unit_cube_surface();
        let fine = refine_faces(&coarse);
        for (id, node) in &coarse.nodes {
            let refined = &fine.nodes[id];
            assert_eq!(refined.position, node.position);
        }
    }

    /// A naive quad split along the (a, c) diagonal, for comparison.
    fn naive_triangulate(mesh: &Mesh) -> Mesh {
        let mut out = Mesh::new();
        for node in mesh.nodes.values() {
            out.add_node(node.clone());
        }
        let mut id = 1_u64;
        for element in &mesh.elements {
            let ids = &element.node_ids;
            if ids.len() == 4 {
                out.add_element(Element::new(
                    id,
                    ElementType::Triangle3,
                    vec![ids[0], ids[1], ids[2]],
                ));
                id += 1;
                out.add_element(Element::new(
                    id,
                    ElementType::Triangle3,
                    vec![ids[0], ids[2], ids[3]],
                ));
                id += 1;
            } else {
                out.add_element(element.clone());
                id += 1;
            }
        }
        out
    }

    #[test]
    fn refinement_shortens_the_face_diagonals() {
        let coarse = unit_cube_surface();
        let naive = naive_triangulate(&coarse);
        let fine = refine_faces(&coarse);
        // A unit-cube face diagonal is sqrt(2); the refined centre-to-corner
        // edges are sqrt(2)/2 and the cube edges are 1, so the longest edge
        // drops from sqrt(2) to 1.
        assert!((max_edge_length(&naive) - std::f64::consts::SQRT_2).abs() < 1.0e-12);
        assert!((max_edge_length(&fine) - 1.0).abs() < 1.0e-12);
        assert!(max_edge_length(&fine) < max_edge_length(&naive));
    }

    #[test]
    fn projected_refinement_places_centres_on_the_surface() {
        let coarse = unit_cube_surface();
        // Project the cube to the unit sphere (a stand-in for a curved
        // surface): the added centres must land on the sphere, not the chord.
        let fine = refine_faces_with(&coarse, |p| {
            let norm = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            if norm > 0.0 {
                [p[0] / norm, p[1] / norm, p[2] / norm]
            } else {
                p
            }
        });
        for (id, node) in &fine.nodes {
            if *id > 8 {
                let r =
                    (node.position.x.powi(2) + node.position.y.powi(2) + node.position.z.powi(2))
                        .sqrt();
                assert!((r - 1.0).abs() < 1.0e-12, "centre off the sphere: {r}");
            }
        }
    }
}
