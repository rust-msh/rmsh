//! Projected surface smoothing (fairing).
//!
//! A kernel display tessellation is watertight but not necessarily a quality
//! surface mesh. Laplacian smoothing moves every node toward the average of
//! its edge neighbours, then a caller-supplied projection restores it to the
//! geometry. Connectivity is unchanged, so the mesh stays watertight; only
//! the node positions move.
//!
//! The projection is what keeps the domain on the geometry: for a closed
//! surface, plain Laplacian smoothing shrinks it, and the projection undoes
//! that. For a planar surface the identity projection is exact.

use std::collections::{BTreeMap, BTreeSet};

use rmsh_model::{Mesh, Node};

/// Smooth `mesh` for `iterations` rounds, moving each node a fraction
/// `lambda` toward its edge-neighbour average, then applying `project`.
///
/// Every node is treated as a surface node. The element connectivity is
/// preserved verbatim. A `lambda` outside `[0, 1]` is clamped.
pub fn smooth_surface(
    mesh: &Mesh,
    project: impl Fn([f64; 3]) -> [f64; 3],
    iterations: usize,
    lambda: f64,
) -> Mesh {
    let lambda = lambda.clamp(0.0, 1.0);
    if iterations == 0 || lambda == 0.0 || mesh.elements.is_empty() {
        return mesh.clone();
    }

    // Undirected edge adjacency.
    let mut neighbours: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for element in &mesh.elements {
        let ids = &element.node_ids;
        for i in 0..ids.len() {
            let a = ids[i];
            let b = ids[(i + 1) % ids.len()];
            if a != b {
                neighbours.entry(a).or_default().insert(b);
                neighbours.entry(b).or_default().insert(a);
            }
        }
    }

    let mut positions: BTreeMap<u64, [f64; 3]> = mesh
        .nodes
        .iter()
        .map(|(id, node)| (*id, [node.position.x, node.position.y, node.position.z]))
        .collect();

    for _ in 0..iterations {
        let mut next = positions.clone();
        for (id, adjacent) in &neighbours {
            if adjacent.is_empty() {
                continue;
            }
            let Some(&current) = positions.get(id) else {
                continue;
            };
            let mut sum = [0.0_f64; 3];
            for other in adjacent {
                if let Some(&q) = positions.get(other) {
                    sum[0] += q[0];
                    sum[1] += q[1];
                    sum[2] += q[2];
                }
            }
            let count = adjacent.len() as f64;
            let moved = [
                current[0] + lambda * (sum[0] / count - current[0]),
                current[1] + lambda * (sum[1] / count - current[1]),
                current[2] + lambda * (sum[2] / count - current[2]),
            ];
            next.insert(*id, project(moved));
        }
        positions = next;
    }

    let mut out = Mesh::new();
    for (id, p) in positions {
        out.add_node(Node::new(id, p[0], p[1], p[2]));
    }
    for element in &mesh.elements {
        out.add_element(element.clone());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn normalize(p: [f64; 3]) -> [f64; 3] {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if n > 0.0 {
            [p[0] / n, p[1] / n, p[2] / n]
        } else {
            p
        }
    }

    #[test]
    fn smoothing_keeps_connectivity_and_projects_every_node() {
        let mesh = crate::corpus::box_surface([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let before = mesh.clone();
        let smoothed = smooth_surface(&mesh, normalize, 5, 0.5);
        assert_eq!(smoothed.elements.len(), before.elements.len());
        assert_eq!(smoothed.nodes.len(), before.nodes.len());
        for node in smoothed.nodes.values() {
            let r = (node.position.x.powi(2)
                + node.position.y.powi(2)
                + node.position.z.powi(2))
            .sqrt();
            assert!((r - 1.0).abs() < 1.0e-9, "node off the sphere: {r}");
        }
        // A non-regular projected cube must actually move.
        let moved = smoothed.nodes.values().any(|node| {
            let old = before.nodes[&node.id].position;
            (old.x - node.position.x).abs() > 1.0e-6
                || (old.y - node.position.y).abs() > 1.0e-6
                || (old.z - node.position.z).abs() > 1.0e-6
        });
        assert!(moved, "smoothing did not move any node");
    }

    #[test]
    fn zero_iterations_is_the_identity() {
        let mesh = crate::corpus::box_surface([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let same = smooth_surface(&mesh, normalize, 0, 0.5);
        assert_eq!(same.nodes.len(), mesh.nodes.len());
        for node in same.nodes.values() {
            let old = mesh.nodes[&node.id].position;
            assert_eq!(old, node.position);
        }
    }
}
