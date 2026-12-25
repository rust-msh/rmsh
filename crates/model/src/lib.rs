//! rmsh mesh-product model surface.
//!
//! The finite-element mesh data model ([`Mesh`], [`Node`], [`Element`],
//! [`ElementType`], the MSH partition semantics) is owned here, in the mesh
//! product, and is completely independent of any CAD kernel. A kernel
//! integration crate (for example `rmsh-springrep`) tessellates its own
//! geometry into this model through [`mesh_from_triangles`].
//!
//! What also lives here is the Gmsh-style geometry topology model
//! ([`GModel`] and its entities), which is rmsh-specific.

pub mod element;
pub mod mesh;
pub mod node;
pub mod partition;
pub mod topology;

pub use element::{Element, ElementType, gmsh_node_count};
pub use mesh::{Mesh, PeriodicLink};
pub use node::Node;
pub use partition::{GhostElement, GhostEntity, PartitionInfo, PartitionedEntity};
pub use topology::{GEdge, GFace, GModel, GRegion, GSelection, GVertex};

// Backward compatibility aliases
pub use topology::{TopoEdge, TopoFace, TopoSelection, TopoVertex, TopoVolume, Topology};

/// 3D point type alias
pub type Point3 = nalgebra::Point3<f64>;
/// 3D vector type alias
pub type Vector3 = nalgebra::Vector3<f64>;

/// Build a [`Mesh`] from a triangle soup.
///
/// `positions` are the vertex coordinates and `triangles` are triples of
/// indices into `positions`. Vertices that coincide exactly (bit-equal
/// coordinates) are welded to one node, so a triangle soup whose faces meet
/// along shared vertices becomes an edge-manifold shell. This is the neutral
/// door a kernel integration uses to mount its own tessellation as a mesh;
/// it names no geometry-kernel type.
pub fn mesh_from_triangles(positions: &[[f64; 3]], triangles: &[[u32; 3]]) -> Mesh {
    use std::collections::HashMap;

    let mut mesh = Mesh::new();
    // Exact-coordinate welding: (x, y, z) bits -> the node id first given to
    // that position.
    let mut weld: HashMap<(u64, u64, u64), u64> = HashMap::with_capacity(positions.len());
    let mut next_id = 1_u64;
    let mut remap = Vec::with_capacity(positions.len());
    for p in positions {
        let key = (p[0].to_bits(), p[1].to_bits(), p[2].to_bits());
        let id = *weld.entry(key).or_insert_with(|| {
            let id = next_id;
            next_id += 1;
            mesh.add_node(Node::new(id, p[0], p[1], p[2]));
            id
        });
        remap.push(id);
    }

    let mut element_id = 1_u64;
    for tri in triangles {
        let [i, j, k] = tri;
        let (Some(&a), Some(&b), Some(&c)) = (
            remap.get(*i as usize),
            remap.get(*j as usize),
            remap.get(*k as usize),
        ) else {
            continue;
        };
        mesh.add_element(Element::new(
            element_id,
            ElementType::Triangle3,
            vec![a, b, c],
        ));
        element_id += 1;
    }
    mesh
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triangle_soup_welds_shared_vertices() {
        // Two triangles sharing an edge: positions 0,1,2 and 1,2,3.
        let positions = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let triangles = [[0u32, 1, 2], [1, 2, 3]];
        let mesh = mesh_from_triangles(&positions, &triangles);
        assert_eq!(mesh.nodes.len(), 4, "shared vertices weld to one node each");
        assert_eq!(mesh.elements.len(), 2);
        for element in &mesh.elements {
            assert_eq!(element.etype, ElementType::Triangle3);
        }
    }

    #[test]
    fn triangle_soup_welds_coincident_positions_across_faces() {
        // Two triangles listing the same three coordinates independently.
        let positions = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let triangles = [[0u32, 1, 2], [3, 4, 5]];
        let mesh = mesh_from_triangles(&positions, &triangles);
        assert_eq!(mesh.nodes.len(), 3, "coincident vertices weld");
        assert_eq!(mesh.elements.len(), 2);
    }
}
