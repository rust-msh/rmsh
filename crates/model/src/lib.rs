//! rmsh mesh-product model surface.
//!
//! The shared finite-element mesh data model ([`Mesh`], [`Node`],
//! [`Element`], [`ElementType`], the MSH partition semantics) is defined
//! ONCE in `rcad-mesh` and re-exported here, so the mesh product and the
//! geometry kernel import the same types. What stays in this crate is the
//! Gmsh-style geometry topology model ([`GModel`] and its entities), which
//! is rmsh-specific and has no rcad counterpart.

pub mod topology;

pub use rcad_mesh::{
    Element, ElementType, GhostElement, GhostEntity, Mesh, Node, PartitionInfo, PartitionedEntity,
    PeriodicLink, Point3, Vector3, gmsh_node_count,
};
/// The geometry-body -> FEA surface mesh bridge (rmsh's single import path).
/// `rcad-core` owns the neutral display triangulation; `rcad-mesh` owns the
/// FEA data model; this adapter mounts the body's triangle arrays as a
/// deduplicated `rcad_mesh::Mesh`.
pub fn surface_mesh(body: &rcad_core::Body) -> Mesh {
    let (nodes, indices) = body.triangle_arrays();
    rcad_mesh::mesh_from_triangles(&nodes, &indices)
}

// Backward compatibility aliases
pub use topology::{TopoEdge, TopoFace, TopoSelection, TopoVertex, TopoVolume, Topology};
pub use topology::{GEdge, GFace, GModel, GRegion, GSelection, GVertex};
