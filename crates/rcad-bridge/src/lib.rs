//! rmsh bridge to the open-source rcad kernel: the [`rmsh_algo::GeometrySource`]
//! adapter ([`RcadGeometrySource`]).
//!
//! # Layering (charter, ROADMAP §0)
//!
//! The dependency direction is rmsh → rcad: this crate depends on rmsh-algo
//! (the [`rmsh_algo::GeometrySource`] trait), rmsh-model (the mesh data model,
//! re-exported from `rcad-mesh`) and rcad-core (the neutral [`rcad_core::Body`]
//! boundary); rmsh-algo itself stays zero-rcad. This crate is the ONLY
//! sanctioned place where an rmsh-adjacent implementation touches rcad types.
//!
//! On top of the neutral surface conversion (`rcad_core::mesh_convert::surface_mesh`,
//! re-exported through rmsh-model) this crate carries the body → volume mesh
//! bridge ([`brep_to_volume_mesh`]) and the no-solver mesh validation
//! ([`inspect_volume_mesh`]). It is the general meshing half only: the CAE
//! contract projection belongs to the domain consumer (see the rmsh ROADMAP
//! §0 dependency whitelist).

pub mod brep_to_volume;
pub mod geometry_source;

#[cfg(test)]
mod brep_walk_consumability;
#[cfg(test)]
pub(crate) mod test_support;

pub use brep_to_volume::{BridgeError, VolumeMeshReport, brep_to_volume_mesh, inspect_volume_mesh};
pub use geometry_source::RcadGeometrySource;
// The bridge's public signature names `MeshParams`; re-export it so a
// consumer needs only this crate (rmsh-algo stays an internal dependency).
pub use rmsh_algo::MeshParams;
