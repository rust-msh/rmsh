//! The [springrep](https://github.com/springcraft-ai/springrep) kernel
//! integration for rmsh.
//!
//! This crate is the optional kernel half of the mesh product. The core
//! crates (`rmsh-model`, `rmsh-geo`, `rmsh-io`, `rmsh-algo`, `rmsh-cli`) are
//! kernel-independent; a consumer opts into this integration by depending on
//! `rmsh-springrep`. It provides, over the springrep [`Solid`] type:
//!
//! - [`surface_mesh`] / [`volume_mesh`]: tessellate a solid and fill it with
//!   tetrahedra through the kernel-neutral `rmsh-algo` bridge;
//! - [`fragment`] / [`mesh_parts`]: conforming meshes of solids that touch;
//! - [`SpringrepGeometrySource`]: the `rmsh_algo::GeometrySource` adapter;
//! - primitive builders, booleans, transforms, mass properties and STEP I/O,
//!   used by the Python bindings.
//!
//! The public [`Solid`] alias is `springrep::topo::Brep`; [`springrep`] is
//! re-exported so a consumer can reach the kernel's own API when needed.

pub use springrep;

use thiserror::Error;

pub mod assembly;
pub mod boolean;
pub mod geometry_source;
pub mod measure;
pub mod mesh;
mod plane_map;
pub mod primitives;
pub mod sphere_patches;
pub mod step;
mod surface_improve;
pub mod surface_remesh;
pub mod transform;

pub use assembly::{Fragments, PartsMesh, fragment, mesh_parts};
pub use geometry_source::SpringrepGeometrySource;
pub use mesh::{surface_mesh, surface_mesh_with_options, volume_mesh};
pub use surface_remesh::{
    RemeshOptions, RemeshReport, SphereStrategy, surface_remesh, volume_mesh_remeshed,
};

/// The solid type carried by this integration: a springrep boundary
/// representation (a solid or an open sheet of faces).
pub type Solid = springrep::topo::Brep;

/// An error from the springrep integration.
#[derive(Debug, Error)]
pub enum SpringrepError {
    /// The kernel refused the operation.
    #[error(transparent)]
    Kernel(#[from] springrep::Error),
    /// The surface carries no triangles, so there is nothing to fill.
    #[error("the shape carries no faces")]
    EmptyShape,
    /// The kernel-neutral volume mesher failed.
    #[error(transparent)]
    Volume(#[from] rmsh_algo::VolumeMeshError),
    /// STEP import failed.
    #[error("STEP import failed: {0}")]
    StepImport(String),
    /// STEP export failed.
    #[error("STEP export failed: {0}")]
    StepExport(String),
    /// Surface remeshing failed.
    #[error("surface remeshing failed: {0}")]
    Remesh(String),
}

/// The integration's result type.
pub type Result<T> = std::result::Result<T, SpringrepError>;
