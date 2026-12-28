//! MeshAdapt-style 2-D mesher (Gmsh algorithm 1).
//!
//! [`MeshAdapt2D`] triangulates the domain at a spacing slightly finer than the
//! element size. The split, collapse and swap passes of the original are not
//! implemented; [`crate::FrontalDelaunay2D`] gives better meshes.

use rmsh_model::Mesh;

use crate::planar_meshing::mesh_domain_triangles;
use crate::traits::{Domain2D, MeshAlgoError, MeshParams, Mesher2D};

// ─── Public struct ────────────────────────────────────────────────────────────

/// MeshAdapt 2-D mesher (Gmsh algorithm 1).
///
/// See the module docs.
#[derive(Debug, Clone)]
pub struct MeshAdapt2D {
    /// Refines the spacing by 5% each, up to `10` (the default).
    pub max_passes: u32,
}

impl Default for MeshAdapt2D {
    fn default() -> Self {
        Self { max_passes: 10 }
    }
}

impl MeshAdapt2D {
    pub fn new() -> Self {
        Self::default()
    }
}

// ─── Trait implementation ─────────────────────────────────────────────────────

impl Mesher2D for MeshAdapt2D {
    fn name(&self) -> &'static str {
        "MeshAdapt 2D"
    }

    fn mesh_2d(&self, domain: &Domain2D, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        let pass_factor = 1.0 + 0.05 * self.max_passes.min(10) as f64;
        let spacing = (params.element_size / pass_factor)
            .max(params.min_size)
            .min(params.max_size);
        mesh_domain_triangles(domain, spacing, spacing * 0.866, 0.5)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mesh_adapt_handles_square_with_hole() {
        let domain = Domain2D::from_outer(vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]])
            .with_hole(vec![[0.8, 0.8], [1.2, 0.8], [1.2, 1.2], [0.8, 1.2]]);
        let params = MeshParams::with_size(0.35);
        let mesh = MeshAdapt2D::default().mesh_2d(&domain, &params).unwrap();
        assert!(mesh.element_count() > 0);
    }
}
