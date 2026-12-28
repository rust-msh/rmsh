//! Quad mesher (Gmsh algorithms 9 and 11), limited to rectangles.
//!
//! [`QuadPaving2D`] fills an axis-aligned rectangle with structured quads.
//! Any other domain gets a triangle mesh, or an error with
//! [`QuadPaving2D::require_pure_quad`]; see [`crate::quad_recombine`] for
//! turning triangles into quads.

use rmsh_model::Mesh;

use crate::planar_meshing::{
    is_axis_aligned_rectangle, mesh_domain_triangles, structured_quad_mesh_rectangle,
};
use crate::traits::{Domain2D, MeshAlgoError, MeshParams, Mesher2D};

// ─── Strategy ────────────────────────────────────────────────────────────────

/// Strategy for producing a quad mesh.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum QuadStrategy {
    /// Packing of parallelograms: cross-field + streamline + patch (Gmsh 9).
    #[default]
    PackingOfParallelograms,

    /// Quasi-structured quads with better alignment for smooth geometry (Gmsh 11).
    QuasiStructured,

    /// Start from a triangle mesh and recombine triangles into quads (Blossom-Quad).
    Recombine,
}

// ─── Public struct ────────────────────────────────────────────────────────────

/// Quad-paving 2-D mesher (Gmsh algorithms 9 / 11).
///
/// Structured quads on rectangles, triangles elsewhere.
#[derive(Debug, Clone)]
pub struct QuadPaving2D {
    /// The strategy asked for; the current implementation ignores it.
    pub strategy: QuadStrategy,

    /// Fail instead of returning triangles. Defaults to `false`.
    pub require_pure_quad: bool,
}

impl Default for QuadPaving2D {
    fn default() -> Self {
        Self {
            strategy: QuadStrategy::PackingOfParallelograms,
            require_pure_quad: false,
        }
    }
}

impl QuadPaving2D {
    pub fn new() -> Self {
        Self::default()
    }
}

// ─── Trait implementation ─────────────────────────────────────────────────────

impl Mesher2D for QuadPaving2D {
    fn name(&self) -> &'static str {
        "Quad Paving 2D"
    }

    fn mesh_2d(&self, domain: &Domain2D, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        if domain.boundaries.len() == 1 {
            if let Some((min, max)) = is_axis_aligned_rectangle(domain.outer()) {
                return Ok(structured_quad_mesh_rectangle(
                    min,
                    max,
                    params.element_size,
                ));
            }
        }

        let tri_mesh =
            mesh_domain_triangles(domain, params.element_size, params.element_size, 0.0)?;
        if self.require_pure_quad {
            return Err(MeshAlgoError::Generation(
                "pure quad output currently requires an axis-aligned rectangular domain"
                    .to_string(),
            ));
        }
        Ok(tri_mesh)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quad_paving_rectangle_produces_quads() {
        let domain = Domain2D::from_outer(vec![[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]]);
        let mesh = QuadPaving2D::default()
            .mesh_2d(&domain, &MeshParams::with_size(0.5))
            .unwrap();
        assert!(
            mesh.elements
                .iter()
                .all(|e| e.etype == rmsh_model::ElementType::Quad4)
        );
    }
}
