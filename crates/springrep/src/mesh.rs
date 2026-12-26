//! Tessellation and volume meshing over a springrep [`Solid`].
//!
//! [`surface_mesh`] mounts the kernel's watertight triangle tessellation as an
//! [`rmsh_model::Mesh`], and [`volume_mesh`] fills the resulting closed shell
//! through the kernel-neutral `rmsh-algo` bridge.

use rmsh_algo::{MeshParams, volume_mesh_from_surface};
use rmsh_model::Mesh;
use springrep::mesh::{MeshOptions, tessellate};

use crate::{Result, Solid, SpringrepError};

/// Tessellate `shape` with explicit kernel mesh options and mount the result
/// as an [`rmsh_model::Mesh`].
pub fn surface_mesh_with_options(shape: &Solid, options: MeshOptions) -> Result<Mesh> {
    let mesh = tessellate(shape, &options)?;
    let positions: Vec<[f64; 3]> = mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect();
    Ok(rmsh_model::mesh_from_triangles(&positions, &mesh.triangles))
}

/// Tessellate `shape` to within `deflection` (a linear distance) and mount
/// the result as an [`rmsh_model::Mesh`].
pub fn surface_mesh(shape: &Solid, deflection: f64) -> Result<Mesh> {
    surface_mesh_with_options(shape, MeshOptions::within(deflection))
}

/// Fill a solid's interior with a tetrahedral volume mesh.
///
/// The solid is tessellated at a deflection scaled to its own size, the
/// resulting closed shell is validated by the kernel-neutral bridge, and the
/// shell is tetrahedralized.
pub fn volume_mesh(shape: &Solid, params: &MeshParams) -> Result<Mesh> {
    if shape.face_ids().next().is_none() {
        return Err(SpringrepError::EmptyShape);
    }
    let surface = surface_mesh(shape, default_deflection(shape))?;
    Ok(volume_mesh_from_surface(&surface, params)?)
}

/// A deflection a fraction of the shape's diagonal, floored at the kernel's
/// linear tolerance.
pub(crate) fn default_deflection(shape: &Solid) -> f64 {
    let diagonal = springrep::measure::loose_bbox(shape).diagonal();
    (diagonal * 0.005).max(1.0e-4)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives;
    use rmsh_model::ElementType;

    fn unit_box_params() -> MeshParams {
        MeshParams::with_size(0.4)
    }

    #[test]
    fn a_box_tessellates_to_a_triangle_mesh() {
        let body = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
        let surface = surface_mesh(&body, 0.05).expect("the box tessellates");
        assert!(!surface.nodes.is_empty());
        assert!(
            surface
                .elements
                .iter()
                .all(|e| e.etype == ElementType::Triangle3)
        );
        assert_eq!(surface.elements.len(), 12, "a box is 12 triangles");
    }

    #[test]
    fn a_box_fills_with_tetrahedra_and_conserves_volume() {
        let body = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
        let mesh = volume_mesh(&body, &unit_box_params()).expect("the box bridges");
        let report = rmsh_algo::inspect_volume_mesh(&mesh);
        assert!(report.tet_count > 0);
        assert!(
            report.volume_error(1.0) < 0.02,
            "volume {} vs 1",
            report.volume
        );
    }

    #[test]
    fn an_empty_shape_is_reported() {
        let body = Solid::new();
        let err = volume_mesh(&body, &unit_box_params()).unwrap_err();
        assert!(matches!(err, SpringrepError::EmptyShape));
    }
}
