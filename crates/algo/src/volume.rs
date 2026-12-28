//! The general meshing bridge: a closed surface mesh -> volume mesh.
//!
//! This is the kernel-neutral half the old kernel bridge carried. It starts
//! from an [`rmsh_model::Mesh`] of triangles (any kernel integration can
//! produce one), validates that it is a closed manifold shell, and fills it
//! with tetrahedra through [`Hxt3D`]: quality-gated Delaunay meshing and
//! volume optimization.
//!
//! [`inspect_volume_mesh`] is the no-solver validation: total volume and the
//! tetrahedral quality statistics, so a consumer can assert volume
//! conservation and quality without a solver in the loop.

use std::collections::HashMap;

use rmsh_model::{Element, ElementType, Mesh};
use thiserror::Error;

use crate::corpus::{TetQualityStats, tet_quality_stats};
use crate::hxt_3d::Hxt3D;
use crate::traits::{MeshParams, Mesher3D};

/// A volume-meshing failure, with the reason a consumer needs to act on.
#[derive(Debug, Error, PartialEq)]
pub enum VolumeMeshError {
    /// The surface carries no triangles at all.
    #[error("the surface carries no triangles")]
    EmptySurface,
    /// The surface is not a closed manifold triangle shell.
    #[error("the surface is not a closed manifold shell: {0}")]
    NotClosed(String),
    /// The volume mesher refused the surface.
    #[error("volume meshing failed: {0}")]
    Meshing(String),
}

/// The no-solver validation of a volume mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct VolumeMeshReport {
    /// The number of mesh nodes.
    pub node_count: usize,
    /// The number of tetrahedra.
    pub tet_count: usize,
    /// The total enclosed volume (the sum of the absolute tetra volumes, so
    /// an inconsistent tet winding does not cancel it away).
    pub volume: f64,
    /// The minimum dihedral angle over the tetrahedra, in degrees.
    pub min_dihedral_deg: f64,
    /// The 95th percentile of the circumradius-over-shortest-edge ratio.
    pub p95_radius_edge: f64,
    /// The fraction of sliver-like tetrahedra.
    pub sliver_fraction: f64,
}

impl VolumeMeshReport {
    /// The relative volume error against an analytically known volume.
    pub fn volume_error(&self, expected: f64) -> f64 {
        if expected.abs() <= f64::EPSILON {
            return 0.0;
        }
        (self.volume - expected).abs() / expected
    }

    /// The underlying tetrahedral quality statistics.
    pub fn quality(&self) -> TetQualityStats {
        TetQualityStats {
            min_dihedral_deg: self.min_dihedral_deg,
            p95_radius_edge: self.p95_radius_edge,
            sliver_fraction: self.sliver_fraction,
            tet_count: self.tet_count,
        }
    }
}

/// Fill a closed surface mesh's interior with a tetrahedral volume mesh.
///
/// The surface must be a closed manifold triangle shell; anything else is a
/// typed error rather than a partial volume mesh.
///
/// The input triangles are the boundary of the result, and the elements inside
/// have the target size, or less where the triangles are smaller.
/// [`MeshParams::optimize_passes`] bounds the rounds of the volume optimizer;
/// a poor mesh gets as many again.
/// `0` turns it off; the elements then grow away from the boundary as far as
/// their shape allows.
pub fn volume_mesh_from_surface(
    surface: &Mesh,
    params: &MeshParams,
) -> Result<Mesh, VolumeMeshError> {
    let triangle_count = surface
        .elements
        .iter()
        .filter(|e| e.etype == ElementType::Triangle3 && e.node_ids.len() == 3)
        .count();
    if triangle_count == 0 {
        return Err(VolumeMeshError::EmptySurface);
    }
    check_closed_shell(surface).map_err(VolumeMeshError::NotClosed)?;

    Hxt3D::new()
        .with_quality_gate()
        .mesh_3d(surface, params)
        .map_err(|e| VolumeMeshError::Meshing(e.to_string()))
}

/// Refine the boundary faces around their centroids, then fill the shell.
///
/// This is the recommended preprocessing for a coarse boundary whose long
/// face diagonals anchor sliver tetrahedra: the refinement keeps every
/// existing node on the boundary (the domain is unchanged) and replaces the
/// diagonal with shorter centre-to-corner edges. It is exact for planar
/// faces; for a curved face the added centre is the corner average, so a
/// caller that needs it on the surface should project it first.
pub fn volume_mesh_from_surface_refined(
    surface: &Mesh,
    params: &MeshParams,
) -> Result<Mesh, VolumeMeshError> {
    let refined = crate::surface_refine::refine_faces(surface);
    volume_mesh_from_surface(&refined, params)
}

/// Validate a volume mesh without a solver: volume plus tet quality.
pub fn inspect_volume_mesh(mesh: &Mesh) -> VolumeMeshReport {
    let quality = tet_quality_stats(mesh);
    VolumeMeshReport {
        node_count: mesh.nodes.len(),
        tet_count: quality.tet_count,
        volume: mesh_volume(mesh),
        min_dihedral_deg: quality.min_dihedral_deg,
        p95_radius_edge: quality.p95_radius_edge,
        sliver_fraction: quality.sliver_fraction,
    }
}

/// The boundary must be a closed manifold triangle shell: every undirected
/// edge shared by exactly two triangles.
fn check_closed_shell(mesh: &Mesh) -> Result<(), String> {
    let mut edges: HashMap<(u64, u64), u32> = HashMap::new();
    let mut triangles = 0usize;
    for elem in &mesh.elements {
        if elem.etype != ElementType::Triangle3 || elem.node_ids.len() != 3 {
            continue;
        }
        triangles += 1;
        let ids = elem.node_ids.as_slice();
        for k in 0..3 {
            let a = ids[k];
            let b = ids[(k + 1) % 3];
            let key = if a < b { (a, b) } else { (b, a) };
            *edges.entry(key).or_insert(0) += 1;
        }
    }
    if triangles == 0 {
        return Err("no triangles".to_string());
    }
    let boundary = edges.values().filter(|c| **c == 1).count();
    let non_manifold = edges.values().filter(|c| **c > 2).count();
    if boundary > 0 || non_manifold > 0 {
        return Err(format!(
            "{boundary} boundary edges and {non_manifold} non-manifold edges over {triangles} triangles"
        ));
    }
    Ok(())
}

/// The sum of the absolute signed tetra volumes.
fn mesh_volume(mesh: &Mesh) -> f64 {
    let mut sum = 0.0_f64;
    for elem in &mesh.elements {
        if elem.etype != ElementType::Tetrahedron4 || elem.node_ids.len() != 4 {
            continue;
        }
        let p = |id: &u64| -> [f64; 3] {
            let n = &mesh.nodes[id];
            [n.position.x, n.position.y, n.position.z]
        };
        let (a, b, c, d) = (
            p(&elem.node_ids[0]),
            p(&elem.node_ids[1]),
            p(&elem.node_ids[2]),
            p(&elem.node_ids[3]),
        );
        let b = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let c = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let d = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
        let cross = [
            b[1] * c[2] - b[2] * c[1],
            b[2] * c[0] - b[0] * c[2],
            b[0] * c[1] - b[1] * c[0],
        ];
        sum += (d[0] * cross[0] + d[1] * cross[1] + d[2] * cross[2]).abs() / 6.0;
    }
    sum
}

/// Collect the tetrahedral elements of a volume mesh (the FEA-facing slice).
pub fn tetrahedra(mesh: &Mesh) -> Vec<[u64; 4]> {
    mesh.elements
        .iter()
        .filter(|e: &&Element| e.etype == ElementType::Tetrahedron4 && e.node_ids.len() == 4)
        .map(|e| [e.node_ids[0], e.node_ids[1], e.node_ids[2], e.node_ids[3]])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rmsh_model::{Element, Mesh, Node, mesh_from_triangles};

    fn unit_box_params() -> MeshParams {
        MeshParams::with_size(0.4)
    }

    /// A unit cube as a closed triangle shell (12 triangles, outward wound).
    fn box_shell(lo: [f64; 3], hi: [f64; 3]) -> Mesh {
        let p = [
            [lo[0], lo[1], lo[2]],
            [hi[0], lo[1], lo[2]],
            [hi[0], hi[1], lo[2]],
            [lo[0], hi[1], lo[2]],
            [lo[0], lo[1], hi[2]],
            [hi[0], lo[1], hi[2]],
            [hi[0], hi[1], hi[2]],
            [lo[0], hi[1], hi[2]],
        ];
        let tris: [[u32; 3]; 12] = [
            [0, 2, 1],
            [0, 3, 2], // z = lo
            [4, 5, 6],
            [4, 6, 7], // z = hi
            [0, 1, 5],
            [0, 5, 4], // y = lo
            [1, 2, 6],
            [1, 6, 5], // x = hi
            [2, 3, 7],
            [2, 7, 6], // y = hi
            [3, 0, 4],
            [3, 4, 7], // x = lo
        ];
        mesh_from_triangles(&p, &tris)
    }

    #[test]
    fn a_closed_box_fills_with_tetrahedra() {
        let surface = box_shell([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let mesh = volume_mesh_from_surface(&surface, &unit_box_params()).expect("the box bridges");

        let report = inspect_volume_mesh(&mesh);
        assert!(report.tet_count > 0, "the box must tetrahedralize");
        assert!(!mesh.elements.is_empty());
        assert!(tetrahedra(&mesh).len() == report.tet_count);
        assert!(
            report.volume_error(1.0) < 0.02,
            "volume {} vs 1 ({}% off)",
            report.volume,
            report.volume_error(1.0) * 100.0
        );
        assert!(report.min_dihedral_deg > 0.0);
    }

    #[test]
    fn refining_the_boundary_still_fills_the_box() {
        let surface = box_shell([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let mesh = volume_mesh_from_surface_refined(&surface, &unit_box_params())
            .expect("the refined box bridges");
        let report = inspect_volume_mesh(&mesh);
        assert!(report.tet_count > 0);
        assert!(
            report.volume_error(1.0) < 0.02,
            "refined volume {} vs 1",
            report.volume
        );
    }

    /// `inner` added to `outer` as a separate shell.
    fn nested(outer: &Mesh, inner: &Mesh) -> Mesh {
        let mut out = outer.clone();
        let (n, e) = (outer.nodes.len() as u64, outer.elements.len() as u64);
        for node in inner.nodes.values() {
            let p = node.position;
            out.add_node(rmsh_model::Node::new(node.id + n, p.x, p.y, p.z));
        }
        for t in &inner.elements {
            let ids = t.node_ids.iter().map(|id| id + n).collect();
            out.add_element(rmsh_model::Element::new(t.id + e, t.etype, ids));
        }
        out
    }

    #[test]
    fn voids_stay_empty_and_solids_inside_them_are_filled() {
        let cube = box_shell([0.0; 3], [1.0; 3]);
        let void = box_shell([0.25; 3], [0.75; 3]);
        let core = box_shell([0.4; 3], [0.6; 3]);
        let hollow = nested(&cube, &void);
        for (surface, volume) in [(&hollow, 0.875), (&nested(&hollow, &core), 0.883)] {
            let mesh = volume_mesh_from_surface(surface, &unit_box_params()).unwrap();
            let report = inspect_volume_mesh(&mesh);
            assert!((report.volume - volume).abs() < 1e-9, "{report:?}");
        }
    }

    #[test]
    fn separate_solids_are_filled_separately() {
        let surface = nested(
            &box_shell([0.0; 3], [1.0; 3]),
            &box_shell([2.0, 0.0, 0.0], [3.0, 1.0, 1.0]),
        );
        let mesh = volume_mesh_from_surface(&surface, &unit_box_params()).unwrap();
        assert!((inspect_volume_mesh(&mesh).volume - 2.0).abs() < 1e-9);
    }

    #[test]
    fn an_open_shell_is_reported() {
        // A single planar triangle: an open boundary.
        let positions = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let surface = mesh_from_triangles(&positions, &[[0, 1, 2]]);
        let err = volume_mesh_from_surface(&surface, &unit_box_params()).unwrap_err();
        assert!(
            matches!(err, VolumeMeshError::NotClosed(_)),
            "expected NotClosed, got {err:?}"
        );
    }

    #[test]
    fn an_empty_surface_is_reported() {
        let surface = Mesh::new();
        let err = volume_mesh_from_surface(&surface, &unit_box_params()).unwrap_err();
        assert_eq!(err, VolumeMeshError::EmptySurface);
    }

    #[test]
    fn a_single_triangle_surface_is_not_a_volume() {
        let mut surface = Mesh::new();
        surface.add_node(Node::new(1, 0.0, 0.0, 0.0));
        surface.add_node(Node::new(2, 1.0, 0.0, 0.0));
        surface.add_node(Node::new(3, 0.0, 1.0, 0.0));
        surface.add_element(Element::new(1, ElementType::Triangle3, vec![1, 2, 3]));
        assert!(volume_mesh_from_surface(&surface, &unit_box_params()).is_err());
    }
}
