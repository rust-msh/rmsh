//! Frontal 3-D mesher (Gmsh algorithm 4).
//!
//! [`Frontal3D`] is not an advancing front yet: it meshes with
//! [`Delaunay3D`] and then splits the tetrahedra with the smallest dihedral
//! angles at the point that improves them most.
//!
//! # Reference
//!
//! J. Schöberl, "NETGEN — An advancing front 2D/3D-mesh generator based on
//! abstract rules", *Computing and Visualization in Science* 1(1), 1997.

use rmsh_model::{ElementType, Mesh};

use crate::delaunay_3d::{
    Delaunay3D, centroid, min_dihedral_points, mix, next_element_id, point_in_tetrahedron,
    quality_score, split_min_dihedral, split_tet_at, tet_points,
};
use crate::mesh_optimize::tetra_circumcenter;
use crate::traits::{MeshAlgoError, MeshParams, Mesher3D};

/// Frontal 3-D mesher (Gmsh algorithm 4); see the module docs.
#[derive(Debug, Clone)]
pub struct Frontal3D {
    /// Tetrahedra with a smaller dihedral angle (degrees) are split.
    /// Defaults to `5.0`; values below `0.5` count as `0.5`.
    pub min_dihedral_angle_deg: f64,

    /// How many tetrahedra are split at most. Defaults to `20`.
    pub max_backtrack: u32,

    /// Return the mesh before the splits when it scores higher.
    /// Defaults to `false`.
    pub quality_gate: bool,
}

impl Default for Frontal3D {
    fn default() -> Self {
        Self {
            min_dihedral_angle_deg: 5.0,
            max_backtrack: 20,
            quality_gate: false,
        }
    }
}

impl Frontal3D {
    pub fn new() -> Self {
        Self::default()
    }

    /// Enable [`Self::quality_gate`], also for the Delaunay base mesh.
    pub fn with_quality_gate(mut self) -> Self {
        self.quality_gate = true;
        self
    }
}

impl Mesher3D for Frontal3D {
    fn name(&self) -> &'static str {
        "Frontal-Delaunay 3D"
    }

    fn mesh_3d(&self, surface: &Mesh, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        let delaunay = Delaunay3D {
            max_radius_edge_ratio: 2.2,
            quality_gate: self.quality_gate,
        };
        let base = delaunay.mesh_3d(surface, params)?;
        let mesh = split_flat_tetrahedra(
            base.clone(),
            self.min_dihedral_angle_deg.max(0.5),
            self.max_backtrack,
        )?;
        if self.quality_gate && quality_score(&mesh) < quality_score(&base) {
            return Ok(base);
        }
        Ok(mesh)
    }
}

/// Split the tetrahedron with the smallest dihedral angle until none is below
/// `min_dihedral_deg`, a split no longer helps, or `max_splits` are made.
fn split_flat_tetrahedra(
    mut mesh: Mesh,
    min_dihedral_deg: f64,
    max_splits: u32,
) -> Result<Mesh, MeshAlgoError> {
    let mut next_elem_id = next_element_id(&mesh);
    for _ in 0..max_splits {
        let Some((idx, dihedral)) = flattest_tet(&mesh, min_dihedral_deg) else {
            break;
        };
        let ids = &mesh.elements[idx].node_ids;
        let ids = [ids[0], ids[1], ids[2], ids[3]];
        let tet = tet_points(&mesh, &ids)?;

        let center = centroid(tet);
        let mut candidates = vec![center];
        candidates.extend(tet.map(|v| mix(center, 0.8, v, 0.2)));
        candidates.extend(tetra_circumcenter(tet).map(|cc| mix(center, 0.65, cc, 0.35)));

        let mut best: Option<([f64; 3], f64)> = None;
        for p in candidates {
            if !point_in_tetrahedron(tet, p, 1e-12, 16.0) {
                continue;
            }
            let score = split_min_dihedral(tet, p);
            if best.is_none_or(|(_, s)| score > s) {
                best = Some((p, score));
            }
        }
        match best {
            Some((p, score)) if score > dihedral + 0.2 => {
                split_tet_at(&mut mesh, idx, ids, p, &mut next_elem_id);
            }
            _ => break,
        }
    }
    Ok(mesh)
}

/// The tetrahedron with the smallest dihedral angle below `threshold`.
fn flattest_tet(mesh: &Mesh, threshold: f64) -> Option<(usize, f64)> {
    let mut worst: Option<(usize, f64)> = None;
    for (idx, e) in mesh.elements.iter().enumerate() {
        if e.etype != ElementType::Tetrahedron4 {
            continue;
        }
        let Ok(tet) = tet_points(mesh, &e.node_ids) else {
            continue;
        };
        let dihedral = min_dihedral_points(tet);
        if dihedral < worst.map_or(threshold, |(_, w)| w) {
            worst = Some((idx, dihedral));
        }
    }
    worst
}

#[cfg(test)]
mod tests {
    use super::*;
    use rmsh_model::{Element, ElementType, Node};

    fn cube_surface() -> Mesh {
        let mut mesh = Mesh::new();
        for (id, xyz) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [1.0, 1.0, 0.0]),
            (4, [0.0, 1.0, 0.0]),
            (5, [0.0, 0.0, 1.0]),
            (6, [1.0, 0.0, 1.0]),
            (7, [1.0, 1.0, 1.0]),
            (8, [0.0, 1.0, 1.0]),
        ] {
            mesh.add_node(Node::new(id, xyz[0], xyz[1], xyz[2]));
        }
        for (id, nodes) in [
            (1, vec![1, 2, 3, 4]),
            (2, vec![5, 6, 7, 8]),
            (3, vec![1, 2, 6, 5]),
            (4, vec![2, 3, 7, 6]),
            (5, vec![3, 4, 8, 7]),
            (6, vec![4, 1, 5, 8]),
        ] {
            mesh.add_element(Element::new(id, ElementType::Quad4, nodes));
        }
        mesh
    }

    #[test]
    fn frontal_3d_generates_mesh() {
        let mesh = Frontal3D::default()
            .mesh_3d(&cube_surface(), &MeshParams::with_size(0.4))
            .unwrap();
        assert!(mesh.elements_by_dimension(3).len() > 0);
    }
}
