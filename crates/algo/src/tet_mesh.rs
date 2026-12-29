//! Compact tetrahedral mesh: the form the volume optimizer
//! ([`crate::mesh_optimize`]) works on.

use rayon::prelude::*;
use rmsh_model::{Element, ElementType, Mesh, Node};

use crate::tet_complex::FastMap;

/// A tetrahedron. Face `fi` is opposite `nodes[fi]`.
#[derive(Debug, Clone, Copy)]
pub struct Tet {
    /// Four node indices into [`TetMesh::nodes`].
    pub nodes: [u32; 4],
}

/// Nodes and tetrahedra in flat arrays.
#[derive(Debug, Clone)]
pub struct TetMesh {
    /// Node coordinates.
    pub nodes: Vec<[f64; 3]>,
    /// The node ids in the public [`Mesh`], by index.
    pub node_ids: Vec<u64>,
    /// All tetrahedra.
    pub tets: Vec<Tet>,
}

impl TetMesh {
    /// The `Tetrahedron4` elements of `mesh`, with all its nodes in the order of
    /// their ids.
    pub fn from_mesh(mesh: &Mesh) -> Self {
        let mut node_ids: Vec<u64> = mesh.nodes.keys().copied().collect();
        node_ids.par_sort_unstable();
        let nodes = (node_ids.par_iter())
            .map(|id| mesh.nodes[id].position)
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let index: FastMap<u64, u32> = (node_ids.iter().copied()).zip(0..).collect();
        let tets = (mesh.elements.par_iter())
            .filter(|e| e.etype == ElementType::Tetrahedron4 && e.node_ids.len() == 4)
            .map(|e| Tet {
                nodes: std::array::from_fn(|i| index[&e.node_ids[i]]),
            })
            .collect();
        Self {
            nodes,
            node_ids,
            tets,
        }
    }

    /// The public form: the nodes that a tetrahedron uses, and the elements
    /// numbered from 1.
    pub fn to_mesh(&self) -> Mesh {
        let mut used = vec![false; self.nodes.len()];
        for n in self.tets.iter().flat_map(|t| t.nodes) {
            used[n as usize] = true;
        }
        let mut mesh = Mesh::new();
        mesh.nodes.reserve(self.nodes.len());
        for ((&id, p), _) in (self.node_ids.iter().zip(&self.nodes))
            .zip(used)
            .filter(|(_, used)| *used)
        {
            mesh.add_node(Node::new(id, p[0], p[1], p[2]));
        }
        mesh.elements = (self.tets.par_iter().enumerate())
            .map(|(k, t)| {
                let nodes = t.nodes.map(|n| self.node_ids[n as usize]).to_vec();
                Element::new(k as u64 + 1, ElementType::Tetrahedron4, nodes)
            })
            .collect();
        mesh
    }

    /// The nodes of face `fi` of tet `ti`.
    #[inline]
    pub fn face_nodes(&self, ti: usize, fi: usize) -> [u32; 3] {
        let nodes = &self.tets[ti].nodes;
        [1, 2, 3].map(|k| nodes[(fi + k) % 4])
    }

    /// The positions of `nodes`.
    #[inline]
    pub(crate) fn points(&self, [a, b, c, d]: [u32; 4]) -> [[f64; 3]; 4] {
        // (`map` is not always inlined)
        let at = |n: u32| self.nodes[n as usize];
        [at(a), at(b), at(c), at(d)]
    }
}
