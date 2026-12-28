//! Conforming meshes of several solids that touch.
//!
//! [`fragment`] cuts overlapping solids into pieces that share no material.
//! [`mesh_parts`] then meshes such pieces so that touching ones share the nodes
//! and triangles of their contact: the kernel imprints the contacts, the edges
//! around a contact are sampled once for all parts, its triangles are made for
//! the first part and turned over for the second, and every part is filled
//! without changing its surface.
//!
//! Only contacts of positive area are shared. Parts that meet along an edge or
//! at a point alone get nodes of their own there.

use std::collections::{HashMap, HashSet};

use rmsh_algo::{MeshParams, volume_mesh_from_surface};
use rmsh_model::{Element, ElementType, Mesh, Node};
use springrep::boolean::{Glue, Imprinted, imprint, outer_parts};
use springrep::topo::FaceId;

use crate::surface_remesh::{
    NodeRegistry, RemeshOptions, matches_boundary, mesh_face, sample_edges,
};
use crate::{Result, Solid, SpringrepError, boolean};

/// The result of [`fragment`].
#[derive(Clone, Debug)]
pub struct Fragments {
    /// Solids that share no material, each in one piece, with their faces cut
    /// along the contacts.
    pub pieces: Vec<Solid>,
    /// For every piece, the inputs it is part of, in ascending order.
    pub sources: Vec<Vec<usize>>,
}

/// Cut `solids` into pieces so that no two overlap and touching ones have
/// matching faces.
pub fn fragment(solids: &[&Solid]) -> Result<Fragments> {
    let mut pieces: Vec<(Solid, Vec<usize>)> = Vec::new();
    for (i, &solid) in solids.iter().enumerate() {
        let mut rest = solid.clone();
        let mut next = Vec::with_capacity(pieces.len() + 1);
        for (piece, sources) in pieces {
            let common = if boxes_overlap(&piece, &rest) {
                boolean::intersection(&piece, &rest)?
            } else {
                Solid::new()
            };
            if is_empty(&common) {
                next.push((piece, sources));
                continue;
            }
            let outside = boolean::difference(&piece, &rest)?;
            rest = boolean::difference(&rest, &piece)?;
            if !is_empty(&outside) {
                next.push((outside, sources.clone()));
            }
            let mut both = sources;
            both.push(i);
            next.push((common, both));
        }
        if !is_empty(&rest) {
            next.push((rest, vec![i]));
        }
        pieces = next;
    }

    let mut parts = Vec::new();
    let mut sources = Vec::new();
    for (piece, from) in &pieces {
        for solid in piece.solid_ids() {
            for (part, _) in outer_parts(piece, solid)? {
                parts.push(part);
                sources.push(from.clone());
            }
        }
    }
    let imprinted = imprint(&parts.iter().collect::<Vec<_>>(), Glue::Partial)?;
    Ok(Fragments {
        pieces: imprinted.parts,
        sources,
    })
}

fn is_empty(solid: &Solid) -> bool {
    solid.solid_ids().next().is_none()
}

fn boxes_overlap(a: &Solid, b: &Solid) -> bool {
    match (
        crate::measure::bounding_box(a),
        crate::measure::bounding_box(b),
    ) {
        (Some((a0, a1)), Some((b0, b1))) => (0..3).all(|k| a0[k] < b1[k] && b0[k] < a1[k]),
        _ => false,
    }
}

/// The result of [`mesh_parts`].
#[derive(Clone, Debug)]
pub struct PartsMesh {
    /// The triangles of all surfaces, then the tetrahedra. The triangles of a
    /// contact appear once, facing out of the earlier part.
    pub mesh: Mesh,
    /// The index of the part each element of `mesh` belongs to.
    pub part_of: Vec<usize>,
}

/// Mesh solids that may touch with shared nodes on their contacts. With `fill`
/// the parts are filled with tetrahedra, otherwise only the surfaces are meshed.
///
/// The parts must not overlap; [`fragment`] makes them so.
pub fn mesh_parts(
    parts: &[&Solid],
    options: &RemeshOptions,
    fill: Option<&MeshParams>,
) -> Result<PartsMesh> {
    options.validate()?;
    if parts.iter().any(|p| is_empty(p)) {
        return Err(SpringrepError::EmptyShape);
    }
    let assembly = imprint(parts, Glue::Off)?;
    let (registry, surfaces) = mesh_surfaces(&assembly, options)?;

    let mut out = PartsMesh {
        mesh: Mesh::new(),
        part_of: Vec::new(),
    };
    let mut seen = HashSet::new();
    for (part, triangles) in surfaces.iter().enumerate() {
        for t in triangles {
            if seen.insert(sorted(*t)) {
                out.add(part, ElementType::Triangle3, t.to_vec());
            }
        }
    }
    for id in seen.iter().flatten() {
        let [x, y, z] = registry.position(*id);
        out.mesh.add_node(Node::new(*id, x, y, z));
    }
    if let Some(params) = fill {
        let mut next_node = registry.next_id();
        for (part, triangles) in surfaces.iter().enumerate() {
            let surface = registry.mesh_of(triangles.clone());
            let volume = volume_mesh_from_surface(&surface, params)?;
            out.add_volume(part, &surface, &volume, &mut next_node)?;
        }
    }
    Ok(out)
}

impl PartsMesh {
    fn add(&mut self, part: usize, etype: ElementType, nodes: Vec<u64>) {
        let id = self.mesh.elements.len() as u64 + 1;
        self.mesh.add_element(Element::new(id, etype, nodes));
        self.part_of.push(part);
    }

    /// Add the tetrahedra of `volume`, numbering its inner nodes from
    /// `next_node`. Refused if `volume` does not have the triangles of `surface`
    /// as its boundary, because the neighbours would not match.
    fn add_volume(
        &mut self,
        part: usize,
        surface: &Mesh,
        volume: &Mesh,
        next_node: &mut u64,
    ) -> Result<()> {
        let tets = || {
            let all = volume.elements.iter();
            all.filter(|e| e.etype == ElementType::Tetrahedron4)
        };
        let mut faces: HashSet<[u64; 3]> = HashSet::new();
        for tet in tets() {
            let n = &tet.node_ids;
            for [a, b, c] in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
                let key = sorted([n[a], n[b], n[c]]);
                if !faces.remove(&key) {
                    faces.insert(key);
                }
            }
        }
        let kept = surface.elements.iter().all(|t| {
            let n = &t.node_ids;
            faces.contains(&sorted([n[0], n[1], n[2]]))
        });
        if !kept || faces.len() != surface.elements.len() {
            return Err(SpringrepError::Remesh(format!(
                "filling part {part} changed its surface"
            )));
        }

        let mut inner: Vec<u64> = volume.nodes.keys().copied().collect();
        inner.retain(|id| !surface.nodes.contains_key(id));
        inner.sort_unstable();
        let mut renumbered = HashMap::with_capacity(inner.len());
        for id in inner {
            let p = volume.nodes[&id].position;
            self.mesh.add_node(Node::new(*next_node, p.x, p.y, p.z));
            renumbered.insert(id, *next_node);
            *next_node += 1;
        }
        for tet in tets() {
            let nodes = tet.node_ids.iter();
            let nodes = nodes.map(|n| *renumbered.get(n).unwrap_or(n)).collect();
            self.add(part, ElementType::Tetrahedron4, nodes);
        }
        Ok(())
    }
}

fn sorted(mut t: [u64; 3]) -> [u64; 3] {
    t.sort_unstable();
    t
}

/// The triangles of every part, facing out of it. Contacts have the same nodes
/// and triangles on both sides.
fn mesh_surfaces(
    assembly: &Imprinted,
    options: &RemeshOptions,
) -> Result<(NodeRegistry, Vec<Vec<[u64; 3]>>)> {
    let shapes: Vec<&Solid> = assembly.parts.iter().collect();
    let mut twins = Vec::new();
    // the face of a contact in the later part -> its mate in the earlier one
    let mut mates: HashMap<(usize, FaceId), (usize, FaceId)> = HashMap::new();
    for contact in &assembly.contacts {
        mates.insert(contact.b, contact.a);
        let (a, b) = (contact.a.0, contact.b.0);
        twins.extend(contact.edges.iter().map(|&(e, f)| ((a, e), (b, f))));
    }
    let mut registry = NodeRegistry::new();
    let edges = sample_edges(&shapes, &twins, options, &mut registry);

    let contacts: HashSet<(usize, FaceId)> = mates.values().copied().collect();
    let mut shared: HashMap<(usize, FaceId), Vec<[u64; 3]>> = HashMap::new();
    let mut surfaces = Vec::with_capacity(shapes.len());
    for (i, shape) in shapes.iter().enumerate() {
        let mut triangles = Vec::new();
        for face in shape.face_ids() {
            if let Some(mate) = mates.get(&(i, face)) {
                triangles.extend(shared[mate].iter().map(|&[a, b, c]| [a, c, b]));
                continue;
            }
            let meshed = mesh_face(shape, face, &edges[i], options, &mut registry);
            let meshed = meshed.ok_or_else(|| {
                SpringrepError::Remesh(format!("face {} of part {i} has no mesh", face.index()))
            })?;
            if contacts.contains(&(i, face)) {
                shared.insert((i, face), meshed.triangles.clone());
            }
            triangles.extend(meshed.triangles);
        }
        if !matches_boundary(&triangles, &HashSet::new()) {
            return Err(SpringrepError::Remesh(format!(
                "the surface mesh of part {i} is not closed"
            )));
        }
        surfaces.push(triangles);
    }
    Ok((registry, surfaces))
}
