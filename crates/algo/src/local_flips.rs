//! Best-improving bistellar flips on a tetrahedral [`Mesh`]: the convergence
//! step of the legacy refinement in [`crate::delaunay_3d`].
//!
//! Each step takes the best 2-3 or 3-2 flip of the whole mesh. Whether a flip
//! is possible and what it gains depends only on the two or three tetrahedra
//! it replaces, so the possible flips are kept in a table and a step
//! re-evaluates only the faces and edges of the tetrahedra it touched.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use rmsh_model::{Element, ElementType, Mesh};

use crate::delaunay_3d::{
    min_dihedral_points, node_xyz_from_mesh, radius_edge_ratio_points, tetra_volume,
};
use crate::mesh_optimize::segment_pierces_triangle;

type Face = [u64; 3];
type Edge = [u64; 2];

/// Worst dihedral angle, sliver fraction and worst radius-edge ratio.
type Quality = (f64, f64, f64);

/// The mesh is under sliver pressure from this fraction of slivers on, or
/// when one angle (degrees) is this small: edge flips then go first.
const PRESSURE_FRACTION: f64 = 0.30;
const PRESSURE_ANGLE: f64 = 0.12;

/// How many flips were made.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct FlipCounts {
    /// 2-3 flips.
    pub face: usize,
    /// 3-2 flips.
    pub edge: usize,
    /// The 3-2 flips that were taken to remove slivers, although they did not
    /// improve the worst angle.
    pub edge_sliver: usize,
}

/// A 2-3 flip that improves its two tetrahedra (`remove`, ascending).
struct FaceFlip {
    remove: [usize; 2],
    new: [[u64; 4]; 3],
    quality: Quality,
}

/// A 3-2 flip that improves its three tetrahedra (`remove`, ascending).
struct EdgeFlip {
    remove: [usize; 3],
    new: [[u64; 4]; 2],
    quality: Quality,
    sliver_delta: f64,
    /// It removes slivers without improving the worst angle.
    relaxed: bool,
}

/// What a tetrahedron counts for in [`Flips::sliver_pressure`].
#[derive(Clone, Copy, Default)]
struct Pressure {
    solid: bool,
    sliver: bool,
    flat: bool,
}

/// Flip until nothing improves, at most `max_flips` times.
pub(crate) fn optimize_local_face_flips(
    mesh: &mut Mesh,
    next_elem_id: &mut u64,
    max_flips: usize,
) -> FlipCounts {
    let mut counts = FlipCounts::default();
    // Edges a relaxed 3-2 flip has removed. Such a flip may lower the worst
    // angle, so a 2-3 flip can bring the edge straight back; accepting the
    // relaxed flip again would alternate the two until `max_flips`.
    let mut relaxed_edges: HashSet<Edge> = HashSet::new();
    let mut flips = Flips::new(mesh);
    for _ in 0..max_flips {
        let edges_first = flips.sliver_pressure();
        let face = flips.best_face();
        let (remove, new) = match face {
            Some(f) if !edges_first => {
                counts.face += 1;
                (f.remove.to_vec(), f.new.to_vec())
            }
            _ => {
                if let Some((edge, f)) = flips.best_edge(&relaxed_edges) {
                    counts.edge += 1;
                    if f.relaxed {
                        relaxed_edges.insert(edge);
                        counts.edge_sliver += 1;
                    }
                    (f.remove.to_vec(), f.new.to_vec())
                } else if let Some(f) = face {
                    counts.face += 1;
                    (f.remove.to_vec(), f.new.to_vec())
                } else {
                    break;
                }
            }
        };
        flips.apply(mesh, &remove, &new, next_elem_id);
    }
    counts
}

/// The possible flips of a mesh and the adjacency they come from.
/// Tetrahedra are named by their index in `mesh.elements`.
#[derive(Default)]
struct Flips {
    faces: HashMap<Face, Vec<usize>>,
    edges: HashMap<Edge, Vec<usize>>,
    // ordered: equally good flips are taken in the order of their keys
    face_flips: BTreeMap<Face, FaceFlip>,
    edge_flips: BTreeMap<Edge, EdgeFlip>,
    pressure: Vec<Pressure>,
    solid: usize,
    slivers: usize,
    flat: usize,
}

impl Flips {
    fn new(mesh: &Mesh) -> Self {
        let mut flips = Flips::default();
        let mut dirty = Dirty::default();
        for t in 0..mesh.elements.len() {
            flips.attach(mesh, t, &mut dirty);
        }
        flips.evaluate(mesh, &dirty);
        flips
    }

    fn sliver_pressure(&self) -> bool {
        self.solid > 0
            && (self.slivers as f64 / self.solid as f64 >= PRESSURE_FRACTION || self.flat > 0)
    }

    fn best_face(&self) -> Option<&FaceFlip> {
        self.face_flips.values().reduce(|best, f| {
            if is_better_quality(f.quality, best.quality) {
                f
            } else {
                best
            }
        })
    }

    /// The flip that removes most slivers, then a strict improvement before a
    /// relaxed one, then the best quality.
    fn best_edge(&self, done: &HashSet<Edge>) -> Option<(Edge, &EdgeFlip)> {
        self.edge_flips
            .iter()
            .filter(|(edge, f)| !(f.relaxed && done.contains(*edge)))
            .reduce(|best, next| {
                let (b, f) = (best.1, next.1);
                let better = if f.sliver_delta > b.sliver_delta + 1e-9 {
                    true
                } else if (f.sliver_delta - b.sliver_delta).abs() < 1e-9 {
                    if f.relaxed != b.relaxed {
                        !f.relaxed
                    } else {
                        is_better_quality(f.quality, b.quality)
                    }
                } else {
                    false
                };
                if better { next } else { best }
            })
            .map(|(edge, f)| (*edge, f))
    }

    /// Replace the tetrahedra `remove` (ascending) by `new`.
    fn apply(&mut self, mesh: &mut Mesh, remove: &[usize], new: &[[u64; 4]], next_id: &mut u64) {
        let mut dirty = Dirty::default();
        for &t in remove.iter().rev() {
            let last = mesh.elements.len() - 1;
            self.detach(mesh, t, &mut dirty);
            if t != last {
                self.detach(mesh, last, &mut dirty);
            }
            mesh.elements.swap_remove(t);
            self.pressure.truncate(last);
            if t != last {
                self.attach(mesh, t, &mut dirty);
            }
        }
        for tet in new {
            mesh.add_element(Element::new(
                *next_id,
                ElementType::Tetrahedron4,
                tet.to_vec(),
            ));
            *next_id = next_id.saturating_add(1);
            self.attach(mesh, mesh.elements.len() - 1, &mut dirty);
        }
        self.evaluate(mesh, &dirty);
    }

    fn attach(&mut self, mesh: &Mesh, t: usize, dirty: &mut Dirty) {
        if self.pressure.len() <= t {
            self.pressure.resize(t + 1, Pressure::default());
        }
        let Some(n) = tet_nodes(mesh, t) else {
            return;
        };
        for f in faces_of(n) {
            self.faces.entry(f).or_default().push(t);
            dirty.faces.insert(f);
        }
        for e in edges_of(n) {
            self.edges.entry(e).or_default().push(t);
            dirty.edges.insert(e);
        }
        let p = pressure_of(mesh, n);
        self.pressure[t] = p;
        self.solid += usize::from(p.solid);
        self.slivers += usize::from(p.sliver);
        self.flat += usize::from(p.flat);
    }

    fn detach(&mut self, mesh: &Mesh, t: usize, dirty: &mut Dirty) {
        let Some(n) = tet_nodes(mesh, t) else {
            return;
        };
        for f in faces_of(n) {
            remove_tet(&mut self.faces, f, t);
            dirty.faces.insert(f);
        }
        for e in edges_of(n) {
            remove_tet(&mut self.edges, e, t);
            dirty.edges.insert(e);
        }
        let p = std::mem::take(&mut self.pressure[t]);
        self.solid -= usize::from(p.solid);
        self.slivers -= usize::from(p.sliver);
        self.flat -= usize::from(p.flat);
    }

    fn evaluate(&mut self, mesh: &Mesh, dirty: &Dirty) {
        for &f in &dirty.faces {
            let flip = self.faces.get(&f).and_then(|t| face_flip(mesh, f, t));
            match flip {
                Some(flip) => self.face_flips.insert(f, flip),
                None => self.face_flips.remove(&f),
            };
        }
        for &e in &dirty.edges {
            let flip = self.edges.get(&e).and_then(|t| edge_flip(mesh, e, t));
            match flip {
                Some(flip) => self.edge_flips.insert(e, flip),
                None => self.edge_flips.remove(&e),
            };
        }
    }
}

/// The faces and edges whose tetrahedra changed.
#[derive(Default)]
struct Dirty {
    faces: BTreeSet<Face>,
    edges: BTreeSet<Edge>,
}

fn remove_tet<K: std::hash::Hash + Eq>(map: &mut HashMap<K, Vec<usize>>, key: K, t: usize) {
    if let Some(tets) = map.get_mut(&key) {
        tets.retain(|&x| x != t);
        if tets.is_empty() {
            map.remove(&key);
        }
    }
}

fn tet_nodes(mesh: &Mesh, t: usize) -> Option<[u64; 4]> {
    let e = mesh.elements.get(t)?;
    if e.etype != ElementType::Tetrahedron4 {
        return None;
    }
    e.node_ids.as_slice().try_into().ok()
}

fn faces_of(n: [u64; 4]) -> [Face; 4] {
    [
        [n[0], n[1], n[2]],
        [n[0], n[1], n[3]],
        [n[0], n[2], n[3]],
        [n[1], n[2], n[3]],
    ]
    .map(|mut f| {
        f.sort_unstable();
        f
    })
}

fn edges_of(n: [u64; 4]) -> [Edge; 6] {
    [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]].map(|[a, b]| {
        let (a, b) = (n[a], n[b]);
        [a.min(b), a.max(b)]
    })
}

/// The 2-3 flip of `face`, if it is valid and improves the two tetrahedra.
fn face_flip(mesh: &Mesh, face: Face, tets: &[usize]) -> Option<FaceFlip> {
    let mut remove: [usize; 2] = tets.try_into().ok()?;
    remove.sort_unstable();
    let old = [tet_nodes(mesh, remove[0])?, tet_nodes(mesh, remove[1])?];
    let apex = |n: [u64; 4]| n.into_iter().find(|v| !face.contains(v));
    let (o0, o1) = (apex(old[0])?, apex(old[1])?);
    if o0 == o1 {
        return None;
    }
    // Bistellar 2-3 validity: the new edge (o0, o1) must strictly pierce the
    // interior of the removed shared face, so the three replacement tets
    // decompose exactly the old pair's region. Same gate as
    // mesh_optimize::edge_swap_pass.
    if !pierces(mesh, [o0, o1], face)? {
        return None;
    }
    let new = [
        [o0, o1, face[0], face[1]],
        [o0, o1, face[1], face[2]],
        [o0, o1, face[2], face[0]],
    ];
    let before = aggregate_tet_quality(mesh, &old)?;
    let quality = aggregate_tet_quality(mesh, &new)?;
    is_better_quality(quality, before).then_some(FaceFlip {
        remove,
        new,
        quality,
    })
}

/// The 3-2 flip of `edge`, if it is valid and improves the three tetrahedra
/// or removes slivers at a bounded loss.
fn edge_flip(mesh: &Mesh, edge: Edge, tets: &[usize]) -> Option<EdgeFlip> {
    let mut remove: [usize; 3] = tets.try_into().ok()?;
    remove.sort_unstable();
    let mut old = [[0u64; 4]; 3];
    let mut ring = BTreeSet::new();
    let mut sides = BTreeSet::new();
    for (slot, &t) in old.iter_mut().zip(&remove) {
        *slot = tet_nodes(mesh, t)?;
        let mut rest = slot.iter().copied().filter(|v| !edge.contains(v));
        let (p, q) = (rest.next()?, rest.next()?);
        ring.extend([p, q]);
        sides.insert([p.min(q), p.max(q)]);
    }
    // three different sides of one triangle
    if ring.len() != 3 || sides.len() != 3 {
        return None;
    }
    let mut ring = ring.into_iter();
    let (a, b, c) = (ring.next()?, ring.next()?, ring.next()?);
    // Bistellar 3-2 validity: the removed edge must pierce the interior of
    // the opposite triangle, so the replacement pair decomposes exactly the
    // three ring tets' region. Same gate as
    // mesh_optimize::edge_removal_pass_3_2.
    if !pierces(mesh, edge, [a, b, c])? {
        return None;
    }
    let new = [[a, b, c, edge[0]], [a, b, c, edge[1]]];
    let (old_d, old_s, old_r) = aggregate_tet_quality(mesh, &old)?;
    let quality = aggregate_tet_quality(mesh, &new)?;
    let (new_d, new_s, new_r) = quality;
    let strict = is_better_quality(quality, (old_d, old_s, old_r));
    let sliver_delta = old_s - new_s;
    let relaxed = (sliver_delta > 0.08 || (old_s >= 0.66 && new_s <= 0.34))
        && new_d >= old_d * 0.70
        && new_r <= old_r * 1.35;
    (strict || relaxed).then_some(EdgeFlip {
        remove,
        new,
        quality,
        sliver_delta,
        relaxed: !strict,
    })
}

fn pierces(mesh: &Mesh, [u, v]: Edge, [a, b, c]: Face) -> Option<bool> {
    let at = |id| node_xyz_from_mesh(mesh, id).ok();
    Some(segment_pierces_triangle(
        at(u)?,
        at(v)?,
        [at(a)?, at(b)?, at(c)?],
    ))
}

fn is_better_quality(a: Quality, b: Quality) -> bool {
    (a.0 > b.0 + 1e-6)
        || ((a.0 - b.0).abs() < 1e-6
            && ((a.1 < b.1 - 1e-9) || ((a.1 - b.1).abs() < 1e-9 && a.2 < b.2 - 1e-9)))
}

/// Worst dihedral angle and radius-edge ratio of a tetrahedron, `None` when
/// it is flat.
fn shape(mesh: &Mesh, n: [u64; 4]) -> Option<(f64, f64)> {
    let mut p = [[0.0f64; 3]; 4];
    for (p, id) in p.iter_mut().zip(n) {
        *p = node_xyz_from_mesh(mesh, id).ok()?;
    }
    let [a, b, c, d] = p;
    (tetra_volume(a, b, c, d) > 1e-15).then(|| {
        (
            min_dihedral_points(a, b, c, d),
            radius_edge_ratio_points(a, b, c, d),
        )
    })
}

fn is_sliver(angle: f64, ratio: f64) -> bool {
    angle < 6.0 && ratio > 1.8
}

fn pressure_of(mesh: &Mesh, n: [u64; 4]) -> Pressure {
    let Some((angle, ratio)) = shape(mesh, n) else {
        return Pressure::default();
    };
    let finite = angle.is_finite() && ratio.is_finite();
    Pressure {
        solid: true,
        sliver: finite && is_sliver(angle, ratio),
        flat: finite && angle <= PRESSURE_ANGLE,
    }
}

fn aggregate_tet_quality(mesh: &Mesh, tets: &[[u64; 4]]) -> Option<Quality> {
    let mut min_d = f64::MAX;
    let mut max_r = 0.0_f64;
    let mut slivers = 0usize;
    for &tet in tets {
        let (angle, ratio) = shape(mesh, tet)?;
        if !angle.is_finite() || !ratio.is_finite() {
            return None;
        }
        min_d = min_d.min(angle);
        max_r = max_r.max(ratio);
        slivers += usize::from(is_sliver(angle, ratio));
    }
    Some((min_d, slivers as f64 / (tets.len() as f64), max_r))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rmsh_model::Node;

    /// Six tetrahedra around the diagonal of each cell of a jittered grid.
    fn jittered_grid(n: u64) -> Mesh {
        let mut mesh = Mesh::new();
        let id = |i: u64, j: u64, k: u64| 1 + i + (n + 1) * (j + (n + 1) * k);
        let mut seed = 7u64;
        for k in 0..=n {
            for j in 0..=n {
                for i in 0..=n {
                    let mut at = |x: u64| {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                        x as f64 + 0.9 * ((seed >> 40) as f64 / (1u64 << 24) as f64 - 0.5)
                    };
                    let (x, y, z) = (at(i), at(j), at(k));
                    mesh.add_node(Node::new(id(i, j, k), x, y, z));
                }
            }
        }
        let mut next = 1;
        for k in 0..n {
            for j in 0..n {
                for i in 0..n {
                    for order in [
                        [0, 1, 2],
                        [0, 2, 1],
                        [1, 0, 2],
                        [1, 2, 0],
                        [2, 0, 1],
                        [2, 1, 0],
                    ] {
                        let mut c = [i, j, k];
                        let mut nodes = vec![id(c[0], c[1], c[2])];
                        for axis in order {
                            c[axis] += 1;
                            nodes.push(id(c[0], c[1], c[2]));
                        }
                        mesh.add_element(Element::new(next, ElementType::Tetrahedron4, nodes));
                        next += 1;
                    }
                }
            }
        }
        mesh
    }

    /// After any number of flips the table is the one a full scan builds.
    #[test]
    fn the_flip_table_matches_a_full_scan() {
        let mut mesh = jittered_grid(4);
        let mut next = 10_000;
        let mut flips = Flips::new(&mesh);
        let mut made = 0;
        while let Some(f) = flips.best_face() {
            let (remove, new) = (f.remove, f.new);
            flips.apply(&mut mesh, &remove, &new, &mut next);
            if let Some((_, f)) = flips.best_edge(&HashSet::new()) {
                let (remove, new) = (f.remove, f.new);
                flips.apply(&mut mesh, &remove, &new, &mut next);
            }
            made += 1;
            let fresh = Flips::new(&mesh);
            let key = |f: &Flips| {
                let faces: Vec<_> = f
                    .face_flips
                    .iter()
                    .map(|(k, v)| (*k, v.remove, v.new))
                    .collect();
                let edges: Vec<_> = f
                    .edge_flips
                    .iter()
                    .map(|(k, v)| (*k, v.remove, v.new))
                    .collect();
                (faces, edges, f.solid, f.slivers, f.flat)
            };
            assert_eq!(key(&flips), key(&fresh), "after step {made}");
            if made == 40 {
                break;
            }
        }
        assert!(made > 5, "only {made} steps");
    }
}
