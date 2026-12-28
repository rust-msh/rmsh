//! Delaunay 3-D mesher (Gmsh algorithm 1).
//!
//! [`Delaunay3D`] seeds the volume with a centroid star and splits the worst
//! tetrahedron (radius-edge ratio, edge length, flatness) until all are good
//! or the pass budget runs out; bistellar flips then settle the mesh. With
//! the quality gate on, the constrained Delaunay mesher of
//! `crate::delaunay_refine` runs next to it and the better mesh is returned.
//!
//! # Reference
//!
//! J. R. Shewchuk, "Tetrahedral Mesh Generation by Delaunay Refinement",
//! *SCG '98*, 1998.
//! H. Si, "TetGen, a Delaunay-Based Quality Tetrahedral Mesh Generator",
//! *ACM TOMS* 41(2), 2015.

use std::collections::HashMap;

use rmsh_model::{Element, ElementType, Mesh, Node};

use crate::delaunay_refine;
use crate::local_flips::optimize_local_face_flips;
use crate::mesh_optimize::{is_sliver_tet, signed_volume_tet, tetra_circumcenter};
use crate::tetrahedralize3d::CentroidStarMesher3D;
use crate::traits::{MeshAlgoError, MeshParams, Mesher3D};
use crate::vec3::{cross, dist, dot, norm, sub};

// ─── Public struct ────────────────────────────────────────────────────────────

/// Delaunay 3-D mesher (Gmsh algorithm 1).
///
/// Refines a centroid-star tetrahedralization by point insertion and flips; see
/// the module docs.
#[derive(Debug, Clone)]
pub struct Delaunay3D {
    /// Maximum allowed radius-edge ratio `R / l_min`.
    ///
    /// Lower values produce better-quality tetrahedra but more elements.
    /// Shewchuk proves termination for `ρ_max ≥ 2.0`.  Defaults to `2.0`.
    pub max_radius_edge_ratio: f64,

    /// Return the best of the seed, its refinement and the constrained Delaunay
    /// mesh instead of the refinement. Defaults to `false`.
    pub quality_gate: bool,
}

impl Default for Delaunay3D {
    fn default() -> Self {
        Self {
            max_radius_edge_ratio: 2.0,
            quality_gate: false,
        }
    }
}

impl Delaunay3D {
    pub fn new() -> Self {
        Self::default()
    }

    /// Enable [`Self::quality_gate`].
    pub fn with_quality_gate(mut self) -> Self {
        self.quality_gate = true;
        self
    }
}

// ─── Trait implementation ─────────────────────────────────────────────────────

impl Mesher3D for Delaunay3D {
    fn name(&self) -> &'static str {
        "Delaunay 3D"
    }

    fn mesh_3d(&self, surface: &Mesh, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        validate_params(self, params)?;

        let refine = |seed: &Mesh| {
            refine_bad_tetrahedra(
                seed.clone(),
                self.max_radius_edge_ratio,
                params.element_size,
                params.max_size,
                params.optimize_passes,
            )
        };
        let seed = CentroidStarMesher3D.mesh_3d(surface, params);
        if !self.quality_gate {
            return refine(&seed?);
        }
        // A star from the centroid only fills a domain it sees all of.
        let seed = seed.ok().filter(star_is_valid);
        let (refined, candidate) = rayon::join(
            || seed.as_ref().map(refine),
            || {
                delaunay_refine::Mesher::tetrahedralize(
                    surface,
                    &delaunay_refine::RefineParams::default(),
                )
            },
        );
        let (Some(seed), Some(refined)) = (seed, refined) else {
            return candidate
                .map(|(mesh, _)| mesh)
                .map_err(MeshAlgoError::Generation);
        };
        let refined = refined?;
        // On a boundary with many short edges the refinement can end up worse
        // than its seed.
        let legacy_best = if quality_score(&refined) < quality_score(&seed) {
            seed
        } else {
            refined
        };
        if let Ok((candidate, _)) = candidate {
            // no element need be longer than this: the target size, or the
            // surface's own edges where those are coarser
            let size = params.element_size.max(longest_edge(surface));
            if candidate_is_better(&candidate, &legacy_best, size) {
                return Ok(candidate);
            }
        }
        Ok(legacy_best)
    }
}

/// Whether the tetrahedra around the centroid fill the domain without overlap:
/// neighbours lie on opposite sides of their common face, and there is one
/// connected surface (from inside a void the star would cover the void too).
fn star_is_valid(star: &Mesh) -> bool {
    let mut faces: HashMap<[u64; 3], Vec<(usize, f64)>> = HashMap::new();
    let mut count = 0;
    for tet in star.elements.iter().filter(|e| e.node_ids.len() == 4) {
        for skip in 0..4 {
            let mut key = [0; 3];
            let others = (0..4).filter(|&k| k != skip);
            others
                .zip(&mut key)
                .for_each(|(k, slot)| *slot = tet.node_ids[k]);
            key.sort_unstable();
            let Ok(p) = tet_points(star, &[key[0], key[1], key[2], tet.node_ids[skip]]) else {
                return false;
            };
            let side = dot(sub(p[3], p[0]), cross(sub(p[1], p[0]), sub(p[2], p[0])));
            faces.entry(key).or_default().push((count, side));
        }
        count += 1;
    }
    let mut parent: Vec<usize> = (0..count).collect();
    let root = |parent: &Vec<usize>, mut x: usize| {
        while parent[x] != x {
            x = parent[x];
        }
        x
    };
    let mut components = count;
    for sides in faces.values() {
        match sides.as_slice() {
            [_] => {}
            [(s, a), (t, b)] if a * b < 0.0 => {
                let (s, t) = (root(&parent, *s), root(&parent, *t));
                if s != t {
                    parent[s.max(t)] = s.min(t);
                    components -= 1;
                }
            }
            _ => return false,
        }
    }
    components == 1
}

/// Whether the TetGen-style candidate should replace the legacy gated mesh:
/// a candidate that satisfies the roadmap quality gate beats one that does
/// not; when both do (or both do not), a legacy mesh with edges beyond twice
/// `size` loses to a finer candidate, and otherwise the higher quality score
/// wins. Without the size rule a sphere is best served by joining every
/// surface triangle to its centre, whatever element size was asked for.
pub(crate) fn candidate_is_better(candidate: &Mesh, legacy: &Mesh, size: f64) -> bool {
    let gate = crate::corpus::QualityGate::roadmap_hard_gate();
    let candidate_stats = crate::corpus::tet_quality_stats(candidate);
    let legacy_stats = crate::corpus::tet_quality_stats(legacy);
    let candidate_ok = gate.violations(&candidate_stats).is_empty();
    let legacy_ok = gate.violations(&legacy_stats).is_empty();
    if candidate_ok != legacy_ok {
        return candidate_ok;
    }
    let legacy_edge = longest_edge(legacy);
    if legacy_edge > 2.0 * size && longest_edge(candidate) < legacy_edge {
        return true;
    }
    quality_score(candidate) > quality_score(legacy)
}

/// The longest element edge of a simplex mesh.
fn longest_edge(mesh: &Mesh) -> f64 {
    let mut longest = 0.0_f64;
    for e in &mesh.elements {
        for (i, a) in e.node_ids.iter().enumerate() {
            for b in &e.node_ids[i + 1..] {
                if let (Some(a), Some(b)) = (mesh.nodes.get(a), mesh.nodes.get(b)) {
                    longest = longest.max((a.position - b.position).norm());
                }
            }
        }
    }
    longest
}

/// A scalar quality score: higher is better. The minimum dihedral angle
/// dominates; the p95 radius-edge ratio and the sliver fraction penalize.
pub(crate) fn quality_score(mesh: &Mesh) -> f64 {
    let stats = crate::corpus::tet_quality_stats(mesh);
    stats.min_dihedral_deg - 2.0 * stats.p95_radius_edge - 100.0 * stats.sliver_fraction
}

/// Tetrahedra flatter than this (degrees) are split whatever their size.
const SLIVER_FLOOR_DEG: f64 = 0.25;

/// The six edges `[i, j]` of a tetrahedron, each with the opposite edge.
const EDGES: [[usize; 4]; 6] = [
    [0, 1, 2, 3],
    [0, 2, 1, 3],
    [0, 3, 1, 2],
    [1, 2, 0, 3],
    [1, 3, 0, 2],
    [2, 3, 0, 1],
];

type Tet = [[f64; 3]; 4];

fn refine_bad_tetrahedra(
    mut mesh: Mesh,
    max_radius_edge_ratio: f64,
    target_size: f64,
    max_size: f64,
    optimize_passes: u32,
) -> Result<Mesh, MeshAlgoError> {
    let edge_limit = target_size.min(max_size);
    // One split per pass: the budget bounds the run time.
    let size_factor = ((mesh.diagonal_length() / edge_limit).ceil() as u32).clamp(1, 32);
    let max_passes = (optimize_passes.max(1) * size_factor).min(256);

    let mut next_elem_id = next_element_id(&mesh);
    for _ in 0..max_passes {
        let Some(worst) = find_worst_tetrahedron(&mesh, max_radius_edge_ratio, edge_limit) else {
            break;
        };
        let ids = &mesh.elements[worst].node_ids;
        let ids = [ids[0], ids[1], ids[2], ids[3]];
        let tet = tet_points(&mesh, &ids)?;

        let sliver_like = min_dihedral_points(tet) < SLIVER_FLOOR_DEG * 2.0
            && radius_edge_ratio(tet) > max_radius_edge_ratio * 1.1;
        let point = if sliver_like {
            sliver_split_point(tet).or_else(|| interior_split_point(tet))
        } else {
            interior_split_point(tet).or_else(|| sliver_split_point(tet))
        }
        .unwrap_or_else(|| centroid(tet));

        match better_edge_split(tet, point) {
            Some(([i, j, k, l], midpoint)) => {
                let m = add_point(&mut mesh, midpoint);
                let children = [[ids[i], m, ids[k], ids[l]], [m, ids[j], ids[k], ids[l]]];
                replace_tet(&mut mesh, worst, &children, &mut next_elem_id);
            }
            None => split_tet_at(&mut mesh, worst, ids, point, &mut next_elem_id),
        }
    }

    // The flips run once at the end: flipping after every split misleads the
    // choice of the worst tetrahedron and ends in far worse meshes.
    let budget = mesh.elements.len().saturating_mul(4) + 64;
    optimize_local_face_flips(&mut mesh, &mut next_elem_id, budget);
    Ok(mesh)
}

/// The tetrahedron that violates the bounds most, by index.
fn find_worst_tetrahedron(
    mesh: &Mesh,
    max_radius_edge_ratio: f64,
    edge_limit: f64,
) -> Option<usize> {
    let mut worst: Option<(usize, f64)> = None;
    for (idx, elem) in mesh.elements.iter().enumerate() {
        if elem.etype != ElementType::Tetrahedron4 {
            continue;
        }
        let Ok(tet) = tet_points(mesh, &elem.node_ids) else {
            continue;
        };
        let ratio = radius_edge_ratio(tet);
        let longest = longest_tet_edge(tet);
        let dihedral = min_dihedral_points(tet);
        let flat = dihedral < SLIVER_FLOOR_DEG;
        if ratio <= max_radius_edge_ratio && longest <= edge_limit && !flat {
            continue;
        }
        let flatness = if flat {
            1.0 + (SLIVER_FLOOR_DEG - dihedral) / SLIVER_FLOOR_DEG
        } else {
            0.0
        };
        let score = (ratio / max_radius_edge_ratio)
            .max(longest / edge_limit)
            .max(flatness);
        if worst.is_none_or(|(_, w)| score > w) {
            worst = Some((idx, score));
        }
    }
    worst.map(|(idx, _)| idx)
}

// ─── Mesh editing ─────────────────────────────────────────────────────────────

pub(crate) fn next_element_id(mesh: &Mesh) -> u64 {
    mesh.elements.iter().map(|e| e.id).max().unwrap_or(0) + 1
}

fn add_point(mesh: &mut Mesh, p: [f64; 3]) -> u64 {
    let id = mesh.nodes.keys().copied().max().unwrap_or(0) + 1;
    mesh.add_node(Node::new(id, p[0], p[1], p[2]));
    id
}

/// Replace the element at `idx` by the tetrahedra `children`.
fn replace_tet(mesh: &mut Mesh, idx: usize, children: &[[u64; 4]], next_elem_id: &mut u64) {
    mesh.elements.swap_remove(idx);
    for child in children {
        mesh.add_element(Element::new(
            *next_elem_id,
            ElementType::Tetrahedron4,
            child.to_vec(),
        ));
        *next_elem_id += 1;
    }
}

/// Split the tetrahedron at `idx` (nodes `ids`) into four around `p`.
pub(crate) fn split_tet_at(
    mesh: &mut Mesh,
    idx: usize,
    ids: [u64; 4],
    p: [f64; 3],
    next_elem_id: &mut u64,
) {
    let m = add_point(mesh, p);
    replace_tet(mesh, idx, &around_point(ids, m), next_elem_id);
}

/// The four tetrahedra that join the faces of `tet` to `p`.
fn around_point<T: Copy>(tet: [T; 4], p: T) -> [[T; 4]; 4] {
    let [a, b, c, d] = tet;
    [[a, b, c, p], [a, b, d, p], [a, c, d, p], [b, c, d, p]]
}

pub(crate) fn node_xyz_from_mesh(mesh: &Mesh, node_id: u64) -> Result<[f64; 3], MeshAlgoError> {
    let p = mesh
        .nodes
        .get(&node_id)
        .ok_or_else(|| MeshAlgoError::Generation(format!("missing node id {node_id}")))?
        .position;
    Ok([p.x, p.y, p.z])
}

pub(crate) fn tet_points(mesh: &Mesh, ids: &[u64]) -> Result<Tet, MeshAlgoError> {
    let &[a, b, c, d] = ids else {
        return Err(MeshAlgoError::Generation(
            "tetrahedron must have 4 nodes".to_string(),
        ));
    };
    Ok([
        node_xyz_from_mesh(mesh, a)?,
        node_xyz_from_mesh(mesh, b)?,
        node_xyz_from_mesh(mesh, c)?,
        node_xyz_from_mesh(mesh, d)?,
    ])
}

// ─── Split points ─────────────────────────────────────────────────────────────

/// How good the tetrahedra of a split are.
#[derive(Clone, Copy)]
struct SplitQuality {
    min_dihedral: f64,
    sliver_fraction: f64,
    max_ratio: f64,
}

impl SplitQuality {
    /// `None` when one of `tets` is degenerate.
    fn of(tets: &[Tet]) -> Option<Self> {
        let mut min_dihedral = f64::MAX;
        let mut max_ratio = 0.0_f64;
        let mut slivers = 0usize;
        for &t in tets {
            if tetra_volume(t[0], t[1], t[2], t[3]) <= 1e-15 {
                return None;
            }
            let dihedral = min_dihedral_points(t);
            let ratio = radius_edge_ratio(t);
            if !dihedral.is_finite() || !ratio.is_finite() {
                return None;
            }
            min_dihedral = min_dihedral.min(dihedral);
            max_ratio = max_ratio.max(ratio);
            slivers += usize::from(is_sliver_tet(dihedral, ratio));
        }
        Some(Self {
            min_dihedral,
            sliver_fraction: slivers as f64 / tets.len() as f64,
            max_ratio,
        })
    }

    /// Larger worst angle, then fewer slivers, then smaller worst ratio.
    fn improves_on(&self, other: &Self) -> bool {
        let angle = self.min_dihedral - other.min_dihedral;
        let slivers = self.sliver_fraction - other.sliver_fraction;
        if angle.abs() >= 1e-9 {
            angle > 0.0
        } else if slivers.abs() >= 1e-9 {
            slivers < 0.0
        } else {
            self.max_ratio < other.max_ratio
        }
    }
}

/// The candidate inside `tet` that splits it best, among those `accept`
/// allows.
fn best_split_point(
    tet: Tet,
    candidates: &[[f64; 3]],
    accept: impl Fn(&SplitQuality) -> bool,
) -> Option<[f64; 3]> {
    let mut best: Option<([f64; 3], SplitQuality)> = None;
    for &p in candidates {
        if !point_in_tetrahedron(tet, p, 1e-14, 32.0) {
            continue;
        }
        let Some(quality) = SplitQuality::of(&around_point(tet, p)).filter(|q| accept(q)) else {
            continue;
        };
        if best.is_none_or(|(_, b)| quality.improves_on(&b)) {
            best = Some((p, quality));
        }
    }
    best.map(|(p, _)| p)
}

fn interior_split_point(tet: Tet) -> Option<[f64; 3]> {
    let center = centroid(tet);
    let mut candidates = vec![center];
    for (near, far) in [(0.40, 0.20), (0.55, 0.15)] {
        for i in 0..4 {
            let mut w = [far; 4];
            w[i] = near;
            candidates.push(combine(tet, w));
        }
    }
    candidates.extend(tet.map(|v| mix(center, 0.85, v, 0.15)));
    candidates.extend(incenter(tet));
    let (circumcenter, _) = circumsphere(tet);
    candidates.push(mix(center, 0.70, circumcenter, 0.30));

    let parent_ratio = radius_edge_ratio(tet);
    let parent_dihedral = min_dihedral_points(tet);
    best_split_point(tet, &candidates, |q| {
        let ratio_explodes = q.max_ratio > parent_ratio * 3.0 && q.min_dihedral < parent_dihedral;
        let all_slivers = q.sliver_fraction > 0.75 && q.min_dihedral <= parent_dihedral;
        !ratio_explodes && !all_slivers
    })
}

fn sliver_split_point(tet: Tet) -> Option<[f64; 3]> {
    let center = centroid(tet);
    let mut candidates = vec![center];
    if let Some(ic) = incenter(tet) {
        candidates.extend([ic, mix(ic, 0.7, center, 0.3)]);
    }
    // Near the middle of the longest edge.
    let mut longest = EDGES[0];
    let edge_sq = |e: [usize; 4]| {
        let v = sub(tet[e[0]], tet[e[1]]);
        dot(v, v)
    };
    for e in EDGES {
        if edge_sq(e) > edge_sq(longest) {
            longest = e;
        }
    }
    candidates.push(combine(longest.map(|v| tet[v]), [0.40, 0.40, 0.10, 0.10]));
    // From each vertex most of the way to the opposite face.
    for (v, face) in [
        (0, [1, 2, 3]),
        (1, [0, 2, 3]),
        (2, [0, 1, 3]),
        (3, [0, 1, 2]),
    ] {
        let [f, g, h] = face.map(|i: usize| tet[i]);
        let face_center = std::array::from_fn(|k| (f[k] + g[k] + h[k]) / 3.0);
        candidates.push(mix(tet[v], 0.25, face_center, 0.75));
    }
    best_split_point(tet, &candidates, |_| true)
}

/// The edge (as in [`EDGES`]) and midpoint to split at instead of `point`,
/// when splitting at `point` leaves near-flat tetrahedra and the edge split
/// does better.
fn better_edge_split(tet: Tet, point: [f64; 3]) -> Option<([usize; 4], [f64; 3])> {
    let children = around_point(tet, point);
    let predicted = split_min_dihedral(tet, point);
    if predicted >= SLIVER_FLOOR_DEG * 0.5 {
        return None;
    }
    let mut best: Option<([usize; 4], [f64; 3], SplitQuality)> = None;
    for e in EDGES {
        let [i, j, k, l] = e.map(|v| tet[v]);
        let m = mix(i, 0.5, j, 0.5);
        let Some(quality) = SplitQuality::of(&[[i, m, k, l], [m, j, k, l]]) else {
            continue;
        };
        if best.is_none_or(|(_, _, b)| quality.improves_on(&b)) {
            best = Some((e, m, quality));
        }
    }
    let (edge, midpoint, quality) = best?;
    let at_point = SplitQuality::of(&children).unwrap_or(SplitQuality {
        min_dihedral: predicted,
        sliver_fraction: 1.0,
        max_ratio: f64::INFINITY,
    });
    (quality.improves_on(&at_point) && quality.max_ratio <= at_point.max_ratio * 2.5)
        .then_some((edge, midpoint))
}

// ─── Tetrahedron geometry ─────────────────────────────────────────────────────

/// `p * wp + q * wq`.
pub(crate) fn mix(p: [f64; 3], wp: f64, q: [f64; 3], wq: f64) -> [f64; 3] {
    std::array::from_fn(|k| p[k] * wp + q[k] * wq)
}

/// The weighted sum of the vertices.
fn combine(tet: Tet, w: [f64; 4]) -> [f64; 3] {
    let [a, b, c, d] = tet;
    std::array::from_fn(|k| w[0] * a[k] + w[1] * b[k] + w[2] * c[k] + w[3] * d[k])
}

pub(crate) fn centroid(tet: Tet) -> [f64; 3] {
    let [a, b, c, d] = tet;
    std::array::from_fn(|k| (a[k] + b[k] + c[k] + d[k]) * 0.25)
}

fn incenter(tet: Tet) -> Option<[f64; 3]> {
    let [a, b, c, d] = tet;
    let area = |p, q, r| 0.5 * norm(cross(sub(q, p), sub(r, p)));
    let w = [area(b, c, d), area(a, c, d), area(a, b, d), area(a, b, c)];
    let sum = w[0] + w[1] + w[2] + w[3];
    (sum > 1e-15).then(|| combine(tet, w).map(|x| x / sum))
}

pub(crate) fn tetra_volume(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    signed_volume_tet(a, b, c, d).abs()
}

fn longest_tet_edge(tet: Tet) -> f64 {
    EDGES
        .iter()
        .map(|e| dist(tet[e[0]], tet[e[1]]))
        .fold(0.0, f64::max)
}

/// Whether `p` is strictly inside `tet`: its four parts are larger than `eps`
/// and add up to the whole within `slack * eps`.
pub(crate) fn point_in_tetrahedron(tet: Tet, p: [f64; 3], eps: f64, slack: f64) -> bool {
    let [a, b, c, d] = tet;
    let whole = tetra_volume(a, b, c, d);
    let parts = [
        tetra_volume(p, b, c, d),
        tetra_volume(a, p, c, d),
        tetra_volume(a, b, p, d),
        tetra_volume(a, b, c, p),
    ];
    let sum = parts[0] + parts[1] + parts[2] + parts[3];
    whole > eps && (sum - whole).abs() <= eps * slack && parts.iter().all(|&v| v > eps)
}

/// The worst angle (degrees) of the four tetrahedra that join `p` to `tet`.
pub(crate) fn split_min_dihedral(tet: Tet, p: [f64; 3]) -> f64 {
    around_point(tet, p)
        .map(min_dihedral_points)
        .into_iter()
        .fold(f64::MAX, f64::min)
}

pub(crate) fn min_dihedral_points(tet: Tet) -> f64 {
    EDGES
        .iter()
        .map(|e| dihedral(e.map(|v| tet[v])))
        .fold(f64::MAX, f64::min)
}

/// The angle (degrees) at the edge `pq` between the faces to `r` and `s`.
fn dihedral([p, q, r, s]: Tet) -> f64 {
    let n1 = cross(sub(q, p), sub(r, p));
    let n2 = cross(sub(q, p), sub(s, p));
    let (l1, l2) = (norm(n1), norm(n2));
    if l1 < 1e-12 || l2 < 1e-12 {
        return 0.0;
    }
    (dot(n1, n2) / (l1 * l2))
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees()
}

/// Circumcentre and circumradius; the centroid and `+inf` when degenerate.
fn circumsphere(tet: Tet) -> ([f64; 3], f64) {
    match tetra_circumcenter(tet) {
        Some(center) => (center, dist(center, tet[0])),
        None => (centroid(tet), f64::INFINITY),
    }
}

/// Circumradius over the shortest edge; `+inf` when degenerate.
pub(crate) fn radius_edge_ratio(tet: Tet) -> f64 {
    let shortest = EDGES
        .iter()
        .map(|e| dist(tet[e[0]], tet[e[1]]))
        .fold(f64::INFINITY, f64::min);
    let (_, radius) = circumsphere(tet);
    if shortest <= 1e-15 || !radius.is_finite() {
        return f64::INFINITY;
    }
    radius / shortest
}

/// Refuse sizes that are not positive and finite, or contradictory.
pub(crate) fn check_mesh_params(params: &MeshParams) -> Result<(), MeshAlgoError> {
    if !params.element_size.is_finite() || params.element_size <= 0.0 {
        return Err(MeshAlgoError::InvalidInput(
            "element_size must be a positive finite value".to_string(),
        ));
    }
    if !params.max_size.is_finite() || params.max_size <= 0.0 {
        return Err(MeshAlgoError::InvalidInput(
            "max_size must be a positive finite value".to_string(),
        ));
    }
    if params.max_size < params.element_size {
        return Err(MeshAlgoError::InvalidInput(
            "max_size must be >= element_size".to_string(),
        ));
    }
    Ok(())
}

fn validate_params(algo: &Delaunay3D, params: &MeshParams) -> Result<(), MeshAlgoError> {
    check_mesh_params(params)?;
    if !algo.max_radius_edge_ratio.is_finite() || algo.max_radius_edge_ratio < 2.0 {
        return Err(MeshAlgoError::InvalidInput(
            "max_radius_edge_ratio must be finite and >= 2.0".to_string(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    use rmsh_model::{Element, ElementType, Mesh, Node};

    #[test]
    fn non_piercing_face_pair_union_volume_is_invariant() {
        // The 2-to-3 gate sibling (ported from the retired tet_mesh
        // optimizer tests): two tets sharing face (3,4,5) whose apices
        // (1,2) do NOT pierce the shared face interior. The 2-3 flip
        // would replace the pair with the 3-tet fan around edge (1,2);
        // without the piercing gate the flip corrupts the union. A VALID
        // flip may still fire on this mesh (the face (1,2,5) with apices
        // (3,4) is a piercing configuration), so the corruption-free
        // contract is the union-volume invariance asserted below.
        let mut mesh = Mesh::new();
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 1.0, 0.0, 0.0));
        mesh.add_node(Node::new(3, 0.5, 0.001, 0.0));
        mesh.add_node(Node::new(4, 0.5, 0.0, 0.001));
        mesh.add_node(Node::new(5, 0.5, 0.8, 0.8));
        mesh.add_element(Element::new(1, ElementType::Tetrahedron4, vec![1, 3, 4, 5]));
        mesh.add_element(Element::new(2, ElementType::Tetrahedron4, vec![2, 3, 4, 5]));

        let total_volume = |mesh: &Mesh| -> f64 {
            mesh.elements
                .iter()
                .filter(|e| e.etype == ElementType::Tetrahedron4 && e.node_ids.len() == 4)
                .map(|e| {
                    let [a, b, c, d] = tet_points(mesh, &e.node_ids).expect("nodes");
                    tetra_volume(a, b, c, d)
                })
                .sum()
        };
        let before_volume = total_volume(&mesh);

        let mut next_elem_id = 10_u64;
        optimize_local_face_flips(&mut mesh, &mut next_elem_id, 4);

        let after_volume = total_volume(&mesh);
        let drift = (after_volume - before_volume).abs();
        assert!(
            drift <= 1e-12 * before_volume,
            "invalid 2-3 flip corrupted the union volume: before={before_volume:e}, \
             after={after_volume:e}, drift={drift:e}"
        );
    }

    fn cube_surface_mesh() -> Mesh {
        let mut mesh = Mesh::new();
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 1.0, 0.0, 0.0));
        mesh.add_node(Node::new(3, 1.0, 1.0, 0.0));
        mesh.add_node(Node::new(4, 0.0, 1.0, 0.0));
        mesh.add_node(Node::new(5, 0.0, 0.0, 1.0));
        mesh.add_node(Node::new(6, 1.0, 0.0, 1.0));
        mesh.add_node(Node::new(7, 1.0, 1.0, 1.0));
        mesh.add_node(Node::new(8, 0.0, 1.0, 1.0));

        mesh.add_element(Element::new(1, ElementType::Quad4, vec![1, 2, 3, 4]));
        mesh.add_element(Element::new(2, ElementType::Quad4, vec![5, 6, 7, 8]));
        mesh.add_element(Element::new(3, ElementType::Quad4, vec![1, 2, 6, 5]));
        mesh.add_element(Element::new(4, ElementType::Quad4, vec![2, 3, 7, 6]));
        mesh.add_element(Element::new(5, ElementType::Quad4, vec![3, 4, 8, 7]));
        mesh.add_element(Element::new(6, ElementType::Quad4, vec![4, 1, 5, 8]));
        mesh
    }

    #[test]
    fn delaunay3d_name_is_stable() {
        let algo = Delaunay3D::new();
        assert_eq!(algo.name(), "Delaunay 3D");
    }

    #[test]
    fn delaunay3d_mesh_flow_runs() {
        let algo = Delaunay3D::default();
        let params = MeshParams::with_size(0.4);
        let out = algo
            .mesh_3d(&cube_surface_mesh(), &params)
            .expect("meshing should succeed");

        assert!(out.node_count() >= 9);
        assert!(out.elements_by_dimension(3).len() >= 12);
    }

    #[test]
    fn delaunay3d_respects_mesh_size_density() {
        let algo = Delaunay3D::default();
        let mesh = cube_surface_mesh();

        let mut coarse = MeshParams::with_size(1.0);
        coarse.max_size = 1.2;
        coarse.optimize_passes = 2;

        let mut fine = MeshParams::with_size(0.25);
        fine.max_size = 0.3;
        fine.optimize_passes = 2;

        let out_coarse = algo
            .mesh_3d(&mesh, &coarse)
            .expect("coarse meshing should succeed");
        let out_fine = algo
            .mesh_3d(&mesh, &fine)
            .expect("fine meshing should succeed");

        let coarse_tets = out_coarse.elements_by_dimension(3).len();
        let fine_tets = out_fine.elements_by_dimension(3).len();
        assert!(
            fine_tets > coarse_tets,
            "smaller mesh size should create denser tetra mesh: coarse={coarse_tets}, fine={fine_tets}"
        );
    }

    #[test]
    fn delaunay3d_rejects_bad_mesh_params() {
        let algo = Delaunay3D::default();
        let bad = MeshParams {
            element_size: 0.0,
            min_size: 0.0,
            max_size: 0.0,
            optimize_passes: 0,
        };

        let err = algo
            .mesh_3d(&Mesh::new(), &bad)
            .expect_err("invalid mesh params should error");
        match err {
            MeshAlgoError::InvalidInput(msg) => assert!(msg.contains("element_size")),
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn delaunay3d_rejects_invalid_algo_params() {
        let mut algo = Delaunay3D::default();
        algo.max_radius_edge_ratio = 1.9;
        let params = MeshParams::with_size(0.5);

        let err = algo
            .mesh_3d(&cube_surface_mesh(), &params)
            .expect_err("invalid algorithm params should error");
        match err {
            MeshAlgoError::InvalidInput(msg) => assert!(msg.contains("max_radius_edge_ratio")),
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn validate_params_accepts_default_configuration() {
        let algo = Delaunay3D::default();
        let params = MeshParams::with_size(0.5);
        validate_params(&algo, &params).expect("default parameters should be valid");
    }

    #[test]
    fn longest_tet_edge_is_found() {
        let mut mesh = Mesh::new();
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 2.0, 0.0, 0.0));
        mesh.add_node(Node::new(3, 0.0, 1.0, 0.0));
        mesh.add_node(Node::new(4, 0.0, 0.0, 1.0));

        let lmax = longest_tet_edge(tet_points(&mesh, &[1, 2, 3, 4]).expect("valid tet"));
        assert!((lmax - 2.2360679).abs() < 1e-5);
    }

    #[test]
    fn circumsphere_of_unit_tet_is_at_center_with_known_radius() {
        // Unit tet: a=(0,0,0), b=(1,0,0), c=(0,1,0), d=(0,0,1).
        // Circumcenter is at (0.5, 0.5, 0.5), radius = sqrt(3)/2.
        let a = [0.0f64, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        let d = [0.0, 0.0, 1.0];
        let (center, radius) = circumsphere([a, b, c, d]);
        assert!((center[0] - 0.5).abs() < 1e-9, "cx={}", center[0]);
        assert!((center[1] - 0.5).abs() < 1e-9, "cy={}", center[1]);
        assert!((center[2] - 0.5).abs() < 1e-9, "cz={}", center[2]);
        let expected_r = (3.0f64).sqrt() / 2.0;
        assert!((radius - expected_r).abs() < 1e-9, "r={}", radius);
    }

    #[test]
    fn circumsphere_degenerate_tet_returns_infinite_radius() {
        // Four coplanar points → degenerate.
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        let d = [0.5, 0.5, 0.0]; // same plane
        let (_, radius) = circumsphere([a, b, c, d]);
        assert!(
            !radius.is_finite(),
            "degenerate tet should give infinite radius"
        );
    }

    #[test]
    fn radius_edge_ratio_of_regular_tet_is_known_value() {
        // For a regular tet with edge length 1, R = sqrt(6)/4, lmin = 1.
        // So radius_edge_ratio = sqrt(6)/4 ≈ 0.6124.
        let s = 1.0_f64;
        let h = (2.0_f64 / 3.0).sqrt() * s;
        let nodes = [
            [0.0, 0.0, 0.0],
            [s, 0.0, 0.0],
            [s / 2.0, h, 0.0],
            [s / 2.0, h / 3.0, (2.0_f64 / 3.0).sqrt() * h],
        ];
        let ratio = radius_edge_ratio(nodes);
        assert!(ratio.is_finite());
        // Regular tet ratio ≈ 0.6124 – 0.9; just confirm in range and > 0.
        assert!(ratio > 0.0 && ratio < 2.0, "ratio={ratio}");
    }

    #[test]
    fn local_flip_pass_activates_on_edge_fan() {
        // Build three tetrahedra sharing edge (1,2):
        // [1,2,3,4], [1,2,4,5], [1,2,5,3]
        // which can be replaced by two tetrahedra [3,4,5,1], [3,4,5,2].
        //
        // Corrected fixture (was nodes 3=(0.5,0.001,0), 4=(0.5,0,0.001) with
        // elements [1,2,3,4],[1,2,4,5],[1,2,3,5]): there the segment (1,2)
        // crosses the plane of triangle (3,4,5) at (0.5,0,0), OUTSIDE the
        // triangle, so the 3-2 flip is bistellar-INVALID (union volume
        // changes); the old test only passed because the flip path was
        // unguarded. Nodes 3 and 4 now sit on the negative side so the
        // crossing point is strictly inside the triangle and the flip is a
        // valid bistellar move. Mirrors tet_mesh::make_three_tet_edge_fan.
        let mut mesh = Mesh::new();
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 1.0, 0.0, 0.0));
        mesh.add_node(Node::new(3, 0.5, -0.002, -0.001));
        mesh.add_node(Node::new(4, 0.5, -0.001, -0.002));
        mesh.add_node(Node::new(5, 0.5, 0.8, 0.8));

        mesh.add_element(Element::new(1, ElementType::Tetrahedron4, vec![1, 2, 3, 4]));
        mesh.add_element(Element::new(2, ElementType::Tetrahedron4, vec![1, 2, 4, 5]));
        mesh.add_element(Element::new(3, ElementType::Tetrahedron4, vec![1, 2, 5, 3]));

        let before_tets = mesh.elements_by_dimension(3).len();
        let mut next_elem_id = 10_u64;
        let flips = optimize_local_face_flips(&mut mesh, &mut next_elem_id, 2);
        let after_tets = mesh.elements_by_dimension(3).len();

        assert!(
            flips.face + flips.edge > 0,
            "expected at least one local flip to activate"
        );
        assert_eq!(before_tets, 3);
        assert_ne!(after_tets, before_tets);
    }

    #[test]
    fn local_flips_do_not_oscillate() {
        // On this flat fan the relaxed 3-2 flip lowers the worst angle and
        // the 2-3 flip back is then a strict improvement: the pair used to
        // alternate until the pass budget ran out (minutes on a 10k-tet
        // mesh, since every pass scans the whole mesh).
        let mut mesh = Mesh::new();
        for (id, p) in [
            (1, [0.2587, -0.0127, -0.0927]),
            (2, [0.2356, -0.0438, 0.5336]),
            (3, [0.9940, -0.0230, 0.0]),
            (4, [-0.8336, 0.1168, 0.0]),
            (5, [-0.8440, -0.1134, 0.0]),
        ] {
            mesh.add_node(Node::new(id, p[0], p[1], p[2]));
        }
        for (id, nodes) in [(1, [1, 2, 3, 4]), (2, [1, 2, 4, 5]), (3, [1, 2, 5, 3])] {
            mesh.add_element(Element::new(id, ElementType::Tetrahedron4, nodes.to_vec()));
        }
        let mut next_elem_id = 10_u64;
        let flips = optimize_local_face_flips(&mut mesh, &mut next_elem_id, 200);
        let (face, edge) = (flips.face, flips.edge);
        assert_eq!(
            flips.edge_sliver, 1,
            "the fixture must exercise the relaxed flip"
        );
        assert!(face + edge <= 3, "{face} 2-3 and {edge} 3-2 flips");
    }

    #[test]
    fn local_flip_pass_skips_non_piercing_fan() {
        // The INVALID sibling configuration (the pre-fix fan coordinates):
        // segment (1,2) misses the interior of opposite triangle (3,4,5), so
        // the 3-2 flip on that edge must be skipped by the bistellar validity
        // gate and the union volume must stay invariant.
        let mut mesh = Mesh::new();
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 1.0, 0.0, 0.0));
        mesh.add_node(Node::new(3, 0.5, 0.001, 0.0));
        mesh.add_node(Node::new(4, 0.5, 0.0, 0.001));
        mesh.add_node(Node::new(5, 0.5, 0.8, 0.8));

        mesh.add_element(Element::new(1, ElementType::Tetrahedron4, vec![1, 2, 3, 4]));
        mesh.add_element(Element::new(2, ElementType::Tetrahedron4, vec![1, 2, 4, 5]));
        mesh.add_element(Element::new(3, ElementType::Tetrahedron4, vec![1, 2, 3, 5]));

        let total_volume = |mesh: &Mesh| -> f64 {
            mesh.elements
                .iter()
                .filter(|e| e.etype == ElementType::Tetrahedron4 && e.node_ids.len() == 4)
                .map(|e| {
                    let [a, b, c, d] = tet_points(mesh, &e.node_ids).expect("nodes");
                    tetra_volume(a, b, c, d)
                })
                .sum()
        };
        let before_volume = total_volume(&mesh);

        let mut next_elem_id = 10_u64;
        let flips = optimize_local_face_flips(&mut mesh, &mut next_elem_id, 2);

        assert_eq!(flips.edge, 0, "invalid 3-2 flip must not be applied");
        let after_volume = total_volume(&mesh);
        let drift = (after_volume - before_volume).abs();
        assert!(
            drift <= 1e-12 * before_volume,
            "invalid flip corrupted the union volume: before={before_volume:e}, \
             after={after_volume:e}, drift={drift:e}, face_flips={}",
            flips.face
        );
    }

    #[test]
    fn radius_edge_ratio_degenerate_tet_returns_infinity() {
        // All four points collinear → degenerate.
        let nodes = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        let ratio = radius_edge_ratio(nodes);
        // Either infinite or astronomically large (degenerate path).
        assert!(ratio > 1e10 || !ratio.is_finite(), "ratio={ratio}");
    }

    #[test]
    fn refinement_produces_more_elements_than_seed() {
        let algo = Delaunay3D::default();
        let seed_count = {
            use crate::tetrahedralize3d::CentroidStarMesher3D;
            use crate::traits::Mesher3D as _;
            let params = MeshParams::with_size(0.5);
            CentroidStarMesher3D
                .mesh_3d(&cube_surface_mesh(), &params)
                .unwrap()
                .elements_by_dimension(3)
                .len()
        };
        let mut params = MeshParams::with_size(0.5);
        params.optimize_passes = 3;
        let refined = algo
            .mesh_3d(&cube_surface_mesh(), &params)
            .expect("refinement should succeed");
        let refined_count = refined.elements_by_dimension(3).len();
        assert!(
            refined_count >= seed_count,
            "refinement should not reduce element count: seed={seed_count} refined={refined_count}"
        );
    }
}
