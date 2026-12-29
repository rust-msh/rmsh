//! Boundary recovery after TetGen (`recoverboundary`): the segments, then
//! the facets of the boundary model are forced into the Delaunay
//! tetrahedralization — first by flips (`recoveredgebyflips`,
//! `recoverfacebyflips` and the n-to-m flip `flipnm`, with the link level
//! raised while the number of missing features stalls), then by Steiner
//! points (`add_steinerpt_to_recover_edge`, the facet split of
//! `recoversubfaces`); `carveholes` removes the exterior.
//!
//! Every geometric decision is an exact predicate. A flip is refused when
//! one of its new faces or edges would touch the feature being recovered
//! (`checkflipeligibility`): shared vertices excepted, and — along
//! pre-existing edges only — a segment running in the new face's plane.

use std::collections::{HashMap, HashSet, VecDeque};

use super::Mesher;
use rayon::prelude::*;

use crate::intersect::{self, SegTri, Spot};
use crate::mesh_optimize::min_dihedral_deg_tet;
use crate::predicates::{insphere, orient3d};
use crate::tet_complex::{
    Direction, EdgeRing, FastMap, FastSet, TetId, VertexKind, face_key, max_dihedral_cos,
};
use crate::vec3::{cross, dist, dot, sub};

/// The feature a flip must stay clear of (TetGen's `flipconstraints`).
#[derive(Clone, Copy, Default)]
pub(crate) struct FlipCtx {
    /// The segment being recovered.
    pub seg: Option<[u32; 2]>,
    /// The facet being recovered.
    pub fac: Option<[u32; 3]>,
    /// Set for an "improving" flip (TetGen's `remove_large_angle`): every
    /// new tetrahedron must have a smaller largest dihedral angle, i.e. a
    /// larger cosine than this.
    pub improve_cos: Option<f64>,
}

impl FlipCtx {
    /// Whether a tetrahedron satisfies the improvement bound of this flip.
    pub(crate) fn improves(&self, tet: [[f64; 3]; 4]) -> bool {
        match self.improve_cos {
            None => true,
            Some(cos_in) => max_dihedral_cos(tet) > cos_in + 1.0e-9 * cos_in.abs(),
        }
    }
}

/// The link level recovery flips may reach once they have stalled for three
/// rounds (TetGen's auto link level: unbounded for segments, 30 for facets).
const MAX_LINK_LEVEL: usize = 30;
/// Rounds of flips per recovery phase.
const MAX_ROUNDS: usize = 64;
/// Flips inside one attempt at recovering a segment or facet (TetGen's
/// `fliplinklevel` bounds the recursion; this bounds the whole chain).
pub(crate) const FLIP_ATTEMPT_BUDGET: u64 = 20_000;
/// A Steiner candidate closer than this fraction of the feature's shortest
/// edge to an existing vertex is replaced by the feature's centre.
const NEAR_VERTEX: f64 = 0.02;
/// A refinement boundary split is refused when it would create a tetrahedron
/// flatter than this (degrees). TetGen has no such guard; it is a safety net
/// for the missing Delaunay restore of this kernel.
const MIN_SPLIT_DIH_DEG: f64 = 10.0;

pub(crate) fn recover_boundary(m: &mut Mesher) -> Result<(), String> {
    // the initial tetrahedralization of a co-spherical point set is not
    // locally Delaunay; restore it (TetGen's `recoverdelaunay`)
    lawson(m);
    recover_segments(m)?;
    recover_facets(m)?;
    Ok(())
}

// ─── shared drivers ───────────────────────────────────────────────────────────

/// Flip rounds with TetGen's automatic link level: the level rises while
/// the number of missing features stalls and is unbounded after three
/// stalled rounds. Returns whether all are there.
fn flip_rounds<T: Feature>(m: &mut Mesher, seed: &mut u64) -> bool {
    let mut level = 1usize;
    let mut stall = 0usize;
    let mut best = usize::MAX;
    let mut missing = T::all_missing(m);
    for _ in 0..MAX_ROUNDS {
        m.link_level = level;
        let mut order = missing.clone();
        shuffle(&mut order, seed);
        let count = T::all(m).len();
        T::round(m, &order);
        // Flips keep what is there. A split feature is replaced by several.
        if T::all(m).len() == count {
            missing.retain(|f| f.is_missing(m));
        } else {
            missing = T::all_missing(m);
        }
        let mut after = missing.iter().filter(|f| f.is_wanted(m)).count();
        if after == 0 {
            if order.is_empty() {
                return true;
            }
            missing = T::all_missing(m);
            after = missing.iter().filter(|f| f.is_wanted(m)).count();
            if after == 0 {
                return true;
            }
        }
        if after < best {
            best = after;
            stall = 0;
        } else {
            stall += 1;
        }
        if stall >= 3 {
            if level >= MAX_LINK_LEVEL {
                break;
            }
            level = MAX_LINK_LEVEL;
            stall = 0;
        } else if stall > 0 {
            level += 1;
        }
    }
    false
}

/// What the recovery is for: a segment or a facet.
trait Feature: Copy + Send + Sync {
    /// All that the mesh should have.
    fn all(m: &Mesher) -> &[Self];

    /// Whether the mesh does not have it.
    fn is_missing(&self, m: &Mesher) -> bool;

    /// Whether the mesh has to have it.
    fn is_wanted(&self, m: &Mesher) -> bool;

    /// Try to recover the `missing` ones, one by one.
    fn round(m: &mut Mesher, missing: &[Self]);

    fn all_missing(m: &Mesher) -> Vec<Self> {
        let all = Self::all(m).par_iter().copied();
        all.filter(|f| f.is_missing(m)).collect()
    }
}

fn shuffle<T>(items: &mut [T], seed: &mut u64) {
    for k in (1..items.len()).rev() {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let j = ((*seed >> 33) as usize) % (k + 1);
        items.swap(k, j);
    }
}

#[inline]
fn o3(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> i32 {
    orient3d(a, b, c, d).unwrap_or(0)
}

/// Debug output of the recovery, behind `RM_RECOVER_DBG`.
fn dbg_recover(msg: impl Fn() -> String) {
    // read once: this sits in the innermost flip loops
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *ON.get_or_init(|| std::env::var_os("RM_RECOVER_DBG").is_some()) {
        eprintln!("recover: {}", msg());
    }
}

#[inline]
fn centroid(pts: &[[f64; 3]]) -> [f64; 3] {
    let n = pts.len() as f64;
    [
        pts.iter().map(|p| p[0]).sum::<f64>() / n,
        pts.iter().map(|p| p[1]).sum::<f64>() / n,
        pts.iter().map(|p| p[2]).sum::<f64>() / n,
    ]
}

/// The point at fraction `t` along `[pa, pb]`.
fn lerp(pa: [f64; 3], pb: [f64; 3], t: f64) -> [f64; 3] {
    [
        pa[0] + t * (pb[0] - pa[0]),
        pa[1] + t * (pb[1] - pa[1]),
        pa[2] + t * (pb[2] - pa[2]),
    ]
}

/// TetGen's `get_steiner_on_segment` projection: the foot of the perpendicular
/// from `q` onto `[pa, pb]`, or `None` when it falls outside the segment or is
/// closer to an endpoint than to `q` (then the midpoint is used).
fn projection_on_segment(pa: [f64; 3], pb: [f64; 3], q: [f64; 3]) -> Option<[f64; 3]> {
    let d = sub(pb, pa);
    let dd = dot(d, d);
    if dd <= 0.0 {
        return None;
    }
    let t = dot(sub(q, pa), d) / dd;
    if !(0.0 < t && t < 1.0) {
        return None;
    }
    let s = lerp(pa, pb, t);
    let ds = dist(s, q);
    (dist(s, pa) >= ds && dist(s, pb) >= ds).then_some(s)
}

/// The first face (or link face of the first edge) the segment `[a, b]`
/// crosses, as a point strictly inside `[pa, pb]`. `None` when the segment
/// is already an edge or runs along a feature.
fn first_crossing(m: &Mesher, a: u32, b: u32, pa: [f64; 3], pb: [f64; 3]) -> Option<[f64; 3]> {
    let plane = match m.cx.find_direction(a, b).ok()? {
        Direction::Face(t, i) => m.cx.face_points(m.cx.face(t, i)),
        Direction::Edge(t, [u, v]) => {
            let w =
                m.cx.vertices_of(t)
                    .into_iter()
                    .find(|x| *x != a && *x != u && *x != v)?;
            [m.cx.pos(u), m.cx.pos(v), m.cx.pos(w)]
        }
        Direction::Vert(..) => return None,
    };
    let (crossing, u) = intersect::plane_crossing(pa, pb, plane);
    (0.0 < u && u < 1.0).then_some(crossing)
}

// ─── segments ─────────────────────────────────────────────────────────────────

impl Feature for [u32; 2] {
    fn all(m: &Mesher) -> &[Self] {
        &m.segments
    }

    fn is_missing(&self, m: &Mesher) -> bool {
        !m.cx.has_edge(self[0], self[1])
    }

    fn is_wanted(&self, _: &Mesher) -> bool {
        true
    }

    fn round(m: &mut Mesher, missing: &[Self]) {
        segment_round(m, missing);
    }
}

fn segment_round(m: &mut Mesher, missing: &[[u32; 2]]) {
    for &[a, b] in missing {
        if m.cx.has_edge(a, b) {
            continue;
        }
        let fc = FlipCtx {
            seg: Some([a, b]),
            fac: None,
            improve_cos: None,
        };
        if recover_edge_by_flips(m, a, b, &fc) || m.cx.has_edge(a, b) {
            continue;
        }
        // the other direction (TetGen tries both ends of the segment)
        recover_edge_by_flips(m, b, a, &fc);
    }
}

fn recover_segments(m: &mut Mesher) -> Result<(), String> {
    let mut seed = 0x0de1_a0b5u64;
    let mut budget = 4 * m.segments.len() + 64;
    loop {
        if flip_rounds::<[u32; 2]>(m, &mut seed) {
            return Ok(());
        }
        let mut missing = <[u32; 2]>::all_missing(m);
        // TetGen's second phase: `fullsearch` — flip away any face or edge
        // the stuck segment crosses, not only the first one.
        m.link_level = MAX_LINK_LEVEL;
        let before = missing.len();
        for &[a, b] in &missing {
            if m.cx.has_edge(a, b) {
                continue;
            }
            let fc = FlipCtx {
                seg: Some([a, b]),
                fac: None,
                improve_cos: None,
            };
            m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
            recover_edge_by_flips_full(m, a, b, &fc);
            if !m.cx.has_edge(a, b) {
                m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
                recover_edge_by_flips_full(m, b, a, &fc);
            }
        }
        missing.retain(|&[a, b]| !m.cx.has_edge(a, b));
        if missing.is_empty() {
            return Ok(());
        }
        if missing.len() < before {
            continue;
        }
        // Flips are exhausted: split the stuck segments at their first
        // crossing (TetGen's last resort).
        let mut split = 0usize;
        for &[a, b] in &missing {
            if budget == 0 {
                break;
            }
            if m.cx.has_edge(a, b) {
                continue;
            }
            if split_segment(m, a, b, None, true).is_some() {
                split += 1;
                budget -= 1;
            }
        }
        if split == 0 {
            return Err(format!(
                "{} of {} boundary segments could not be recovered: {}",
                missing.len(),
                m.segments.len(),
                describe_segments(m, &missing)
            ));
        }
    }
}

/// A diagnostic listing the missing segments with their nearest recovered
/// neighbour (the recovery error path).
fn describe_segments(m: &Mesher, missing: &[[u32; 2]]) -> String {
    missing
        .iter()
        .map(|&[a, b]| {
            let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
            let mut nearest = (f64::INFINITY, [0u32; 2]);
            for s in &m.segments {
                if *s == super::key2(a, b) || m.cx.has_edge(s[0], s[1]) {
                    continue;
                }
                let (pc, pd) = (m.cx.pos(s[0]), m.cx.pos(s[1]));
                let d = dist(centroid(&[pa, pb]), centroid(&[pc, pd]));
                if d < nearest.0 {
                    nearest = (d, *s);
                }
            }
            let [c, d] = nearest.1;
            format!(
                "({},{}) [{:.4},{:.4},{:.4}]-[{:.4},{:.4},{:.4}] near ({},{}) [{:.4},{:.4},{:.4}]-[{:.4},{:.4},{:.4}] d={:.5}",
                m.node_ids[a as usize],
                m.node_ids[b as usize],
                pa[0], pa[1], pa[2], pb[0], pb[1], pb[2],
                m.node_ids[c as usize],
                m.node_ids[d as usize],
                m.cx.pos(c)[0], m.cx.pos(c)[1], m.cx.pos(c)[2],
                m.cx.pos(d)[0], m.cx.pos(d)[1], m.cx.pos(d)[2],
                nearest.0
            )
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// Lawson's algorithm over the whole complex: flip every face whose two
/// tetrahedra are not locally Delaunay (the apex of one is strictly inside
/// the other's circumsphere) until none is left. TetGen restores the Delaunay
/// property between the recovery steps (`recoverdelaunay` / `lawsonflip3d`);
/// on co-spherical input — a tessellated sphere — the initial incremental
/// tetrahedralization alone is not locally Delaunay, and the flip chains of
/// the recovery only terminate in a locally Delaunay one.
pub(crate) fn lawson(m: &mut Mesher) {
    // A face looks the same from both sides. The later tetrahedron comes first
    // off the stack.
    let has_bad_face = |&t: &TetId| {
        let [a, b, c, d] = m.cx.points(t);
        (0..4).any(|i| {
            let across = m.cx.face_neighbor(t, i).filter(|&nb| nb < t);
            across.is_some_and(|nb| {
                let face = m.cx.face(t, i);
                let apex = (m.cx.vertices_of(nb).into_iter()).find(|x| !face.contains(x));
                !m.cx.face_constrained(t, i)
                    && apex.is_some_and(|e| insphere(a, b, c, d, m.cx.pos(e)) == Some(1))
            })
        })
    };
    let all: Vec<TetId> = m.cx.alive_tets().collect();
    let bad = all.into_par_iter().filter(has_bad_face).collect();
    lawson_from(m, bad);
}

/// [`lawson`] restricted to what a local change can have broken: the faces of
/// `stack` (the tetrahedra the change created) and, transitively, of every
/// tetrahedron the flips create.
///
/// Each flip replaces a face that fails the strict in-sphere test, so it
/// strictly lowers the lifted surface and no configuration can recur; the
/// limit is a safety net only.
pub(crate) fn lawson_from(m: &mut Mesher, mut stack: Vec<TetId>) {
    let limit = 8 * m.cx.alive_count() + 1024;
    let mut flips = 0usize;
    // Tetrahedra with a non-Delaunay face no flip applies to right now; a
    // later flip nearby may unlock it.
    let mut stuck: Vec<TetId> = Vec::new();
    let mut progress = false;
    loop {
        while let Some(t) = stack.pop() {
            if !m.cx.is_alive(t) {
                continue;
            }
            match lawson_flip(m, t) {
                Lawson::Delaunay => {}
                Lawson::Stuck => stuck.push(t),
                Lawson::Flipped(new) => {
                    m.flips += 1;
                    flips += 1;
                    if flips > limit {
                        return;
                    }
                    progress = true;
                    stack.extend(new);
                }
            }
        }
        if !progress || stuck.is_empty() {
            return;
        }
        progress = false;
        std::mem::swap(&mut stack, &mut stuck);
    }
}

/// What [`lawson_flip`] found at a tetrahedron.
enum Lawson {
    /// Every unconstrained face is locally Delaunay.
    Delaunay,
    /// Some face is not, but no flip applies to it.
    Stuck,
    /// A flip replaced the tetrahedron by these.
    Flipped(Vec<TetId>),
}

/// Flip the first non-Delaunay face of `t` a flip applies to: 2-to-3 when the
/// two tetrahedra form a convex union, else the 3-to-2 or (exactly flat)
/// 4-to-4 flip that removes one of the *face's* edges. Segments and facets
/// are never flipped.
fn lawson_flip(m: &mut Mesher, t: TetId) -> Lawson {
    let mut stuck = false;
    let q = m.cx.points(t);
    for i in 0..4 {
        let face = m.cx.face(t, i);
        if m.cx.face_constrained(t, i) {
            continue;
        }
        let Some(t2) = m.cx.face_neighbor(t, i) else {
            continue;
        };
        let Some(e) = m.cx.vertices_of(t2).into_iter().find(|x| !face.contains(x)) else {
            continue;
        };
        if insphere(q[0], q[1], q[2], q[3], m.cx.pos(e)) != Some(1) {
            continue; // locally Delaunay
        }
        if let Ok(new) = m.cx.flip23(t, i) {
            return Lawson::Flipped(new);
        }
        for k in 0..3 {
            let (a, b, c) = (face[k], face[(k + 1) % 3], face[(k + 2) % 3]);
            if m.is_segment(a, b) {
                continue;
            }
            let Some(ring) = m.cx.edge_ring(a, b) else {
                continue;
            };
            if !ring.closed
                || ring
                    .link
                    .iter()
                    .any(|&x| m.cx.is_constrained(face_key([a, b, x])))
            {
                continue;
            }
            let flipped = match ring.tets.len() {
                3 => m.cx.flip32(a, b),
                4 => match ring.link.iter().position(|&x| x == c) {
                    Some(at) => m.cx.flip44(a, b, at),
                    None => continue,
                },
                _ => continue,
            };
            if let Ok(new) = flipped {
                return Lawson::Flipped(new);
            }
        }
        stuck = true;
    }
    if stuck {
        Lawson::Stuck
    } else {
        Lawson::Delaunay
    }
}

/// How often a recovery meets each obstacle (a face or an edge, by its
/// vertices). Flips can run in a circle — each obstacle removed brings the
/// next one back — which would only end with the flip budget.
#[derive(Default)]
struct Obstacles(HashMap<[u32; 3], u32>);

impl Obstacles {
    /// Far above what a recovery that gets anywhere needs.
    const MAX_VISITS: u32 = 8;

    /// Count a visit; `false` once the obstacle keeps coming back.
    fn visit(&mut self, key: [u32; 3]) -> bool {
        let n = self.0.entry(key).or_insert(0);
        *n += 1;
        *n <= Self::MAX_VISITS
    }

    /// The key of an edge, distinct from that of any face.
    fn edge(a: u32, b: u32) -> [u32; 3] {
        let [a, b] = super::key2(a, b);
        [a, b, u32::MAX]
    }
}

/// TetGen's `recoveredgebyflips` (first crossing only): walk from `a`
/// toward `b` and flip away every face or edge the segment meets first.
pub(crate) fn recover_edge_by_flips(m: &mut Mesher, a: u32, b: u32, fc: &FlipCtx) -> bool {
    m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
    let mut obstacles = Obstacles::default();
    while m.may_flip() {
        let dir = match m.cx.find_direction(a, b) {
            Ok(d) => d,
            Err(e) => {
                dbg_recover(|| {
                    format!(
                        "[{}] [{}] find_direction {e:?}",
                        m.node_ids[a as usize], m.node_ids[b as usize]
                    )
                });
                return false;
            }
        };
        match dir {
            // The ray hits a vertex of the star: recovered only if it is `b`
            // (another vertex on the segment is a self-intersection).
            Direction::Vert(_, v) => {
                dbg_recover(|| {
                    format!(
                        "[{}] ray hits vertex {} ({})",
                        m.node_ids[a as usize], m.node_ids[v as usize], v
                    )
                });
                return v == b;
            }
            Direction::Face(t, i) => {
                // a recovered facet is in the way
                if m.cx.face_constrained(t, i) {
                    dbg_recover(|| {
                        format!(
                            "[{}->{}] constrained face",
                            m.node_ids[a as usize], m.node_ids[b as usize]
                        )
                    });
                    return false;
                }
                if !obstacles.visit(face_key(m.cx.face(t, i))) {
                    return false;
                }
                if !remove_face_by_flips(m, t, i, fc) {
                    dbg_recover(|| {
                        format!(
                            "[{}->{}] face {} of tet {} not removable",
                            m.node_ids[a as usize], m.node_ids[b as usize], i, t
                        )
                    });
                    return false;
                }
            }
            Direction::Edge(_, [u, v]) => {
                if m.is_segment(u, v) {
                    dbg_recover(|| {
                        format!(
                            "[{}->{}] segment {}-{} in the way",
                            m.node_ids[a as usize],
                            m.node_ids[b as usize],
                            m.node_ids[u as usize],
                            m.node_ids[v as usize]
                        )
                    });
                    return false;
                }
                if !obstacles.visit(Obstacles::edge(u, v)) {
                    return false;
                }
                if !remove_edge_by_flips(m, u, v, 0, fc, &HashSet::new()) {
                    dbg_recover(|| {
                        format!(
                            "[{}->{}] edge {}-{} not removable",
                            m.node_ids[a as usize],
                            m.node_ids[b as usize],
                            m.node_ids[u as usize],
                            m.node_ids[v as usize]
                        )
                    });
                    return false;
                }
            }
        }
    }
    dbg_recover(|| {
        format!(
            "[{}->{}] budget exhausted",
            m.node_ids[a as usize], m.node_ids[b as usize]
        )
    });
    false
}

/// TetGen's `fullsearch` mode of `recoveredgebyflips`: instead of only the
/// first feature the segment meets, try to flip away *any* face or edge it
/// crosses. Returns `true` when the edge exists afterwards.
fn recover_edge_by_flips_full(m: &mut Mesher, a: u32, b: u32, fc: &FlipCtx) -> bool {
    if m.cx.has_edge(a, b) {
        return true;
    }
    for _ in 0..64 {
        let crossings = crossed_features(m, a, b);
        if crossings.is_empty() || !m.may_flip() {
            break;
        }
        let mut progress = false;
        for c in crossings {
            match c {
                Crossed::Face(t, i) => {
                    if !m.cx.is_alive(t) || m.cx.face_constrained(t, i) {
                        continue;
                    }
                    if remove_face_by_flips(m, t, i, fc) {
                        progress = true;
                        break;
                    }
                }
                Crossed::Edge(u, v) => {
                    if m.is_segment(u, v) || !m.cx.has_edge(u, v) {
                        continue;
                    }
                    if remove_edge_by_flips(m, u, v, 0, fc, &HashSet::new()) {
                        progress = true;
                        break;
                    }
                }
            }
        }
        if !progress {
            break;
        }
        if m.cx.has_edge(a, b) {
            return true;
        }
    }
    m.cx.has_edge(a, b)
}

/// A feature the segment `[a, b]` crosses.
enum Crossed {
    Face(TetId, usize),
    Edge(u32, u32),
}

/// The faces and edges the open segment `(a, b)` crosses, from `a` on: the
/// tetrahedra along the segment are visited breadth first from the star of
/// `a`, each through the feature the segment leaves the previous one by.
fn crossed_features(m: &Mesher, a: u32, b: u32) -> Vec<Crossed> {
    let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
    let mut out = Vec::new();
    let mut queue: VecDeque<TetId> = m.cx.star(a).collect();
    let mut visited: HashSet<TetId> = queue.iter().copied().collect();
    let mut seen_edges: HashSet<[u32; 2]> = HashSet::new();
    let mut seen_faces: HashSet<[u32; 3]> = HashSet::new();
    while let Some(t) = queue.pop_front() {
        for i in 0..4 {
            let f = m.cx.face(t, i);
            if f.contains(&a) || f.contains(&b) || !seen_faces.insert(face_key(f)) {
                continue;
            }
            let p = m.cx.face_points(f);
            // the end points on opposite sides of the face's plane, and the
            // line on one side of its three edges
            if o3(p[0], p[1], p[2], pa) * o3(p[0], p[1], p[2], pb) != -1 {
                continue;
            }
            let o = [0, 1, 2].map(|k| o3(pa, pb, p[k], p[(k + 1) % 3]));
            if o.contains(&1) && o.contains(&-1) {
                continue;
            }
            let on: Vec<usize> = (0..3).filter(|&k| o[k] == 0).collect();
            let next: Vec<TetId> = match on[..] {
                [] => {
                    out.push(Crossed::Face(t, i));
                    m.cx.face_neighbor(t, i).into_iter().collect()
                }
                [k] => {
                    let (u, v) = (f[k], f[(k + 1) % 3]);
                    if !seen_edges.insert(super::key2(u, v)) {
                        continue;
                    }
                    out.push(Crossed::Edge(u, v));
                    m.cx.edge_ring(u, v).map_or_else(Vec::new, |r| r.tets)
                }
                // through a vertex: nothing a flip can remove
                _ => continue,
            };
            for t in next {
                if visited.insert(t) {
                    queue.push_back(t);
                }
            }
        }
    }
    out
}

/// TetGen's `removefacebyflips`: a 2-to-3 flip when the bipyramid is
/// convex, otherwise remove one of the face's reflex edges.
pub(crate) fn remove_face_by_flips(m: &mut Mesher, t: TetId, i: usize, fc: &FlipCtx) -> bool {
    let f = m.cx.face(t, i);
    let Some(t2) = m.cx.face_neighbor(t, i) else {
        return false;
    };
    let d = m.cx.vertices_of(t)[i];
    let e = match m.cx.vertices_of(t2).into_iter().find(|x| !f.contains(x)) {
        Some(e) => e,
        None => return false,
    };
    let (pd, pe) = (m.cx.pos(d), m.cx.pos(e));
    let pf = m.cx.face_points(f);
    let o = [
        orient3d(pf[0], pf[1], pd, pe),
        orient3d(pf[1], pf[2], pd, pe),
        orient3d(pf[2], pf[0], pd, pe),
    ];
    dbg_recover(|| {
        format!(
            "  face {} d={} e={} edges=({},{},{})",
            f.iter()
                .map(|&x| m.node_ids[x as usize].to_string())
                .collect::<Vec<_>>()
                .join(","),
            m.node_ids[d as usize],
            m.node_ids[e as usize],
            o[0].unwrap_or(9),
            o[1].unwrap_or(9),
            o[2].unwrap_or(9)
        )
    });
    // TetGen's choice: the 2-to-3 flip when the face's three edges are
    // locally convex, else remove a reflex edge. The kernel also refuses a
    // flip whose side faces are not strictly convex, so a refused flip
    // falls back to the face's edges.
    let convex = o.iter().all(|&x| x == Some(1));
    if convex {
        if eligible_23(m, fc, f, d, e) && m.may_flip() {
            m.flip_budget -= 1;
            match m.cx.flip23(t, i) {
                Ok(_) => {
                    m.flips += 1;
                    return true;
                }
                Err(err) => dbg_recover(|| {
                    let has = m.cx.has_edge(d, e);
                    format!("  face: 2-3 refused {err:?} has_edge={has}")
                }),
            }
        } else {
            dbg_recover(|| "  face: 2-3 not eligible".to_string());
        }
        // fall through: remove one of the face's edges
    }
    let mut order = [0usize, 1, 2];
    if !convex {
        order.sort_by_key(|&k| match o[k] {
            Some(1) => 1,
            _ => 0,
        });
    }
    for k in order {
        if !m.cx.is_alive(t) {
            return true;
        }
        dbg_recover(|| {
            format!(
                "  face: removing edge ({},{})",
                m.node_ids[f[k] as usize],
                m.node_ids[f[(k + 1) % 3] as usize]
            )
        });
        if remove_edge_by_flips(m, f[k], f[(k + 1) % 3], 0, fc, &HashSet::new()) {
            return true;
        }
    }
    false
}

/// TetGen's `flipnm` through `removeedgebyflips`: remove the edge `[a, b]`
/// by a chain of flips. With more than three tetrahedra in its ring, a
/// locally convex ring face is flipped first and the reduced ring is tried
/// again; when no ring face is flippable, a reflex link edge is removed
/// instead, up to the link level. `outer` are the tetrahedra of the stars
/// this call is nested in — their faces must not be touched. Partial
/// reductions are kept when the edge survives.
pub(crate) fn remove_edge_by_flips(
    m: &mut Mesher,
    a: u32,
    b: u32,
    level: usize,
    fc: &FlipCtx,
    outer: &HashSet<TetId>,
) -> bool {
    if m.is_segment(a, b) {
        return false;
    }
    // Every retry must work on a strictly smaller ring. Partial reductions
    // are kept (TetGen undoes them), so without this a link-edge flip that
    // grows the ring and a ring flip that shrinks it chase each other until
    // the flip budget is gone.
    let mut smallest = usize::MAX;
    'restart: loop {
        if !m.may_flip() {
            return false;
        }
        let Some(ring) = m.cx.ring_ccw(a, b) else {
            dbg_recover(|| format!("  edge {}: no closed ring", m.node_ids[a as usize]));
            return false;
        };
        let n = ring.tets.len();
        if n >= smallest {
            return false;
        }
        smallest = n;
        if n == 3 {
            let tri = [ring.link[0], ring.link[1], ring.link[2]];
            if !eligible_32(m, fc, tri, a, b) {
                dbg_recover(|| {
                    format!(
                        "  edge {}-{}: 3-2 not eligible",
                        m.node_ids[a as usize], m.node_ids[b as usize]
                    )
                });
                return false;
            }
            m.flip_budget -= 1;
            return match m.cx.flip32(a, b) {
                Ok(_) => {
                    m.flips += 1;
                    true
                }
                Err(e) => {
                    dbg_recover(|| {
                        format!(
                            "  edge {}-{}: 3-2 refused {e:?}",
                            m.node_ids[a as usize], m.node_ids[b as usize]
                        )
                    });
                    false
                }
            };
        }
        if n < 3 {
            dbg_recover(|| {
                format!(
                    "  edge {}-{}: ring of {n}",
                    m.node_ids[a as usize], m.node_ids[b as usize]
                )
            });
            return false;
        }
        let mut star = outer.clone();
        star.extend(ring.tets.iter().copied());
        let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
        let mut reflex = false;
        for i in 0..n {
            let t = ring.tets[i];
            let (c, d, e) = (
                ring.link[i],
                ring.link[(i + 1) % n],
                ring.link[(i + n - 1) % n],
            );
            let (pc, pd, pe) = (m.cx.pos(c), m.cx.pos(d), m.cx.pos(e));
            let (c1, c2, c3) = (o3(pb, pc, pd, pe), o3(pc, pa, pd, pe), o3(pa, pb, pd, pe));
            if c1 > 0 && c2 > 0 && c3 == 0 && n == 4 {
                // TetGen's flat case: a 2-to-3 flip of the flat ring face
                // followed by the 3-to-2 flip that removes the flat
                // tetrahedron, i.e. a 4-to-4 flip.
                if flat_flip_eligible(m, fc, a, b, ring.link[i], d, e, ring.link[(i + 2) % n])
                    && m.may_flip()
                {
                    m.flip_budget -= 1;
                    if m.cx.flip44(a, b, i).is_ok() {
                        m.flips += 1;
                        return true;
                    }
                }
                reflex = true;
                continue;
            }
            // the ring face [a, b, c] gives a 2-to-3 flip when [b, c], [c, a]
            // and [a, b] are locally convex
            if !(c1 > 0 && c2 > 0 && c3 > 0) {
                reflex = true;
                continue;
            }
            let key = face_key([a, b, c]);
            if m.cx.is_constrained(key)
                || m.cx.has_edge(d, e)
                || !eligible_23(m, fc, [a, b, c], d, e)
                || !m.may_flip()
            {
                continue;
            }
            let Some(fi) = (0..4).find(|&j| face_key(m.cx.face(t, j)) == key) else {
                continue;
            };
            m.flip_budget -= 1;
            if m.cx.flip23(t, fi).is_err() {
                continue;
            }
            m.flips += 1;
            continue 'restart; // the ring is one tetrahedron smaller
        }
        if !reflex || level >= m.link_level {
            dbg_recover(|| {
                format!(
                    "  edge {}-{}: n={n} level={level} limit={} reflex={reflex} link={:?}",
                    m.node_ids[a as usize],
                    m.node_ids[b as usize],
                    m.link_level,
                    ring.link
                        .iter()
                        .map(|&x| m.node_ids[x as usize])
                        .collect::<Vec<_>>()
                )
            });
            return false;
        }
        for i in 0..n {
            let (c, d, e) = (
                ring.link[i],
                ring.link[(i + 1) % n],
                ring.link[(i + n - 1) % n],
            );
            let (pc, pd, pe) = (m.cx.pos(c), m.cx.pos(d), m.cx.pos(e));
            // the reflex link edge: [c, b], else [a, c]
            let (u, v) = if o3(pb, pc, pd, pe) <= 0 {
                (c, b)
            } else if o3(pc, pa, pd, pe) <= 0 {
                (a, c)
            } else {
                continue;
            };
            if m.is_segment(u, v) {
                continue;
            }
            // the link edge's star may overlap the parent star only
            let Some(r) = m.cx.ring_ccw(u, v) else {
                continue;
            };
            if r.tets.iter().filter(|x| outer.contains(x)).count() > 2 {
                continue;
            }
            let before = m.flips;
            if remove_edge_by_flips(m, u, v, level + 1, fc, &star) || m.flips != before {
                // the link edge is gone, or it survived with a changed star:
                // refresh the ring
                continue 'restart;
            }
        }
        return false;
    }
}

// ─── flip eligibility ─────────────────────────────────────────────────────────

/// TetGen's `checkflipeligibility` for a 2-to-3 flip: the face `f`, with
/// apexes `d` and `e`, is replaced by the edge `[d, e]`.
fn eligible_23(m: &Mesher, fc: &FlipCtx, f: [u32; 3], d: u32, e: u32) -> bool {
    let (pd, pe) = (m.cx.pos(d), m.cx.pos(e));
    if let Some([s0, s1]) = fc.seg {
        let (ps0, ps1) = (m.cx.pos(s0), m.cx.pos(s1));
        for &x in &f {
            // the new faces [e, d, x]: their edge 0 is the new edge
            if new_face_hits_segment([pe, pd, m.cx.pos(x)], ps0, ps1, Some(0)) != Some(false) {
                return false;
            }
        }
    }
    if let Some(fac) = fc.fac {
        // the new edge must not touch the facet (shared vertices excepted)
        if intersect::proper_contact(pe, pd, m.cx.face_points(fac)) != Some(false) {
            return false;
        }
    }
    if let Some(cos_in) = fc.improve_cos {
        // each new tetrahedron must be flatter than the sliver it repairs
        let pf = m.cx.face_points(f);
        for k in 0..3 {
            let t = [pe, pd, pf[k], pf[(k + 1) % 3]];
            if max_dihedral_cos(t) <= cos_in + 1.0e-9 * cos_in.abs() {
                return false;
            }
        }
    }
    true
}

/// The eligibility of the 4-to-4 (flat) flip: the 2-to-3 step's three new
/// faces against the recovered features, the two surviving tetrahedra
/// against the improvement bound, and the 3-to-2 step's new face.
fn flat_flip_eligible(
    m: &Mesher,
    fc: &FlipCtx,
    a: u32,
    b: u32,
    c: u32,
    d: u32,
    e: u32,
    f: u32,
) -> bool {
    let (pa, pb, pc, pd, pe) = (
        m.cx.pos(a),
        m.cx.pos(b),
        m.cx.pos(c),
        m.cx.pos(d),
        m.cx.pos(e),
    );
    if let Some([s0, s1]) = fc.seg {
        let (ps0, ps1) = (m.cx.pos(s0), m.cx.pos(s1));
        for &x in &[pa, pb, pc] {
            if new_face_hits_segment([pe, pd, x], ps0, ps1, Some(0)) != Some(false) {
                return false;
            }
        }
    }
    if let Some(fac) = fc.fac {
        if intersect::proper_contact(pe, pd, m.cx.face_points(fac)) != Some(false) {
            return false;
        }
    }
    // the 3-to-2 step's new face [d, f, e]
    if !eligible_32(m, fc, [d, f, e], a, b) {
        return false;
    }
    if fc.improve_cos.is_some() {
        for tet in [[pe, pd, pb, pc], [pe, pd, pc, pa]] {
            if !fc.improves(tet) {
                return false;
            }
        }
    }
    true
}

/// TetGen's `checkflipeligibility` for a 3-to-2 flip: the new face `tri`
/// with the two apexes `a` and `b`.
fn eligible_32(m: &Mesher, fc: &FlipCtx, tri: [u32; 3], a: u32, b: u32) -> bool {
    let pf = m.cx.face_points(tri);
    if let Some([s0, s1]) = fc.seg {
        if new_face_hits_segment_32(pf, m.cx.pos(s0), m.cx.pos(s1)) != Some(false) {
            return false;
        }
    }
    if let Some(cos_in) = fc.improve_cos {
        for apex in [m.cx.pos(a), m.cx.pos(b)] {
            if max_dihedral_cos([pf[0], pf[1], pf[2], apex]) <= cos_in + 1.0e-9 * cos_in.abs() {
                return false;
            }
        }
    }
    true
}

/// TetGen's rejection rule for the new face of a 3-to-2 flip against the
/// recovered segment: the segment may not pass through the new face's
/// interior; crossing one of its (pre-existing) edges is allowed, as are
/// the segment's own endpoints at a vertex of the face.
fn new_face_hits_segment_32(tri: [[f64; 3]; 3], s0: [f64; 3], s1: [f64; 3]) -> Option<bool> {
    use SegTri::*;
    Some(match intersect::segment_triangle(s0, s1, tri)? {
        Disjoint => false,
        Point {
            spot: Spot::Vertex(_),
            at_p,
            at_q,
        } => !(at_p || at_q),
        // through an existing edge of the face: allowed
        Point {
            spot: Spot::Edge(_),
            at_p: false,
            at_q: false,
        } => false,
        // through the interior, or an endpoint touching an edge or the face
        Point { .. } => true,
        Coplanar { p_in, q_in, events } => {
            let vertex_only = |s: Option<Spot>| matches!(s, None | Some(Spot::Vertex(_)));
            !(events.is_empty() && vertex_only(p_in) && vertex_only(q_in))
        }
    })
}

/// Whether the new face must not be created while the segment `[s0, s1]` is
/// being recovered. `new_edge` is the edge the flip creates, if any (the
/// only edge of the face a segment may cross or run along). `None` when an
/// exact predicate fails (the caller treats it as a rejection).
fn new_face_hits_segment(
    tri: [[f64; 3]; 3],
    s0: [f64; 3],
    s1: [f64; 3],
    new_edge: Option<usize>,
) -> Option<bool> {
    use SegTri::*;
    Some(match intersect::segment_triangle(s0, s1, tri)? {
        Disjoint => false,
        // the segment passes a vertex of the new face: fine at its own endpoint
        Point {
            spot: Spot::Vertex(_),
            at_p,
            at_q,
        } => !(at_p || at_q),
        // the segment crosses an edge of the new face: only the new edge is
        // protected (the others exist already and are recovered in turn)
        Point {
            spot: Spot::Edge(k),
            at_p: false,
            at_q: false,
        } => new_edge == Some(k),
        // through the interior, or an endpoint touching an edge or the face
        Point { .. } => true,
        Coplanar { p_in, q_in, events } => {
            let vertex_only = |s: Option<Spot>| matches!(s, None | Some(Spot::Vertex(_)));
            // only the segment's own endpoints at vertices of the new face:
            // the flip creates the segment itself (TetGen's SHAREEDGE/SHAREVERT)
            if events.is_empty() && vertex_only(p_in) && vertex_only(q_in) {
                return Some(false);
            }
            match intersect::coplanar_edge_line(s0, s1, tri)? {
                // running along an edge: allowed unless that edge is the new
                // one or the segment passes one of its vertices
                Some(k) => {
                    let on_line = |s: Option<Spot>| match s {
                        None | Some(Spot::Vertex(_)) => true,
                        Some(Spot::Edge(j)) => j == k,
                        Some(Spot::Face) => false,
                    };
                    !(events.is_empty() && on_line(p_in) && on_line(q_in) && new_edge != Some(k))
                }
                // any other coplanar contact
                None => true,
            }
        }
    })
}

// ─── Steiner points ───────────────────────────────────────────────────────────
/// Insert a boundary Steiner point through a trial copy of the complex.
///
/// The recovered facets — except `splitting`, which the caller replaces by
/// its own parts — must survive the insertion (they are topological
/// constraints of the surface). The segments, on the contrary, are only
/// constraints to enforce: like TetGen (whose `subseg` records live
/// independently of the tetrahedralization and are re-recovered), an
/// insertion may drop the edges of segments recovered earlier — the
/// recovery loop retries them, and each Steiner point halves a feature, so
/// the process terminates. `Ok` carries the segments it dropped, if any.
/// The segments among the edges of a cavity: the only ones its replacement
/// can drop.
fn cavity_segments(m: &Mesher, cavity: &[TetId]) -> Vec<[u32; 2]> {
    const EDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
    let mut out: Vec<[u32; 2]> = (cavity.par_iter().with_min_len(1024))
        .flat_map_iter(|&t| {
            let v = m.cx.vertices_of(t);
            let edges = EDGES.into_iter().map(move |[i, j]| (v[i], v[j]));
            edges.filter(|&(a, b)| m.is_segment(a, b))
        })
        .map(|(a, b)| super::key2(a, b))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Record an inserted boundary Steiner vertex: its node id, its insertion
/// radius and the statistics. Returns the vertex.
fn register_boundary_steiner(m: &mut Mesher, vertex: u32, lost: &[[u32; 2]], radius: f64) -> u32 {
    let id = m.next_node_id;
    m.next_node_id += 1;
    let v = vertex as usize;
    if m.node_ids.len() <= v {
        m.node_ids.resize(v + 1, u64::MAX);
        m.ins_radius.resize(v + 1, 0.0);
    }
    m.node_ids[v] = id;
    m.ins_radius[v] = radius;
    m.stats.boundary_steiner += 1;
    m.stats.segments_lost += lost.len();
    vertex
}

fn try_insert_boundary(
    m: &mut Mesher,
    p: [f64; 3],
    splitting: Option<[u32; 3]>,
) -> Result<(u32, Vec<[u32; 2]>), ()> {
    // TetGen's `useinsertradius`: a boundary Steiner point carries the
    // distance to its nearest vertex as its insertion radius, so later
    // circumcentres are not inserted inside its protecting ball. During
    // recovery the radius is unused (recovery has no circumcentres).
    let protect = if m.refining {
        m.cx.nearest_vertex_distance(p).unwrap_or(0.0)
    } else {
        0.0
    };
    // Start the locate from a tetrahedron adjacent to the facet being split:
    // after carving, a point exactly on a boundary face is `Outside` when the
    // walk starts elsewhere (the boundary face has no neighbour).
    let hint = splitting.and_then(|f| {
        let (a, b) = m.cx.face_tets(face_key(f));
        a.or(b)
    });
    if m.cx.has_position(p) {
        return Err(());
    }
    // An existing facet is split as such: `p` is in its plane only up to
    // rounding, which the plain insertion would take literally.
    if let Some(f) = splitting.filter(|f| m.face_exists(*f)) {
        let plan = m.cx.plan_split(&f, p).map_err(|e| {
            dbg_recover(|| format!("  split facet {p:?}: {e:?}"));
        })?;
        let mut lost = cavity_segments(m, &plan.cavity);
        let out =
            m.cx.commit_split(&plan, VertexKind::Boundary)
                .map_err(|e| {
                    dbg_recover(|| format!("  split facet {p:?}: {e:?}"));
                })?;
        lost.retain(|s| !m.cx.has_edge(s[0], s[1]));
        let vertex = register_boundary_steiner(m, out.vertex, &lost, protect);
        return Ok((vertex, lost));
    }
    let plan = match m.cx.plan_insertion(p, hint) {
        Ok(plan) => plan,
        Err(e) => {
            dbg_recover(|| format!("  insert {p:?}: {e:?}"));
            return Err(());
        }
    };
    if m.cx
        .splits_constrained_face(p, &plan, splitting.map(face_key))
    {
        dbg_recover(|| format!("  insert {p:?}: a recovered facet was split"));
        return Err(());
    }
    let mut lost = cavity_segments(m, &plan.cavity);
    let out = match m.cx.commit_insertion(p, VertexKind::Boundary, &plan) {
        Ok(out) => out,
        Err(e) => {
            dbg_recover(|| format!("  insert {p:?}: {e:?}"));
            return Err(());
        }
    };
    lost.retain(|s| !m.cx.has_edge(s[0], s[1]));
    for &[a, b] in lost.iter().take(3) {
        dbg_recover(|| {
            format!(
                "  insert {p:?}: segment ({},{}) dropped, to be re-recovered",
                m.node_ids[a as usize], m.node_ids[b as usize]
            )
        });
    }
    let vertex = register_boundary_steiner(m, out.vertex, &lost, protect);
    Ok((vertex, lost))
}

/// Insert a boundary Steiner point exactly on an existing segment edge
/// (TetGen's `splitseg` insertion): the edge ring is split in place. The
/// recovered facets not through `[a, b]` must survive.
fn try_split_edge_boundary(
    m: &mut Mesher,
    a: u32,
    b: u32,
    p: [f64; 3],
) -> Option<(u32, Vec<[u32; 2]>)> {
    let plan = match m.cx.plan_split(&[a, b], p) {
        Ok(plan) => plan,
        Err(e) => {
            dbg_recover(|| format!("  split edge {p:?}: {e:?}"));
            return None;
        }
    };
    // a split that creates a near-degenerate tetrahedron is not worth the
    // shorter edge
    let worst = plan
        .fan
        .iter()
        .map(|&f| {
            let [x, y, z] = m.cx.face_points(f);
            min_dihedral_deg_tet(x, y, z, p)
        })
        .fold(180.0, f64::min);
    if worst < MIN_SPLIT_DIH_DEG {
        dbg_recover(|| format!("  split edge {p:?}: new tets reach {worst:.2} deg, refused"));
        return None;
    }
    let mut lost = cavity_segments(m, &plan.cavity);
    // the split edge itself is replaced by its halves
    lost.retain(|s| *s != super::key2(a, b));
    let out = match m.cx.commit_split(&plan, VertexKind::Boundary) {
        Ok(out) => out,
        Err(e) => {
            dbg_recover(|| format!("  split edge {p:?}: {e:?}"));
            return None;
        }
    };
    lost.retain(|s| !m.cx.has_edge(s[0], s[1]));
    let vertex = register_boundary_steiner(m, out.vertex, &lost, 0.0);
    // the new boundary vertex protects itself with its shortest incident
    // edge (TetGen's insertion radius), so later circumcentres are not
    // inserted right next to it
    let shortest =
        m.cx.star(vertex)
            .map(|t| m.cx.quality(t).shortest_edge)
            .fold(f64::INFINITY, f64::min);
    if shortest.is_finite() {
        m.ins_radius[vertex as usize] = shortest;
    }
    Some((vertex, lost))
}

/// TetGen's `does_seg_contain_acute_vertex`: the smallest boundary angle at
/// an endpoint of `[a, b]`, measured between the segment and the other edge
/// of an adjacent facet. Below 60 degrees the endpoint is a feature corner
/// and the segment is not refined.
fn segment_has_acute_endpoint(m: &Mesher, a: u32, b: u32) -> bool {
    // the boundary faces through `v` and `w`, with unit normals
    let faces_with = |v: u32, w: u32| -> Vec<([u32; 3], [f64; 3])> {
        let mut out = Vec::new();
        for t in m.cx.star(v) {
            for i in 0..4 {
                let f = m.cx.face(t, i);
                if !(f.contains(&v) && f.contains(&w)) {
                    continue;
                }
                if !(m.cx.face_constrained(t, i) || m.cx.face_neighbor(t, i).is_none()) {
                    continue;
                }
                let p = m.cx.face_points(f);
                let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
                let l = dot(n, n).sqrt();
                if l > 0.0 {
                    out.push((f, [n[0] / l, n[1] / l, n[2] / l]));
                }
            }
        }
        out
    };
    for &(v, w) in &[(a, b), (b, a)] {
        let (pv, pw) = (m.cx.pos(v), m.cx.pos(w));
        let uw = sub(pw, pv);
        let lw = dot(uw, uw).sqrt();
        if lw <= 0.0 {
            continue;
        }
        let fw = faces_with(v, w);
        let mut max_cos = f64::NEG_INFINITY;
        // the facet angle at `v` is between the segment and the other
        // *segment* edge of a coplanar facet (a merged planar patch sums its
        // triangle angles; a curved single-triangle facet uses its own angle)
        for &z in m.segments_at(v) {
            if z == w {
                continue;
            }
            let uz = sub(m.cx.pos(z), pv);
            let lz = dot(uz, uz).sqrt();
            if lz <= 0.0 {
                continue;
            }
            let fz = faces_with(v, z);
            let coplanar = fw
                .iter()
                .any(|(_, n1)| fz.iter().any(|(_, n2)| dot(*n1, *n2).abs() > 0.9999));
            if coplanar {
                max_cos = max_cos.max(dot(uw, uz) / (lw * lz));
            }
        }
        if max_cos > 0.5 {
            return true;
        }
    }
    false
}

/// TetGen's `add_steinerpt_to_recover_edge` with `splitsegflag`, and the
/// ENCSEGMENT branch of `split_tetrahedron` during refinement: split the
/// segment at its intersection with the first face (or the link face of the
/// first edge) it crosses, then at sampled points along it. An existing edge
/// (the refinement case) is split at the projection of the encroaching point
/// (or its midpoint). `acute_guard` is the `does_seg_contain_acute_vertex`
/// check, which TetGen applies to the direct split but not to
/// `repairencsegs`. Returns the new vertex, if the split succeeded.
pub(crate) fn split_segment(
    m: &mut Mesher,
    a: u32,
    b: u32,
    encpt: Option<[f64; 3]>,
    acute_guard: bool,
) -> Option<u32> {
    let is_edge = m.cx.has_edge(a, b);
    // TetGen's `does_seg_contain_acute_vertex`: a refinement split (one
    // triggered by a rejected circumcentre, `encpt != None`) is refused when
    // an endpoint carries a boundary angle below 60 degrees — a feature
    // corner, where refining the segment would create slivers. TetGen skips
    // the guard in `repairencsegs` (`encpt != NULL`), so the queue drain
    // passes `acute_guard = false`.
    if acute_guard && encpt.is_some() && segment_has_acute_endpoint(m, a, b) {
        dbg_recover(|| {
            format!(
                "  split {}-{}: an endpoint is an acute corner",
                m.node_ids[a as usize], m.node_ids[b as usize]
            )
        });
        return None;
    }
    let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
    let length = dist(pa, pb);
    let mut candidates: Vec<[f64; 3]> = Vec::new();
    if let Some(q) = encpt {
        // TetGen's `get_steiner_on_segment`: the projection of the encroaching
        // point, or the midpoint when the projection is closer to an endpoint
        // than to the point. It does not retry at sampled points.
        candidates.push(projection_on_segment(pa, pb, q).unwrap_or_else(|| lerp(pa, pb, 0.5)));
    } else {
        // recovery: the first crossing (if the segment is not yet an edge),
        // then sampled points along it
        if !is_edge {
            if let Some(c) = first_crossing(m, a, b, pa, pb) {
                candidates.push(c);
            }
        }
        for t in [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875, 0.0625, 0.9375] {
            candidates.push(lerp(pa, pb, t));
        }
    }
    for p in candidates {
        if m.cx
            .nearest_vertex_distance(p)
            .is_some_and(|d| d < NEAR_VERTEX * length)
        {
            dbg_recover(|| {
                format!(
                    "  split {}-{}: near-vertex point {:?}",
                    m.node_ids[a as usize], m.node_ids[b as usize], p
                )
            });
            continue;
        }
        // TetGen's `check_insert_radius`: do not place the point inside the
        // protecting ball of an existing vertex.
        if (0..m.ins_radius.len().min(m.cx.verts.len())).any(|i| {
            let r = m.ins_radius[i];
            r > 0.0 && dist(p, m.cx.pos(i as u32)) < r
        }) {
            dbg_recover(|| {
                format!(
                    "  split {}-{}: inside an insertion radius at {:?}",
                    m.node_ids[a as usize], m.node_ids[b as usize], p
                )
            });
            continue;
        }
        let inserted = if is_edge {
            try_split_edge_boundary(m, a, b, p)
        } else {
            try_insert_boundary(m, p, None).ok()
        };
        let Some((v, lost)) = inserted else {
            dbg_recover(|| {
                format!(
                    "  split {}-{}: insertion rejected at {:?}",
                    m.node_ids[a as usize], m.node_ids[b as usize], p
                )
            });
            continue;
        };
        replace_segment(m, a, b, v);
        m.stats.segment_splits += 1;
        if m.refining {
            re_recover_segments(m, &lost);
        }
        return Some(v);
    }
    None
}

/// Re-recover the segments a boundary Steiner insertion dropped (TetGen
/// re-queues them in `repairencsegs`). A flip that fails leaves the segment
/// to the next recovery round; the segment set itself is unchanged.
fn re_recover_segments(m: &mut Mesher, lost: &[[u32; 2]]) {
    for &[a, b] in lost {
        if m.cx.has_edge(a, b) {
            continue;
        }
        let fc = FlipCtx {
            seg: Some([a, b]),
            fac: None,
            improve_cos: None,
        };
        if recover_edge_by_flips(m, a, b, &fc) || m.cx.has_edge(a, b) {
            continue;
        }
        recover_edge_by_flips(m, b, a, &fc);
    }
}

/// The segment `[a, b]` becomes `[a, v]` and `[v, b]`; every facet around
/// it (none exists in the complex yet) is split accordingly.
fn replace_segment(m: &mut Mesher, a: u32, b: u32, v: u32) {
    let key = super::key2(a, b);
    m.seg_set.remove(&key);
    if let Some(i) = m.segments.iter().position(|&s| s == key) {
        m.segments.swap_remove(i);
        for (x, y) in [(a, b), (b, a)] {
            if let Some(ends) = m.seg_ends.get_mut(&x) {
                ends.retain(|&e| e != y);
            }
        }
    }
    m.add_segment(a, v);
    m.add_segment(v, b);
    let mut i = 0;
    while i < m.facets.len() {
        let f = m.facets[i];
        let mut split_at = None;
        for k in 0..3 {
            let (p, q) = (f[k], f[(k + 1) % 3]);
            if (p == a && q == b) || (p == b && q == a) {
                split_at = Some(k);
                break;
            }
        }
        if let Some(k) = split_at {
            let (p, q, r) = (f[k], f[(k + 1) % 3], f[(k + 2) % 3]);
            let first = [p, v, r];
            let second = [v, q, r];
            m.facets[i] = first;
            m.facets.push(second);
            // the facet bookkeeping follows: both parts take the place of
            // their parent (they are single patches as well)
            if let Some(j) = m.singles.iter().position(|x| *x == f) {
                m.singles[j] = first;
                m.singles.push(second);
            }
        }
        i += 1;
    }
}

// ─── facets ───────────────────────────────────────────────────────────────────

impl Feature for [u32; 3] {
    fn all(m: &Mesher) -> &[Self] {
        &m.singles
    }

    fn is_missing(&self, m: &Mesher) -> bool {
        !m.face_exists(*self)
    }

    fn is_wanted(&self, m: &Mesher) -> bool {
        !m.skipped_facets.contains(self)
    }

    fn round(m: &mut Mesher, missing: &[Self]) {
        facet_round(m, missing);
    }
}

/// Protect the facets that are there: they are surfaces from now on. Returns
/// how many are missing.
fn constrain_facets(m: &mut Mesher) -> usize {
    let faces: Vec<_> = (m.singles.par_iter())
        .map(|&f| m.cx.find_face(face_key(f)).ok_or(f))
        .collect();
    let mut missing = 0;
    for face in faces {
        match face {
            Ok((t, i)) => m.cx.constrain_face_of(t, i),
            Err(f) => missing += usize::from(f.is_wanted(m)),
        }
    }
    missing
}

/// Facets whose area is (numerically) zero: they are part of the surface's
/// triangulation but not of its geometry, and nothing can be recovered for
/// them. They are skipped instead of failing the whole recovery.
fn skip_degenerate_facets(m: &mut Mesher) {
    let scale2 = m.scale * m.scale;
    if !matches!(scale2.partial_cmp(&0.0), Some(std::cmp::Ordering::Greater)) {
        return;
    }
    for f in <[u32; 3]>::all_missing(m) {
        let p = m.cx.face_points(f);
        let area = tri_area(&p);
        if area <= 1.0e-12 * scale2 {
            m.skipped_facets.insert(f);
        }
    }
}

/// The three edges of a facet exist. Edges that are not segments are the
/// diagonals of a merged planar region (TetGen's `mergefacets`): they are
/// recovered by flips with the facet as the only constraint.
fn ensure_facet_edges(m: &mut Mesher, f: [u32; 3]) -> bool {
    for k in 0..3 {
        let (a, b) = (f[k], f[(k + 1) % 3]);
        if m.cx.has_edge(a, b) {
            continue;
        }
        if m.is_segment(a, b) {
            return false; // the segment phase recovers it
        }
        let fc = FlipCtx {
            seg: None,
            fac: Some(f),
            improve_cos: None,
        };
        if recover_edge_by_flips(m, a, b, &fc) || recover_edge_by_flips(m, b, a, &fc) {
            continue;
        }
        // TetGen's last resort for a missing subface edge: split it in the
        // middle. The two halves become segments and the facets around it
        // are split, so the next round can finish the job.
        let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
        let mid = centroid(&[pa, pb]);
        let length = dist(pa, pb);
        if m.cx
            .nearest_vertex_distance(mid)
            .is_some_and(|d| d < NEAR_VERTEX * length)
        {
            return false;
        }
        let Ok((v, _)) = try_insert_boundary(m, mid, None) else {
            return false;
        };
        replace_segment(m, a, b, v);
        m.stats.segment_splits += 1;
        return false;
    }
    true
}

fn facet_round(m: &mut Mesher, missing: &[[u32; 3]]) {
    for &f in missing {
        // a flip for another facet may have created this one: protect it
        // too, or the carving leaks through it
        if m.face_exists(f) {
            m.constrain(f);
            continue;
        }
        if m.skipped_facets.contains(&f) || !ensure_facet_edges(m, f) {
            continue;
        }
        let fc = FlipCtx {
            seg: None,
            fac: Some(f),
            improve_cos: None,
        };
        if recover_face_by_flips(m, f, &fc) {
            m.constrain(f);
        }
    }
}

/// `recover_facets`: the curved facets (their own planar patch) are
/// recovered exactly; the coplanar patches (TetGen's `mergefacets`) are
/// covered by the complex' own faces in their plane, which become the
/// surface. The coverage is verified by area.
fn recover_facets(m: &mut Mesher) -> Result<(), String> {
    skip_degenerate_facets(m);
    if std::env::var_os("RM_RECOVER_DBG").is_some() {
        let mut hist: HashMap<usize, usize> = HashMap::new();
        for p in &m.patches {
            *hist.entry(p.len()).or_default() += 1;
        }
        let mut hist: Vec<(usize, usize)> = hist.into_iter().collect();
        hist.sort_unstable();
        eprintln!(
            "facets={} singles={} patches={:?} segments={}",
            m.facets.len(),
            m.singles.len(),
            hist,
            m.segments.len()
        );
    }
    constrain_facets(m);
    let mut seed = 0xfa_ce7e_u64;
    // how often each facet has been attacked with Steiner points (a facet
    // that cannot be recovered must not be split forever)
    let mut attempts: HashMap<[u32; 3], usize> = HashMap::new();
    loop {
        // splits of facets and segments bring new segments: recover them first
        recover_segments(m)?;
        if flip_rounds::<[u32; 3]>(m, &mut seed) {
            break;
        }
        let missing = <[u32; 3]>::all_missing(m);
        let mut split = 0usize;
        for &f in &missing {
            if m.skipped_facets.contains(&f) || m.face_exists(f) {
                continue;
            }
            let used = *attempts.get(&f).unwrap_or(&0);
            if used >= 4 {
                m.skipped_facets.insert(f);
                continue;
            }
            attempts.insert(f, used + 1);
            if !ensure_facet_edges(m, f) {
                continue;
            }
            if split_facet(m, f).is_some() {
                split += 1;
            }
        }
        if split == 0 {
            break;
        }
    }
    // every recovered facet separates the domain from its exterior
    let missing = constrain_facets(m);
    if missing > 0 {
        return Err(format!(
            "{} of {} boundary facets could not be recovered",
            missing,
            m.singles.len()
        ));
    }
    // the planar patches: cover each region with the complex' own faces
    let covers: Vec<_> = (m.patches.par_iter())
        .filter(|patch| patch.len() > 1)
        .map(|patch| patch_cover(m, patch))
        .collect();
    for cover in covers {
        for (t, i) in cover? {
            m.cx.constrain_face_of(t, i);
        }
    }
    Ok(())
}

#[inline]
fn tri_area(t: &[[f64; 3]; 3]) -> f64 {
    0.5 * cross(sub(t[1], t[0]), sub(t[2], t[0]))
        .iter()
        .map(|c| c * c)
        .sum::<f64>()
        .sqrt()
}

/// The triangles of a planar region, binned so that finding the one under a
/// point does not visit them all.
struct PlanarRegion {
    tris: Vec<[[f64; 3]; 3]>,
    /// The two coordinates the region is projected on.
    axes: [usize; 2],
    origin: [f64; 2],
    cell: [f64; 2],
    /// Cells per axis.
    n: usize,
    bins: Vec<Vec<u32>>,
}

impl PlanarRegion {
    fn new(tris: Vec<[[f64; 3]; 3]>) -> Self {
        let normal = tris.iter().fold([0.0f64; 3], |sum, t| {
            let c = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            [0, 1, 2].map(|k| sum[k] + c[k].abs())
        });
        let widest = (0..3).fold(0, |w, k| if normal[k] > normal[w] { k } else { w });
        let axes = [(widest + 1) % 3, (widest + 2) % 3];
        let (lo, hi) = Self::extent(tris.iter().flatten(), axes);
        let n = (tris.len() as f64).sqrt().ceil().max(1.0) as usize;
        let mut region = Self {
            tris,
            axes,
            origin: lo,
            cell: [0, 1].map(|k| (hi[k] - lo[k]) / n as f64),
            n,
            bins: vec![Vec::new(); n * n],
        };
        // wider than the rounding of a centroid
        let pad = [0, 1].map(|k| 1.0e-9 * (hi[k] - lo[k]));
        for i in 0..region.tris.len() {
            let (lo, hi) = Self::extent(region.tris[i].iter(), axes);
            for x in region.index(0, lo[0] - pad[0])..=region.index(0, hi[0] + pad[0]) {
                for y in region.index(1, lo[1] - pad[1])..=region.index(1, hi[1] + pad[1]) {
                    region.bins[x * n + y].push(i as u32);
                }
            }
        }
        region
    }

    fn extent<'a>(
        pts: impl Iterator<Item = &'a [f64; 3]>,
        axes: [usize; 2],
    ) -> ([f64; 2], [f64; 2]) {
        pts.fold(
            ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
            |(lo, hi), p| {
                (
                    [0, 1].map(|k| lo[k].min(p[axes[k]])),
                    [0, 1].map(|k| hi[k].max(p[axes[k]])),
                )
            },
        )
    }

    /// The cell of a coordinate; points beyond the region go to its border.
    fn index(&self, k: usize, x: f64) -> usize {
        // a negative or NaN quotient casts to zero
        (((x - self.origin[k]) / self.cell[k]) as usize).min(self.n - 1)
    }

    /// Whether a point of the plane lies in the region.
    fn contains(&self, p: [f64; 3]) -> bool {
        let [x, y] = [0, 1].map(|k| self.index(k, p[self.axes[k]]));
        self.bins[x * self.n + y]
            .iter()
            .any(|&i| intersect::spot_in_plane(p, self.tris[i as usize]).is_some())
    }
}

/// Every face of the complex that lies in the patch's plane with its interior
/// in the patch's region, as a tetrahedron and the index of the face; fails
/// unless they cover the region.
///
/// The faces are found from the patch's own vertices outward: whatever covers
/// the region is connected to them.
fn patch_cover(m: &Mesher, patch: &[usize]) -> Result<Vec<(TetId, usize)>, String> {
    let region = PlanarRegion::new(
        patch
            .iter()
            .map(|&i| m.cx.face_points(m.facets[i]))
            .collect(),
    );
    let [a, b, c] = region.tris[0];
    let mut known: FastMap<u32, bool> = FastMap::default();
    let mut in_plane =
        |v: u32| *(known.entry(v)).or_insert_with(|| orient3d(a, b, c, m.cx.pos(v)) == Some(0));
    let own: FastSet<[u32; 3]> = patch.iter().map(|&i| face_key(m.facets[i])).collect();
    let mut front: Vec<u32> = patch.iter().flat_map(|&i| m.facets[i]).collect();
    let mut reached: FastSet<u32> = front.iter().copied().collect();
    let mut seen: FastSet<[u32; 3]> = FastSet::default();
    let mut covered: Vec<(TetId, usize)> = Vec::new();
    let mut area = 0.0;
    front.sort_unstable();
    front.dedup();
    // the vertices faces of the cover may have
    let mut possible: FastMap<u32, bool> = front.iter().map(|&v| (v, true)).collect();
    while let Some(v) = front.pop() {
        for t in m.cx.star(v) {
            // most tetrahedra have two vertices elsewhere, and no such face
            let mut elsewhere = None;
            let mut count = 0;
            for (i, x) in m.cx.vertices_of(t).into_iter().enumerate() {
                if x != v && !*(possible.entry(x)).or_insert_with(|| in_plane(x)) {
                    elsewhere = Some(i);
                    count += 1;
                    if count > 1 {
                        break;
                    }
                }
            }
            if count > 1 {
                continue;
            }
            for i in elsewhere.map_or(0..4, |i| i..i + 1) {
                // (the tetrahedron on the other side has the face too)
                if m.cx.face_neighbor(t, i).is_some_and(|nb| nb < t) {
                    continue;
                }
                let face = m.cx.face(t, i);
                let key = face_key(face);
                if !face.contains(&v) || m.cx.face_constrained(t, i) || !seen.insert(key) {
                    continue;
                }
                let fp = m.cx.face_points(face);
                if !own.contains(&key)
                    && !(face.into_iter().all(&mut in_plane) && region.contains(centroid(&fp)))
                {
                    continue;
                }
                covered.push((t, i));
                area += tri_area(&fp);
                front.extend(face.into_iter().filter(|&x| reached.insert(x)));
            }
        }
    }
    let want: f64 = region.tris.iter().map(tri_area).sum();
    if covered.is_empty() || (area - want).abs() > 1.0e-9 * want.max(1.0) {
        return Err(format!(
            "a planar boundary region is not covered by the mesh ({area:.6} of {want:.6})"
        ));
    }
    Ok(covered)
}

/// TetGen's `recoverfacebyflips`: spin around every edge of the facet and
/// flip away the opposite edges that cross the facet.
fn recover_face_by_flips(m: &mut Mesher, f: [u32; 3], fc: &FlipCtx) -> bool {
    let tri = m.cx.face_points(f);
    m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
    let mut obstacles = Obstacles::default();
    for i in 0..3 {
        let (a, b) = (f[i], f[(i + 1) % 3]);
        while m.may_flip() {
            if m.face_exists(f) {
                return true;
            }
            let Some(ring) = m.cx.edge_ring(a, b) else {
                return false;
            };
            if ring.link.contains(&f[(i + 2) % 3]) {
                return true;
            }
            let mut removed = false;
            for [d, e] in crossing_edges(m, &ring, a, b, tri) {
                // a segment crossing the facet: a self-intersection
                if m.is_segment(d, e) {
                    return false;
                }
                if !obstacles.visit(Obstacles::edge(d, e)) {
                    continue;
                }
                if remove_edge_by_flips(m, d, e, 0, fc, &HashSet::new()) {
                    removed = true;
                    break;
                }
            }
            if !removed {
                break;
            }
        }
    }
    m.face_exists(f)
}

/// The edges opposite to `[a, b]` in its ring whose interior crosses the
/// interior of the triangle (TetGen's `tri_edge_test`, ACROSSFACE).
fn crossing_edges(
    m: &Mesher,
    ring: &EdgeRing,
    a: u32,
    b: u32,
    tri: [[f64; 3]; 3],
) -> Vec<[u32; 2]> {
    let mut out = Vec::new();
    for &t in &ring.tets {
        let others: Vec<u32> =
            m.cx.vertices_of(t)
                .into_iter()
                .filter(|x| *x != a && *x != b)
                .collect();
        let [d, e] = [others[0], others[1]];
        let hit = matches!(
            intersect::segment_triangle(m.cx.pos(d), m.cx.pos(e), tri),
            Some(SegTri::Point {
                spot: Spot::Face,
                at_p: false,
                at_q: false
            })
        );
        if hit && !out.contains(&[d, e]) && !out.contains(&[e, d]) {
            out.push([d, e]);
        }
    }
    out
}

/// TetGen's Steiner point of `recoversubfaces`: the intersection of a
/// crossing edge with the facet when it lies strictly inside, else the
/// barycenter. Also the ENCSUBFACE branch of `split_tetrahedron` during
/// refinement. Returns the new vertex, if the split succeeded.
pub(crate) fn split_facet(m: &mut Mesher, f: [u32; 3]) -> Option<u32> {
    let tri = m.cx.face_points(f);
    let mut ip = centroid(&tri);
    // Nothing crosses a facet that is a face of the complex (the refinement
    // case); a crossing found there is a rounding artefact on its edges.
    let sides = if m.face_exists(f) { 0..0 } else { 0..3 };
    'outer: for i in sides {
        let (a, b) = (f[i], f[(i + 1) % 3]);
        let Some(ring) = m.cx.edge_ring(a, b) else {
            continue;
        };
        for [d, e] in crossing_edges(m, &ring, a, b, tri) {
            let (x, u) = intersect::plane_crossing(m.cx.pos(d), m.cx.pos(e), tri);
            if u > 0.0 && u < 1.0 && intersect::spot_in_plane(x, tri) == Some(Spot::Face) {
                ip = x;
                break 'outer;
            }
        }
    }
    if intersect::spot_in_plane(ip, tri) != Some(Spot::Face) {
        // a very thin facet: split it at its barycenter (TetGen's rule; no
        // near-vertex guard here — a thin seam triangle would never pass)
        ip = centroid(&tri);
        if intersect::spot_in_plane(ip, tri) != Some(Spot::Face) {
            let p = m.cx.face_points(f);
            dbg_recover(|| {
                format!(
                    "  facet {} area {:.6e} tri {:?}: centroid not inside",
                    f.iter()
                        .map(|&x| m.node_ids[x as usize].to_string())
                        .collect::<Vec<_>>()
                        .join(","),
                    tri_area(&p),
                    p.iter()
                        .map(|q| (q[0] * 1000.0).round() / 1000.0)
                        .collect::<Vec<_>>()
                )
            });
            return None;
        }
    }
    insert_facet_steiner(m, f, ip)
}

/// Insert the facet Steiner point `ip`, split the facet into its three
/// parts and re-constrain the parts.
fn insert_facet_steiner(m: &mut Mesher, f: [u32; 3], ip: [f64; 3]) -> Option<u32> {
    let Ok((v, lost)) = try_insert_boundary(m, ip, Some(f)) else {
        dbg_recover(|| {
            format!(
                "  split facet {}: insertion rejected at {:?}",
                f.iter()
                    .map(|&x| m.node_ids[x as usize].to_string())
                    .collect::<Vec<_>>()
                    .join(","),
                ip
            )
        });
        return None;
    };
    // the facet becomes its three parts, around the new vertex
    if let Some(k) = m.facets.iter().position(|x| *x == f) {
        m.facets.swap_remove(k);
    }
    if let Some(k) = m.singles.iter().position(|x| *x == f) {
        m.singles.swap_remove(k);
    }
    for k in 0..3 {
        let part = [f[k], f[(k + 1) % 3], v];
        m.facets.push(part);
        m.singles.push(part);
        m.add_segment(f[k], v);
    }
    m.stats.facet_splits += 1;
    if m.refining {
        re_recover_segments(m, &lost);
    }
    Some(v)
}

// ─── carving ──────────────────────────────────────────────────────────────────

/// TetGen's `carveholes`: remove the exterior, which is everything reached from
/// the super-tetrahedron without crossing a facet, and the voids inside the
/// domain, which are reached across an even number of facets.
pub(crate) fn carve(m: &mut Mesher) -> Result<(), String> {
    dbg_recover(|| {
        let mut keys: HashSet<[u32; 3]> = HashSet::new();
        for t in m.cx.alive_tets() {
            for i in 0..4 {
                let k = face_key(m.cx.face(t, i));
                if m.cx.face_constrained(t, i) {
                    keys.insert(k);
                }
            }
        }
        format!(
            "carve: tets={} constrained_faces={} facets={} singles={} segments={} missing_segments={}",
            m.cx.alive_count(),
            keys.len(),
            m.facets.len(),
            m.singles.len(),
            m.segments.len(),
            <[u32; 2]>::all_missing(m).len()
        )
    });
    const UNSEEN: u32 = u32::MAX;
    let mut layer = vec![UNSEEN; m.cx.next_tet() as usize];
    let mut queue = VecDeque::new();
    for t in m.cx.alive_tets() {
        let touches_super =
            m.cx.vertices_of(t)
                .iter()
                .any(|&v| m.cx.vertex(v).kind == VertexKind::Super);
        if touches_super {
            layer[t as usize] = 0;
            queue.push_back(t);
        }
    }
    // tetrahedra across a facet belong to the next layer, visited once the
    // current one is complete
    let mut next = Vec::new();
    let mut depth = 0;
    loop {
        while let Some(t) = queue.pop_front() {
            for i in 0..4 {
                let Some(nb) = m.cx.face_neighbor(t, i) else {
                    continue;
                };
                if m.cx.face_constrained(t, i) {
                    next.push(nb);
                } else if layer[nb as usize] == UNSEEN {
                    layer[nb as usize] = depth;
                    queue.push_back(nb);
                }
            }
        }
        depth += 1;
        for t in next.drain(..) {
            if layer[t as usize] == UNSEEN {
                layer[t as usize] = depth;
                queue.push_back(t);
            }
        }
        if queue.is_empty() {
            break;
        }
    }
    let removed = m.cx.alive_tets().filter(|&t| layer[t as usize] % 2 == 0);
    let removed: Vec<TetId> = removed.collect();
    m.cx.delete_tets(&removed);
    // every constrained face — a recovered facet or a face of a planar
    // patch — is now the face of exactly one tetrahedron
    for t in m.cx.alive_tets() {
        for i in 0..4 {
            if m.cx.face_constrained(t, i) && m.cx.face_neighbor(t, i).is_some() {
                let key = face_key(m.cx.face(t, i));
                return Err(format!(
                    "the boundary does not separate the domain from its exterior at {key:?}"
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bins only skip triangles that cannot contain the point.
    #[test]
    fn a_planar_region_is_the_union_of_its_triangles() {
        // an L of unit squares in a slanted plane, next to a long sliver
        let at = |x: f64, y: f64| [x, y, 0.5 * x - 0.25 * y];
        let mut tris = vec![[at(0.0, 3.0), at(9.0, 3.0), at(9.0, 3.125)]];
        for (x, y) in [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0)] {
            let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
            let [a, b, c, d] = corners.map(|(u, v)| at(x + u, y + v));
            tris.extend([[a, b, c], [a, c, d]]);
        }
        let region = PlanarRegion::new(tris.clone());
        let mut inside = 0;
        for i in -8..80 {
            for j in -8..32 {
                let p = at(f64::from(i) * 0.125, f64::from(j) * 0.125);
                let expected = tris
                    .iter()
                    .any(|t| intersect::spot_in_plane(p, *t).is_some());
                assert_eq!(region.contains(p), expected, "{p:?}");
                inside += usize::from(expected);
            }
        }
        assert!(inside > 0);
    }
}
