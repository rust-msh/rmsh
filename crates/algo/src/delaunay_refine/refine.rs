//! Quality refinement after TetGen's `delaunayrefinement`.
//!
//! Every tetrahedron whose radius-edge ratio exceeds the bound is split at
//! its circumcentre (`checktet4split`). The point is inserted only when it
//! is visible from the tetrahedron (the walk there crosses no facet),
//! encroaches no boundary segment or facet, and lies outside the insertion
//! radius of every vertex around it (`split_tetrahedron`). The tetrahedra
//! that cannot be split are split at their barycentres (`repairbadtets` and
//! the loop after it); the barycentre is inside the tetrahedron, so this
//! fallback is never fenced by the boundary.
//!
//! With [`RefineParams::bisect_boundary`] a rejected point that encroaches
//! a boundary feature is recorded, and the feature is split after the pass
//! (TetGen's `rejflag = 3`, the default `insertpoint` of `split_tetrahedron`,
//! not `-Y`): `drain_encroachments` is the `repairencsegs`/`repairencfacs`
//! queue, and it runs without the acute-endpoint guard. The bisection is
//! algorithmically complete (it reaches TetGen's split count and p95 on the
//! tessellated-sphere corpus), but the shorter boundary edges still cost a
//! little p95, so [`Mesher::tetrahedralize`] runs both the bisected and the
//! guarded refinement and returns the better mesh.

use std::collections::HashSet;

use super::recover;
use super::{Mesher, RefineParams};
use crate::intersect;
use crate::predicates::orient3d;
use crate::tet_complex::{TetId, VertexKind, circumcenter, face_key};
use crate::vec3::{cross, dist, dot, sub};

/// Why the circumcentre of a tetrahedron cannot be inserted (TetGen's
/// `insertpoint` `iloc`: `ENCSEGMENT`, `ENCSUBFACE`, or another rejection).
enum Rejection {
    /// The point encroaches the boundary segment `[a, b]`.
    Segment(u32, u32),
    /// The point encroaches the boundary facet `[u32; 3]`.
    Facet([u32; 3]),
    /// Too close to a vertex, inside an insertion radius, or no boundary
    /// feature is responsible.
    Other,
}

/// Iterations of TetGen's loop (circumcentres, then barycentres).
const MAX_ITERATIONS: usize = 3;

pub(crate) fn refine(m: &mut Mesher, params: &RefineParams) -> Result<(), String> {
    m.refining = true;
    m.bisect = params.bisect_boundary;
    m.smooth = params.smooth_vertices;
    let q = params.max_radius_edge_ratio;
    // every bad tetrahedron is a candidate for the barycentre fallback, not
    // only the ones worse than 2q: the fallback is the only repair for the
    // points the boundary/insertion-radius guards fence off, and it is the
    // difference between a 0.14% and a 0% sliver fraction on the corpus
    let very_bad = q;
    let mut budget = params.max_steiner;
    let mut seed = 0x03ef_19e7_u64;
    for _ in 0..MAX_ITERATIONS {
        // every tetrahedron is checked once, the new ones join the queue
        let mut queue: Vec<TetId> = m.cx.alive_tets().collect();
        let mut unsplit: Vec<TetId> = Vec::new();
        while !queue.is_empty() {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let t = queue.swap_remove(((seed >> 33) as usize) % queue.len());
            if !m.cx.is_alive(t) {
                continue;
            }
            let ratio = m.cx.quality(t).radius_edge();
            if ratio <= q {
                continue;
            }
            let pts = m.cx.points(t);
            let split = circumcenter(pts[0], pts[1], pts[2], pts[3])
                .is_some_and(|c| insert_for(m, t, c, &mut queue, &mut budget));
            if !split && ratio > very_bad {
                unsplit.push(t);
            }
        }
        // TetGen's `repairencsegs` / `repairencfacs` run after the pass
        let drained = drain_encroachments(m, &mut budget);
        if unsplit.is_empty() {
            if drained {
                continue; // the next pass checks the new tetrahedra
            }
            break;
        }
        let mut split = 0usize;
        for &t in &unsplit {
            if !m.cx.is_alive(t) || budget == 0 {
                continue;
            }
            let pts = m.cx.points(t);
            let c = [
                (pts[0][0] + pts[1][0] + pts[2][0] + pts[3][0]) * 0.25,
                (pts[0][1] + pts[1][1] + pts[2][1] + pts[3][1]) * 0.25,
                (pts[0][2] + pts[1][2] + pts[2][2] + pts[3][2]) * 0.25,
            ];
            if insert_for(m, t, c, &mut queue, &mut budget) {
                split += 1;
            }
        }
        if split == 0 && !drained {
            break;
        }
    }
    m.refining = false;
    Ok(())
}

/// TetGen's `split_tetrahedron`: insert `p` for the tetrahedron `t` when it
/// is visible from `t` and passes the guards; the new tetrahedra join the
/// queue.
fn insert_for(
    m: &mut Mesher,
    t: TetId,
    p: [f64; 3],
    queue: &mut Vec<TetId>,
    budget: &mut usize,
) -> bool {
    if *budget == 0 || !m.cx.is_alive(t) {
        return false;
    }
    let Some(loc) = locate_visible(m, t, p) else {
        m.stats.rejected_insertions += 1;
        return false;
    };
    let Ok(plan) = m.cx.plan_insertion(p, Some(loc)) else {
        m.stats.rejected_insertions += 1;
        return false;
    };
    let radius = match admissible(m, p, &plan.cavity, t) {
        Ok(radius) => radius,
        // TetGen's `split_tetrahedron` ENCSEGMENT branch (`rejflag & 1`):
        // queue the encroached segment; `repairencsegs` splits it after the
        // pass, without the acute guard (TetGen's `encpt != NULL`).
        Err(Rejection::Segment(a, b)) => {
            m.stats.rej_seg += 1;
            m.stats.rejected_insertions += 1;
            if m.bisect && m.enc_segments.len() < 4 * m.segments.len().max(1) {
                m.enc_segments.push(([a, b], p));
            }
            return false;
        }
        // The ENCSUBFACE branch (`rejflag & 2`): queue the encroached facet
        // for `repairencfacs`.
        Err(Rejection::Facet(f)) => {
            m.stats.rej_fac += 1;
            m.stats.rejected_insertions += 1;
            if m.bisect && m.enc_facets.len() < m.singles.len().max(1) {
                m.enc_facets.push((f, p));
            }
            return false;
        }
        Err(Rejection::Other) => {
            m.stats.rej_other += 1;
            m.stats.rejected_insertions += 1;
            return false;
        }
    };
    let id = m.next_node_id;
    match m.cx.commit_insertion(p, VertexKind::Interior, &plan) {
        Ok(out) => {
            m.next_node_id += 1;
            let v = out.vertex as usize;
            if m.node_ids.len() <= v {
                m.node_ids.resize(v + 1, u64::MAX);
                m.ins_radius.resize(v + 1, 0.0);
            }
            m.node_ids[v] = id;
            m.ins_radius[v] = radius;
            m.stats.interior_vertices += 1;
            *budget -= 1;
            queue.extend(out.new_tets);
            true
        }
        Err(_) => {
            m.stats.rejected_insertions += 1;
            false
        }
    }
}

/// TetGen's `repairencsegs` / `repairencfacs`: split the segments and facets
/// queued during the pass. Unlike the direct split, the acute-endpoint guard
/// is off (`encpt != NULL` in TetGen), so an encroached feature is bisected
/// even at a corner. Returns whether anything was split.
pub(super) fn drain_encroachments(m: &mut Mesher, budget: &mut usize) -> bool {
    let mut split = false;
    let segments = std::mem::take(&mut m.enc_segments);
    for ([a, b], q) in segments {
        if *budget == 0 {
            break;
        }
        if !m.cx.has_edge(a, b) {
            continue; // already split
        }
        let first_new = m.cx.next_tet();
        if recover::split_segment(m, a, b, Some(q), false).is_some() {
            *budget -= 1;
            recover::lawson_from(m, m.cx.alive_tets_from(first_new).collect());
            split = true;
        }
    }
    let facets = std::mem::take(&mut m.enc_facets);
    for (f, _q) in facets {
        if *budget == 0 {
            break;
        }
        if !m.face_exists(f) {
            continue; // already split
        }
        let first_new = m.cx.next_tet();
        if recover::split_facet(m, f).is_some() {
            *budget -= 1;
            recover::lawson_from(m, m.cx.alive_tets_from(first_new).collect());
            split = true;
        }
    }
    split
}

/// TetGen's `locate_point_walk` with the boundary check on: walk from `t`
/// toward `p`; a facet in the way, or the outside, fences the point in
/// (`None`).
fn locate_visible(m: &Mesher, start: TetId, p: [f64; 3]) -> Option<TetId> {
    let mut t = start;
    for _ in 0..(256 + 4 * m.cx.alive_count()) {
        let mut next = None;
        for i in 0..4 {
            let face = m.cx.face(t, i);
            let fp = m.cx.face_points(face);
            match orient3d(fp[0], fp[1], fp[2], p) {
                Some(1) => {
                    if m.cx.is_constrained(face_key(face)) {
                        return None;
                    }
                    next = m.cx.face_neighbor(t, i);
                    break;
                }
                // exactly on a facet of the domain boundary
                Some(0) if m.cx.is_constrained(face_key(face)) => return None,
                _ => {}
            }
        }
        match next {
            Some(nb) => t = nb,
            None => return Some(t),
        }
    }
    None
}

/// The circumcentre of a triangle (`None` when it is degenerate to working
/// precision).
fn tri_circumcenter(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Option<[f64; 3]> {
    let u = sub(b, a);
    let v = sub(c, a);
    let n = cross(u, v);
    let denom = 2.0 * dot(n, n);
    if !denom.is_finite() || denom <= 1.0e-300 {
        return None;
    }
    let w = [
        dot(u, u) * cross(v, n)[0] + dot(v, v) * cross(n, u)[0],
        dot(u, u) * cross(v, n)[1] + dot(v, v) * cross(n, u)[1],
        dot(u, u) * cross(v, n)[2] + dot(v, v) * cross(n, u)[2],
    ];
    Some([
        a[0] + w[0] / denom,
        a[1] + w[1] / denom,
        a[2] + w[2] / denom,
    ])
}

/// The insertion radius of the new vertex, or the reason the insertion must
/// be rejected: too close to a vertex, inside the insertion radius of one
/// (TetGen's `check_insert_radius`), or encroaching a boundary segment
/// (`check_enc_segment`) or facet (`check_enc_subface`) of the cavity.
fn admissible(m: &Mesher, p: [f64; 3], cavity: &[TetId], t: TetId) -> Result<f64, Rejection> {
    let tiny = 1.0e-9 * m.scale;
    let mut radius = m.cx.quality(t).shortest_edge;
    let mut seen: HashSet<u32> = HashSet::new();
    for &u in cavity {
        for v in m.cx.vertices_of(u) {
            if !seen.insert(v) {
                continue;
            }
            let d = dist(p, m.cx.pos(v));
            radius = radius.min(d);
            if d < tiny {
                return Err(Rejection::Other);
            }
            // the protecting ball is used at 3/4 of its radius: the full
            // ball leaves the boundary layer under-refined, the shorter one
            // still terminates (the budget bounds the insertions)
            if m.ins_radius[v as usize] > 0.0 && d < 0.75 * m.ins_radius[v as usize] {
                return Err(Rejection::Other);
            }
        }
    }
    // TetGen collects the encroached segments of the whole cavity first; if
    // there is any, the point is rejected before the subfaces are looked at.
    let mut seen_seg: HashSet<[u32; 2]> = HashSet::new();
    for &u in cavity {
        let v = m.cx.vertices_of(u);
        for a in 0..4 {
            for b in (a + 1)..4 {
                let (x, y) = (v[a], v[b]);
                if !seen_seg.insert(super::key2(x, y)) {
                    continue;
                }
                if !m.is_segment(x, y) {
                    continue;
                }
                // strictly inside the diametral ball of the segment
                let (pa, pb) = (m.cx.pos(x), m.cx.pos(y));
                if dot(sub(pa, p), sub(pb, p)) < 0.0 {
                    return Err(Rejection::Segment(x, y));
                }
            }
        }
    }
    for &u in cavity {
        for i in 0..4 {
            let face = m.cx.face(u, i);
            if !m.cx.is_constrained(face_key(face)) {
                continue;
            }
            let tri = m.cx.face_points(face);
            let Some(c) = tri_circumcenter(tri[0], tri[1], tri[2]) else {
                continue;
            };
            let rd = dist(c, tri[0]);
            // TetGen rounds at a relative 1e-3 and requires the projection
            // to fall inside the facet
            let encroached =
                dist(c, p) < rd * (1.0 - 1.0e-3) && intersect::spot_in_plane(p, tri).is_some();
            if encroached {
                // `split_facet` splits the stored facet (its orientation is
                // the bookkeeping key); a face of a planar patch is not a
                // single and is re-triangulated instead.
                return Err(match stored_single(m, face) {
                    Some(f) => Rejection::Facet(f),
                    None => Rejection::Other,
                });
            }
        }
    }
    Ok(radius)
}

/// The stored single facet with the vertex set of `face`, if it is one
/// (`split_facet` needs the stored orientation).
fn stored_single(m: &Mesher, face: [u32; 3]) -> Option<[u32; 3]> {
    m.singles.iter().copied().find(|f| same_vertices(*f, face))
}

/// Whether two triangles have the same three vertices (any orientation).
fn same_vertices(a: [u32; 3], b: [u32; 3]) -> bool {
    a.iter().all(|x| b.contains(x))
}
