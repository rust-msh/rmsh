//! Quality refinement after TetGen's `delaunayrefinement`.
//!
//! Every tetrahedron whose radius-edge ratio exceeds the bound is split at
//! its circumcentre (`checktet4split`). The point is inserted only when it
//! is visible from the tetrahedron (the walk there crosses no facet),
//! encroaches no boundary segment or facet, and lies outside the insertion
//! radius of every vertex around it (`split_tetrahedron`: the guards that
//! make the refinement terminate); a rejected point is simply dropped — the
//! boundary is never refined here (TetGen's `-Y`). The tetrahedra that
//! cannot be split and are worse than twice the bound are split at their
//! barycentres (`repairbadtets` and the loop after it).

use std::collections::HashSet;

use super::{Mesher, RefineParams};
use crate::intersect;
use crate::predicates::orient3d;
use crate::tet_complex::{circumcenter, cross, dist, dot, face_key, sub, TetId, VertexKind};

/// Iterations of TetGen's loop (circumcentres, then barycentres).
const MAX_ITERATIONS: usize = 3;

pub(crate) fn refine(m: &mut Mesher, params: &RefineParams) -> Result<(), String> {
    let q = params.max_radius_edge_ratio;
    let very_bad = 2.0 * q.max(2.0);
    let mut budget = params.max_steiner;
    let mut seed = 0x3ef1_9e7u64;
    for _ in 0..MAX_ITERATIONS {
        // every tetrahedron is checked once, the new ones join the queue
        let mut queue: Vec<TetId> = m.cx.alive_tets().collect();
        let mut unsplit: Vec<TetId> = Vec::new();
        while !queue.is_empty() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let t = queue.swap_remove(((seed >> 33) as usize) % queue.len());
            if !m.cx.is_alive(t) {
                continue;
            }
            let ratio = m.cx.quality(t).radius_edge();
            if ratio <= q {
                continue;
            }
            let pts = m.cx.points(t);
            let split =
                circumcenter(pts[0], pts[1], pts[2], pts[3]).is_some_and(|c| insert_for(m, t, c, &mut queue, &mut budget));
            if !split && ratio > very_bad {
                unsplit.push(t);
            }
        }
        if unsplit.is_empty() {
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
        if split == 0 {
            break;
        }
    }
    Ok(())
}

/// TetGen's `split_tetrahedron`: insert `p` for the tetrahedron `t` when it
/// is visible from `t` and passes the guards; the new tetrahedra join the
/// queue.
fn insert_for(m: &mut Mesher, t: TetId, p: [f64; 3], queue: &mut Vec<TetId>, budget: &mut usize) -> bool {
    if *budget == 0 {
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
    let Some(radius) = admissible(m, p, &plan.cavity, t) else {
        m.stats.rejected_insertions += 1;
        return false;
    };
    let id = m.next_node_id;
    match m.cx.commit_insertion(p, VertexKind::Interior, id, &plan) {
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
    Some([a[0] + w[0] / denom, a[1] + w[1] / denom, a[2] + w[2] / denom])
}

/// The insertion radius of the new vertex, or `None` when the insertion
/// must be rejected: too close to a vertex, inside the insertion radius of
/// one (TetGen's `check_insert_radius`), or encroaching a boundary segment
/// (`check_enc_segment`) or facet (`check_enc_subface`) of the cavity.
fn admissible(m: &Mesher, p: [f64; 3], cavity: &[TetId], t: TetId) -> Option<f64> {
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
                return None;
            }
            if m.ins_radius[v as usize] > 0.0 && d < m.ins_radius[v as usize] {
                return None;
            }
        }
    }
    for &u in cavity {
        let v = m.cx.vertices_of(u);
        for a in 0..4 {
            for b in (a + 1)..4 {
                if !m.is_segment(v[a], v[b]) {
                    continue;
                }
                // strictly inside the diametral ball of the segment
                let (pa, pb) = (m.cx.pos(v[a]), m.cx.pos(v[b]));
                if dot(sub(pa, p), sub(pb, p)) < 0.0 {
                    return None;
                }
            }
        }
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
            let encroached = dist(c, p) < rd * (1.0 - 1.0e-3) && intersect::spot_in_plane(p, tri).is_some();
            if encroached {
                return None;
            }
        }
    }
    Some(radius)
}
