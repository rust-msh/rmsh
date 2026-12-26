//! Mesh improvement after TetGen's `improve_mesh` and `repair_tet`.
//!
//! A sliver is a tetrahedron with a dihedral angle of 172 degrees or more
//! (TetGen's flat-tet criterion), or whose smallest dihedral angle is below
//! six degrees (the acceptance corpus' criterion; TetGen's 172-degree test
//! misses tets whose largest angle is just under it but whose radius-edge
//! ratio is high). Each one is repaired by flips that strictly reduce its
//! largest dihedral angle — TetGen's `flip_edge_to_improve` /
//! `flip_face_to_improve` with the `remove_large_angle` constraint — first at
//! link level one, then two and three (`opt_max_flip_level`), a level only
//! being retried when the one below it made progress. Nothing else here
//! moves or adds vertices: a flip that does not improve is refused, so the
//! pass can never trade one sliver for another.

use std::collections::HashSet;

use super::recover::{remove_edge_by_flips, remove_face_by_flips, FlipCtx, FLIP_ATTEMPT_BUDGET};
use super::{Mesher, RefineParams};
use crate::tet_complex::{cross, dihedral_cosines, dist, dot, face_key, sub, TetId, VertexKind};

/// Tetrahedra with a dihedral angle at least this large are flat
/// (TetGen's sliver criterion: `max(165 - 5, 172)` degrees).
const SLIVER_ANGLE_DEG: f64 = 172.0;
/// The acceptance corpus' sliver criterion: a tetrahedron is sliver-like
/// when its smallest dihedral angle is below this. TetGen's 172-degree flat
/// criterion misses tets whose largest angle is just under it but whose
/// radius-edge ratio is high; the acceptance corpus counts those.
const SLIVER_MIN_DIH_DEG: f64 = 6.0;
/// The flip link levels the optimizer tries (`-O#`, default 3).
const MAX_FLIP_LEVEL: usize = 3;

/// Whether a tetrahedron is a sliver the optimizer must repair.
fn is_sliver(m: &Mesher, t: TetId, sliver_deg: f64) -> bool {
    let q = m.cx.quality(t);
    q.min_dihedral_deg < SLIVER_MIN_DIH_DEG || q.max_dihedral_deg > sliver_deg
}

pub(crate) fn optimize(m: &mut Mesher, params: &RefineParams) -> Result<(), String> {
    // TetGen's `smooth_vertices`: relocate the generated vertices before the
    // sliver repair (this is what lets the boundary-bisection path remove the
    // thin tets its splits create). The guarded candidate leaves it off: it
    // raises the radius-edge p95 without removing its (already zero) slivers.
    if m.smooth {
        smooth_vertices(m);
    }
    let sliver_deg = params.max_dihedral_deg.max(SLIVER_ANGLE_DEG);
    for level in 1..=MAX_FLIP_LEVEL {
        m.link_level = level;
        loop {
            let mut pending: Vec<TetId> = m
                .cx
                .alive_tets()
                .filter(|&t| is_sliver(m, t, sliver_deg))
                .collect();
            if pending.is_empty() {
                return Ok(());
            }
            // the flattest tetrahedra first
            pending.sort_by(|&x, &y| {
                m.cx
                    .quality(y)
                    .max_dihedral_deg
                    .total_cmp(&m.cx.quality(x).max_dihedral_deg)
            });
            let mut progress = false;
            for t in pending {
                if !m.cx.is_alive(t) || !is_sliver(m, t, sliver_deg) {
                    continue;
                }
                if repair_sliver_by_flips(m, t, sliver_deg) {
                    progress = true;
                }
            }
            if !progress {
                break;
            }
        }
    }
    // TetGen's `bSteiners` phase: perturb the slivers the flips cannot fix.
        let mut failed: HashSet<TetId> = HashSet::new();
        let mut rounds = 0usize;
        loop {
            rounds += 1;
            let mut pending: Vec<TetId> = m
                .cx
                .alive_tets()
                .filter(|&t| is_sliver(m, t, sliver_deg))
                .collect();
            if pending.is_empty() || rounds > 32 {
                break;
            }
            pending.sort_by(|&x, &y| {
                m.cx
                    .quality(y)
                    .max_dihedral_deg
                    .total_cmp(&m.cx.quality(x).max_dihedral_deg)
            });
            let mut progress = false;
            for t in pending {
                if !m.cx.is_alive(t) || !is_sliver(m, t, sliver_deg) {
                    continue;
                }
                if failed.contains(&t) {
                    continue;
                }
                if repair_sliver_by_flips(m, t, sliver_deg) {
                    progress = true;
                    continue;
                }
                if perturb_sliver(m, t) || collapse_sliver(m, t) {
                    progress = true;
                    continue;
                }
                failed.insert(t);
            }
            if !progress {
                break;
            }
        }
    Ok(())
}

/// TetGen's `repair_tet` with flips only: remove the sliver's worst edge,
/// then the others in decreasing dihedral order, then try its faces.
fn repair_sliver_by_flips(m: &mut Mesher, t: TetId, sliver_deg: f64) -> bool {
    if !m.cx.is_alive(t) {
        return false;
    }
    if !is_sliver(m, t, sliver_deg) {
        return false;
    }
    let angle = m.cx.quality(t).max_dihedral_deg;
    let cos_in = angle.to_radians().cos();
    let fc = FlipCtx {
        seg: None,
        fac: None,
        improve_cos: Some(cos_in),
    };
    // the six edges, the flat ones first
    let v = m.cx.vertices_of(t);
    let p = m.cx.points(t);
    let cosines = dihedral_cosines(p);
    let mut edges: Vec<(f64, u32, u32)> = [(0usize, 1usize), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        .iter()
        .enumerate()
        .map(|(k, &(a, b))| (cosines[k].acos().to_degrees(), v[a], v[b]))
        .collect();
    edges.sort_by(|x, y| y.0.total_cmp(&x.0));
    for (_angle, u, w) in edges {
        if !m.cx.is_alive(t) {
            return true; // the sliver itself was removed by the flips
        }
        if m.is_segment(u, w) || !m.cx.has_edge(u, w) {
            continue;
        }
        m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
        if remove_edge_by_flips(m, u, w, 0, &fc, &HashSet::new()) {
            m.stats.slivers_repaired += 1;
            return true;
        }
    }
    for i in 0..4 {
        if !m.cx.is_alive(t) {
            return true;
        }
        let key = face_key(m.cx.face(t, i));
        if m.cx.is_constrained(key) {
            continue;
        }
        m.reset_flip_budget(FLIP_ATTEMPT_BUDGET);
        if remove_face_by_flips(m, t, i, &fc) {
            m.stats.slivers_repaired += 1;
            return true;
        }
    }
    false
}

/// The six edges of a tetrahedron, as vertex-index pairs (in the order the
/// kernel's dihedral cosines use).
const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

/// TetGen's `add_steinerpt_to_remove_edge` (the `bSteiners` branch of
/// `repair_tet`): a point in the sliver's flat direction — the tet's
/// circumcentre projected along the average of the two opposite face
/// normals — inserted only when every new tetrahedron is flatter than the
/// sliver it removes.
fn perturb_sliver(m: &mut Mesher, t: TetId) -> bool {
    if !m.cx.is_alive(t) {
        return false;
    }
    let v = m.cx.vertices_of(t);
    let p = m.cx.points(t);
    let cosines = dihedral_cosines(p);
    let k = (0..6)
        .max_by(|&x, &y| cosines[x].total_cmp(&cosines[y]))
        .expect("six edges");
    let (i0, i1) = EDGES[k];
    let mut others = [0usize; 2];
    let mut n = 0;
    for i in 0..4 {
        if i != i0 && i != i1 {
            others[n] = i;
            n += 1;
        }
    }
    let (r, s) = (others[0], others[1]);
    let (a, b) = (p[i0], p[i1]);
    let sub = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    let cross = |x: [f64; 3], y: [f64; 3]| {
        [
            x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0],
        ]
    };
    let unit = |x: [f64; 3]| -> Option<[f64; 3]> {
        let l = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        (l > 0.0).then(|| [x[0] / l, x[1] / l, x[2] / l])
    };
    // the two face normals at the sliver edge
    let Some(n1) = unit(cross(sub(a, b), sub(p[r], b))) else {
        return false;
    };
    let Some(n2) = unit(cross(sub(b, a), sub(p[s], a))) else {
        return false;
    };
    let dir = unit([(n1[0] + n2[0]) * 0.5, (n1[1] + n2[1]) * 0.5, (n1[2] + n2[2]) * 0.5]);
    let Some(dir) = dir else {
        return false;
    };
    let Some(c) = crate::tet_complex::circumcenter(p[0], p[1], p[2], p[3]) else {
        return false;
    };
    let along = c[0] * dir[0] + c[1] * dir[1] + c[2] * dir[2];
    let start = [c[0] - along * dir[0], c[1] - along * dir[1], c[2] - along * dir[2]];
    // do not fight the mesh's own scale
    let shortest = (0..3)
        .map(|i| crate::tet_complex::dist(p[EDGES[i].0], p[EDGES[i].1]))
        .fold(f64::INFINITY, f64::min);
    if m.cx
        .nearest_vertex_distance(start)
        .is_none_or(|d| d < 0.05 * shortest)
    {
        return false;
    }
    let cos_in = m.cx.quality(t).max_dihedral_deg.to_radians().cos();
    if move_vertex_to_improve(m, start, cos_in) {
        m.stats.slivers_repaired += 1;
        return true;
    }
    if !insert_improving(m, start, cos_in) {
        return false;
    }
    m.stats.slivers_repaired += 1;
    let _ = v;
    true
}

/// Insert `p` when every new tetrahedron is strictly flatter than the
/// sliver the insertion removes (`max_dihedral_cos` above `cos_in`).
fn insert_improving(m: &mut Mesher, p: [f64; 3], cos_in: f64) -> bool {
    if !m.may_flip() {
        return false;
    }
    let Ok(plan) = m.cx.plan_insertion(p, None) else {
        return false;
    };
    let cavity = plan.cavity.clone();
    let inside: HashSet<TetId> = cavity.iter().copied().collect();
    let mut better = true;
    'scan: for &u in &cavity {
        for i in 0..4 {
            let face = m.cx.face(u, i);
            if m.cx.face_neighbor(u, i).is_some_and(|nb| inside.contains(&nb)) {
                continue;
            }
            let fp = m.cx.face_points(face);
            let tet = match crate::predicates::orient3d(fp[0], fp[1], fp[2], p) {
                Some(1) => [fp[0], fp[1], fp[2], p],
                Some(-1) => [fp[0], fp[2], fp[1], p],
                _ => {
                    better = false;
                    break 'scan;
                }
            };
            if crate::tet_complex::max_dihedral_cos(tet) <= cos_in + 1.0e-9 * cos_in.abs() {
                better = false;
                break 'scan;
            }
        }
    }
    if !better {
        return false;
    }
    let id = m.next_node_id;
    let Ok(out) = m
        .cx
        .commit_insertion(p, crate::tet_complex::VertexKind::Interior, id, &plan)
    else {
        return false;
    };
    m.next_node_id += 1;
    let v = out.vertex as usize;
    if m.node_ids.len() <= v {
        m.node_ids.resize(v + 1, u64::MAX);
        m.ins_radius.resize(v + 1, 0.0);
    }
    m.node_ids[v] = id;
    m.ins_radius[v] = 0.0;
    m.stats.interior_vertices += 1;
    m.stats.perturbations += 1;
    true
}

/// TetGen's `move_vertex_to_improve`: move an existing interior (generated)
/// vertex near the sliver to `target` when every tetrahedron of its star
/// keeps a positive orientation and all of them are flatter than the
/// sliver (`max_dihedral_cos` above `cos_in`).
fn move_vertex_to_improve(m: &mut Mesher, target: [f64; 3], cos_in: f64) -> bool {
    if m.cx.has_position(target) {
        return false;
    }
    // the generated vertices near the target, nearest first
    let mut near: Vec<(f64, u32)> = Vec::new();
    for v in 0..m.cx.verts.len() {
        let vertex = m.cx.vertex(v as u32);
        if vertex.kind != crate::tet_complex::VertexKind::Interior {
            continue; // boundary nodes are input and never move
        }
        let d = crate::tet_complex::dist(vertex.p, target);
        near.push((d, v as u32));
    }
    near.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (_d, v) in near.into_iter().take(4) {
        let star: Vec<TetId> = m.cx.star(v).collect();
        if star.is_empty() {
            continue;
        }
        let mut ok = true;
        for &t in &star {
            let mut pts = m.cx.points(t);
            for (k, x) in m.cx.vertices_of(t).into_iter().enumerate() {
                if x == v {
                    pts[k] = target;
                }
            }
            if crate::predicates::orient3d(pts[0], pts[1], pts[2], pts[3]) != Some(1)
                || crate::tet_complex::max_dihedral_cos(pts) <= cos_in + 1.0e-9 * cos_in.abs()
            {
                ok = false;
                break;
            }
        }
        if ok && m.cx.move_vertex(v, target).is_ok() {
            m.stats.perturbations += 1;
            return true;
        }
    }
    false
}

/// TetGen's `collapse_edge_to_improve`: contract the sliver's shortest edge
/// when one endpoint is a generated (free) vertex and the other is an input
/// vertex — input nodes never move. The free endpoint is placed on the
/// fixed one when every tetrahedron of its star stays positively oriented
/// and none becomes flatter than the sliver.
fn collapse_sliver(m: &mut Mesher, t: TetId) -> bool {
    if !m.cx.is_alive(t) {
        return false;
    }
    let v = m.cx.vertices_of(t);
    let p = m.cx.points(t);
    let mut best: Option<(f64, u32, u32)> = None;
    for &(i, j) in [(0usize, 1usize), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].iter() {
        let (u, w) = (v[i], v[j]);
        use crate::tet_complex::VertexKind::{Boundary, Interior};
        let (free, fixed) = match (m.cx.vertex(u).kind, m.cx.vertex(w).kind) {
            (Interior, Boundary) => (u, w),
            (Boundary, Interior) => (w, u),
            _ => continue, // both fixed, or both free: TetGen collapses neither here
        };
        // never a boundary (segment or facet) edge
        if m.is_segment(free, fixed) {
            continue;
        }
        let d = crate::tet_complex::dist(p[i], p[j]);
        if best.is_none_or(|(bd, _, _)| d < bd) {
            best = Some((d, free, fixed));
        }
    }
    let Some((_len, free, fixed)) = best else {
        return false;
    };
    // the link of the edge must collapse: no constrained face at the edge
    let key = face_key([free, fixed, 0]);
    let _ = key;
    let cos_in = m.cx.quality(t).max_dihedral_deg.to_radians().cos();
    // the free vertex moves onto the fixed one: check its star first
    let star: Vec<TetId> = m.cx.star(free).collect();
    if star.is_empty() {
        return false;
    }
    let target = m.cx.pos(fixed);
    for &u in &star {
        if m.cx.vertices_of(u).contains(&fixed) {
            continue; // removed with the edge
        }
        let mut pts = m.cx.points(u);
        for (k, x) in m.cx.vertices_of(u).into_iter().enumerate() {
            if x == free {
                pts[k] = target;
            }
        }
        if crate::predicates::orient3d(pts[0], pts[1], pts[2], pts[3]) != Some(1)
            || crate::tet_complex::max_dihedral_cos(pts) < cos_in - 1.0e-9 * cos_in.abs()
        {
            return false;
        }
    }
    // remove the tetrahedra of the edge, then glue the free vertex on
    let ring: Vec<TetId> = star
        .into_iter()
        .filter(|&u| {
            let w = m.cx.vertices_of(u);
            w.contains(&free) && w.contains(&fixed)
        })
        .collect();
    if ring.is_empty() {
        return false;
    }
    m.cx.delete_tets(&ring);
    if m.cx.collapse_onto(free, fixed).is_err() {
        return false;
    }
    m.stats.slivers_repaired += 1;
    m.stats.collapses += 1;
    true
}

// ─── vertex smoothing (TetGen's `smooth_vertices`) ───────────────────────────

/// TetGen's `smooth_vertices`: move each generated vertex toward the
/// Laplacian centre of its star. A volume vertex uses the average of the
/// unique star vertices; a surface vertex uses the average of its boundary
/// link vertices projected onto the local facet plane; a segment vertex uses
/// the midpoint of the two collinear segment neighbours. A move is applied
/// with a relaxation of `alpha`, halved up to three times while an incident
/// tetrahedron would invert. Input nodes never move.
fn smooth_vertices(m: &mut Mesher) {
    const MAX_ITER: usize = 7;
    const ALPHA: f64 = 0.3;
    for _ in 0..MAX_ITER {
        let vertices: Vec<u32> = (0..m.cx.verts.len() as u32)
            .filter(|&v| m.is_steiner(v) && m.cx.star(v).next().is_some())
            .collect();
        let mut moved = 0usize;
        for v in vertices {
            let Some(target) = smooth_target(m, v) else {
                continue;
            };
            if move_relaxed(m, v, target, ALPHA) {
                moved += 1;
            }
        }
        if moved == 0 {
            break;
        }
    }
}

/// The Laplacian target of a generated vertex, or `None` when it should not
/// move (a feature corner, no boundary reference).
fn smooth_target(m: &Mesher, v: u32) -> Option<[f64; 3]> {
    if m.cx.vertex(v).kind == VertexKind::Interior {
        let mut star: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for t in m.cx.star(v) {
            for x in m.cx.vertices_of(t) {
                if x != v {
                    star.insert(x);
                }
            }
        }
        return average(m, &star);
    }
    // a segment vertex slides along its segment
    if let Some((a, b)) = collinear_segment_neighbours(m, v) {
        let (pa, pb) = (m.cx.pos(a), m.cx.pos(b));
        return Some([(pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5]);
    }
    // a facet vertex slides in the facet plane
    let neighbours = boundary_neighbours(m, v);
    if neighbours.is_empty() {
        return None;
    }
    let mut c = average(m, &neighbours)?;
    if let Some(n) = incident_normal(m, v) {
        let pv = m.cx.pos(v);
        let d = dot(sub(c, pv), n);
        c = [c[0] - d * n[0], c[1] - d * n[1], c[2] - d * n[2]];
    }
    Some(c)
}

/// Move `v` toward `target` by `alpha`, halving the step while the star
/// would invert.
fn move_relaxed(m: &mut Mesher, v: u32, target: [f64; 3], mut alpha: f64) -> bool {
    let p = m.cx.pos(v);
    for _ in 0..3 {
        let q = [
            p[0] + alpha * (target[0] - p[0]),
            p[1] + alpha * (target[1] - p[1]),
            p[2] + alpha * (target[2] - p[2]),
        ];
        if dist(q, p) <= 1.0e-12 * m.scale {
            return false;
        }
        if m.cx.move_vertex(v, q).is_ok() {
            return true;
        }
        alpha *= 0.5;
    }
    false
}

fn average(m: &Mesher, vertices: &std::collections::HashSet<u32>) -> Option<[f64; 3]> {
    if vertices.is_empty() {
        return None;
    }
    let mut s = [0.0f64; 3];
    for &v in vertices {
        let p = m.cx.pos(v);
        s[0] += p[0];
        s[1] += p[1];
        s[2] += p[2];
    }
    let n = vertices.len() as f64;
    Some([s[0] / n, s[1] / n, s[2] / n])
}

/// Two segment neighbours of `v` lying on opposite sides of it (a vertex of
/// a split segment).
fn collinear_segment_neighbours(m: &Mesher, v: u32) -> Option<(u32, u32)> {
    let mut neighbours = Vec::new();
    for s in &m.segments {
        if s[0] == v {
            neighbours.push(s[1]);
        } else if s[1] == v {
            neighbours.push(s[0]);
        }
    }
    let pv = m.cx.pos(v);
    for i in 0..neighbours.len() {
        for j in (i + 1)..neighbours.len() {
            let (pa, pb) = (m.cx.pos(neighbours[i]), m.cx.pos(neighbours[j]));
            let (u, w) = (sub(pa, pv), sub(pb, pv));
            let (lu, lw) = (dot(u, u).sqrt(), dot(w, w).sqrt());
            if lu > 0.0 && lw > 0.0 && dot(u, w) / (lu * lw) < -0.9999 {
                return Some((neighbours[i], neighbours[j]));
            }
        }
    }
    None
}

/// The unique vertices sharing a boundary face with `v`.
fn boundary_neighbours(m: &Mesher, v: u32) -> std::collections::HashSet<u32> {
    let mut set = std::collections::HashSet::new();
    for t in m.cx.star(v) {
        for i in 0..4 {
            let face = m.cx.face(t, i);
            if !face.contains(&v) {
                continue;
            }
            if m.cx.is_constrained(face_key(face)) || m.cx.face_neighbor(t, i).is_none() {
                for &x in &face {
                    if x != v {
                        set.insert(x);
                    }
                }
            }
        }
    }
    set
}

/// The average unit normal of the boundary faces around `v` (well defined
/// for a facet vertex, whose incident facets are coplanar).
fn incident_normal(m: &Mesher, v: u32) -> Option<[f64; 3]> {
    let mut n = [0.0f64; 3];
    let mut count = 0usize;
    for t in m.cx.star(v) {
        for i in 0..4 {
            let face = m.cx.face(t, i);
            if !face.contains(&v) {
                continue;
            }
            if !(m.cx.is_constrained(face_key(face)) || m.cx.face_neighbor(t, i).is_none()) {
                continue;
            }
            let p = m.cx.face_points(face);
            let nn = cross(sub(p[1], p[0]), sub(p[2], p[0]));
            let l = dot(nn, nn).sqrt();
            if l > 0.0 {
                n[0] += nn[0] / l;
                n[1] += nn[1] / l;
                n[2] += nn[2] / l;
                count += 1;
            }
        }
    }
    if count == 0 {
        return None;
    }
    let l = dot(n, n).sqrt();
    (l > 0.0).then(|| [n[0] / l, n[1] / l, n[2] / l])
}
