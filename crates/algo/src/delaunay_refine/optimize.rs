//! Mesh improvement after TetGen's `improve_mesh` and `repair_tet`.
//!
//! A sliver is a tetrahedron with a dihedral angle of 172 degrees or more
//! (TetGen's flat-tet criterion). Each one is repaired by flips that
//! strictly reduce its largest dihedral angle — TetGen's
//! `flip_edge_to_improve` / `flip_face_to_improve` with the
//! `remove_large_angle` constraint — first at link level one, then two and
//! three (`opt_max_flip_level`), a level only being retried when the one
//! below it made progress. Nothing else here moves or adds vertices: a flip
//! that does not improve is refused, so the pass can never trade one sliver
//! for another.

use std::collections::HashSet;

use super::recover::{remove_edge_by_flips, remove_face_by_flips, FlipCtx, FLIP_ATTEMPT_BUDGET};
use super::{Mesher, RefineParams};
use crate::tet_complex::{dihedral_cosines, face_key, TetId};

/// Tetrahedra with a dihedral angle at least this large are flat
/// (TetGen's sliver criterion: `max(165 - 5, 172)` degrees).
const SLIVER_ANGLE_DEG: f64 = 172.0;
/// The flip link levels the optimizer tries (`-O#`, default 3).
const MAX_FLIP_LEVEL: usize = 3;

pub(crate) fn optimize(m: &mut Mesher, params: &RefineParams) -> Result<(), String> {
    let sliver_deg = params.max_dihedral_deg.max(SLIVER_ANGLE_DEG);
    for level in 1..=MAX_FLIP_LEVEL {
        m.link_level = level;
        loop {
            let mut pending: Vec<TetId> = m
                .cx
                .alive_tets()
                .filter(|&t| m.cx.quality(t).max_dihedral_deg > sliver_deg)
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
                if !m.cx.is_alive(t) || m.cx.quality(t).max_dihedral_deg <= sliver_deg {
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
    let mut perturbations = 0usize;
    loop {
        let mut pending: Vec<TetId> = m
            .cx
            .alive_tets()
            .filter(|&t| m.cx.quality(t).max_dihedral_deg > sliver_deg)
            .collect();
        if pending.is_empty() || perturbations >= 200 {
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
            if !m.cx.is_alive(t) || m.cx.quality(t).max_dihedral_deg <= sliver_deg {
                continue;
            }
            if repair_sliver_by_flips(m, t, sliver_deg) {
                progress = true;
                continue;
            }
            if perturb_sliver(m, t) {
                perturbations += 1;
                progress = true;
            }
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
    let angle = m.cx.quality(t).max_dihedral_deg;
    if angle <= sliver_deg {
        return false;
    }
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
