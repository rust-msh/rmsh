//! General edge removal: the ring of four to seven tetrahedra around an
//! interior edge is replaced by the best triangulation of its link polygon,
//! joined to both end points of the edge.
//!
//! The bistellar 3-2 flip is the case of a ring of three. Longer rings have
//! many triangulations; Klincsek's dynamic program finds the one whose worst
//! tetrahedron is best without listing them (J. R. Shewchuk, "Two Discrete
//! Optimization Algorithms for the Topological Improvement of Tetrahedral
//! Meshes", 2002). Rings beyond seven are left alone: they hardly ever admit
//! an improvement, and their cost grows with the cube of the length.

use super::{
    Incidence, QualityMetric, TetMesh, affected_quality, quality_tuple_better, signed_volume_tet,
    tet_edge_map,
};

/// The longest ring considered.
const MAX_RING: usize = 7;
/// The shortest one (a ring of three is the 3-2 flip).
const MIN_RING: usize = 4;
/// Sweeps of one pass; only the first visits every edge.
const MAX_SWEEPS: usize = 8;

/// What a pass did.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct EdgeRemovals {
    pub(crate) removals: usize,
    /// Tetrahedra gained: a ring of `n` becomes `2 (n - 2)`.
    pub(crate) tets_added: usize,
}

/// Remove every interior edge whose ring can be re-triangulated with a
/// strictly better worst tetrahedron. An edge is tried again only after the
/// tetrahedra at both of its end points have changed.
pub(crate) fn edge_removal_pass(tm: &mut TetMesh, metric: QualityMetric) -> EdgeRemovals {
    let mut out = EdgeRemovals::default();
    let mut touched = vec![true; tm.nodes.len()];
    for _ in 0..MAX_SWEEPS {
        let candidates: Vec<[u32; 2]> = tet_edge_map(tm)
            .into_iter()
            .filter(|(edge, ring)| {
                (MIN_RING..=MAX_RING).contains(&ring.len())
                    && edge.iter().all(|&n| touched[n as usize])
            })
            .map(|(edge, _)| edge)
            .collect();
        touched.fill(false);
        let mut incidence = Incidence::new(tm);
        let before = out.removals;
        for [u, v] in candidates {
            // the ring in the current mesh, which earlier removals changed
            let ring = incidence.tets_with(tm, &[u, v]);
            let Some(link) = closed_link(tm, &ring, u, v) else {
                continue;
            };
            let old: Vec<[u32; 4]> = ring.iter().map(|&t| tm.tets[t as usize].nodes).collect();
            let Some(old_quality) = affected_quality(tm, &old, metric) else {
                continue;
            };
            let Some(new) = best_replacement(tm, &link, u, v, metric, old_quality) else {
                continue;
            };
            incidence.remove(tm, &ring);
            for &tet in &new {
                incidence.push(tm, tet);
            }
            for n in link.into_iter().chain([u, v]) {
                touched[n as usize] = true;
            }
            out.removals += 1;
            out.tets_added += new.len() - ring.len();
        }
        if out.removals == before {
            break;
        }
    }
    if out.removals > 0 {
        tm.build_neighbors();
    }
    out
}

/// The link of the edge `[u, v]`, counter-clockwise seen from `u`. `None`
/// when it is not a single cycle of a supported length: the edge is on the
/// boundary, or its ring too long.
fn closed_link(tm: &TetMesh, ring: &[u32], u: u32, v: u32) -> Option<Vec<u32>> {
    if !(MIN_RING..=MAX_RING).contains(&ring.len()) {
        return None;
    }
    let mut steps: Vec<[u32; 2]> = Vec::with_capacity(ring.len());
    for &t in ring {
        let mut rest = tm.tets[t as usize]
            .nodes
            .into_iter()
            .filter(|&n| n != u && n != v);
        let (x, y) = (rest.next()?, rest.next()?);
        steps.push(if volume(tm, [u, v, x, y]) > 0.0 {
            [x, y]
        } else {
            [y, x]
        });
    }
    let mut link = vec![steps[0][0]];
    let mut at = steps[0][1];
    while at != link[0] {
        if link.len() == steps.len() {
            return None;
        }
        link.push(at);
        at = steps.iter().find(|s| s[0] == at)?[1];
    }
    (link.len() == steps.len()).then_some(link)
}

/// The two tetrahedra joining the link triangle `[a, b, c]` to the edge.
fn pair(a: u32, b: u32, c: u32, u: u32, v: u32) -> [[u32; 4]; 2] {
    [[b, a, c, u], [a, b, c, v]]
}

/// The tetrahedra of the best triangulation of `link`, when all of them are
/// positive and the worst is strictly better than `old`.
fn best_replacement(
    tm: &TetMesh,
    link: &[u32],
    u: u32,
    v: u32,
    metric: QualityMetric,
    old: (f64, f64),
) -> Option<Vec<[u32; 4]>> {
    let n = link.len();
    // the best triangulation of the sub-polygon i..=j: its worst quality and
    // the apex of the triangle on the side [i, j]
    let mut best = [[None::<((f64, f64), usize)>; MAX_RING]; MAX_RING];
    let sub = |best: &[[Option<((f64, f64), usize)>; MAX_RING]; MAX_RING], i: usize, j: usize| {
        if j == i + 1 {
            Some((f64::MAX, f64::MAX))
        } else {
            best[i][j].map(|(q, _)| q)
        }
    };
    for span in 2..n {
        for i in 0..n - span {
            let j = i + span;
            for k in i + 1..j {
                let (Some(left), Some(right)) = (sub(&best, i, k), sub(&best, k, j)) else {
                    continue;
                };
                // (`None` for a pair that is not positive)
                let Some(q) = affected_quality(tm, &pair(link[i], link[k], link[j], u, v), metric)
                else {
                    continue;
                };
                // a triangle worse than the ring rules its triangulation out
                if q.0 < old.0 - 1e-6 {
                    continue;
                }
                let worst = (q.0.min(left.0).min(right.0), q.1.min(left.1).min(right.1));
                if best[i][j].is_none_or(|(b, _)| quality_tuple_better(worst, b)) {
                    best[i][j] = Some((worst, k));
                }
            }
        }
    }
    let (quality, _) = best[0][n - 1]?;
    if !quality_tuple_better(quality, old) {
        return None;
    }
    let mut tets = Vec::with_capacity(2 * (n - 2));
    let mut open = vec![(0, n - 1)];
    while let Some((i, j)) = open.pop() {
        if j == i + 1 {
            continue;
        }
        let (_, k) = best[i][j]?;
        tets.extend(pair(link[i], link[k], link[j], u, v));
        open.push((k, j));
        open.push((i, k));
    }
    Some(tets)
}

fn volume(tm: &TetMesh, tet: [u32; 4]) -> f64 {
    let [a, b, c, d] = tet.map(|n| tm.nodes[n as usize]);
    signed_volume_tet(a, b, c, d)
}

#[cfg(test)]
mod tests {
    use super::super::tests::{assert_all_positive, build_tm, tm_min_dihedral};
    use super::*;

    /// A ring of `n` tetrahedra around a vertical edge at `x = off`, inside a
    /// regular polygon. Near a side of the polygon the ring has a flat
    /// tetrahedron; in the middle it is as good as it gets.
    fn ring(n: usize, off: f64, half: f64) -> TetMesh {
        let mut nodes = vec![(1u64, [off, 0.01, half]), (2, [off, 0.0, -half])];
        for k in 0..n {
            let a = std::f64::consts::TAU * (k as f64 + 0.5) / n as f64;
            nodes.push((3 + k as u64, [a.cos(), a.sin(), 0.02 * (k % 2) as f64]));
        }
        let tets: Vec<(u64, [u64; 4])> = (0..n as u64)
            .map(|k| (k + 1, [1, 2, 3 + k, 3 + (k + 1) % n as u64]))
            .collect();
        build_tm(&nodes, &tets)
    }

    fn total_volume(tm: &TetMesh) -> f64 {
        tm.tets.iter().map(|t| volume(tm, t.nodes).abs()).sum()
    }

    #[test]
    fn long_rings_are_retriangulated_when_that_improves_them() {
        for n in 4..=MAX_RING {
            let side = (std::f64::consts::PI / n as f64).cos();
            let mut tm = ring(n, 0.95 * side, 1.0);
            let (angle, volume) = (tm_min_dihedral(&tm), total_volume(&tm));
            let done = edge_removal_pass(&mut tm, QualityMetric::MinAngle);
            assert!(done.removals >= 1, "ring of {n}");
            assert_eq!(tm.tets.len(), n + done.tets_added);
            assert!(tm_min_dihedral(&tm) > angle, "ring of {n}");
            assert!((total_volume(&tm) - volume).abs() < 1e-12);
            assert_all_positive(&tm);
        }
    }

    #[test]
    fn good_long_and_open_rings_are_left_alone() {
        // nothing to gain around a central edge; a ring of eight is too long
        for (n, off) in [(5, 0.0), (6, 0.0), (8, 0.87)] {
            let mut tm = ring(n, off, 1.0);
            let done = edge_removal_pass(&mut tm, QualityMetric::MinAngle);
            assert_eq!(done, EdgeRemovals::default(), "ring of {n}");
        }
        // without one of its tetrahedra the edge is on the boundary
        let mut tm = ring(6, 0.8, 1.0);
        tm.tets.pop();
        tm.build_neighbors();
        let done = edge_removal_pass(&mut tm, QualityMetric::MinAngle);
        assert_eq!(done, EdgeRemovals::default());
    }
}
