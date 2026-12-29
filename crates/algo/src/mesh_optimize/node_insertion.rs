//! Node insertion: the tetrahedra around an interior edge of a bad tetrahedron
//! make room for a new node, with some of their neighbours if need be.
//!
//! Flips and relocation cannot repair a flat tetrahedron whose nodes all lie on
//! the boundary, along two surface triangles: these nodes stay, and so do the
//! triangles. A node below them does.

use super::shape::quality;
use super::{Incidence, QualityMetric, TetMesh, best_position, tet_edges};
use crate::vec3::dist;
use rayon::prelude::*;

/// The least gain worth a node, in degrees.
const MIN_GAIN_DEG: f64 = 1.0;

/// Insert a node for every tetrahedron with a dihedral angle below `limit`
/// degrees where that raises the smallest angle around, and no edge gets shorter
/// than `min_size`. One after the other, the worst first, and at most `max_nodes`.
/// Returns their number.
pub(super) fn node_insertion_pass(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    limit: f64,
    min_size: f64,
    max_nodes: usize,
) -> usize {
    let mut bad: Vec<(f64, [u32; 4])> = (tm.tets.par_iter().zip(&incidence.quality))
        .filter_map(|(tet, quality)| Some((quality.map_or(0.0, |q| q.0), tet.nodes)))
        .filter(|&(angle, _)| angle < limit)
        .collect();
    bad.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut next_id = tm.node_ids.iter().max().map_or(1, |id| id + 1);
    let mut count = 0;
    for (_, nodes) in bad {
        if count == max_nodes {
            break;
        }
        // an earlier insertion may have replaced it
        if incidence.tets_with(tm, &nodes).is_empty() {
            continue;
        }
        let plans = tet_edges(nodes).map(|edge| plan(tm, incidence, edge, limit, min_size));
        let best = (plans.into_iter().flatten()).reduce(|a, b| if b.gain > a.gain { b } else { a });
        let Some(Plan { cavity, new, p, .. }) = best else {
            continue;
        };
        tm.nodes.push(p);
        tm.node_ids.push(next_id);
        next_id += 1;
        incidence.add_node();
        incidence.remove(tm, &cavity);
        for tet in new {
            incidence.push(tm, tet);
        }
        count += 1;
    }
    count
}

struct Plan {
    /// The tetrahedra to replace, in ascending order.
    cavity: Vec<u32>,
    /// Those around the new node, which has the next free index.
    new: Vec<[u32; 4]>,
    /// Where the new node goes.
    p: [f64; 3],
    /// What the smallest angle gains, in degrees.
    gain: f64,
}

/// A node in place of the edge `[a, b]`; `None` when it gains too little, or the
/// edge is on the boundary. The cavity grows across the face with the smallest
/// angle until all are at least `limit`.
fn plan(
    tm: &TetMesh,
    incidence: &Incidence,
    [a, b]: [u32; 2],
    limit: f64,
    min_size: f64,
) -> Option<Plan> {
    const MAX_GROWTH: usize = 8;
    let mut cavity = incidence.tets_with(tm, &[a, b]);
    let at = |n: u32| tm.nodes[n as usize];
    let node = tm.nodes.len() as u32;
    let mut new = around(tm, &cavity, node);
    if new.iter().any(|tet| tet.contains(&a) && tet.contains(&b)) {
        return None; // the edge is on the boundary
    }
    // In the middle of the edge no tetrahedron is inverted, but there is no room
    // when one is flat. There is more towards the centre, which may not see all.
    let middle = [0, 1, 2].map(|k| 0.5 * (at(a)[k] + at(b)[k]));
    let around_node = || new.iter().flatten().filter(|&&n| n != node);
    let sum = around_node().fold([0.0; 3], |s, &n| [0, 1, 2].map(|k| s[k] + at(n)[k]));
    let centre = sum.map(|x| x / around_node().count() as f64);
    let worst_angle = |p| {
        let angles = new
            .iter()
            .map(|&tet| quality(points(tm, tet, p)).map_or(-1.0, |q| q.0));
        angles.fold(f64::INFINITY, f64::min)
    };
    let starts = [0.0, 0.125, 0.25, 0.5, 1.0]
        .map(|w| [0, 1, 2].map(|k| middle[k] + w * (centre[k] - middle[k])));
    let mut p = middle;
    let mut start_angle = f64::NEG_INFINITY;
    for start in starts {
        let angle = worst_angle(start);
        if angle > start_angle {
            (p, start_angle) = (start, angle);
        }
    }
    let mut best: Option<Plan> = None;
    for _ in 0..=MAX_GROWTH {
        let mut angle = 0.0;
        for _ in 0..8 {
            let star: Vec<([[f64; 3]; 4], usize)> = (new.iter())
                .filter_map(|&tet| Some((points(tm, tet, p), position(tet, node)?)))
                .collect();
            let (q, quality) = best_position(&star, QualityMetric::MinAngle)?;
            let settled = quality.0 < angle + 0.1;
            (p, angle) = (q, quality.0);
            if settled {
                break;
            }
        }
        let gain = angle - incidence.quality_of(&cavity)?.0;
        let is_free = |&n: &u32| n == node || dist(p, at(n)) >= min_size;
        if gain >= MIN_GAIN_DEG.max(best.as_ref().map_or(0.0, |plan| plan.gain))
            && new.iter().flatten().all(is_free)
        {
            best = Some(Plan {
                cavity: cavity.clone(),
                new: new.clone(),
                p,
                gain,
            });
        }
        if angle >= limit {
            break;
        }
        let angle_of = |&tet: &[u32; 4]| quality(points(tm, tet, p)).map_or(0.0, |q| q.0);
        let Some(worst) = (new.iter()).min_by(|x, y| angle_of(x).total_cmp(&angle_of(y))) else {
            break;
        };
        let face: Vec<u32> = worst.iter().copied().filter(|&n| n != node).collect();
        let beyond = incidence.tets_with(tm, &face);
        let Some(&next) = beyond.iter().find(|t| !cavity.contains(t)) else {
            break; // a boundary face
        };
        let inside = tm.tets[next as usize].nodes;
        cavity.push(next);
        cavity.sort_unstable();
        new = around(tm, &cavity, node);
        // the node has to see all faces, and no other node may get lost
        if new.iter().any(|&tet| quality(points(tm, tet, p)).is_none())
            || !inside.iter().all(|n| new.iter().flatten().any(|m| m == n))
        {
            break;
        }
    }
    best
}

/// The tetrahedra that join `node` to the outer faces of `cavity`.
fn around(tm: &TetMesh, cavity: &[u32], node: u32) -> Vec<[u32; 4]> {
    let mut faces: Vec<([u32; 3], [u32; 4])> = (cavity.iter())
        .flat_map(|&t| {
            [0, 1, 2, 3].map(|i| {
                let mut key = tm.face_nodes(t as usize, i);
                key.sort_unstable();
                let mut tet = tm.tets[t as usize].nodes;
                tet[i] = node;
                (key, tet)
            })
        })
        .collect();
    faces.sort_unstable();
    (faces.chunk_by(|x, y| x.0 == y.0))
        .filter(|same| same.len() == 1)
        .map(|same| same[0].1)
        .collect()
}

/// The corners of `tet`, one of which is the new node at `p`.
fn points(tm: &TetMesh, tet: [u32; 4], p: [f64; 3]) -> [[f64; 3]; 4] {
    tet.map(|n| tm.nodes.get(n as usize).copied().unwrap_or(p))
}

fn position(tet: [u32; 4], node: u32) -> Option<usize> {
    tet.iter().position(|&n| n == node)
}

#[cfg(test)]
mod tests {
    use super::super::tests::{assert_all_positive, build_tm, tm_min_dihedral};
    use super::*;

    /// Two almost coplanar triangles with the edge 2-3, a flat tetrahedron along
    /// them, and two more around its other edge 1-4.
    fn sliver() -> TetMesh {
        let nodes = [
            (1, [-1.0, 0.0, -0.05]),
            (2, [0.0, -0.8, 0.0]),
            (3, [0.0, 0.8, 0.0]),
            (4, [1.0, 0.0, -0.05]),
            (5, [0.0, 0.0, -1.2]),
        ];
        let mut tm = build_tm(
            &nodes,
            &[(1, [1, 4, 2, 3]), (2, [1, 4, 3, 5]), (3, [1, 4, 5, 2])],
        );
        super::super::normalize_orientations(&mut tm).expect("sound tetrahedra");
        tm
    }

    fn insert(tm: &mut TetMesh, limit: f64, min_size: f64, max_nodes: usize) -> usize {
        let incidence = &mut Incidence::new(tm, QualityMetric::MinAngle);
        let count = node_insertion_pass(tm, incidence, limit, min_size, max_nodes);
        // what it kept up to date is what a new one finds
        let fresh = Incidence::new(tm, QualityMetric::MinAngle);
        assert_eq!(incidence.quality, fresh.quality);
        assert_eq!(incidence.boundary, fresh.boundary);
        for n in 0..tm.nodes.len() as u32 {
            let sorted = |incidence: &Incidence| {
                let mut tets = incidence.tets_of(n).to_vec();
                tets.sort_unstable();
                tets
            };
            assert_eq!(sorted(incidence), sorted(&fresh));
        }
        count
    }

    #[test]
    fn a_node_replaces_a_flat_tetrahedron_on_the_boundary() {
        let mut tm = sliver();
        let volume = |tm: &TetMesh| -> f64 {
            let of = |tet: [u32; 4]| {
                let [a, b, c, d] = tm.points(tet);
                super::super::signed_volume_tet(a, b, c, d)
            };
            tm.tets.iter().map(|t| of(t.nodes)).sum()
        };
        let (angle, before) = (tm_min_dihedral(&tm), volume(&tm));
        assert!(angle < 10.0);
        assert_eq!(insert(&mut tm, 25.0, 0.0, 9), 1);
        assert_eq!((tm.nodes.len(), tm.node_ids[5]), (6, 6));
        assert_all_positive(&tm);
        assert!(tm_min_dihedral(&tm) > angle + MIN_GAIN_DEG);
        assert!((volume(&tm) - before).abs() < 1e-12);
    }

    #[test]
    fn nodes_are_only_inserted_where_they_are_needed_and_fit() {
        // no angle is below the limit; the node would be too close to others;
        // there may be no more nodes
        for (limit, min_size, max_nodes) in [(1.0, 0.0, 9), (25.0, 2.0, 9), (25.0, 0.0, 0)] {
            let mut tm = sliver();
            assert_eq!(insert(&mut tm, limit, min_size, max_nodes), 0);
            assert_eq!((tm.nodes.len(), tm.tets.len()), (5, 3));
        }
        // all edges of a single tetrahedron are on the boundary
        let nodes = [
            (1, [0.0; 3]),
            (2, [1.0, 0.0, 0.0]),
            (3, [0.0, 1.0, 0.0]),
            (4, [0.3, 0.3, 0.05]),
        ];
        let mut tm = build_tm(&nodes, &[(1, [1, 2, 3, 4])]);
        assert_eq!(insert(&mut tm, 25.0, 0.0, 9), 0);
    }
}
