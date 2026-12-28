//! Exact intersection classification for boundary recovery.
//!
//! This is the role of TetGen's `tri_edge_test`: decide, without any
//! tolerance, how a segment meets a triangle (or another segment). The
//! classification is derived from exact predicates only — CAD-like inputs
//! (planar face grids, co-spherical box corners) hit the degenerate branches
//! constantly, so every zero is meaningful:
//!
//! * a segment whose endpoints lie strictly on opposite sides of the
//!   triangle's plane crosses that plane once; the line passes through the
//!   triangle's interior iff `orient3d(p, q, ·, ·)` has the same strict sign
//!   for the three edges, exactly one zero means the crossing lies in an
//!   edge's interior, two zeros mean it lies on the opposite vertex;
//! * an endpoint in the plane is the only possible contact;
//! * a coplanar segment is classified in the plane, after dropping the
//!   dominant axis of the normal, with the exact 2-D orientation.

use crate::predicates::{orient2d_sign, orient3d};

/// Where on a triangle a contact point lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Spot {
    /// Strictly inside the triangle.
    Face,
    /// In the interior of the edge `(tri[k], tri[(k + 1) % 3])`.
    Edge(usize),
    /// At vertex `k`.
    Vertex(usize),
}

/// Intersection of the closed segment `[p, q]` with a closed triangle.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum SegTri {
    /// No common point.
    Disjoint,
    /// Exactly one common point: it coincides with `p` when `at_p`, with `q`
    /// when `at_q` (both for a zero-length segment).
    Point { spot: Spot, at_p: bool, at_q: bool },
    /// The segment lies in the triangle's plane. `p_in` / `q_in` tell where
    /// the endpoints are (`None` outside the triangle); `events` are the
    /// boundary contacts strictly inside the segment, ordered from `p` to
    /// `q`, each with an approximate parameter (ordering only).
    Coplanar {
        p_in: Option<Spot>,
        q_in: Option<Spot>,
        events: Vec<(f64, Spot)>,
    },
}

/// Intersection of two closed segments.
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SegSeg {
    Disjoint,
    /// One common point; it is an endpoint of the first segment when
    /// `at_p` / `at_q`, of the second when `at_d` / `at_e`.
    Point {
        at_p: bool,
        at_q: bool,
        at_d: bool,
        at_e: bool,
    },
    /// A shared sub-segment of positive length.
    Overlap,
}

#[inline]
fn o3(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> Option<i32> {
    orient3d(a, b, c, d)
}

/// The coordinate axis to drop for in-plane tests of this triangle (the one
/// where the normal is largest, so the projection keeps it non-degenerate),
/// or `None` for a degenerate triangle.
fn plane_axis(tri: &[[f64; 3]; 3]) -> Option<usize> {
    let e0 = [
        tri[1][0] - tri[0][0],
        tri[1][1] - tri[0][1],
        tri[1][2] - tri[0][2],
    ];
    let e1 = [
        tri[2][0] - tri[0][0],
        tri[2][1] - tri[0][1],
        tri[2][2] - tri[0][2],
    ];
    let n = [
        e0[1] * e1[2] - e0[2] * e1[1],
        e0[2] * e1[0] - e0[0] * e1[2],
        e0[0] * e1[1] - e0[1] * e1[0],
    ];
    let mut axes = [0usize, 1, 2];
    axes.sort_by(|&x, &y| n[y].abs().total_cmp(&n[x].abs()));
    for axis in axes {
        let (a, b, c) = (proj(tri[0], axis), proj(tri[1], axis), proj(tri[2], axis));
        if orient2d_sign(a, b, c) != 0 {
            return Some(axis);
        }
    }
    None
}

#[inline]
fn proj(q: [f64; 3], axis: usize) -> [f64; 2] {
    match axis {
        0 => [q[1], q[2]],
        1 => [q[0], q[2]],
        _ => [q[0], q[1]],
    }
}

/// Position of a point known to lie in the triangle's plane.
pub(crate) fn spot_in_plane(x: [f64; 3], tri: [[f64; 3]; 3]) -> Option<Spot> {
    let axis = plane_axis(&tri)?;
    let (a, b, c, q) = (
        proj(tri[0], axis),
        proj(tri[1], axis),
        proj(tri[2], axis),
        proj(x, axis),
    );
    let s = orient2d_sign(a, b, c);
    let t = [
        orient2d_sign(a, b, q) * s,
        orient2d_sign(b, c, q) * s,
        orient2d_sign(c, a, q) * s,
    ];
    if t.iter().any(|&v| v < 0) {
        return None;
    }
    // edges: t[0] ↔ (a, b), t[1] ↔ (b, c), t[2] ↔ (c, a)
    match (t[0], t[1], t[2]) {
        (0, 0, _) => Some(Spot::Vertex(1)),
        (_, 0, 0) => Some(Spot::Vertex(2)),
        (0, _, 0) => Some(Spot::Vertex(0)),
        (0, _, _) => Some(Spot::Edge(0)),
        (_, 0, _) => Some(Spot::Edge(1)),
        (_, _, 0) => Some(Spot::Edge(2)),
        _ => Some(Spot::Face),
    }
}

/// Whether collinear point `x` lies strictly between `p` and `q` (exact
/// coordinate comparison along the widest axis).
fn strictly_between(p: [f64; 2], q: [f64; 2], x: [f64; 2]) -> bool {
    let c = if (q[0] - p[0]).abs() >= (q[1] - p[1]).abs() {
        0
    } else {
        1
    };
    let (lo, hi) = if p[c] <= q[c] {
        (p[c], q[c])
    } else {
        (q[c], p[c])
    };
    x[c] > lo && x[c] < hi
}

/// Whether point `x` lies between `p` and `q` (endpoints included).
#[cfg(test)]
fn between(p: [f64; 2], q: [f64; 2], x: [f64; 2]) -> bool {
    let c = if (q[0] - p[0]).abs() >= (q[1] - p[1]).abs() {
        0
    } else {
        1
    };
    let (lo, hi) = if p[c] <= q[c] {
        (p[c], q[c])
    } else {
        (q[c], p[c])
    };
    x[c] >= lo && x[c] <= hi
}

/// Approximate parameter of the in-plane point `x` on `p -> q` (ordering).
fn param2(p: [f64; 2], q: [f64; 2], x: [f64; 2]) -> f64 {
    let (dc, d) = if (q[0] - p[0]).abs() >= (q[1] - p[1]).abs() {
        (q[0] - p[0], x[0] - p[0])
    } else {
        (q[1] - p[1], x[1] - p[1])
    };
    if dc == 0.0 {
        0.0
    } else {
        (d / dc).clamp(0.0, 1.0)
    }
}

fn coplanar(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> Option<SegTri> {
    let axis = plane_axis(&tri)?;
    let (pp, qq) = (proj(p, axis), proj(q, axis));
    let t2 = [proj(tri[0], axis), proj(tri[1], axis), proj(tri[2], axis)];
    let mut events: Vec<(f64, Spot)> = Vec::new();
    for k in 0..3 {
        // a vertex of the triangle strictly inside the segment
        if orient2d_sign(pp, qq, t2[k]) == 0 && strictly_between(pp, qq, t2[k]) {
            events.push((param2(pp, qq, t2[k]), Spot::Vertex(k)));
        }
    }
    for j in 0..3 {
        let (u, v) = (t2[j], t2[(j + 1) % 3]);
        let (a, b) = (orient2d_sign(pp, qq, u), orient2d_sign(pp, qq, v));
        let (c, d) = (orient2d_sign(u, v, pp), orient2d_sign(u, v, qq));
        // proper crossing of the open edge and the open segment
        if a != 0 && b != 0 && a != b && c != 0 && d != 0 && c != d {
            // the crossing point, by the segment parameter along the edge line
            let (cv, dv) = (orient2d_value(u, v, pp), orient2d_value(u, v, qq));
            let t = if cv == dv { 0.5 } else { cv / (cv - dv) };
            events.push((
                if t.is_finite() {
                    t.clamp(0.0, 1.0)
                } else {
                    0.5
                },
                Spot::Edge(j),
            ));
        }
    }
    events.sort_by(|x, y| x.0.total_cmp(&y.0));
    Some(SegTri::Coplanar {
        p_in: spot_in_plane(p, tri),
        q_in: spot_in_plane(q, tri),
        events,
    })
}

/// Classify the intersection of the closed segment `[p, q]` with the closed
/// triangle. `None` when an exact predicate exceeds its arithmetic range.
pub(crate) fn segment_triangle(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> Option<SegTri> {
    let hp = o3(tri[0], tri[1], tri[2], p)?;
    let hq = o3(tri[0], tri[1], tri[2], q)?;
    Some(match (hp, hq) {
        (0, 0) => return coplanar(p, q, tri),
        (0, _) => match spot_in_plane(p, tri) {
            None => SegTri::Disjoint,
            Some(spot) => SegTri::Point {
                spot,
                at_p: true,
                at_q: false,
            },
        },
        (_, 0) => match spot_in_plane(q, tri) {
            None => SegTri::Disjoint,
            Some(spot) => SegTri::Point {
                spot,
                at_p: false,
                at_q: true,
            },
        },
        (s, t) if s == t => SegTri::Disjoint,
        _ => {
            // one crossing of the plane, strictly inside the segment
            let o = [
                o3(p, q, tri[1], tri[2])?,
                o3(p, q, tri[2], tri[0])?,
                o3(p, q, tri[0], tri[1])?,
            ];
            let nonzero: Vec<i32> = o.iter().copied().filter(|&x| x != 0).collect();
            let zeros = 3 - nonzero.len();
            let agree = nonzero.windows(2).all(|w| w[0] == w[1]);
            if zeros == 0 && agree {
                SegTri::Point {
                    spot: Spot::Face,
                    at_p: false,
                    at_q: false,
                }
            } else if zeros == 1 && agree {
                let k = o.iter().position(|&x| x == 0).unwrap();
                SegTri::Point {
                    spot: Spot::Edge((k + 1) % 3),
                    at_p: false,
                    at_q: false,
                }
            } else if zeros == 2 {
                let k = o.iter().position(|&x| x != 0).unwrap();
                SegTri::Point {
                    spot: Spot::Vertex(k),
                    at_p: false,
                    at_q: false,
                }
            } else {
                SegTri::Disjoint
            }
        }
    })
}

/// Whether the segment and the triangle share a point other than their
/// common vertices (by exact position). This is TetGen's rejection rule for
/// flips during recovery: a new face or edge must not touch the feature
/// being recovered, shared endpoints excepted.
pub(crate) fn proper_contact(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> Option<bool> {
    let shared = |x: [f64; 3]| tri.contains(&x);
    Some(match segment_triangle(p, q, tri)? {
        SegTri::Disjoint => false,
        SegTri::Point {
            spot: Spot::Vertex(_),
            at_p,
            at_q,
        } => !((at_p && shared(p)) || (at_q && shared(q))),
        SegTri::Point { .. } => true,
        SegTri::Coplanar { p_in, q_in, events } => {
            // an endpoint in the triangle counts only beyond a shared vertex
            let inside = |s: Option<Spot>, x: [f64; 3]| s.is_some_and(|_| !shared(x));
            inside(p_in, p) || inside(q_in, q) || !events.is_empty()
        }
    })
}

/// Classify the intersection of the closed segments `[p, q]` and `[d, e]`.
/// `None` when an exact predicate exceeds its arithmetic range.
#[cfg(test)]
pub(crate) fn segment_segment(
    p: [f64; 3],
    q: [f64; 3],
    d: [f64; 3],
    e: [f64; 3],
) -> Option<SegSeg> {
    use SegSeg::{Disjoint, Overlap, Point};
    if o3(p, q, d, e)? != 0 {
        // four points not in a plane: no common point
        return Some(Disjoint);
    }
    // Project along the dominant axis of the plane's normal, so that the
    // projection is one-to-one on that plane (all four points are coplanar).
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dir = sub(q, p);
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut n = cross(dir, sub(d, p));
    if n == [0.0, 0.0, 0.0] {
        n = cross(dir, sub(e, p));
    }
    let axis = if n == [0.0, 0.0, 0.0] {
        // collinear: keep the direction visible in the projection
        (0..3)
            .min_by(|&x, &y| dir[x].abs().total_cmp(&dir[y].abs()))
            .unwrap()
    } else {
        (0..3)
            .max_by(|&x, &y| n[x].abs().total_cmp(&n[y].abs()))
            .unwrap()
    };
    let (pp, qq, dd, ee) = (proj(p, axis), proj(q, axis), proj(d, axis), proj(e, axis));
    let on_pq = |x: [f64; 2]| orient2d_sign(pp, qq, x) == 0;
    if on_pq(dd) && on_pq(ee) {
        // collinear: compare the 1-D extents along the widest coordinate
        let c = if (qq[0] - pp[0]).abs() >= (qq[1] - pp[1]).abs() {
            0
        } else {
            1
        };
        let (a0, a1) = if pp[c] <= qq[c] {
            (pp[c], qq[c])
        } else {
            (qq[c], pp[c])
        };
        let (b0, b1) = if dd[c] <= ee[c] {
            (dd[c], ee[c])
        } else {
            (ee[c], dd[c])
        };
        let (lo, hi) = (a0.max(b0), a1.min(b1));
        if lo > hi {
            return Some(Disjoint);
        }
        if lo < hi {
            return Some(Overlap);
        }
        // a single touching point
        return Some(Point {
            at_p: lo == a0,
            at_q: lo == a1,
            at_d: lo == b0,
            at_e: lo == b1,
        });
    }
    let s = [
        orient2d_sign(pp, qq, dd),
        orient2d_sign(pp, qq, ee),
        orient2d_sign(dd, ee, pp),
        orient2d_sign(dd, ee, qq),
    ];
    // proper crossing: both pairs strictly separated
    if s[0] != 0 && s[1] != 0 && s[0] != s[1] && s[2] != 0 && s[3] != 0 && s[2] != s[3] {
        return Some(Point {
            at_p: false,
            at_q: false,
            at_d: false,
            at_e: false,
        });
    }
    // touching: an endpoint of one segment on the other one
    let touch =
        |x: [f64; 2], a: [f64; 2], b: [f64; 2]| orient2d_sign(a, b, x) == 0 && between(a, b, x);
    Some(Point {
        at_p: touch(pp, dd, ee),
        at_q: touch(qq, dd, ee),
        at_d: touch(dd, pp, qq),
        at_e: touch(ee, pp, qq),
    })
}

/// For a segment coplanar with the triangle: the edge whose line contains
/// the segment, if any (`None` for a degenerate triangle).
pub(crate) fn coplanar_edge_line(
    p: [f64; 3],
    q: [f64; 3],
    tri: [[f64; 3]; 3],
) -> Option<Option<usize>> {
    let axis = plane_axis(&tri)?;
    let (pp, qq) = (proj(p, axis), proj(q, axis));
    let t = [proj(tri[0], axis), proj(tri[1], axis), proj(tri[2], axis)];
    for k in 0..3 {
        let (a, b) = (t[k], t[(k + 1) % 3]);
        if orient2d_sign(a, b, pp) == 0 && orient2d_sign(a, b, qq) == 0 {
            return Some(Some(k));
        }
    }
    Some(None)
}

/// The floating-point twice-signed area of `(a, b, c)`.
fn orient2d_value(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// The floating-point signed volume (six times) of `(a, b, c, d)`.
pub(crate) fn orient3d_value(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let ad = [a[0] - d[0], a[1] - d[1], a[2] - d[2]];
    let bd = [b[0] - d[0], b[1] - d[1], b[2] - d[2]];
    let cd = [c[0] - d[0], c[1] - d[1], c[2] - d[2]];
    ad[0] * (cd[1] * bd[2] - cd[2] * bd[1])
        + ad[1] * (cd[2] * bd[0] - cd[0] * bd[2])
        + ad[2] * (cd[0] * bd[1] - cd[1] * bd[0])
}

/// Where the segment `[p, q]` crosses the plane of the triangle (the caller
/// has established exactly one transversal crossing); the parameter is in
/// `(0, 1)`.
pub(crate) fn plane_crossing(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> ([f64; 3], f64) {
    let hp = orient3d_value(tri[0], tri[1], tri[2], p);
    let hq = orient3d_value(tri[0], tri[1], tri[2], q);
    let t = if hp == hq { 0.5 } else { hp / (hp - hq) };
    let t = if t.is_finite() {
        t.clamp(0.0, 1.0)
    } else {
        0.5
    };
    (
        [
            p[0] + t * (q[0] - p[0]),
            p[1] + t * (q[1] - p[1]),
            p[2] + t * (q[2] - p[2]),
        ],
        t,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const TRI: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

    fn point(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> SegTri {
        match segment_triangle(p, q, tri).unwrap() {
            SegTri::Point { spot, .. } => SegTri::Point {
                spot,
                at_p: false,
                at_q: false,
            },
            other => other,
        }
    }

    #[test]
    fn transversal_crossings() {
        // through the interior
        assert_eq!(
            point([0.25, 0.25, -1.0], [0.25, 0.25, 1.0], TRI),
            SegTri::Point {
                spot: Spot::Face,
                at_p: false,
                at_q: false
            }
        );
        // exactly through the hypotenuse (edge 1)
        assert_eq!(
            point([0.5, 0.5, -1.0], [0.5, 0.5, 1.0], TRI).spot(),
            Some(Spot::Edge(1))
        );
        // exactly through the origin (vertex 0)
        assert_eq!(
            point([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], TRI).spot(),
            Some(Spot::Vertex(0))
        );
        // outside the triangle, same plane crossing
        assert_eq!(
            point([2.0, 2.0, -1.0], [2.0, 2.0, 1.0], TRI),
            SegTri::Disjoint
        );
        // both endpoints on the same side
        assert_eq!(
            point([0.25, 0.25, 0.1], [0.25, 0.25, 1.0], TRI),
            SegTri::Disjoint
        );
    }

    impl SegTri {
        fn spot(&self) -> Option<Spot> {
            match self {
                SegTri::Point { spot, .. } => Some(*spot),
                _ => None,
            }
        }
    }

    #[test]
    fn endpoint_in_the_plane() {
        // the start endpoint strictly inside, the end point above
        assert_eq!(
            segment_triangle([0.25, 0.25, 0.0], [0.25, 0.25, 1.0], TRI).unwrap(),
            SegTri::Point {
                spot: Spot::Face,
                at_p: true,
                at_q: false
            }
        );
        // the end point exactly on edge 0
        assert_eq!(
            segment_triangle([0.5, 0.5, 1.0], [0.5, 0.0, 0.0], TRI).unwrap(),
            SegTri::Point {
                spot: Spot::Edge(0),
                at_p: false,
                at_q: true
            }
        );
        // an endpoint in the plane but outside the triangle
        assert_eq!(
            segment_triangle([2.0, 2.0, 0.0], [2.0, 2.0, 1.0], TRI).unwrap(),
            SegTri::Disjoint
        );
    }

    fn cop(p: [f64; 3], q: [f64; 3]) -> SegTri {
        segment_triangle(p, q, TRI).unwrap()
    }

    #[test]
    fn coplanar_segments() {
        // running through the interior: enters through the vertical leg
        // (edge 2), leaves through the hypotenuse (edge 1)
        match cop([-0.5, 0.25, 0.0], [0.9, 0.25, 0.0]) {
            SegTri::Coplanar { p_in, q_in, events } => {
                assert_eq!(p_in, None);
                assert_eq!(q_in, None);
                assert_eq!(events.len(), 2);
                assert_eq!(events[0].1, Spot::Edge(2));
                assert_eq!(events[1].1, Spot::Edge(1));
                assert!((events[0].0 - 5.0 / 14.0).abs() < 1.0e-12);
                assert!(events[0].0 < events[1].0);
            }
            other => panic!("{other:?}"),
        }
        // exactly through the vertex (1, 0): reported once, as a vertex
        match cop([0.5, -0.5, 0.0], [1.5, 0.5, 0.0]) {
            SegTri::Coplanar { events, .. } => {
                assert_eq!(events.len(), 1);
                assert_eq!(events[0].1, Spot::Vertex(1));
            }
            other => panic!("{other:?}"),
        }
        // along the edge from vertex 0 toward vertex 2 and beyond
        match cop([0.0, 0.0, 0.0], [0.0, 2.0, 0.0]) {
            SegTri::Coplanar { p_in, q_in, events } => {
                assert_eq!(p_in, Some(Spot::Vertex(0)));
                assert_eq!(q_in, None);
                assert_eq!(events.len(), 1);
                assert_eq!(events[0].1, Spot::Vertex(2));
            }
            other => panic!("{other:?}"),
        }
        // a diagonal of the square lying in the plane, leaving the triangle
        // through the hypotenuse
        match cop([0.0, 0.0, 0.0], [1.0, 1.0, 0.0]) {
            SegTri::Coplanar { p_in, q_in, events } => {
                assert_eq!(p_in, Some(Spot::Vertex(0)));
                assert_eq!(q_in, None);
                assert_eq!(events.len(), 1);
                assert_eq!(events[0].1, Spot::Edge(1));
            }
            other => panic!("{other:?}"),
        }
        // an endpoint strictly inside, leaving through the hypotenuse
        match cop([0.25, 0.25, 0.0], [0.85, 0.2, 0.0]) {
            SegTri::Coplanar { p_in, q_in, events } => {
                assert_eq!(p_in, Some(Spot::Face));
                assert_eq!(q_in, None);
                assert_eq!(events.len(), 1);
                assert_eq!(events[0].1, Spot::Edge(1));
            }
            other => panic!("{other:?}"),
        }
        // a segment entirely inside the triangle
        match cop([0.2, 0.2, 0.0], [0.3, 0.4, 0.0]) {
            SegTri::Coplanar { p_in, q_in, events } => {
                assert_eq!(p_in, Some(Spot::Face));
                assert_eq!(q_in, Some(Spot::Face));
                assert!(events.is_empty());
            }
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn contact_beyond_shared_vertices() {
        // the segment ab is an edge of the triangle: only shared vertices
        assert!(!proper_contact([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], TRI).unwrap());
        // touching at a shared vertex only
        assert!(!proper_contact([1.0, 0.0, 0.0], [2.0, -1.0, 0.5], TRI).unwrap());
        // the same start, running into the face's plane and interior
        assert!(proper_contact([0.0, 0.0, 0.0], [0.25, 0.25, 0.0], TRI).unwrap());
        // crossing the interior
        assert!(proper_contact([0.25, 0.25, -1.0], [0.25, 0.25, 1.0], TRI).unwrap());
        // an endpoint on an edge's interior
        assert!(proper_contact([0.5, 0.0, 0.0], [0.5, -1.0, 1.0], TRI).unwrap());
        // disjoint
        assert!(!proper_contact([2.0, 0.0, 0.0], [2.0, 1.0, 0.0], TRI).unwrap());
    }

    #[test]
    fn segment_pairs() {
        use SegSeg::{Disjoint, Overlap, Point};
        let touch = |at_p: bool, at_q: bool, at_d: bool, at_e: bool| Point {
            at_p,
            at_q,
            at_d,
            at_e,
        };
        // crossing diagonals of the unit square (coplanar)
        assert_eq!(
            segment_segment(
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0]
            )
            .unwrap(),
            touch(false, false, false, false)
        );
        // sharing an endpoint
        assert_eq!(
            segment_segment(
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0]
            )
            .unwrap(),
            touch(true, false, true, false)
        );
        // the endpoint of one on the other
        assert_eq!(
            segment_segment(
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [0.5, 1.0, 0.0]
            )
            .unwrap(),
            Point {
                at_p: false,
                at_q: false,
                at_d: true,
                at_e: false
            }
        );
        // collinear overlap
        assert_eq!(
            segment_segment(
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [2.0, 0.0, 0.0]
            )
            .unwrap(),
            Overlap
        );
        // skew segments in 3-D
        assert_eq!(
            segment_segment(
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.5, -1.0, 1.0],
                [0.5, 1.0, 1.0]
            )
            .unwrap(),
            Disjoint
        );
    }
}
