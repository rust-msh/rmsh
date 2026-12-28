//! Interior points on a body-centred cubic lattice.
//!
//! The Delaunay tetrahedra of this lattice have dihedral angles of 60 and 90
//! degrees only, and no two of its points are closer than `sqrt(3)/2` cells.

use rayon::prelude::*;

use crate::predicates::orient2d_sign;

/// Side of the cubic cells for the element size 1: the edges of the lattice are
/// this long, and `sqrt(3)/2` times.
const CELL: f64 = 1.25;
/// Shift of a point off the lattice, in cells: lattice points are co-spherical
/// and coplanar in many ways, which the exact predicates pay for.
const JITTER: f64 = 1.0e-3;

/// The lattice points per unit of volume for the element size `h`.
pub(super) fn points_per_volume(h: f64) -> f64 {
    2.0 / (CELL * h).powi(3)
}

/// The points of the lattice for the element size `h` inside a closed surface, in groups to be inserted one after the other. The groups go from
/// coarse to fine, and the points of a group are at least two spacings of the
/// lattice so far apart from each other.
pub(super) fn interior_points(
    triangles: &[[[f64; 3]; 3]],
    lo: [f64; 3],
    h: f64,
) -> Vec<Vec<[f64; 3]>> {
    // In steps of half a cell the lattice points are the integer points with
    // three even or three odd coordinates. The origin is off the bounding box
    // so that the lines of the lattice miss the edges of a box.
    let cell = CELL * h;
    let step = 0.5 * cell;
    let origin = [0, 1, 2].map(|k| lo[k] - step * [0.3819, 0.2763, 0.4142][k]);
    let at = |k: usize, i: u32| origin[k] + step * f64::from(i);

    // where the lines parallel to x cross the surface
    let mut crossings: Vec<([u32; 2], f64)> = triangles
        .par_iter()
        .flat_map_iter(|tri| {
            let range = |k: usize| {
                let (lo, hi) = tri.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |r, p| {
                    (r.0.min(p[k]), r.1.max(p[k]))
                });
                let index = |x: f64| (x - origin[k]) / step;
                index(lo).ceil() as u32..=index(hi).floor() as u32
            };
            let (ys, zs) = (range(1), range(2));
            zs.flat_map(move |z| ys.clone().map(move |y| [z, y]))
                .filter(|[z, y]| z % 2 == y % 2)
                .filter_map(move |[z, y]| Some(([z, y], crossing(tri, [at(1, y), at(2, z)])?)))
        })
        .collect();
    crossings.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));

    // the points between the first and second crossing of a line, the third
    // and fourth, and so on
    let lines: Vec<&[([u32; 2], f64)]> = crossings.chunk_by(|a, b| a.0 == b.0).collect();
    let mut points: Vec<(u16, [f64; 3])> = lines
        .par_iter()
        .filter(|line| line.len() % 2 == 0)
        .flat_map_iter(|line| line.chunks_exact(2))
        .flat_map_iter(|pair| {
            let [z, y] = pair[0].0;
            let index = |x: f64| ((x - origin[0]) / step).ceil() as u32;
            let first = index(pair[0].1);
            (first + ((first % 2) ^ (y % 2))..index(pair[1].1))
                .step_by(2)
                .map(move |x| {
                    let i = [x, y, z];
                    let shift = jitter(i);
                    let p = [0, 1, 2].map(|k| at(k, i[k]) + JITTER * cell * shift[k]);
                    (group(i), p)
                })
        })
        .collect();
    points.par_sort_by_key(|p| p.0);
    points
        .chunk_by(|a, b| a.0 == b.0)
        .map(|group| group.iter().map(|p| p.1).collect())
        .collect()
}

/// Where the line parallel to x through `(y, z)` crosses the triangle.
fn crossing(tri: &[[f64; 3]; 3], q: [f64; 2]) -> Option<f64> {
    let [a, b, c] = tri.map(|p| [p[1], p[2]]);
    let side = orient2d_sign(a, b, q);
    if side == 0 || orient2d_sign(b, c, q) != side || orient2d_sign(c, a, q) != side {
        return None;
    }
    let area = |a: [f64; 2], b: [f64; 2]| {
        ((a[0] - q[0]) * (b[1] - q[1]) - (a[1] - q[1]) * (b[0] - q[0])).abs()
    };
    let w = [area(b, c), area(c, a), area(a, b)];
    let sum = w[0] + w[1] + w[2];
    (sum > 0.0).then(|| (w[0] * tri[0][0] + w[1] * tri[1][0] + w[2] * tri[2][0]) / sum)
}

/// The insertion group of a lattice point. The even points form a cubic
/// lattice, inserted by halving its spacing; the odd points come at the end.
/// In each of these steps the group is given by the parities on the grid of
/// the step and on the next coarser one, so that cavities hardly ever meet.
fn group(i: [u32; 3]) -> u16 {
    let parity = |i: [u32; 3], bit: u32| i.iter().fold(0, |g, &x| g << 1 | (x >> bit & 1) as u16);
    let level = (i[0] | i[1] | i[2]).trailing_zeros().min(30);
    let coarse_first = if i[0] % 2 == 1 { 31 } else { 30 - level as u16 };
    coarse_first * 64 + parity(i, level) * 8 + parity(i, level + 1)
}

/// Three numbers in `[-1, 1]` that look random.
fn jitter(i: [u32; 3]) -> [f64; 3] {
    let mut state = i.iter().fold(0x9e37_79b9_7f4a_7c15u64, |h, &x| {
        (h ^ u64::from(x))
            .wrapping_mul(0xbf58_476d_1ce4_e5b9)
            .rotate_left(29)
    });
    [0; 3].map(|_| {
        state = (state ^ state >> 31).wrapping_mul(0x94d0_49bb_1331_11eb);
        (state >> 32) as f64 / f64::from(u32::MAX) * 2.0 - 1.0
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::dist;

    #[test]
    fn the_lattice_fills_a_box_and_its_groups_are_sparse() {
        // the box [0, 2] x [0, 1] x [0, 1]
        let p = |i: usize| {
            [
                2.0 * (i & 1) as f64,
                (i >> 1 & 1) as f64,
                (i >> 2 & 1) as f64,
            ]
        };
        let quads = [
            [0, 1, 3, 2],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 3, 7, 6],
            [0, 2, 6, 4],
            [1, 3, 7, 5],
        ];
        let triangles: Vec<_> = quads
            .iter()
            .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]])
            .map(|t| t.map(p))
            .collect();
        let h = 0.1;
        let groups = interior_points(&triangles, [0.0; 3], h);
        let count: usize = groups.iter().map(Vec::len).sum();
        let expected = 2.0 * points_per_volume(h);
        assert!(
            (count as f64 / expected - 1.0).abs() < 0.1,
            "{count} of {expected}"
        );
        for group in &groups {
            for (i, a) in group.iter().enumerate() {
                assert!((0..3).all(|k| a[k] > -0.01 && a[k] < [2.01, 1.01, 1.01][k]));
                for b in &group[i + 1..] {
                    assert!(dist(*a, *b) > 1.99 * CELL * h);
                }
            }
        }
    }
}
