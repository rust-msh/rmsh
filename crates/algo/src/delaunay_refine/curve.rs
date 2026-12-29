//! The Hilbert curve: positions along it put points in an order in which
//! neighbours are close in space.

use std::sync::LazyLock;

const BITS: u32 = 13;

/// A Hilbert curve through a cube around a point set.
pub(super) struct Curve {
    lo: [f64; 3],
    scale: f64,
    steps: &'static [[Step; 8]],
}

impl Curve {
    /// `shift` in `[0, 1)` moves the curve relative to the points.
    pub(super) fn new(points: &[[f64; 3]], shift: [f64; 3]) -> Self {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let side = (0..3).fold(f64::MIN_POSITIVE, |s, k| s.max(hi[k] - lo[k]));
        Self {
            lo: [0, 1, 2].map(|k| lo[k] - shift[k] * side),
            scale: f64::from((1u32 << BITS) - 1) / (2.0 * side),
            steps: &STEPS,
        }
    }

    /// The position of `p` on the curve.
    pub(super) fn position(&self, p: [f64; 3]) -> u64 {
        let [x, y, z] = [0, 1, 2].map(|k| ((p[k] - self.lo[k]) * self.scale) as u32);
        let mut state = 0;
        (0..BITS).rev().fold(0, |code, b| {
            let octant = (x >> b & 1) << 2 | (y >> b & 1) << 1 | (z >> b & 1);
            let step = self.steps[state][octant as usize];
            state = usize::from(step.next);
            code << 3 | u64::from(step.place)
        })
    }
}

/// What an octant of a cube means for the curve: its place among the eight, and
/// the state of the curve inside it.
#[derive(Clone, Copy, Default)]
struct Step {
    place: u8,
    next: u8,
}

/// The steps from every state of the curve, which begins in the first. They
/// follow from the bitwise algorithm of J. Skilling, "Programming the Hilbert
/// curve", AIP Conf. Proc. 707, 2004.
static STEPS: LazyLock<Vec<[Step; 8]>> = LazyLock::new(|| {
    // A state is the axis and the reflection of each coordinate, and
    // whether the place is complemented.
    let mut states = vec![([(0, 0), (1, 0), (2, 0)], 0)];
    let mut steps = Vec::new();
    while let Some(&(axes, complement)) = states.get(steps.len()) {
        steps.push([0, 1, 2, 3, 4, 5, 6, 7].map(|octant: u8| {
            let bits = axes.map(|(axis, flip)| (octant >> (2 - axis) & 1) ^ flip);
            let mut inner = axes;
            for i in 0..3 {
                if bits[i] == 1 {
                    inner[0].1 ^= 1;
                } else {
                    inner.swap(0, i);
                }
            }
            let gray = [bits[0], bits[0] ^ bits[1], bits[0] ^ bits[1] ^ bits[2]];
            let place = gray.iter().fold(0, |p, bit| p << 1 | (bit ^ complement));
            let state = (inner, complement ^ gray[2]);
            let next = states.iter().position(|s| *s == state).unwrap_or_else(|| {
                states.push(state);
                states.len() - 1
            });
            Step {
                place,
                next: next as u8,
            }
        }));
    }
    steps
});

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::dist;

    /// The curve visits every cell of a grid once, from neighbour to neighbour.
    #[test]
    fn successive_cells_on_the_curve_share_a_face() {
        const N: usize = 16;
        let cells = (0..N * N * N).map(|i| [i % N, i / N % N, i / (N * N)].map(|x| x as f64));
        let mut cells: Vec<[f64; 3]> = cells.collect();
        // cells of the finest level, so that the grid is a cube of the curve
        let curve = Curve {
            lo: [0.0; 3],
            scale: 1.0,
            steps: &STEPS,
        };
        cells.sort_by_key(|&p| curve.position(p));
        for (i, step) in cells.windows(2).enumerate() {
            assert_eq!(curve.position(step[0]), i as u64);
            assert_eq!(dist(step[0], step[1]), 1.0);
        }
    }
}
