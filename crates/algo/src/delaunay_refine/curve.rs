//! The Hilbert curve: positions along it put points in an order in which
//! neighbours are close in space.

const BITS: u32 = 13;

/// A Hilbert curve through a cube around a point set.
pub(super) struct Curve {
    lo: [f64; 3],
    scale: f64,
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
        }
    }

    /// The position of `p` on the curve (J. Skilling, "Programming the Hilbert
    /// curve", AIP Conf. Proc. 707, 2004).
    pub(super) fn position(&self, p: [f64; 3]) -> u64 {
        let mut x = [0, 1, 2].map(|k| ((p[k] - self.lo[k]) * self.scale) as u32);
        let mut q = 1 << (BITS - 1);
        while q > 1 {
            let low = q - 1;
            for i in 0..3 {
                if x[i] & q != 0 {
                    x[0] ^= low;
                } else {
                    let t = (x[0] ^ x[i]) & low;
                    x[0] ^= t;
                    x[i] ^= t;
                }
            }
            q >>= 1;
        }
        x[1] ^= x[0];
        x[2] ^= x[1];
        let mut t = 0;
        q = 1 << (BITS - 1);
        while q > 1 {
            if x[2] & q != 0 {
                t ^= q - 1;
            }
            q >>= 1;
        }
        let x = x.map(|x| x ^ t);
        (0..BITS).rev().fold(0, |code, b| {
            (0..3).fold(code, |code, i| code << 1 | u64::from(x[i] >> b & 1))
        })
    }
}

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
        };
        cells.sort_by_key(|&p| curve.position(p));
        for (i, step) in cells.windows(2).enumerate() {
            assert_eq!(curve.position(step[0]), i as u64);
            assert_eq!(dist(step[0], step[1]), 1.0);
        }
    }
}
