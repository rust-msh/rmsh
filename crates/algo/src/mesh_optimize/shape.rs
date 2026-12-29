//! The angles and the radius-edge ratio of tetrahedra, a block at a time.
//!
//! These take most of the optimizer's time. The numbers of a block lie side by
//! side, one row for each coordinate, and the loops over them have no branches:
//! the compiler turns them into vector instructions. The results are the same as
//! for one tetrahedron at a time.

use super::{TetQuality, VOL_EPS};
use crate::vec3::{cross, dot, norm, sub};

/// The size of the blocks where there are many tetrahedra.
pub(super) const WIDTH: usize = 8;

/// A number for each tetrahedron of a block.
type Row<const N: usize> = [f64; N];

/// `f64::min` without its care for NaN, which costs time.
#[inline(always)]
fn smaller(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}

#[inline(always)]
fn column<const N: usize>(rows: &[Row<N>; 3], i: usize) -> [f64; 3] {
    [rows[0][i], rows[1][i], rows[2][i]]
}

fn rows<const N: usize>(points: [[f64; 3]; N]) -> [Row<N>; 3] {
    [0, 1, 2].map(|k| points.map(|p| p[k]))
}

/// Three corners of the tetrahedra of a block, with all that does not depend on
/// the fourth: the relocation search tries many positions of one corner.
pub(super) struct Base<const N: usize> {
    corners: [[Row<N>; 3]; 3],
    /// The unit normal, towards the fourth corner.
    normal: [Row<N>; 3],
    /// The square of the shortest side.
    shortest2: Row<N>,
}

/// What [`Base::with_apex`] finds. The rest is void without a positive volume.
struct Shapes<const N: usize> {
    /// Six times the volume.
    volume6: Row<N>,
    /// The cosine of the smallest dihedral angle.
    cos: Row<N>,
    /// The square of the radius-edge ratio.
    ratio2: Row<N>,
}

impl<const N: usize> Base<N> {
    /// A tetrahedron with such corners and its fourth has a positive volume.
    #[inline(always)]
    pub(super) fn new(triangles: [[[f64; 3]; 3]; N]) -> Self {
        let mut base = Self {
            corners: [0, 1, 2].map(|k| rows(triangles.map(|t| t[k]))),
            normal: [[0.0; N]; 3],
            shortest2: [0.0; N],
        };
        for i in 0..N {
            let [a, b, c] = [0, 1, 2].map(|k| column(&base.corners[k], i));
            let (ab, ac, bc) = (sub(b, a), sub(c, a), sub(c, b));
            let n = cross(ac, ab);
            let scale = 1.0 / norm(n);
            base.normal[0][i] = n[0] * scale;
            base.normal[1][i] = n[1] * scale;
            base.normal[2][i] = n[2] * scale;
            base.shortest2[i] = smaller(smaller(dot(ab, ab), dot(ac, ac)), dot(bc, bc));
        }
        base
    }

    #[inline]
    fn with_apex(&self, apex: &[Row<N>; 3]) -> Shapes<N> {
        let mut shapes = Shapes {
            volume6: [0.0; N],
            cos: [0.0; N],
            ratio2: [0.0; N],
        };
        for i in 0..N {
            let d = column(apex, i);
            let a = sub(column(&self.corners[0], i), d);
            let b = sub(column(&self.corners[1], i), d);
            let c = sub(column(&self.corners[2], i), d);
            // the other normals, inward too
            let (bc, ca, ab) = (cross(b, c), cross(c, a), cross(a, b));
            let volume6 = dot(a, bc);
            let (a2, b2, c2) = (dot(a, a), dot(b, b), dot(c, c));
            // (a tetrahedron with a volume has no flat face)
            let (p, q, r) = (1.0 / norm(bc), 1.0 / norm(ca), 1.0 / norm(ab));
            let n = column(&self.normal, i);
            let with_base = smaller(smaller(dot(n, bc) * p, dot(n, ca) * q), dot(n, ab) * r);
            let others = smaller(
                smaller(dot(bc, ca) * p * q, dot(ca, ab) * q * r),
                dot(ab, bc) * r * p,
            );
            // the circumcentre relative to `d`, times `2 volume6`
            let center = [
                a2 * bc[0] + b2 * ca[0] + c2 * ab[0],
                a2 * bc[1] + b2 * ca[1] + c2 * ab[1],
                a2 * bc[2] + b2 * ca[2] + c2 * ab[2],
            ];
            let shortest2 = smaller(smaller(self.shortest2[i], a2), smaller(b2, c2));
            shapes.volume6[i] = volume6;
            shapes.cos[i] = -smaller(with_base, others);
            shapes.ratio2[i] = dot(center, center) / (4.0 * volume6 * volume6 * shortest2);
        }
        shapes
    }
}

/// The largest cosine of a dihedral angle and the largest squared
/// radius-edge ratio of some tetrahedra. The `acos` and the root are taken once,
/// at the end.
pub(super) struct Extremes {
    pub(super) cos: f64,
    ratio2: f64,
}

impl Extremes {
    pub(super) const NONE: Self = Self {
        cos: f64::NEG_INFINITY,
        ratio2: f64::NEG_INFINITY,
    };

    /// Add the tetrahedra of `base` and `apex`; `None` when one has no volume.
    #[inline(always)]
    pub(super) fn add<const N: usize>(&mut self, base: &Base<N>, apex: [f64; 3]) -> Option<()> {
        let shapes = base.with_apex(&apex.map(|x| [x; N]));
        let least = shapes.volume6.into_iter().fold(f64::INFINITY, smaller);
        if least / 6.0 <= VOL_EPS {
            return None;
        }
        let larger = |a: f64, b: f64| if a > b { a } else { b };
        self.cos = shapes.cos.into_iter().fold(self.cos, larger);
        self.ratio2 = shapes.ratio2.into_iter().fold(self.ratio2, larger);
        Some(())
    }

    /// `(minimum dihedral, -maximum radius-edge ratio)`.
    pub(super) fn quality(&self) -> (f64, f64) {
        if self.cos == f64::NEG_INFINITY {
            return (f64::MAX, f64::MAX); // no tets
        }
        (
            self.cos.clamp(-1.0, 1.0).acos().to_degrees(),
            -self.ratio2.sqrt(),
        )
    }
}

/// `(minimum dihedral, -radius-edge ratio)`; `None` without a positive volume.
pub(super) fn quality(tet: [[f64; 3]; 4]) -> TetQuality {
    quality_above(tet, f64::INFINITY)
}

/// A cosine that no dihedral angle of `least` degrees or more exceeds, whatever
/// the rounding.
pub(super) fn cos_limit(least: f64) -> f64 {
    least.max(0.0).to_radians().cos() + 1e-9
}

/// The [`quality`], or `None` when a dihedral angle has a cosine above `limit`.
#[inline]
pub(super) fn quality_above([a, b, c, d]: [[f64; 3]; 4], limit: f64) -> TetQuality {
    // (most of the time is for what comes after the volume)
    if dot(sub(a, d), cross(sub(b, d), sub(c, d))) / 6.0 <= VOL_EPS {
        return None;
    }
    let mut shape = Extremes::NONE;
    shape.add(&Base::new([[a, b, c]]), d)?;
    (shape.cos <= limit).then(|| shape.quality())
}

/// The [`quality`] of `count` tetrahedra.
pub(super) fn qualities(
    count: usize,
    tet: impl Fn(usize) -> [[f64; 3]; 4],
    out: &mut [TetQuality],
) {
    for (block, out) in out[..count].chunks_mut(WIDTH).enumerate() {
        // the last one stands for those the block lacks
        let tets: [_; WIDTH] = std::array::from_fn(|i| tet((block * WIDTH + i).min(count - 1)));
        let base = Base::new(tets.map(|[a, b, c, _]| [a, b, c]));
        let shapes = base.with_apex(&rows(tets.map(|t| t[3])));
        for (i, out) in out.iter_mut().enumerate() {
            let (cos, ratio2) = (shapes.cos[i], shapes.ratio2[i]);
            let sound = shapes.volume6[i] / 6.0 > VOL_EPS;
            *out = sound.then(|| Extremes { cos, ratio2 }.quality());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tetrahedra_together_measure_the_same_as_alone() {
        const COUNT: usize = 5 * WIDTH + 3;
        let corner = |i: usize| ((i * 7919 + 13) * 104_729 % 1009) as f64 / 1009.0;
        let tet = |t: usize| [0, 1, 2, 3].map(|n| [0, 1, 2].map(|k| corner(12 * t + 3 * n + k)));
        let mut together = [None; COUNT];
        qualities(COUNT, tet, &mut together);
        let bits = |q: TetQuality| q.map(|(angle, ratio)| (angle.to_bits(), ratio.to_bits()));
        assert!(together.iter().any(Option::is_some) && together.iter().any(Option::is_none));
        for (t, together) in together.into_iter().enumerate() {
            assert_eq!(bits(together), bits(quality(tet(t))));
        }
    }
}
