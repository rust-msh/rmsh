//! Robust geometric predicates for the Delaunay machinery: adaptive
//! exact orientation, in-circumcircle and in-circumsphere signs over `f64`
//! coordinates.
//!
//! # Method
//!
//! Fast floating-point filters with exact fallbacks, after J. R. Shewchuk,
//! "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//! Predicates", *Discrete & Computational Geometry* 18(3):305-363, 1997 —
//! reimplemented from the published algorithms (error-free transformations
//! plus exact expansion sums); no source text is reused. Every approximate
//! sign is guarded by an error bound sized to cover ALL rounding sources
//! (input-difference rounding, squared-radius rounding, product and sum
//! roundings); when the guard cannot certify the sign, the determinant is
//! recomputed EXACTLY from error-free components whose mathematical total
//! equals the true determinant, and the sign of that exact expansion is
//! returned. Consequences:
//!
//! - a wrong sign is never returned (the filter is conservative);
//! - away from degeneracy the fast path certifies the plain determinant,
//!   so point sets that triangulated correctly keep their triangulation;
//! - exactly degenerate configurations (cocircular grids, collinear
//!   chains) resolve deterministically instead of by rounding noise.
//!
//! An exact zero means TRUE degeneracy (e.g. a point exactly on a
//! circumcircle). Callers own the tie rule.

/// `s = fl(a + b)` with the exact error `e`, so that `s + e == a + b`
/// exactly (Knuth's error-free transformation).
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    (s, err)
}

/// `p = fl(a * b)` with the exact error `e`, so that `p + e == a * b`
/// exactly (Dekker's product realized through the fused multiply-add,
/// which evaluates `a*b - p` with a single rounding).
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

/// Sign of the exact total of a bag of floats: the components are folded
/// into a non-overlapping expansion in ascending-magnitude order (the
/// grow-expansion order), whose total is exact, and the sign of the largest
/// surviving component is the sign of the total. Returns `-1`, `0`, or `1`.
fn exact_sum_sign(mut comps: Vec<f64>) -> i32 {
    comps.retain(|x| *x != 0.0);
    if comps.is_empty() {
        return 0;
    }
    comps.sort_by(|a, b| {
        let (ma, mb) = (a.abs(), b.abs());
        ma.partial_cmp(&mb).unwrap_or(std::cmp::Ordering::Equal)
    });
    // in-place ordered fold: comps[0..n] is always a non-overlapping
    // expansion ordered by increasing magnitude (each insertion is one
    // grow-expansion step)
    let mut n = 0usize;
    for j in 0..comps.len() {
        let mut q = comps[j];
        let mut i = 0;
        while i < n {
            let (s, e) = two_sum(q, comps[i]);
            comps[i] = e;
            q = s;
            i += 1;
        }
        if q != 0.0 {
            comps[n] = q;
            n += 1;
        }
    }
    for &x in comps[..n].iter().rev() {
        if x > 0.0 {
            return 1;
        }
        if x < 0.0 {
            return -1;
        }
    }
    0
}

/// Push the exact product `s * x` (s scalar, x expansion component) as two
/// error-free components, skipping exact zeros.
fn push_scaled(out: &mut Vec<f64>, s: f64, x: f64) {
    if s == 0.0 || x == 0.0 {
        return;
    }
    let (p, e) = two_product(s, x);
    if p != 0.0 {
        out.push(p);
    }
    if e != 0.0 {
        out.push(e);
    }
}

/// Push the exact products of a scalar times a component bag.
fn push_scaled_bag(out: &mut Vec<f64>, s: f64, bag: &[f64]) {
    for &x in bag {
        push_scaled(out, s, x);
    }
}

/// Exact squared radius `vx^2 + vy^2` of the pair-valued vector
/// `(hi + lo, hi' + lo')` as an exact component bag (every product
/// error-free, zeros skipped): `h^2 + 2h·l + l^2` per axis.
fn push_radius2(out: &mut Vec<f64>, hi_x: f64, lo_x: f64, hi_y: f64, lo_y: f64) {
    for (h, l) in [(hi_x, lo_x), (hi_y, lo_y)] {
        if h != 0.0 {
            let (p, e) = two_product(h, h);
            if p != 0.0 {
                out.push(p);
            }
            if e != 0.0 {
                out.push(e);
            }
        }
        if h != 0.0 && l != 0.0 {
            // 2*h is exact (power-of-two scaling)
            let two_h = 2.0 * h;
            let (p, e) = two_product(two_h, l);
            if p != 0.0 {
                out.push(p);
            }
            if e != 0.0 {
                out.push(e);
            }
        }
        if l != 0.0 {
            let (p, e) = two_product(l, l);
            if p != 0.0 {
                out.push(p);
            }
            if e != 0.0 {
                out.push(e);
            }
        }
    }
}

/// Sign of `(b - a) x (c - a)` — the orientation of the ordered triple:
/// `+1` counter-clockwise, `-1` clockwise, `0` exactly collinear. Adaptive
/// exact: the fast filter returns the plain determinant whenever it is
/// certified by the published `orient2d` bound; otherwise the 2x2
/// determinant is recomputed exactly.
pub(crate) fn orient2d_sign(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> i32 {
    let acx = a[0] - c[0];
    let acy = a[1] - c[1];
    let bcx = b[0] - c[0];
    let bcy = b[1] - c[1];
    let detleft = acx * bcy;
    let detright = acy * bcx;
    let det = detleft - detright;
    // the published orient2d filter bound: (3 + 16 eps) * eps
    let errbound = (3.0 + 16.0 * f64::EPSILON) * f64::EPSILON;
    let check = detleft.abs() + detright.abs();
    if det.abs() >= errbound * check || check == 0.0 {
        if det > 0.0 {
            return 1;
        }
        if det < 0.0 {
            return -1;
        }
        return 0;
    }
    // exact path: differences as exact two-component pairs, the four
    // products of each half-determinant error-free, the second half
    // negated (exact), the total summed exactly
    let (acx_hi, acx_lo) = two_sum(a[0], -c[0]);
    let (acy_hi, acy_lo) = two_sum(a[1], -c[1]);
    let (bcx_hi, bcx_lo) = two_sum(b[0], -c[0]);
    let (bcy_hi, bcy_lo) = two_sum(b[1], -c[1]);
    let mut comps: Vec<f64> = Vec::with_capacity(16);
    // det = (acx + acx')(bcy + bcy') - (acy + acy')(bcx + bcx')
    push_scaled_bag(&mut comps, acx_hi, &[bcy_hi, bcy_lo]);
    push_scaled_bag(&mut comps, acx_lo, &[bcy_hi, bcy_lo]);
    push_scaled_bag(&mut comps, -acy_hi, &[bcx_hi, bcx_lo]);
    push_scaled_bag(&mut comps, -acy_lo, &[bcx_hi, bcx_lo]);
    exact_sum_sign(comps)
}

/// Sign of the in-circumcircle predicate: `+1` when `p` lies strictly
/// inside the circumcircle of the counter-clockwise triangle `(a, b, c)`
/// (negative for a clockwise one), `0` when `p` is exactly on the circle.
/// Adaptive exact: the fast filter certifies the plain 3x3 determinant with
/// an error bound covering every rounding source; otherwise the determinant
/// is recomputed exactly from error-free components.
pub(crate) fn incircle_sign(a: [f64; 2], b: [f64; 2], c: [f64; 2], p: [f64; 2]) -> i32 {
    let adx = a[0] - p[0];
    let ady = a[1] - p[1];
    let bdx = b[0] - p[0];
    let bdy = b[1] - p[1];
    let cdx = c[0] - p[0];
    let cdy = c[1] - p[1];
    let ad2 = adx * adx + ady * ady;
    let bd2 = bdx * bdx + bdy * bdy;
    let cd2 = cdx * cdx + cdy * cdy;

    // det = adx·(bdy·cd2 - cdy·bd2) - ady·(bdx·cd2 - cdx·bd2)
    //     + ad2·(bdx·cdy - bdy·cdx)
    let det = adx * (bdy * cd2 - cdy * bd2) - ady * (bdx * cd2 - cdx * bd2)
        + ad2 * (bdx * cdy - bdy * cdx);

    // Conservative permanent: every rounding source is charged in units of
    // eps. Difference roundings contribute <= 2 eps each (c = 2 on the six
    // differences), squared-radius roundings <= 8 eps (c = 8 on the three
    // radii, their magnitudes bounded by |x|^2 + |y|^2), and the products
    // and additions of the plain evaluation <= 10 eps of the six leaf
    // products.
    let leaf = |w: f64, x: f64, y: f64| w.abs() * x.abs() * y.abs();
    let l1 = leaf(adx, bdy, cd2);
    let l2 = leaf(adx, cdy, bd2);
    let l3 = leaf(ady, bdx, cd2);
    let l4 = leaf(ady, cdx, bd2);
    let l5 = leaf(ad2, bdx, cdy);
    let l6 = leaf(ad2, bdy, cdx);
    let ad2m = adx.abs() * adx.abs() + ady.abs() * ady.abs();
    let bd2m = bdx.abs() * bdx.abs() + bdy.abs() * bdy.abs();
    let cd2m = cdx.abs() * cdx.abs() + cdy.abs() * cdy.abs();
    let mut permanent = 10.0 * (l1 + l2 + l3 + l4 + l5 + l6);
    // partial-derivative charges |d det/dq| * c_q * |q| for the six
    // differences (each line bounds one input's propagated error; inputs
    // appearing in two product groups are bounded by the sum of both)
    permanent += 2.0 * adx.abs() * (bdy.abs() * cd2 + cdy.abs() * bd2);
    permanent += 2.0 * ady.abs() * (bdx.abs() * cd2 + cdx.abs() * bd2);
    permanent += 2.0 * bdx.abs() * (ady.abs() * cd2 + ad2 * cdy.abs());
    permanent += 2.0 * bdy.abs() * (adx.abs() * cd2 + ad2 * cdx.abs());
    permanent += 2.0 * cdx.abs() * (ady.abs() * bd2 + ad2 * bdy.abs());
    permanent += 2.0 * cdy.abs() * (adx.abs() * bd2 + ad2 * bdx.abs());
    permanent += 8.0 * ad2 * (bdx.abs() * cdy.abs() + bdy.abs() * cdx.abs());
    permanent += 8.0 * bd2 * (adx.abs() * cdy.abs() + ady.abs() * cdx.abs());
    permanent += 8.0 * cd2 * (adx.abs() * bdy.abs() + ady.abs() * bdx.abs());
    // squared-radius magnitude allowances in the leaf-shaped terms
    permanent += 2.0 * adx.abs() * (bdy.abs() * cd2m + cdy.abs() * bd2m);
    permanent += 2.0 * ady.abs() * (bdx.abs() * cd2m + cdx.abs() * bd2m);
    permanent += 8.0 * ad2m * (bdx.abs() * cdy.abs() + bdy.abs() * cdx.abs());

    if det.abs() >= 2.0 * f64::EPSILON * permanent || permanent == 0.0 {
        if det > 0.0 {
            return 1;
        }
        if det < 0.0 {
            return -1;
        }
        return 0;
    }
    incircle_exact_sign(a, b, c, p)
}

/// Exact sign of the 3x3 incircle determinant: differences as exact
/// two-component pairs, squared radii as exact component bags, all products
/// error-free, the total summed exactly.
fn incircle_exact_sign(a: [f64; 2], b: [f64; 2], c: [f64; 2], p: [f64; 2]) -> i32 {
    let (adx, adxl) = two_sum(a[0], -p[0]);
    let (ady, adyl) = two_sum(a[1], -p[1]);
    let (bdx, bdxl) = two_sum(b[0], -p[0]);
    let (bdy, bdyl) = two_sum(b[1], -p[1]);
    let (cdx, cdxl) = two_sum(c[0], -p[0]);
    let (cdy, cdyl) = two_sum(c[1], -p[1]);

    let mut ad2e: Vec<f64> = Vec::with_capacity(12);
    push_radius2(&mut ad2e, adx, adxl, ady, adyl);
    let mut bd2e: Vec<f64> = Vec::with_capacity(12);
    push_radius2(&mut bd2e, bdx, bdxl, bdy, bdyl);
    let mut cd2e: Vec<f64> = Vec::with_capacity(12);
    push_radius2(&mut cd2e, cdx, cdxl, cdy, cdyl);

    let mut comps: Vec<f64> = Vec::with_capacity(128);
    // inner1 = bdy·cd2 - cdy·bd2 ; term1 = adx · inner1
    push_scaled_bag(&mut comps, bdy, &cd2e);
    push_scaled_bag(&mut comps, bdyl, &cd2e);
    push_scaled_bag(&mut comps, -cdy, &bd2e);
    push_scaled_bag(&mut comps, -cdyl, &bd2e);
    let inner1_len = comps.len();
    let mut term1: Vec<f64> = Vec::with_capacity(inner1_len * 4);
    for &x in &comps[..inner1_len] {
        push_scaled(&mut term1, adx, x);
        push_scaled(&mut term1, adxl, x);
    }
    // inner2 = bdx·cd2 - cdx·bd2 ; term2 = -ady · inner2
    let mut inner2: Vec<f64> = Vec::with_capacity(inner1_len);
    push_scaled_bag(&mut inner2, bdx, &cd2e);
    push_scaled_bag(&mut inner2, bdxl, &cd2e);
    push_scaled_bag(&mut inner2, -cdx, &bd2e);
    push_scaled_bag(&mut inner2, -cdxl, &bd2e);
    for &x in &inner2 {
        push_scaled(&mut term1, -ady, x);
        push_scaled(&mut term1, -adyl, x);
    }
    // inner3 = bdx·cdy - bdy·cdx (pair x pair: four error-free products per
    // side) ; term3 = ad2 (exact bag) · inner3
    let mut inner3: Vec<f64> = Vec::with_capacity(16);
    push_scaled(&mut inner3, bdx, cdy);
    push_scaled(&mut inner3, bdx, cdyl);
    push_scaled(&mut inner3, bdxl, cdy);
    push_scaled(&mut inner3, bdxl, cdyl);
    push_scaled(&mut inner3, -bdy, cdx);
    push_scaled(&mut inner3, -bdy, cdxl);
    push_scaled(&mut inner3, -bdyl, cdx);
    push_scaled(&mut inner3, -bdyl, cdxl);
    for &x in &inner3 {
        for &s in &ad2e {
            push_scaled(&mut term1, s, x);
        }
    }
    exact_sum_sign(term1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sgn(x: f64) -> i32 {
        if x > 0.0 {
            1
        } else if x < 0.0 {
            -1
        } else {
            0
        }
    }

    #[test]
    fn orient2d_matches_plain_determinant_away_from_degeneracy() {
        let cases: Vec<[[f64; 2]; 3]> = vec![
            [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
            [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0]],
            [[1.0, 2.0], [3.5, 4.25], [-2.0, 7.125]],
        ];
        for c in cases {
            let plain = (c[1][0] - c[0][0]) * (c[2][1] - c[0][1])
                - (c[1][1] - c[0][1]) * (c[2][0] - c[0][0]);
            assert_eq!(orient2d_sign(c[0], c[1], c[2]), sgn(plain));
        }
    }

    #[test]
    fn orient2d_exact_on_near_collinear_offset_points() {
        // large common offset destroys the plain determinant's low bits;
        // these points are exactly collinear (integer coordinates far from
        // the origin, differences exact), so the exact sign must be 0
        let a = [1e15, 1e15 + 1.0];
        let b = [1e15 + 1.0, 1e15 + 2.0];
        let c = [1e15 + 2.0, 1e15 + 3.0];
        assert_eq!(orient2d_sign(a, b, c), 0);
        // a true bend away from the line resolves with the correct sign
        // even though the plain determinant saturates to 0
        let d = [1e15 + 3.0, 1e15 + 5.0];
        assert_eq!(orient2d_sign(a, b, d), 1);
        assert_eq!(orient2d_sign(a, d, b), -1);
    }

    #[test]
    fn incircle_matches_plain_determinant_away_from_degeneracy() {
        let inside = [0.5, 0.5];
        let outside = [3.0, 3.0];
        let tri = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        assert_eq!(incircle_sign(tri[0], tri[1], tri[2], inside), 1);
        assert_eq!(incircle_sign(tri[0], tri[1], tri[2], outside), -1);
    }

    #[test]
    fn incircle_exact_on_unit_square_fourth_corner() {
        // the unit square is exactly cocircular: testing the fourth corner
        // against the diagonal triangles must read EXACTLY on-circle
        let a = [0.0, 0.0];
        let b = [1.0, 0.0];
        let c = [1.0, 1.0];
        let d = [0.0, 1.0];
        assert_eq!(incircle_sign(a, b, c, d), 0);
        assert_eq!(incircle_sign(b, c, d, a), 0);
        // the center is strictly inside; a far point strictly outside
        assert_eq!(incircle_sign(a, b, c, [0.5, 0.5]), 1);
        assert_eq!(incircle_sign(a, b, c, [2.0, 0.0]), -1);
    }

    #[test]
    fn incircle_exact_survives_large_offsets() {
        // cocircular square translated far from the origin by an exact
        // power-of-two-scale offset: the plain determinant loses the low
        // bits, the exact expansion still reports on-circle
        let off = 4503599627370496.0; // 2^52
        let a = [off, off];
        let b = [off + 1.0, off];
        let c = [off + 1.0, off + 1.0];
        let d = [off, off + 1.0];
        assert_eq!(incircle_sign(a, b, c, d), 0);
    }
}

// ─── 3-D predicates ────────────────────────────────────────────────────────────
//
// The same filter-then-exact discipline for the tetrahedral machinery
// (`crate::tet_complex`): the floating-point filter returns the plain
// determinant whenever its magnitude exceeds a bound covering EVERY rounding
// source (input differences, the lifted sums, the cofactor products, the final
// additions); otherwise the determinant is recomputed exactly over
// `crate::exact_int::Int`. An exact zero is TRUE degeneracy — exactly coplanar
// face grids, co-spherical box corners — which CAD-like inputs produce
// constantly and which the tetrahedral kernel relies on never being
// misreported. `None` means the exponent range of the call exceeded the exact
// integer's width (coordinates ~2^150 apart in scale within one predicate):
// callers treat it as a failure of the exact path, never as a sign.

use crate::exact_int::Int;

/// A double-double (`hi + lo`, about 106 significant bits): the second stage
/// of the filter. Points of a curved surface are co-spherical up to rounding,
/// so the first stage gives up on them constantly although their determinant
/// is far above this one's noise; only (near-)exact degeneracies are left to
/// the integers.
#[derive(Clone, Copy)]
struct Dd(f64, f64);

/// `p + e == a * b` exactly, by Dekker's splitting: unlike `mul_add` it is no
/// library call on targets without a fused multiply-add. Valid while neither
/// factor exceeds ~1e300 and the product does not underflow.
fn two_product_split(a: f64, b: f64) -> (f64, f64) {
    let split = |x: f64| {
        let c = 134_217_729.0 * x; // 2^27 + 1
        let hi = c - (c - x);
        (hi, x - hi)
    };
    let p = a * b;
    let ((ah, al), (bh, bl)) = (split(a), split(b));
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}

impl Dd {
    /// `a + b` of a dominant `a`, renormalized.
    fn quick(a: f64, b: f64) -> Dd {
        let s = a + b;
        Dd(s, b - (s - a))
    }

    fn add(self, o: Dd) -> Dd {
        let (s, e) = two_sum(self.0, o.0);
        Dd::quick(s, e + (self.1 + o.1))
    }

    fn sub(self, o: Dd) -> Dd {
        self.add(Dd(-o.0, -o.1))
    }

    fn mul(self, o: Dd) -> Dd {
        let (p, e) = two_product_split(self.0, o.0);
        Dd::quick(p, e + (self.0 * o.1 + self.1 * o.0))
    }

    fn det3(p: [Dd; 3], q: [Dd; 3], r: [Dd; 3]) -> Dd {
        let minor = |i: usize, j: usize| q[i].mul(r[j]).sub(q[j].mul(r[i]));
        p[0].mul(minor(1, 2))
            .sub(p[1].mul(minor(0, 2)))
            .add(p[2].mul(minor(0, 1)))
    }

    /// The sign, when the value is beyond `errbound`.
    fn certain_sign(self, errbound: f64) -> Option<i32> {
        (self.0.abs() > errbound).then_some(if self.0 > 0.0 { 1 } else { -1 })
    }
}

/// `2^-100`: a double-double operation loses at most `2^-103` of the
/// magnitudes it combines, whatever cancels.
const DD_EPS: f64 = 7.888_609_052_210_118e-31;

/// The second stage's range: products of the lowest relevant order stay far
/// from underflow and the split far from overflow.
const DD_RANGE: std::ops::RangeInclusive<f64> = 1.0e-40..=1.0e40;

/// `x = mantissa * 2^exponent` with an integer mantissa (`None` for zero).
fn decompose(x: f64) -> Option<(u64, i32)> {
    if x == 0.0 {
        return None;
    }
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1u64 << 52) - 1);
    if biased == 0 {
        Some((fraction, -1074))
    } else {
        Some((fraction | (1u64 << 52), biased - 1075))
    }
}

/// Convert exact `hi + lo` double pairs to integers on one shared power-of-two
/// scale, returning the largest significant bit count of the results.
fn to_exact(pairs: &[(f64, f64)], out: &mut [Int]) -> Option<u32> {
    let mut e_min = i32::MAX;
    for pair in pairs {
        for &v in &[pair.0, pair.1] {
            if let Some((_, e)) = decompose(v) {
                e_min = e_min.min(e);
            }
        }
    }
    if e_min == i32::MAX {
        out.fill(Int::ZERO);
        return Some(0);
    }
    let mut max_shift = 0u32;
    for (slot, pair) in out.iter_mut().zip(pairs) {
        let mut sum = Int::ZERO;
        for &v in &[pair.0, pair.1] {
            if let Some((mantissa, e)) = decompose(v) {
                let shift = (e - e_min) as u32;
                if shift >= crate::exact_int::INT_BITS {
                    return None;
                }
                max_shift = max_shift.max(shift);
                let magnitude = Int::from_shifted(mantissa, shift);
                sum = if v < 0.0 {
                    sum.sub(magnitude)
                } else {
                    sum.add(magnitude)
                };
            }
        }
        *slot = sum;
    }
    Some(53 + max_shift)
}

/// The largest magnitude; a comparison is cheaper than `f64::max`, which also
/// handles NaN.
#[inline(always)]
fn largest<const N: usize>(values: [f64; N]) -> f64 {
    let mut largest = 0.0;
    for v in values {
        let v = v.abs();
        largest = if v > largest { v } else { largest };
    }
    largest
}

/// Sign of `(b - a) . ((c - a) x (d - a))` — six times the signed volume of
/// `(a, b, c, d)`: `+1` when the tetrahedron is positively oriented (`d` is
/// on the negative side of the right-hand normal of the triangle `(a, b, c)`),
/// `-1` negatively oriented, `0` exactly coplanar. Equivalently
/// `orient3d(x, y, z, p) > 0` iff `p` lies strictly on the outer side of the
/// outward-oriented face `(x, y, z)` of a positively oriented tetrahedron.
#[inline]
pub(crate) fn orient3d(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> Option<i32> {
    let adx = a[0] - d[0];
    let ady = a[1] - d[1];
    let adz = a[2] - d[2];
    let bdx = b[0] - d[0];
    let bdy = b[1] - d[1];
    let bdz = b[2] - d[2];
    let cdx = c[0] - d[0];
    let cdy = c[1] - d[1];
    let cdz = c[2] - d[2];

    // (b - a) . ((c - a) x (d - a)), evaluated through the differences to `d`.
    let det = adx * (cdy * bdz - cdz * bdy)
        + ady * (cdz * bdx - cdx * bdz)
        + adz * (cdx * bdy - cdy * bdx);
    let x = largest([adx, ady, adz, bdx, bdy, bdz, cdx, cdy, cdz]);
    if x == 0.0 {
        return Some(0);
    }
    // 3 differences of degree 3: input roundings (9 x 2x^2 * eps x) plus the
    // evaluation roundings (6 products, 5 additions) stay below 40 eps x^3.
    if (1.0e-100..=1.0e100).contains(&x) {
        let errbound = 64.0 * f64::EPSILON * x * x * x;
        if det.abs() > errbound {
            return Some(if det > 0.0 { 1 } else { -1 });
        }
    }
    orient3d_exact(a, b, c, d, x)
}

/// [`orient3d`] when rounding may hide the sign; `x` is the largest difference.
#[cold]
#[inline(never)]
fn orient3d_exact(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3], x: f64) -> Option<i32> {
    // points of a plane across an axis, as on the sides of a box
    if (0..3).any(|k| a[k] == d[k] && b[k] == d[k] && c[k] == d[k]) {
        return Some(0);
    }
    let pairs = [
        two_sum(a[0], -d[0]),
        two_sum(a[1], -d[1]),
        two_sum(a[2], -d[2]),
        two_sum(b[0], -d[0]),
        two_sum(b[1], -d[1]),
        two_sum(b[2], -d[2]),
        two_sum(c[0], -d[0]),
        two_sum(c[1], -d[1]),
        two_sum(c[2], -d[2]),
    ];
    if DD_RANGE.contains(&x) {
        let row = |i: usize| [0, 1, 2].map(|k| Dd(pairs[3 * i + k].0, pairs[3 * i + k].1));
        // the terms sum to at most 6 x^3; `(b-a).((c-a)x(d-a))` = -det[a,b,c]
        let det = Dd::det3(row(0), row(1), row(2));
        if let Some(sign) = det.certain_sign(64.0 * DD_EPS * x * x * x) {
            return Some(-sign);
        }
    }
    let mut v = [Int::ZERO; 9];
    let bits = to_exact(&pairs, &mut v)?;
    if !Int::fits(bits, 3) {
        return None;
    }
    let det = v[0]
        .mul(v[7].mul(v[5]).sub(v[8].mul(v[4])))
        .add(v[1].mul(v[8].mul(v[3]).sub(v[6].mul(v[5]))))
        .add(v[2].mul(v[6].mul(v[4]).sub(v[7].mul(v[3]))));
    Some(det.signum())
}

/// The 3x3 determinant of the rows `x`, `y`, `z` over the exact integers.
fn det3(x: [Int; 3], y: [Int; 3], z: [Int; 3]) -> Int {
    x[0].mul(y[1].mul(z[2]).sub(y[2].mul(z[1])))
        .sub(x[1].mul(y[0].mul(z[2]).sub(y[2].mul(z[0]))))
        .add(x[2].mul(y[0].mul(z[1]).sub(y[1].mul(z[0]))))
}

/// `+1` iff `e` lies strictly inside the circumsphere of the positively
/// oriented tetrahedron `(a, b, c, d)`, `-1` strictly outside, `0` exactly on
/// it — the form the kernel uses (every stored tetrahedron is positively
/// oriented). The raw in-sphere determinant
/// `det[[a-e, |a-e|^2], [b-e, ...], [c-e, ...], [d-e, ...]]` is NEGATIVE
/// inside for a positive tetrahedron; this returns its negated sign. Use
/// [`in_circumsphere`] when the orientation is not known.
#[inline]
pub(crate) fn insphere(
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
    e: [f64; 3],
) -> Option<i32> {
    let diffs = |p: [f64; 3]| [p[0] - e[0], p[1] - e[1], p[2] - e[2]];
    let (da, db, dc, dd) = (diffs(a), diffs(b), diffs(c), diffs(d));
    let x = largest([
        da[0], da[1], da[2], db[0], db[1], db[2], dc[0], dc[1], dc[2], dd[0], dd[1], dd[2],
    ]);
    if x == 0.0 {
        return Some(0);
    }
    // the four determinants of three rows share their minors
    let minor = |p: [f64; 3], q: [f64; 3]| p[0] * q[1] - q[0] * p[1];
    let (ab, bc, cd) = (minor(da, db), minor(db, dc), minor(dc, dd));
    let (ac, ad, bd) = (minor(da, dc), minor(da, dd), minor(db, dd));
    let abc = da[2] * bc - db[2] * ac + dc[2] * ab;
    let abd = da[2] * bd - db[2] * ad + dd[2] * ab;
    let acd = da[2] * cd - dc[2] * ad + dd[2] * ac;
    let bcd = db[2] * cd - dc[2] * bd + dd[2] * bc;
    let lift = |p: [f64; 3]| p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    let det = (lift(db) * acd - lift(da) * bcd) + (lift(dd) * abc - lift(dc) * abd);
    // Cofactor expansion along the lifted column: a degree-5 form in the 12
    // differences. Input roundings (each difference carries a relative eps)
    // and evaluation roundings stay below 1300 eps x^5.
    if (1.0e-60..=1.0e60).contains(&x) && det.is_finite() {
        let errbound = 4096.0 * f64::EPSILON * x * x * x * x * x;
        if det.abs() > errbound {
            return Some(if det > 0.0 { -1 } else { 1 });
        }
    }
    insphere_exact(a, b, c, d, e, x)
}

/// [`insphere`] when rounding may hide the sign; `x` is the largest difference.
#[cold]
#[inline(never)]
fn insphere_exact(
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
    e: [f64; 3],
    x: f64,
) -> Option<i32> {
    let pairs = [
        two_sum(a[0], -e[0]),
        two_sum(a[1], -e[1]),
        two_sum(a[2], -e[2]),
        two_sum(b[0], -e[0]),
        two_sum(b[1], -e[1]),
        two_sum(b[2], -e[2]),
        two_sum(c[0], -e[0]),
        two_sum(c[1], -e[1]),
        two_sum(c[2], -e[2]),
        two_sum(d[0], -e[0]),
        two_sum(d[1], -e[1]),
        two_sum(d[2], -e[2]),
    ];
    if DD_RANGE.contains(&x) {
        let row = |i: usize| [0, 1, 2].map(|k| Dd(pairs[3 * i + k].0, pairs[3 * i + k].1));
        let (ra, rb, rc, rd) = (row(0), row(1), row(2), row(3));
        let lift = |r: [Dd; 3]| r[0].mul(r[0]).add(r[1].mul(r[1])).add(r[2].mul(r[2]));
        // the terms sum to at most 72 x^5
        let det = lift(rb)
            .mul(Dd::det3(ra, rc, rd))
            .sub(lift(ra).mul(Dd::det3(rb, rc, rd)))
            .add(lift(rd).mul(Dd::det3(ra, rb, rc)))
            .sub(lift(rc).mul(Dd::det3(ra, rb, rd)));
        if let Some(sign) = det.certain_sign(4096.0 * DD_EPS * x * x * x * x * x) {
            return Some(-sign);
        }
    }
    let mut v = [Int::ZERO; 12];
    let bits = to_exact(&pairs, &mut v)?;
    if !Int::fits(bits, 5) {
        return None;
    }
    let row = |i: usize| [v[3 * i], v[3 * i + 1], v[3 * i + 2]];
    let (ra, rb, rc, rd) = (row(0), row(1), row(2), row(3));
    let lift = |r: [Int; 3]| r[0].mul(r[0]).add(r[1].mul(r[1])).add(r[2].mul(r[2]));
    let det = lift(ra)
        .mul(det3(rb, rc, rd))
        .neg()
        .add(lift(rb).mul(det3(ra, rc, rd)))
        .sub(lift(rc).mul(det3(ra, rb, rd)))
        .add(lift(rd).mul(det3(ra, rb, rc)));
    Some(-det.signum())
}

/// `+1` iff `p` lies strictly inside the circumsphere of `(a, b, c, d)`,
/// `-1` strictly outside, `0` exactly on it — independent of the tet's
/// orientation (`0` for a degenerate tet, which has no circumsphere).
#[cfg(test)]
pub(crate) fn in_circumsphere(
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
    p: [f64; 3],
) -> Option<i32> {
    let o = orient3d(a, b, c, d)?;
    if o == 0 {
        return Some(0);
    }
    Some(insphere(a, b, c, d, p)? * o)
}

#[cfg(test)]
mod tests_3d {
    use super::*;

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 11
        }
        /// An integer in `[-n, n]`.
        fn sym(&mut self, n: u64) -> i64 {
            (self.next() % (2 * n + 1)) as i64 - n as i64
        }
    }

    #[test]
    fn orient3d_sign_convention() {
        let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert_eq!(orient3d(a, b, c, [0.0, 0.0, 1.0]), Some(1));
        assert_eq!(orient3d(a, b, c, [0.0, 0.0, -1.0]), Some(-1));
        assert_eq!(orient3d(a, b, c, [0.5, 0.5, 0.0]), Some(0));
        assert_eq!(orient3d(a, c, b, [0.0, 0.0, 1.0]), Some(-1));
    }

    #[test]
    fn insphere_reports_inside_for_the_unit_tetrahedron() {
        // The raw sign follows the orientation; `in_circumsphere` does not.
        let (a, b, c, d) = (
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        );
        let inside = [0.3, 0.3, 0.3];
        let outside = [2.0, 2.0, 2.0];
        assert_eq!(orient3d(a, b, c, d), Some(1));
        assert_eq!(insphere(a, b, c, d, inside), Some(1));
        assert_eq!(insphere(a, b, c, d, outside), Some(-1));
        assert_eq!(in_circumsphere(a, b, c, d, inside), Some(1));
        assert_eq!(in_circumsphere(a, b, c, d, outside), Some(-1));
        // a permutation with the opposite orientation
        assert_eq!(orient3d(a, c, b, d), Some(-1));
        assert_eq!(in_circumsphere(a, c, b, d, inside), Some(1));
        assert_eq!(in_circumsphere(a, c, b, d, outside), Some(-1));
    }

    #[test]
    fn exact_zero_on_co_spherical_and_coplanar_sets() {
        // Unit cube: every corner lies on the circumsphere of the tetrahedron
        // formed by four of the others.
        let corners = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let tet = [corners[0], corners[1], corners[2], corners[3]];
        for e in corners {
            assert_eq!(in_circumsphere(tet[0], tet[1], tet[2], tet[3], e), Some(0));
        }
        // the centre is strictly inside
        assert_eq!(
            in_circumsphere(tet[0], tet[1], tet[2], tet[3], [0.5, 0.5, 0.5]),
            Some(1)
        );
        // a planar grid: the face centre is exactly coplanar with its corners
        assert_eq!(
            orient3d(corners[0], corners[1], corners[4], [0.5, 0.5, 0.0]),
            Some(0)
        );
        // octahedron vertices: co-spherical in a non-axis-aligned way
        let (a, b, c, d, e) = (
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
        );
        assert_eq!(in_circumsphere(a, b, c, d, e), Some(0));
    }

    #[test]
    fn matches_exact_integer_arithmetic_on_a_fine_grid() {
        // Coordinates are small multiples of 2^-30, so every difference is
        // exact in `f64` and an i128 evaluation of the same determinant is the
        // exact reference.
        let mut rng = Lcg(0x3d3d_3d3d);
        let scale = |k: i64| k as f64 / 1073741824.0;
        for _ in 0..30_000 {
            let mut pts = [[0i64; 3]; 5];
            for p in &mut pts {
                for k in p.iter_mut() {
                    *k = rng.sym(4000);
                }
            }
            let f = pts.map(|p| p.map(scale));
            let (a, b, c, d, e) = (f[0], f[1], f[2], f[3], f[4]);

            let sub = |p: [i64; 3], q: [i64; 3]| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
            let (ba, ca, da) = (
                sub(pts[1], pts[0]),
                sub(pts[2], pts[0]),
                sub(pts[3], pts[0]),
            );
            let o = ba[0] * (ca[1] * da[2] - ca[2] * da[1])
                + ba[1] * (ca[2] * da[0] - ca[0] * da[2])
                + ba[2] * (ca[0] * da[1] - ca[1] * da[0]);
            let sign = |v: i128| v.signum() as i32;
            assert_eq!(orient3d(a, b, c, d), Some(sign(o as i128)));

            let lift = |p: [i64; 3]| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) as i128;
            let det3 = |x: [i64; 3], y: [i64; 3], z: [i64; 3]| {
                (x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0])
                    + x[2] * (y[0] * z[1] - y[1] * z[0])) as i128
            };
            let (ae, be, ce, de) = (
                sub(pts[0], pts[4]),
                sub(pts[1], pts[4]),
                sub(pts[2], pts[4]),
                sub(pts[3], pts[4]),
            );
            let s = -lift(ae) * det3(be, ce, de) + lift(be) * det3(ae, ce, de)
                - lift(ce) * det3(ae, be, de)
                + lift(de) * det3(ae, be, ce);
            let expected = -sign(s) * sign(o as i128);
            assert_eq!(in_circumsphere(a, b, c, d, e), Some(expected));
            // the kernel form on the positively oriented tetrahedron
            if o > 0 {
                assert_eq!(insphere(a, b, c, d, e), Some(-sign(s)));
            }
        }
    }

    #[test]
    fn second_stage_agrees_with_the_integers_near_degeneracy() {
        // Points on a sphere / in a plane up to rounding: the first stage
        // cannot decide them. Scaling by 2^150 leaves every sign unchanged
        // but is outside `DD_RANGE`, so it takes the integer path.
        let mut rng = Lcg(0x5eed_1234);
        let up = |p: [f64; 3]| p.map(|v| v * 2.0f64.powi(150));
        let mut decided = 0;
        for _ in 0..5_000 {
            let s = [(); 5].map(|_| {
                let p = [(); 3].map(|_| rng.sym(1_000_000) as f64 + 0.5);
                let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                p.map(|v| v / n + 0.1)
            });
            let r = insphere(s[0], s[1], s[2], s[3], s[4]);
            assert!(r.is_some());
            assert_eq!(
                r,
                insphere(up(s[0]), up(s[1]), up(s[2]), up(s[3]), up(s[4]))
            );
            let q = s.map(|p| [p[0], p[1], 0.3 * p[0] + 0.7 * p[1]]);
            let o = orient3d(q[0], q[1], q[2], q[3]);
            assert!(o.is_some());
            assert_eq!(o, orient3d(up(q[0]), up(q[1]), up(q[2]), up(q[3])));
            decided += i32::from(r != Some(0)) + i32::from(o != Some(0));
        }
        assert!(decided > 5_000, "the cases must not all be exact zeros");
    }

    #[test]
    fn large_common_offset_does_not_break_exactness() {
        // A unit-ish cell of side 1e-6 sitting at 1e9: the plain determinant
        // loses everything, the exact path keeps the coplanarity and the
        // co-sphericity.
        let o = [1.0e9, -2.0e9, 3.0e9];
        let h = 1.0e-6;
        let p = |i: i64, j: i64, k: i64| {
            [
                o[0] + i as f64 * h,
                o[1] + j as f64 * h,
                o[2] + k as f64 * h,
            ]
        };
        assert_eq!(
            orient3d(p(0, 0, 0), p(1, 0, 0), p(0, 1, 0), p(1, 1, 0)),
            Some(0)
        );
        assert_eq!(
            orient3d(p(0, 0, 0), p(1, 0, 0), p(0, 1, 0), p(0, 0, 1)),
            Some(1)
        );
        let tet = [p(0, 0, 0), p(1, 0, 0), p(0, 1, 0), p(0, 0, 1)];
        assert_eq!(
            in_circumsphere(tet[0], tet[1], tet[2], tet[3], p(1, 1, 1)),
            Some(0)
        );
        assert_eq!(
            in_circumsphere(tet[0], tet[1], tet[2], tet[3], p(5, 5, 0)),
            Some(-1)
        );
        // the exact path on a scale where the plain determinant is noise:
        // the centre is `h/2` from every corner
        assert_eq!(
            in_circumsphere(tet[0], tet[1], tet[2], tet[3], p(0, 0, 0)),
            Some(0)
        );
    }

    #[test]
    fn out_of_range_scales_report_none_instead_of_a_sign() {
        let tiny = [1.0e-300, 0.0, 0.0];
        // two points 2^1000 apart in one predicate cannot be scaled into the
        // exact integer: the predicate refuses rather than guessing
        let far = [1.0e200, 0.0, 0.0];
        let r = orient3d(tiny, [0.0, 1.0e-300, 0.0], [0.0, 0.0, 1.0e-300], far);
        assert_eq!(r, None);
    }
}
