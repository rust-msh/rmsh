//! Fixed-width signed integer for the exact fallback of the 3-D predicates.
//!
//! [`crate::predicates`] filters every orientation / in-sphere sign in
//! floating point and falls back to this type when the filter cannot
//! certify the sign — which CAD-like inputs (exactly coplanar face grids,
//! co-spherical box corners) trigger constantly. The fallback multiplies
//! coordinate differences of up to ~150 significant bits; a 1024-bit
//! two's-complement integer holds every product such a call can produce
//! with room to spare, so the exact path allocates nothing.
//!
//! Callers bound the exponent range of a call *before* converting
//! ([`Int::fits`]); a conversion that would exceed the width is reported
//! as `None` by the predicate, never silently truncated.

use std::ops::Not;

/// Limb count: 16 x 64 = 1024 bits.
pub(crate) const LIMBS: usize = 16;

/// Usable magnitude of the signed range (the sign bit is not available).
pub(crate) const INT_BITS: u32 = 1023;

/// A 1024-bit signed integer in two's complement, little-endian limbs.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub(crate) struct Int([u64; LIMBS]);

impl Int {
    pub(crate) const ZERO: Int = Int([0; LIMBS]);

    /// Whether a product of `degree` values of at most `bits` significant
    /// bits each (plus a handful of signed additions) is representable.
    pub(crate) const fn fits(bits: u32, degree: u32) -> bool {
        bits == 0 || degree * bits + 16 <= INT_BITS
    }

    #[cfg(test)]
    pub(crate) fn from_i128(v: i128) -> Self {
        let mut limbs = [0u64; LIMBS];
        limbs[0] = v as u64;
        limbs[1] = (v >> 64) as u64;
        if v < 0 {
            for limb in &mut limbs[2..] {
                *limb = u64::MAX;
            }
        }
        Int(limbs)
    }

    /// `mantissa * 2^shift` (mantissa positive, shift below 64 * LIMBS).
    pub(crate) fn from_shifted(mantissa: u64, shift: u32) -> Self {
        let mut limbs = [0u64; LIMBS];
        let limb = (shift / 64) as usize;
        let bit = shift % 64;
        let value = (mantissa as u128) << bit;
        limbs[limb] = value as u64;
        if limb + 1 < LIMBS {
            limbs[limb + 1] = (value >> 64) as u64;
        }
        Int(limbs)
    }

    #[inline]
    pub(crate) fn is_zero(&self) -> bool {
        self.0 == [0u64; LIMBS]
    }

    #[inline]
    pub(crate) fn is_negative(&self) -> bool {
        self.0[LIMBS - 1] >> 63 == 1
    }

    /// `-1`, `0` or `1`.
    #[inline]
    pub(crate) fn signum(&self) -> i32 {
        if self.is_zero() {
            0
        } else if self.is_negative() {
            -1
        } else {
            1
        }
    }

    #[inline]
    pub(crate) fn neg(self) -> Self {
        let mut limbs = self.0;
        for limb in limbs.iter_mut() {
            *limb = limb.not();
        }
        Self(limbs).add(Int::ONE)
    }

    #[inline]
    pub(crate) fn add(self, other: Self) -> Self {
        let mut limbs = [0u64; LIMBS];
        let mut carry = 0u64;
        for i in 0..LIMBS {
            let (s, c1) = self.0[i].overflowing_add(other.0[i]);
            let (s, c2) = s.overflowing_add(carry);
            limbs[i] = s;
            carry = (c1 as u64) | (c2 as u64);
        }
        Int(limbs)
    }

    #[inline]
    pub(crate) fn sub(self, other: Self) -> Self {
        self.add(other.neg())
    }

    /// Schoolbook product of the magnitudes, re-signed. Exact whenever the
    /// callers respected [`Int::fits`].
    pub(crate) fn mul(self, other: Self) -> Self {
        let negative = self.is_negative() != other.is_negative();
        let a = if self.is_negative() {
            self.neg().0
        } else {
            self.0
        };
        let b = if other.is_negative() {
            other.neg().0
        } else {
            other.0
        };
        let la = significant(&a);
        let lb = significant(&b);
        let mut out = [0u64; LIMBS];
        for i in 0..la {
            if a[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..lb {
                if i + j >= LIMBS {
                    break;
                }
                let cur = out[i + j] as u128 + a[i] as u128 * b[j] as u128 + carry;
                out[i + j] = cur as u64;
                carry = cur >> 64;
            }
            if i + lb < LIMBS {
                out[i + lb] = carry as u64;
            }
        }
        let magnitude = Int(out);
        if negative { magnitude.neg() } else { magnitude }
    }

    /// The value as `i128` when it fits (tests and debug assertions).
    #[cfg(test)]
    pub(crate) fn to_i128(&self) -> Option<i128> {
        let magnitude = if self.is_negative() {
            self.neg()
        } else {
            *self
        };
        if significant(&magnitude.0[2..]) != 0 {
            return None;
        }
        let low = (magnitude.0[0] as u128) | ((magnitude.0[1] as u128) << 64);
        if low > i128::MAX as u128 {
            return None;
        }
        let v = low as i128;
        Some(if self.is_negative() { -v } else { v })
    }
}

impl Int {
    const ONE: Int = {
        let mut limbs = [0u64; LIMBS];
        limbs[0] = 1;
        Int(limbs)
    };
}

/// Number of limbs up to the highest non-zero one.
#[inline]
fn significant(limbs: &[u64]) -> usize {
    for (i, limb) in limbs.iter().enumerate().rev() {
        if *limb != 0 {
            return i + 1;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic small LCG so the tests never depend on a seed source.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 11
        }
        fn small(&mut self) -> i128 {
            (self.next() % 200_001) as i128 - 100_000
        }
    }

    fn int(v: i128) -> Int {
        Int::from_i128(v)
    }

    #[test]
    fn add_sub_match_i128() {
        let mut rng = Lcg(0x5eed_1234);
        for _ in 0..20_000 {
            let a = rng.small();
            let b = rng.small();
            assert_eq!(int(a).add(int(b)).to_i128(), Some(a + b));
            assert_eq!(int(a).sub(int(b)).to_i128(), Some(a - b));
            assert_eq!(int(a).neg().to_i128(), Some(-a));
        }
    }

    #[test]
    fn mul_matches_i128() {
        let mut rng = Lcg(0xabcdef01);
        for _ in 0..20_000 {
            let a = rng.small();
            let b = rng.small();
            let got = int(a).mul(int(b)).to_i128();
            assert_eq!(got, Some(a * b), "{a} * {b}");
        }
    }

    #[test]
    fn from_shifted_places_the_mantissa_across_limbs() {
        // 3 * 2^70 = 3 << 70 crosses the first limb boundary.
        assert_eq!(Int::from_shifted(3, 70).to_i128(), Some(3 << 70));
        assert_eq!(
            Int::from_shifted((1 << 53) - 1, 0).to_i128(),
            Some((1i128 << 53) - 1)
        );
        assert_eq!(Int::from_shifted(5, 63).to_i128(), Some(5 << 63));
        assert!(Int::from_shifted(1, 1000).is_negative() == false);
        assert!(Int::ZERO.is_zero());
        assert_eq!(Int::ZERO.signum(), 0);
        assert_eq!(int(-7).signum(), -1);
        assert_eq!(int(9).signum(), 1);
    }

    #[test]
    fn wide_products_keep_all_bits() {
        // (2^300 + 1) * (2^300 - 1) = 2^600 - 1: the product spans 10 limbs.
        let big = Int::from_shifted(1, 300);
        let a = big.add(int(1));
        let b = big.sub(int(1));
        let product = a.mul(b);
        let expected = Int::from_shifted(1, 600).sub(int(1));
        assert_eq!(product, expected);
        assert!(Int::fits(300, 2));
        assert!(!Int::fits(300, 4));
    }
}
