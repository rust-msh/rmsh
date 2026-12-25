//! Boolean operations over springrep solids.

use crate::{Result, Solid};

/// The union of `a` and `b`.
pub fn union(a: &Solid, b: &Solid) -> Result<Solid> {
    Ok(springrep::boolean::union(a, b)?)
}

/// The difference `a - b`.
pub fn difference(a: &Solid, b: &Solid) -> Result<Solid> {
    Ok(springrep::boolean::difference(a, b)?)
}

/// The intersection of `a` and `b`.
pub fn intersection(a: &Solid, b: &Solid) -> Result<Solid> {
    Ok(springrep::boolean::intersection(a, b)?)
}
