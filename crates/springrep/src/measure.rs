//! Mass properties over springrep solids.

use crate::Solid;

/// The enclosed volume of `shape`.
pub fn volume(shape: &Solid) -> f64 {
    springrep::measure::volume(shape)
}

/// The total surface area of `shape`.
pub fn area(shape: &Solid) -> f64 {
    springrep::measure::area(shape)
}

/// The centroid (centre of mass of unit density) of `shape`.
pub fn centroid(shape: &Solid) -> [f64; 3] {
    let c = springrep::measure::mass_properties(shape).centre;
    [c.x, c.y, c.z]
}

/// The tight bounding box of `shape` as `(min, max)`, or `None` for an empty
/// shape.
pub fn bounding_box(shape: &Solid) -> Option<([f64; 3], [f64; 3])> {
    let b = springrep::measure::bbox(shape);
    if b.is_empty() {
        None
    } else {
        Some(([b.min.x, b.min.y, b.min.z], [b.max.x, b.max.y, b.max.z]))
    }
}
