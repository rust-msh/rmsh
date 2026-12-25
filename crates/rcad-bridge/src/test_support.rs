//! Test-only fixtures shared by the bridge modules (compiled under cfg(test)
//! only — never part of the published crate surface).

use rcad_core::Body;

/// A fresh unit box [0,1]^3 body for the bridge and geometry-source tests.
pub fn unit_box_body() -> Body {
    Body::box_solid(1.0, 1.0, 1.0).expect("the unit box builds")
}
