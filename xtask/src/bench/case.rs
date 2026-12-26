//! The benchmark case registry.
//!
//! Every case reuses the shared corpus geometry in `rmsh_algo::corpus`, so
//! the benchmark measures the same families the unit tests pin.

use std::f64::consts::PI;

use rmsh_algo::corpus::{box_surface, l_shape_polygon, plate_with_hole_domain};
use rmsh_algo::Domain2D;
use rmsh_model::Mesh;

/// The identity of a benchmark case.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CaseId {
    PlateWithHole,
    LShape,
    Cube,
}

impl CaseId {
    /// Every case, in registry order.
    pub const ALL: [CaseId; 3] = [CaseId::PlateWithHole, CaseId::LShape, CaseId::Cube];

    /// The stable CLI id.
    pub fn as_str(self) -> &'static str {
        match self {
            CaseId::PlateWithHole => "plate_with_hole",
            CaseId::LShape => "l_shape",
            CaseId::Cube => "cube",
        }
    }

    /// Parse a CLI id.
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "plate_with_hole" => Some(CaseId::PlateWithHole),
            "l_shape" => Some(CaseId::LShape),
            "cube" => Some(CaseId::Cube),
            _ => None,
        }
    }
}

/// The analytically known measure a case's mesh should reproduce.
#[derive(Clone, Copy, Debug)]
pub enum Expected {
    Area(f64),
    Volume(f64),
}

impl Expected {
    /// The numeric target.
    pub fn value(self) -> f64 {
        match self {
            Expected::Area(v) | Expected::Volume(v) => v,
        }
    }

    /// A short label (`area` / `volume`).
    pub fn label(self) -> &'static str {
        match self {
            Expected::Area(_) => "area",
            Expected::Volume(_) => "volume",
        }
    }
}

/// One benchmark case: geometry, target element size and expected measure.
#[derive(Clone, Debug)]
pub struct Case {
    pub id: CaseId,
    pub dim: u8,
    pub size: f64,
    pub expected: Expected,
}

/// The full case registry.
pub fn all() -> Vec<Case> {
    vec![
        Case {
            id: CaseId::PlateWithHole,
            dim: 2,
            size: 0.5,
            // The ±5 square (100) minus the radius-1 hole (π).
            expected: Expected::Area(100.0 - PI),
        },
        Case {
            id: CaseId::LShape,
            dim: 2,
            size: 0.4,
            expected: Expected::Area(3.0),
        },
        Case {
            id: CaseId::Cube,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(1.0),
        },
    ]
}

impl Case {
    /// The 2-D domain, for cases that have one.
    pub fn domain(&self) -> Option<Domain2D> {
        match self.id {
            CaseId::PlateWithHole => Some(plate_with_hole_domain()),
            CaseId::LShape => Some(Domain2D::from_outer(l_shape_polygon())),
            CaseId::Cube => None,
        }
    }

    /// The closed 3-D surface, for cases that have one.
    ///
    /// Each face is refined around its centroid: this keeps every existing
    /// node on the boundary (the domain is unchanged) but replaces the long
    /// corner-to-corner face diagonals that anchor the worst 3-D elements
    /// with shorter centre-to-corner edges.
    pub fn surface(&self) -> Option<Mesh> {
        (self.id == CaseId::Cube).then(|| {
            rmsh_algo::refine_faces(&box_surface([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
        })
    }

    /// The numeric expected measure.
    pub fn expected_value(&self) -> f64 {
        self.expected.value()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rmsh_model::ElementType;

    #[test]
    fn cube_surface_is_a_refined_closed_shell() {
        let case = Case {
            id: CaseId::Cube,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(1.0),
        };
        let surface = case.surface().expect("the cube has a surface");
        // 8 corners + 6 face centres; 6 faces x 4 triangles.
        assert_eq!(surface.nodes.len(), 14);
        assert_eq!(surface.elements.len(), 24);
        assert!(
            surface
                .elements
                .iter()
                .all(|e| e.etype == ElementType::Triangle3)
        );
    }
}
