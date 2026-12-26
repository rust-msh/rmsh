//! The benchmark case registry.
//!
//! The polyhedral cases reuse the shared corpus geometry in
//! `rmsh_algo::corpus`; the curved case is built through the default kernel
//! integration (`rmsh-springrep`), so the benchmark also exercises the real
//! CAD → tessellation → volume pipeline.

use std::f64::consts::PI;

use rmsh_algo::corpus::{box_surface, l_shape_polygon, plate_with_hole_domain};
use rmsh_algo::{Domain2D, GeometrySource};
use rmsh_model::Mesh;
use rmsh_springrep::SphereStrategy;

/// The identity of a benchmark case.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CaseId {
    PlateWithHole,
    LShape,
    Cube,
    Sphere,
    CubeRemeshed,
    SphereCube,
    SphereBand,
    SphereEquator,
}

impl CaseId {
    /// Every case, in registry order.
    pub const ALL: [CaseId; 8] = [
        CaseId::PlateWithHole,
        CaseId::LShape,
        CaseId::Cube,
        CaseId::Sphere,
        CaseId::CubeRemeshed,
        CaseId::SphereCube,
        CaseId::SphereBand,
        CaseId::SphereEquator,
    ];

    /// The stable CLI id.
    pub fn as_str(self) -> &'static str {
        match self {
            CaseId::PlateWithHole => "plate_with_hole",
            CaseId::LShape => "l_shape",
            CaseId::Cube => "cube",
            CaseId::Sphere => "sphere",
            CaseId::CubeRemeshed => "cube_remeshed",
            CaseId::SphereCube => "sphere_cube",
            CaseId::SphereBand => "sphere_band",
            CaseId::SphereEquator => "sphere_equator",
        }
    }

    /// Parse a CLI id.
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "plate_with_hole" => Some(CaseId::PlateWithHole),
            "l_shape" => Some(CaseId::LShape),
            "cube" => Some(CaseId::Cube),
            "sphere" => Some(CaseId::Sphere),
            "cube_remeshed" => Some(CaseId::CubeRemeshed),
            "sphere_cube" => Some(CaseId::SphereCube),
            "sphere_band" => Some(CaseId::SphereBand),
            "sphere_equator" => Some(CaseId::SphereEquator),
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
        Case {
            id: CaseId::Sphere,
            dim: 3,
            size: 0.4,
            // The unit ball.
            expected: Expected::Volume(4.0 / 3.0 * PI),
        },
        Case {
            id: CaseId::CubeRemeshed,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(1.0),
        },
        Case {
            id: CaseId::SphereCube,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(4.0 / 3.0 * PI),
        },
        Case {
            id: CaseId::SphereBand,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(4.0 / 3.0 * PI),
        },
        Case {
            id: CaseId::SphereEquator,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(4.0 / 3.0 * PI),
        },
    ]
}

impl Case {
    /// The 2-D domain, for cases that have one.
    pub fn domain(&self) -> Option<Domain2D> {
        match self.id {
            CaseId::PlateWithHole => Some(plate_with_hole_domain()),
            CaseId::LShape => Some(Domain2D::from_outer(l_shape_polygon())),
            CaseId::Cube
            | CaseId::Sphere
            | CaseId::CubeRemeshed
            | CaseId::SphereCube
            | CaseId::SphereBand
            | CaseId::SphereEquator => None,
        }
    }

    /// The closed 3-D surface, for cases that have one.
    ///
    /// The box and sphere surfaces are refined around each face centre: this
    /// keeps every existing node on the boundary (the domain is unchanged)
    /// but replaces the long corner-to-corner face diagonals that anchor the
    /// worst 3-D elements with shorter centre-to-corner edges. The sphere's
    /// new centres are projected back onto the exact surface.
    pub fn surface(&self) -> Option<Mesh> {
        match self.id {
            CaseId::Cube => Some(rmsh_algo::refine_faces(&box_surface(
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 1.0],
            ))),
            CaseId::Sphere => Some(sphere_surface()),
            CaseId::CubeRemeshed => {
                let solid = rmsh_springrep::primitives::box_solid(
                    [0.0, 0.0, 0.0],
                    [1.0, 1.0, 1.0],
                )
                .ok()?;
                // A boundary coarser than the volume target: a boundary
                // finer than the fill target is what triggers the slivers.
                let options = rmsh_springrep::RemeshOptions::with_size(self.size * 2.0);
                let (mesh, _report) = rmsh_springrep::surface_remesh(&solid, &options).ok()?;
                Some(mesh)
            }
            CaseId::SphereCube => sphere_remeshed(self.size, SphereStrategy::CubeSphere),
            CaseId::SphereBand => sphere_remeshed(self.size, SphereStrategy::BandCaps),
            CaseId::SphereEquator => sphere_remeshed(self.size, SphereStrategy::EquatorSplit),
            CaseId::PlateWithHole | CaseId::LShape => None,
        }
    }

    /// Whether the external adapters have a CAD description for this case.
    /// The curved case is exercised by rmsh only (it is built from the
    /// tessellation, not a CAD primitive); the remeshed cases are surface
    /// experiments, not external-tool inputs.
    pub fn external_supported(&self) -> bool {
        !matches!(
            self.id,
            CaseId::Sphere
                | CaseId::CubeRemeshed
                | CaseId::SphereCube
                | CaseId::SphereBand
                | CaseId::SphereEquator
        )
    }

    /// The numeric expected measure.
    pub fn expected_value(&self) -> f64 {
        self.expected.value()
    }
}

/// A unit-sphere surface from the springrep integration, refined with the
/// centres projected back onto the sphere.
fn sphere_surface() -> Mesh {
    use glam::DVec3;

    let solid =
        rmsh_springrep::primitives::sphere([0.0, 0.0, 0.0], 1.0).expect("the unit sphere builds");
    let coarse =
        rmsh_springrep::surface_mesh(&solid, 0.1).expect("the sphere tessellates");
    let source = rmsh_springrep::SpringrepGeometrySource::new(&solid);
    let refined = rmsh_algo::refine_faces_with(&coarse, |p| {
        source
            .closest_hit(DVec3::new(p[0], p[1], p[2]))
            .map(|hit| [hit.point.x, hit.point.y, hit.point.z])
            .unwrap_or(p)
    });
    // Fair the refined surface on the exact sphere (analytic projection, so
    // the benchmark does not pay for a query per node per round).
    rmsh_algo::smooth_surface(
        &refined,
        |p| {
            let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            if n > 0.0 {
                [p[0] / n, p[1] / n, p[2] / n]
            } else {
                p
            }
        },
        10,
        0.5,
    )
}

/// A unit-sphere surface remeshed with the given strategy.
fn sphere_remeshed(size: f64, strategy: SphereStrategy) -> Option<Mesh> {
    let solid = rmsh_springrep::primitives::sphere([0.0, 0.0, 0.0], 1.0).ok()?;
    let options = rmsh_springrep::RemeshOptions::with_size(size).with_sphere_strategy(strategy);
    let (mesh, _report) = rmsh_springrep::surface_remesh(&solid, &options).ok()?;
    Some(mesh)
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

    #[test]
    fn sphere_surface_nodes_lie_on_the_unit_sphere() {
        let case = Case {
            id: CaseId::Sphere,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(4.0 / 3.0 * PI),
        };
        let surface = case.surface().expect("the sphere has a surface");
        assert!(!surface.elements.is_empty());
        for node in surface.nodes.values() {
            let r = (node.position.x.powi(2)
                + node.position.y.powi(2)
                + node.position.z.powi(2))
            .sqrt();
            assert!((r - 1.0).abs() < 1.0e-6, "node off the sphere: {r}");
        }
    }
}
