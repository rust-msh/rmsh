//! The benchmark case registry.
//!
//! The polyhedral cases reuse the shared corpus geometry in
//! `rmsh_algo::corpus`; the curved case is built through the default kernel
//! integration (`rmsh-springrep`), so the benchmark also exercises the real
//! CAD → tessellation → volume pipeline.

use std::f64::consts::PI;

use rmsh_algo::corpus::{box_surface, l_shape_polygon, plate_with_hole_domain};
use rmsh_algo::{Domain2D, GeometrySource};
use rmsh_model::{Element, ElementType, Mesh, Node};
use rmsh_springrep::SphereStrategy;

/// The identity of a benchmark case.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum CaseId {
    PlateWithHole,
    LShape,
    Cube,
    CubeH,
    Bracket,
    Sphere,
    CubeRemeshed,
    SphereCube,
    SphereBand,
    SphereEquator,
}

impl CaseId {
    /// Every case, in registry order.
    pub const ALL: [CaseId; 10] = [
        CaseId::PlateWithHole,
        CaseId::LShape,
        CaseId::Cube,
        CaseId::CubeH,
        CaseId::Bracket,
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
            CaseId::CubeH => "cube_h",
            CaseId::Bracket => "bracket",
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
            "cube_h" => Some(CaseId::CubeH),
            "bracket" => Some(CaseId::Bracket),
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

/// The analytic CAD primitive a 3-D case describes.
///
/// External meshers that take CAD (gmsh) get this instead of the rmsh
/// tessellation, so their front end does the same job as rmsh's kernel
/// integration. The primitives mirror the case geometry exactly: the cube
/// cases are the unit box, the sphere cases the unit ball.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CadPrimitive {
    Box { lo: [f64; 3], hi: [f64; 3] },
    Sphere { center: [f64; 3], radius: f64 },
    /// A box with a through-hole along +z, centred at `hole_center`.
    BoxWithHole {
        lo: [f64; 3],
        hi: [f64; 3],
        hole_center: [f64; 2],
        hole_radius: f64,
    },
}

impl CadPrimitive {
    /// A short human-readable description for the report notes.
    pub fn label(self) -> &'static str {
        match self {
            CadPrimitive::Box { .. } => "CAD box",
            CadPrimitive::Sphere { .. } => "CAD sphere",
            CadPrimitive::BoxWithHole { .. } => "CAD box - cylinder",
        }
    }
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
            id: CaseId::CubeH,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(1.0),
        },
        Case {
            id: CaseId::Bracket,
            dim: 3,
            // A finer target than the other 3-D cases: a radius-0.2 hole is
            // under-sampled at h=0.4 (the volume error is ~19%).
            size: 0.2,
            // The unit box minus a radius-0.2 through-hole along +z.
            expected: Expected::Volume(1.0 - PI * 0.2 * 0.2),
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
            | CaseId::CubeH
            | CaseId::Bracket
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
            // A boundary sampled at the target size, so the polyhedral
            // comparison is not distorted by a coarse 24-triangle shell.
            CaseId::CubeH => box_remeshed(self.size),
            CaseId::Bracket => bracket_remeshed(self.size),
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

    /// The analytic CAD primitive for the external CAD meshers (gmsh), or
    /// `None` for the 2-D cases.
    pub fn cad_primitive(&self) -> Option<CadPrimitive> {
        match self.id {
            CaseId::Cube | CaseId::CubeH | CaseId::CubeRemeshed => {
                Some(CadPrimitive::Box {
                    lo: [0.0, 0.0, 0.0],
                    hi: [1.0, 1.0, 1.0],
                })
            }
            CaseId::Bracket => Some(CadPrimitive::BoxWithHole {
                lo: [0.0, 0.0, 0.0],
                hi: [1.0, 1.0, 1.0],
                hole_center: [0.5, 0.5],
                hole_radius: 0.2,
            }),
            CaseId::Sphere
            | CaseId::SphereCube
            | CaseId::SphereBand
            | CaseId::SphereEquator => Some(CadPrimitive::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 1.0,
            }),
            CaseId::PlateWithHole | CaseId::LShape => None,
        }
    }

    /// Whether the external adapters have an input for this case.
    ///
    /// 2-D cases are meshed from the boundary `.geo`; 3-D cases either from
    /// the analytic CAD primitive (gmsh) or from the same closed surface rmsh
    /// meshes (TetGen / MMG). Every registered case therefore has an input.
    pub fn external_supported(&self) -> bool {
        self.dim == 2 || self.cad_primitive().is_some()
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

/// A unit-box surface remeshed at the given target size.
fn box_remeshed(size: f64) -> Option<Mesh> {
    let solid =
        rmsh_springrep::primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).ok()?;
    let options = rmsh_springrep::RemeshOptions::with_size(size);
    let (mesh, _report) = rmsh_springrep::surface_remesh(&solid, &options).ok()?;
    Some(mesh)
}

/// The bracket surface: a unit box minus a radius-0.2 through-hole, built
/// procedurally so the boundary is uniform (the kernel boolean tessellation
/// leaves the flat box faces as two huge triangles, and `refine_faces`
/// overflows the stack on the boolean topology).
///
/// The top/bottom faces are annuli between the hole ring and the square
/// boundary sampled along the same rays; the four sides and the cylindrical
/// wall close the shell.
fn bracket_surface(size: f64) -> Mesh {
    const R: f64 = 0.2;
    let n = ((2.0 * PI * R / size).round() as usize)
        .max(16)
        .next_multiple_of(8);
    // Radial rings between the hole and the square boundary, and z layers
    // through the part: both keep the boundary triangles small enough that
    // the volume mesher is not anchored to long edges.
    let radial = 2usize;
    let layers = 2usize;
    let mut mesh = Mesh::new();
    let mut ids: std::collections::BTreeMap<(usize, usize, usize), u64> =
        std::collections::BTreeMap::new();
    let mut next = 1u64;
    let mut node = |mesh: &mut Mesh, i: usize, k: usize, l: usize| -> u64 {
        if let Some(&id) = ids.get(&(i, k, l)) {
            return id;
        }
        let theta = 2.0 * PI * i as f64 / n as f64;
        let (s, c) = theta.sin_cos();
        let hx = 0.5 + R * c;
        let hy = 0.5 + R * s;
        let scale = 0.5 / c.abs().max(s.abs());
        let ox = 0.5 + scale * c;
        let oy = 0.5 + scale * s;
        let t = k as f64 / radial as f64;
        let x = hx + (ox - hx) * t;
        let y = hy + (oy - hy) * t;
        let z = l as f64 / layers as f64;
        let id = next;
        next += 1;
        mesh.add_node(Node::new(id, x, y, z));
        ids.insert((i, k, l), id);
        id
    };
    let mut eid = 1u64;
    let mut tri = |mesh: &mut Mesh, a: u64, b: u64, c: u64| {
        mesh.add_element(Element::new(
            eid,
            ElementType::Triangle3,
            vec![a, b, c],
        ));
        eid += 1;
    };
    for i in 0..n {
        let j = (i + 1) % n;
        for k in 0..radial {
            // top annulus (z=1, outward +z)
            let (a, b, c, d) = (
                node(&mut mesh, i, k, layers),
                node(&mut mesh, i, k + 1, layers),
                node(&mut mesh, j, k + 1, layers),
                node(&mut mesh, j, k, layers),
            );
            tri(&mut mesh, a, b, c);
            tri(&mut mesh, a, c, d);
            // bottom annulus (z=0, outward -z)
            let (a, b, c, d) = (
                node(&mut mesh, i, k, 0),
                node(&mut mesh, j, k, 0),
                node(&mut mesh, j, k + 1, 0),
                node(&mut mesh, i, k + 1, 0),
            );
            tri(&mut mesh, a, b, c);
            tri(&mut mesh, a, c, d);
        }
        for l in 0..layers {
            // side strip (outer ring)
            let (a, b, c, d) = (
                node(&mut mesh, i, radial, l),
                node(&mut mesh, j, radial, l),
                node(&mut mesh, j, radial, l + 1),
                node(&mut mesh, i, radial, l + 1),
            );
            tri(&mut mesh, a, b, c);
            tri(&mut mesh, a, c, d);
            // cylindrical wall (outward normal points into the hole)
            let (a, b, c, d) = (
                node(&mut mesh, i, 0, l),
                node(&mut mesh, i, 0, l + 1),
                node(&mut mesh, j, 0, l + 1),
                node(&mut mesh, j, 0, l),
            );
            tri(&mut mesh, a, b, c);
            tri(&mut mesh, a, c, d);
        }
    }
    mesh
}

fn bracket_remeshed(size: f64) -> Option<Mesh> {
    use glam::DVec3;

    let solid = bracket_solid()?;
    let surface = bracket_surface(size);
    let source = rmsh_springrep::SpringrepGeometrySource::new(&solid);
    // Fair the boundary on the exact B-rep: the Laplacian move improves the
    // triangle aspect ratios, and the projection keeps the volume exact.
    Some(rmsh_algo::smooth_surface(
        &surface,
        |p| {
            source
                .closest_hit(DVec3::new(p[0], p[1], p[2]))
                .map(|hit| [hit.point.x, hit.point.y, hit.point.z])
                .unwrap_or(p)
        },
        10,
        0.5,
    ))
}

/// The bracket solid: a unit box minus a radius-0.2 through-hole along +z.
fn bracket_solid() -> Option<rmsh_springrep::Solid> {
    let solid =
        rmsh_springrep::primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).ok()?;
    let hole =
        rmsh_springrep::primitives::cylinder([0.5, 0.5, -0.1], [0.0, 0.0, 1.2], 0.2)
            .ok()?;
    rmsh_springrep::boolean::difference(&solid, &hole).ok()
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
    fn cad_primitives_match_the_case_geometry() {
        let cube = Case {
            id: CaseId::Cube,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(1.0),
        };
        assert_eq!(
            cube.cad_primitive(),
            Some(CadPrimitive::Box {
                lo: [0.0, 0.0, 0.0],
                hi: [1.0, 1.0, 1.0]
            })
        );
        let sphere = Case {
            id: CaseId::SphereCube,
            dim: 3,
            size: 0.4,
            expected: Expected::Volume(4.0 / 3.0 * PI),
        };
        assert_eq!(
            sphere.cad_primitive(),
            Some(CadPrimitive::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 1.0
            })
        );
        let plate = Case {
            id: CaseId::PlateWithHole,
            dim: 2,
            size: 0.5,
            expected: Expected::Area(100.0 - PI),
        };
        assert_eq!(plate.cad_primitive(), None);
        assert!(plate.external_supported());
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
