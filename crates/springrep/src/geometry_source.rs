//! The [`rmsh_algo::GeometrySource`] adapter over a springrep [`Solid`]
//! ([`SpringrepGeometrySource`]).
//!
//! # Query mapping
//!
//! - Faces: the solid's face table (`Solid::face_ids` / `face`).
//! - Surfaces: each face's analytic [`Surface`](springrep::geom::Surface),
//!   world-placed, projected onto with the kernel's closed-form projection.
//! - Projection / normal: the query is projected onto every face's unbounded
//!   surface and the nearest hit wins. The normal is the surface's natural
//!   (parametrization) normal `∂S/∂u × ∂S/∂v`, not the occurrence-oriented
//!   normal, matching the trait's documented contract.
//! - Curvatures: the principal curvatures from the first and second
//!   fundamental forms at the projected parameters, ordered by magnitude
//!   (`|k1| <= |k2|`), signs preserved.
//!
//! # Honest limits (documented, not hidden)
//!
//! - Projection targets the face's SURFACE, unbounded — face trim is not
//!   consulted. A query far from the solid can therefore answer with an
//!   adjacent face's unbounded surface extension.
//! - A degenerate parametrization point (a sphere pole, a cone apex) answers
//!   `None` for curvature rather than a guessed pair.

use glam::DVec3;
use rmsh_algo::{GeometryHit, GeometrySource};
use springrep::geom::Surface;
use springrep::math::{Point3, Vec2};
use springrep::topo::FaceId;

use crate::Solid;

/// The nearest projection result on one face surface.
struct Projected {
    face: FaceId,
    uv: Vec2,
    point: Point3,
    distance: f64,
}

/// The [`GeometrySource`] implementation over a springrep [`Solid`]: walks the
/// faces, projects onto each face's analytic surface, and answers from the
/// nearest one.
pub struct SpringrepGeometrySource<'a> {
    shape: &'a Solid,
}

impl<'a> SpringrepGeometrySource<'a> {
    /// Wrap a solid borrow. The source never mutates the solid and stays
    /// valid while the borrow lives.
    pub fn new(shape: &'a Solid) -> Self {
        SpringrepGeometrySource { shape }
    }

    /// Project `query` (world) onto every face surface and keep the nearest
    /// hit. `None` when the solid has no faces.
    fn nearest_face_hit(&self, query: DVec3) -> Option<Projected> {
        let p = to_v3(query);
        let mut best: Option<Projected> = None;
        for face in self.shape.face_ids() {
            let surface = &self.shape.face(face).surface;
            let uv = surface.project(p);
            let point = surface.eval(uv.x, uv.y);
            let distance = point.dist(p);
            // Strict `<` keeps the FIRST face on exact ties (walk order).
            if best.as_ref().is_none_or(|b| distance < b.distance) {
                best = Some(Projected {
                    face,
                    uv,
                    point,
                    distance,
                });
            }
        }
        best
    }
}

/// Convert a glam point to a springrep point.
fn to_v3(p: DVec3) -> Point3 {
    Point3::new(p.x, p.y, p.z)
}

/// Convert a springrep vector to a glam vector.
fn to_dvec(v: springrep::math::Vec3) -> DVec3 {
    DVec3::new(v.x, v.y, v.z)
}

/// The principal curvatures of `surface` at `uv` from the first and second
/// fundamental forms, ordered by magnitude (`|k1| <= |k2|`), signs preserved.
/// `None` where the parametrization is degenerate.
pub(crate) fn principal_curvatures_of(surface: &Surface, uv: Vec2) -> Option<[f64; 2]> {
    let (_, su, sv) = surface.d1(uv.x, uv.y);
    let (suu, suv, svv) = surface.d2(uv.x, uv.y);
    let n = su.cross(sv).unit()?;
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    if !matches!(
        det.partial_cmp(&(1e-24 * (e * g).max(1e-300))),
        Some(std::cmp::Ordering::Greater)
    ) {
        return None;
    }
    let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
    // Bending toward the natural (parametrization) normal is negative, so a
    // convex surface such as a ball carries positive curvature.
    let h = -(e * nn - 2.0 * f * m + g * l) / (2.0 * det);
    let k = (l * nn - m * m) / det;
    let r = (h * h - k).max(0.0).sqrt();
    let (a, b) = (h + r, h - r);
    Some(if a.abs() <= b.abs() { [a, b] } else { [b, a] })
}

impl GeometrySource for SpringrepGeometrySource<'_> {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit> {
        let hit = self.nearest_face_hit(query)?;
        let surface = &self.shape.face(hit.face).surface;
        let normal = surface.normal(hit.uv.x, hit.uv.y);
        Some(GeometryHit {
            point: to_dvec(hit.point),
            normal: to_dvec(normal),
            uv: [hit.uv.x, hit.uv.y],
        })
    }

    fn principal_curvatures(&self, query: DVec3) -> Option<[f64; 2]> {
        let hit = self.nearest_face_hit(query)?;
        let surface = &self.shape.face(hit.face).surface;
        principal_curvatures_of(surface, hit.uv)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives;

    /// The unit box's top face (z = 1) answers the query above it: the hit
    /// lands exactly on the face plane with the +Z surface normal.
    #[test]
    fn closest_hit_above_the_top_face_lands_on_it_with_plus_z_normal() {
        let body = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
        let source = SpringrepGeometrySource::new(&body);

        let hit = source
            .closest_hit(DVec3::new(0.5, 0.5, 1.25))
            .expect("the box answers");
        assert!(
            (hit.point - DVec3::new(0.5, 0.5, 1.0)).length() < 1.0e-9,
            "exact plane hit: {:?}",
            hit.point
        );
        assert!(
            (hit.normal - DVec3::Z).length() < 1.0e-9,
            "exact +Z surface normal: {:?}",
            hit.normal
        );
    }

    /// Planes carry DEFINED zero curvature, so the trait answers
    /// `Some([0.0, 0.0])`, not `None`.
    #[test]
    fn curvature_of_a_plane_face_is_the_defined_zero_pair() {
        let body = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
        let source = SpringrepGeometrySource::new(&body);
        assert_eq!(
            source.principal_curvatures(DVec3::new(0.5, 0.5, 1.25)),
            Some([0.0, 0.0])
        );
    }

    /// A sphere answers the radial projection with the outward normal and
    /// both principal curvatures `1/r`.
    #[test]
    fn sphere_answers_radial_hit_and_uniform_curvature() {
        let body = primitives::sphere([0.0, 0.0, 0.0], 2.0).expect("sphere builds");
        let source = SpringrepGeometrySource::new(&body);
        let hit = source
            .closest_hit(DVec3::new(0.0, 0.0, 5.0))
            .expect("the sphere answers");
        assert!(
            (hit.point - DVec3::new(0.0, 0.0, 2.0)).length() < 1.0e-6,
            "radial hit: {:?}",
            hit.point
        );
        let [k1, k2] = source
            .principal_curvatures(DVec3::new(0.0, 0.0, 5.0))
            .expect("sphere curvature answers");
        assert!((k1 - 0.5).abs() < 1.0e-3, "k1 {k1}");
        assert!((k2 - 0.5).abs() < 1.0e-3, "k2 {k2}");
    }

    /// An empty body is a legal empty source: `None` twice.
    #[test]
    fn empty_shape_answers_none() {
        let body = Solid::new();
        let source = SpringrepGeometrySource::new(&body);
        assert_eq!(source.closest_hit(DVec3::ONE), None);
        assert_eq!(source.principal_curvatures(DVec3::ONE), None);
    }

    /// The trait is consumed through the rmsh-algo surface (imported from
    /// there, dispatched dynamically too).
    #[test]
    fn adapter_dispatches_through_the_rmsh_trait_object() {
        let body = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
        let source: Box<dyn GeometrySource> = Box::new(SpringrepGeometrySource::new(&body));
        let hit = source
            .closest_hit(DVec3::new(0.5, 0.5, 1.25))
            .expect("answers");
        assert!((hit.point.z - 1.0).abs() < 1.0e-9);
    }
}
