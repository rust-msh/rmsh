//! The [`rmsh_algo::GeometrySource`] adapter over the neutral rcad-core
//! [`Body`] occurrence doors ([`RcadGeometrySource`]).
//!
//! # Query mapping (neutral doors only)
//!
//! - Faces: the body's occurrence table (`Body::occurrences`) supplies the
//!   face occurrences.
//! - Surfaces: `Body::occurrence_face_surface_value` answers each face's
//!   analytic surface, world-placed, in the neutral
//!   [`SurfaceValue`](rcad_core::geom_value::SurfaceValue) vocabulary.
//! - Projection / normal: closed-form closest-point evaluators for the
//!   analytic families Plane / Cylinder / Sphere / Cone / Torus. The query is
//!   projected onto each face's unbounded surface and the nearest hit wins.
//! - Curvatures: closed-form principal curvatures of the same analytic
//!   families at the projected parameters, ordered by magnitude
//!   (`|k1| <= |k2|`).
//!
//! # Honest limits (documented, not hidden)
//!
//! - Projection targets the face's SURFACE, unbounded — face trim is not
//!   consulted. A query far from the solid can therefore answer with an
//!   adjacent face's unbounded surface extension; the test
//!   `closest_hit_documents_untrimmed_surface_semantics` pins that behavior.
//! - Normal orientation is the surface parametrization normal (see the
//!   trait's module docs): the source does not compose occurrence orientation.
//! - Free-form (`SurfaceValue::Other`) faces are skipped: they have no
//!   analytic evaluator yet.

use glam::DVec3;
use rcad_core::Body;
use rcad_core::geom_value::SurfaceValue;
use rmsh_algo::{GeometryHit, GeometrySource};

/// The nearest projection result on one face surface.
struct Projected {
    point: DVec3,
    normal: DVec3,
    uv: [f64; 2],
    distance: f64,
}

/// The nearest-face projection state shared by both trait methods.
struct FaceHit {
    surface: SurfaceValue,
    projected: Projected,
}

/// The [`GeometrySource`] implementation over a neutral rcad-core
/// [`Body`]: walks the occurrence-table faces, projects onto each face's
/// analytic surface, and answers from the nearest one.
pub struct RcadGeometrySource<'a> {
    body: &'a Body,
}

impl<'a> RcadGeometrySource<'a> {
    /// Wrap a body borrow. The source never mutates the body and stays
    /// valid while the borrow lives.
    pub fn new(body: &'a Body) -> Self {
        RcadGeometrySource { body }
    }

    /// Project `query` (world) onto every face surface and keep the nearest
    /// hit. `None` when no face carries an analytic surface.
    fn nearest_face_hit(&self, query: DVec3) -> Option<FaceHit> {
        let table = self.body.occurrences().ok()?;
        let mut best: Option<FaceHit> = None;
        for face in &table.faces {
            let Ok(Some(surface)) = self.body.occurrence_face_surface_value(*face) else {
                continue;
            };
            let Some(projected) = project_on_surface(&surface, query) else {
                continue;
            };
            let is_better = match &best {
                // Strict `<` keeps the FIRST face on exact ties (walk order).
                None => true,
                Some(b) => projected.distance < b.projected.distance,
            };
            if is_better {
                best = Some(FaceHit {
                    surface,
                    projected,
                });
            }
        }
        best
    }
}

/// A unit vector perpendicular to `n`, stable for any direction.
fn any_perpendicular(n: DVec3) -> DVec3 {
    let reference = if n.x.abs() < 0.9 { DVec3::X } else { DVec3::Y };
    let p = n.cross(reference).normalize_or_zero();
    if p.length_squared() > 0.5 {
        p
    } else {
        DVec3::Z
    }
}

/// Project `query` onto one analytic surface value. `None` for the free-form
/// (`Other`) kind or degenerate parameters.
fn project_on_surface(surface: &SurfaceValue, query: DVec3) -> Option<Projected> {
    match surface {
        SurfaceValue::Plane {
            origin,
            normal,
            x_dir,
        } => {
            let n = normal.normalize_or_zero();
            if n.length_squared() < 0.5 {
                return None;
            }
            let x = orthogonal_dir(*x_dir, n).unwrap_or_else(|| any_perpendicular(n));
            let y = n.cross(x);
            let w = query - *origin;
            let point = *origin + x * w.dot(x) + y * w.dot(y);
            Some(Projected {
                point,
                normal: n,
                uv: [w.dot(x), w.dot(y)],
                distance: query.distance(point),
            })
        }
        SurfaceValue::Cylinder {
            origin,
            axis,
            ref_dir,
            radius,
        } => {
            let a = axis.normalize_or_zero();
            if a.length_squared() < 0.5 {
                return None;
            }
            let x = orthogonal_dir(*ref_dir, a).unwrap_or_else(|| any_perpendicular(a));
            let y = a.cross(x);
            let w = query - *origin;
            let axial = w.dot(a);
            let radial_vec = w - a * axial;
            let rho = radial_vec.length();
            let (radial, u) = if rho > 1.0e-12 {
                let radial = radial_vec / rho;
                let u = radial.dot(y).atan2(radial.dot(x)).rem_euclid(std::f64::consts::TAU);
                (radial, u)
            } else {
                (x, 0.0)
            };
            let point = *origin + a * axial + radial * *radius;
            Some(Projected {
                point,
                normal: radial,
                uv: [u, axial],
                distance: query.distance(point),
            })
        }
        SurfaceValue::Sphere { center, radius } => {
            if *radius <= 0.0 {
                return None;
            }
            let w = query - *center;
            let rho = w.length();
            let dir = if rho > 1.0e-12 { w / rho } else { DVec3::Z };
            // The neutral sphere carrier uses axis Z and reference X.
            let axis = DVec3::Z;
            let x = DVec3::X;
            let y = axis.cross(x);
            let v = dir.dot(axis).clamp(-1.0, 1.0).asin();
            let in_plane = dir - axis * dir.dot(axis);
            let u = if in_plane.length() > 1.0e-12 {
                dir.dot(y).atan2(dir.dot(x)).rem_euclid(std::f64::consts::TAU)
            } else {
                0.0
            };
            let point = *center + dir * *radius;
            Some(Projected {
                point,
                normal: dir,
                uv: [u, v],
                distance: query.distance(point),
            })
        }
        SurfaceValue::Torus {
            center,
            axis,
            ref_dir,
            major_radius,
            minor_radius,
        } => {
            if *minor_radius <= 0.0 {
                return None;
            }
            let a = axis.normalize_or_zero();
            if a.length_squared() < 0.5 {
                return None;
            }
            let x = orthogonal_dir(*ref_dir, a).unwrap_or_else(|| any_perpendicular(a));
            let y = a.cross(x);
            let w = query - *center;
            let axial = w.dot(a);
            let radial_vec = w - a * axial;
            let rho = radial_vec.length();
            let (radial, u) = if rho > 1.0e-12 {
                let radial = radial_vec / rho;
                let u = radial.dot(y).atan2(radial.dot(x)).rem_euclid(std::f64::consts::TAU);
                (radial, u)
            } else {
                (x, 0.0)
            };
            let ring_center = *center + radial * *major_radius;
            let tube_off = query - ring_center;
            let radial_comp = (rho - *major_radius) * radial;
            let r_tube = (radial_comp.length_squared() + axial * axial).sqrt();
            let (tube_radial, v) = if r_tube > 1.0e-12 {
                let tube_radial = (radial_comp + a * axial) / r_tube;
                let v = axial.atan2(rho - *major_radius);
                (tube_radial, v)
            } else {
                (radial, 0.0)
            };
            let point = ring_center + tube_radial * *minor_radius;
            let _ = tube_off;
            Some(Projected {
                point,
                normal: tube_radial,
                uv: [u, v],
                distance: query.distance(point),
            })
        }
        SurfaceValue::Cone {
            apex,
            axis,
            ref_dir,
            radius: _,
            half_angle_rad,
        } => {
            let a = axis.normalize_or_zero();
            if a.length_squared() < 0.5 {
                return None;
            }
            let half = *half_angle_rad;
            let tan_half = half.tan();
            if tan_half.abs() < 1.0e-12 || half.cos().abs() < 1.0e-12 {
                return None;
            }
            let x = orthogonal_dir(*ref_dir, a).unwrap_or_else(|| any_perpendicular(a));
            let y = a.cross(x);
            let w = query - *apex;
            let h = w.dot(a);
            let radial_vec = w - a * h;
            let rho = radial_vec.length();
            let (radial, u) = if rho > 1.0e-12 {
                let radial = radial_vec / rho;
                let u = radial.dot(y).atan2(radial.dot(x)).rem_euclid(std::f64::consts::TAU);
                (radial, u)
            } else {
                (x, 0.0)
            };
            // Closest point on the cone line rho' = tan(half) * h' (one nappe).
            let mut h_proj = (h + tan_half * rho) / (1.0 + tan_half * tan_half);
            if h_proj * tan_half < 0.0 {
                h_proj = 0.0;
            }
            let r_proj = tan_half * h_proj;
            let point = *apex + a * h_proj + radial * r_proj;
            let normal = (radial * half.cos() - a * half.sin()).normalize_or_zero();
            let v = h_proj / half.cos();
            Some(Projected {
                point,
                normal,
                uv: [u, v],
                distance: query.distance(point),
            })
        }
        SurfaceValue::Other => None,
    }
}

/// A direction orthogonalized against `axis`, or `None` when degenerate.
fn orthogonal_dir(dir: DVec3, axis: DVec3) -> Option<DVec3> {
    let p = (dir - axis * dir.dot(axis)).normalize_or_zero();
    (p.length_squared() > 0.5).then_some(p)
}

/// The principal curvatures at the projected parameters of one surface,
/// ordered by magnitude (`|k1| <= |k2|`). `None` for free-form or degenerate
/// points.
fn principal_curvatures_of(
    surface: &SurfaceValue,
    uv: [f64; 2],
    point: DVec3,
) -> Option<[f64; 2]> {
    let order = |a: f64, b: f64| {
        if a.abs() <= b.abs() {
            [a, b]
        } else {
            [b, a]
        }
    };
    match surface {
        SurfaceValue::Plane { .. } => Some([0.0, 0.0]),
        SurfaceValue::Cylinder { radius, .. } => {
            if *radius <= 0.0 {
                return None;
            }
            Some(order(1.0 / *radius, 0.0))
        }
        SurfaceValue::Sphere { radius, .. } => {
            if *radius <= 0.0 {
                return None;
            }
            let k = 1.0 / *radius;
            Some([k, k])
        }
        SurfaceValue::Cone {
            apex,
            axis,
            half_angle_rad,
            ..
        } => {
            let a = axis.normalize_or_zero();
            let w = point - *apex;
            let axial = w.dot(a);
            let rho = (w - a * axial).length();
            if rho <= 1.0e-12 {
                return None;
            }
            let k = half_angle_rad.cos() / rho;
            Some(order(0.0, k))
        }
        SurfaceValue::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
            ..
        } => {
            if *minor_radius <= 0.0 {
                return None;
            }
            let a = axis.normalize_or_zero();
            let w = point - *center;
            let axial = w.dot(a);
            let radial_vec = w - a * axial;
            let rho = radial_vec.length();
            let _ = uv;
            // The tube angle v: point = radial*(R + r cos v) + axis*(r sin v).
            let v = axial.atan2(rho - *major_radius);
            let ring = *major_radius + *minor_radius * v.cos();
            if ring.abs() <= 1.0e-12 {
                return None;
            }
            let k_ring = v.cos() / ring;
            let k_tube = 1.0 / *minor_radius;
            Some(order(k_tube, k_ring))
        }
        SurfaceValue::Other => None,
    }
}

impl GeometrySource for RcadGeometrySource<'_> {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit> {
        let hit = self.nearest_face_hit(query)?;
        Some(GeometryHit {
            point: hit.projected.point,
            normal: hit.projected.normal,
            uv: hit.projected.uv,
        })
    }

    fn principal_curvatures(&self, query: DVec3) -> Option<[f64; 2]> {
        let hit = self.nearest_face_hit(query)?;
        principal_curvatures_of(
            &hit.surface,
            hit.projected.uv,
            hit.projected.point,
        )
    }
}

#[cfg(test)]
mod tests {
    use glam::DVec3;
    use rcad_core::Body;
    use rmsh_algo::GeometrySource;

    use crate::test_support::unit_box_body;

    /// The unit box's top face (z = 1) answers the query above it: the hit
    /// lands exactly on the face plane with the +Z surface normal and the
    /// face's (u, v) at the hit.
    #[test]
    fn closest_hit_above_the_top_face_lands_on_it_with_plus_z_normal() {
        let body = unit_box_body();
        let source = super::RcadGeometrySource::new(&body);

        let hit = source
            .closest_hit(DVec3::new(0.5, 0.5, 1.25))
            .expect("the box answers");
        assert_eq!(hit.point, DVec3::new(0.5, 0.5, 1.0), "exact plane hit");
        assert_eq!(hit.normal, DVec3::Z, "exact +Z surface normal");
        assert_eq!(hit.uv, [0.5, 0.5], "top-face parametrization (u=x, v=y)");
    }

    /// Planes carry DEFINED zero curvature, so the trait answers
    /// `Some([0.0, 0.0])`, not `None` — the documented adjudication of the
    /// "planes and curvature" question.
    #[test]
    fn curvature_of_a_plane_face_is_the_defined_zero_pair() {
        let body = unit_box_body();
        let source = super::RcadGeometrySource::new(&body);
        assert_eq!(
            source.principal_curvatures(DVec3::new(0.5, 0.5, 1.25)),
            Some([0.0, 0.0])
        );
    }

    /// A query inside the box hits the nearest face.
    #[test]
    fn closest_hit_inside_the_box_hits_the_nearest_face() {
        let body = unit_box_body();
        let source = super::RcadGeometrySource::new(&body);

        let hit = source
            .closest_hit(DVec3::new(0.4, 0.5, 0.5))
            .expect("the box answers");
        assert_eq!(hit.point, DVec3::new(0.0, 0.5, 0.5), "the XMin plane");
        assert_eq!(hit.normal.abs(), DVec3::X, "axis-aligned surface normal");
    }

    /// The documented v1 limitation, pinned so it cannot regress silently:
    /// a query far above the box answers with the nearest UNBOUNDED surface
    /// (a side plane's extension) rather than the trimmed top face.
    #[test]
    fn closest_hit_documents_untrimmed_surface_semantics() {
        let body = unit_box_body();
        let source = super::RcadGeometrySource::new(&body);

        let hit = source
            .closest_hit(DVec3::new(0.5, 0.5, 5.0))
            .expect("the box answers");
        assert!(
            (hit.point.z - 5.0).abs() < 1.0e-9,
            "unbounded extension stays off the trimmed face: {:?}",
            hit.point
        );
        assert!(
            hit.normal.x.abs() > 1.0 - 1.0e-9,
            "a side plane answers, normal {:?}",
            hit.normal
        );
    }

    /// An empty body is a legal empty source: `None` twice.
    #[test]
    fn empty_body_answers_none() {
        let body = Body::empty();
        let source = super::RcadGeometrySource::new(&body);
        assert_eq!(source.closest_hit(DVec3::ONE), None);
        assert_eq!(source.principal_curvatures(DVec3::ONE), None);
    }

    /// The trait is consumed through the rmsh-algo surface (imported from
    /// there, dispatched dynamically too) — the bridge adapter slots into
    /// size-field-style generic code.
    #[test]
    fn adapter_dispatches_through_the_rmsh_trait_object() {
        let body = unit_box_body();
        let source: Box<dyn GeometrySource> = Box::new(super::RcadGeometrySource::new(&body));
        let hit = source.closest_hit(DVec3::new(0.5, 0.5, 1.25)).expect("answers");
        assert_eq!(hit.point.z, 1.0);
    }
}
