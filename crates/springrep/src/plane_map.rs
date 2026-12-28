//! The planes that curved faces are meshed in.

use std::collections::HashSet;

use springrep::geom::Surface;
use springrep::math::{Vec2, Vec3};

/// The plane a face is meshed in, and the way there from its `(u, v)`.
/// Parameters are not lengths (an angle on a cylinder is `1 / radius` too
/// large), so meshing in raw `(u, v)` gives wrong sizes and shapes.
#[derive(Clone, Copy, Debug)]
pub(crate) enum PlaneMap {
    /// Each parameter times its mean speed over the face boundary. Unrolls a
    /// cylinder exactly; elsewhere the size is corrected locally.
    Scale([f64; 2]),
    /// A cone unrolled into a circular sector around its apex: exact, and the
    /// apex is an ordinary corner of the domain.
    Cone {
        radius: f64,
        sin: f64,
        /// Which nappe the face is on: the sign of its radius.
        side: f64,
        u_mid: f64,
    },
    /// Stereographic projection of a sphere from the point opposite `axes[2]`:
    /// keeps angles, and has no poles.
    Sphere {
        center: Vec3,
        radius: f64,
        axes: [Vec3; 3],
    },
}

impl PlaneMap {
    /// The map for a face of `surface` with the given boundary loops (the
    /// first one is the outer loop, counter-clockwise in `(u, v)`).
    pub(crate) fn of(surface: &Surface, loops: &[(Vec<Vec2>, Vec<u64>)]) -> Self {
        match surface {
            Surface::Cone(_) => Self::cone(surface, loops),
            Surface::Sphere(_) => Self::sphere(surface, loops),
            _ => None,
        }
        .unwrap_or_else(|| Self::scale(surface, loops))
    }

    fn scale(surface: &Surface, loops: &[(Vec<Vec2>, Vec<u64>)]) -> Self {
        let (mut sum, mut n) = ([0.0f64; 2], 0usize);
        for uv in loops.iter().flat_map(|(uv, _)| uv) {
            let (_, su, sv) = surface.d1(uv.x, uv.y);
            sum[0] += su.norm();
            sum[1] += sv.norm();
            n += 1;
        }
        PlaneMap::Scale(sum.map(|s| {
            let mean = s / n as f64;
            if mean.is_finite() && mean > 1.0e-12 {
                mean
            } else {
                1.0
            }
        }))
    }

    fn cone(surface: &Surface, loops: &[(Vec<Vec2>, Vec<u64>)]) -> Option<Self> {
        let Surface::Cone(cone) = surface else {
            return None;
        };
        let sin = cone.half_angle.sin();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut rho_sum = 0.0;
        for uv in loops.iter().flat_map(|(uv, _)| uv) {
            lo = lo.min(uv.x);
            hi = hi.max(uv.x);
            rho_sum += cone.radius + uv.y * sin;
        }
        // almost a cylinder: the sector would be far from its center; almost
        // a plane: its two straight sides would touch
        let angle = (hi - lo) * sin.abs();
        (sin.abs() > 1.0e-3 && angle < std::f64::consts::TAU * 0.99).then_some(PlaneMap::Cone {
            radius: cone.radius,
            sin,
            side: rho_sum.signum(),
            u_mid: 0.5 * (lo + hi),
        })
    }

    fn sphere(surface: &Surface, loops: &[(Vec<Vec2>, Vec<u64>)]) -> Option<Self> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        // a seam passes the same nodes twice: its two sides would coincide
        let mut seen = HashSet::new();
        if !loops
            .iter()
            .flat_map(|(_, ids)| ids)
            .all(|&id| seen.insert(id))
        {
            return None;
        }
        let center = sphere.frame.origin;
        let outer: Vec<Vec3> = loops[0]
            .0
            .iter()
            .map(|uv| (surface.eval(uv.x, uv.y) - center) / sphere.radius)
            .collect();
        let mean = outer.iter().fold(Vec3::ZERO, |s, &d| s + d);
        let middle = mean.unit()?;
        [middle, -middle].into_iter().find_map(|z| {
            let helper = if z.x.abs() < 0.8 { Vec3::X } else { Vec3::Y };
            let x = helper.cross(z).unit()?;
            let map = PlaneMap::Sphere {
                center,
                radius: sphere.radius,
                axes: [x, z.cross(x), z],
            };
            // the face is the side that the outer loop runs around
            // counter-clockwise, and must stay clear of the projection center
            let ring: Vec<Vec2> = loops[0]
                .0
                .iter()
                .map(|&uv| map.to_plane(surface, uv))
                .map(|p| Vec2::new(p[0], p[1]))
                .collect();
            (outer.iter().all(|d| d.dot(z) > -0.5) && signed_area(&ring) > 0.0).then_some(map)
        })
    }

    pub(crate) fn to_plane(self, surface: &Surface, uv: Vec2) -> [f64; 2] {
        match self {
            PlaneMap::Scale(s) => [uv.x * s[0], uv.y * s[1]],
            PlaneMap::Cone {
                radius,
                sin,
                side,
                u_mid,
            } => {
                let r = side * (radius + uv.y * sin) / sin.abs();
                let (s, c) = ((uv.x - u_mid) * sin.abs()).sin_cos();
                [r * c, r * s]
            }
            PlaneMap::Sphere {
                center,
                radius,
                axes,
            } => {
                let d = (surface.eval(uv.x, uv.y) - center) / radius;
                let k = 2.0 * radius / (1.0 + d.dot(axes[2]));
                [k * d.dot(axes[0]), k * d.dot(axes[1])]
            }
        }
    }

    pub(crate) fn to_uv(self, surface: &Surface, p: [f64; 2]) -> Vec2 {
        match self {
            PlaneMap::Scale(s) => Vec2::new(p[0] / s[0], p[1] / s[1]),
            PlaneMap::Cone {
                radius,
                sin,
                side,
                u_mid,
            } => {
                let r = p[0].hypot(p[1]);
                Vec2::new(
                    u_mid + p[1].atan2(p[0]) / sin.abs(),
                    (side * r * sin.abs() - radius) / sin,
                )
            }
            PlaneMap::Sphere {
                center,
                radius,
                axes,
            } => {
                let (a, b) = (p[0] / (2.0 * radius), p[1] / (2.0 * radius));
                let q = a * a + b * b;
                let d =
                    (axes[0] * (2.0 * a) + axes[1] * (2.0 * b) + axes[2] * (1.0 - q)) / (1.0 + q);
                surface.project(center + d * radius)
            }
        }
    }

    /// Length in the plane per length on the surface at `p`.
    pub(crate) fn stretch(self, surface: &Surface, p: [f64; 2]) -> f64 {
        match self {
            PlaneMap::Scale(s) => {
                let uv = self.to_uv(surface, p);
                let (_, su, sv) = surface.d1(uv.x, uv.y);
                // averaged over directions
                (s[0] * s[1] / (su.norm() * sv.norm()).max(1.0e-300))
                    .sqrt()
                    .clamp(0.25, 4.0)
            }
            PlaneMap::Cone { .. } => 1.0,
            PlaneMap::Sphere { radius, .. } => {
                1.0 + (p[0] * p[0] + p[1] * p[1]) / (4.0 * radius * radius)
            }
        }
    }
}

/// The signed area of a `(u, v)` polygon (positive for CCW).
pub(crate) fn signed_area(poly: &[Vec2]) -> f64 {
    let mut area = 0.0;
    for i in 0..poly.len() {
        let p = poly[i];
        let q = poly[(i + 1) % poly.len()];
        area += p.x * q.y - q.x * p.y;
    }
    area * 0.5
}
