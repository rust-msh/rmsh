//! Primitive builders over a springrep [`Solid`].
//!
//! These mirror the gmsh-style constructors the Python bindings expose: a
//! block from a corner, a sphere at a center, a cylinder/cone along an axis
//! vector, a torus about an axis, and planar polygon/rectangle faces.

use springrep::math::{Frame, Vec3};
use springrep::primitive;
use springrep::sew::Span;
use springrep::sheet;

use crate::{Result, Solid, SpringrepError};

fn vec(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn arr(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// A frame at `origin` with axis `z` and some perpendicular x direction.
fn frame(origin: Vec3, z: Vec3) -> Result<Frame> {
    let z = z.unit().ok_or_else(|| {
        SpringrepError::Kernel(springrep::Error::InvalidInput(
            "a zero-length axis vector".into(),
        ))
    })?;
    Ok(Frame::new(origin, z, z.any_perpendicular())?)
}

/// The axis-aligned box from `corner` out by `size`. The frame is the world
/// frame at `corner`, so the box spans `[corner, corner + size]`.
pub fn box_solid(corner: [f64; 3], size: [f64; 3]) -> Result<Solid> {
    let frame = Frame::new(vec(corner), Vec3::Z, Vec3::X)?;
    Ok(primitive::block(&frame, vec(size), "box")?)
}

/// The sphere of radius `radius` about `center`.
pub fn sphere(center: [f64; 3], radius: f64) -> Result<Solid> {
    let frame = Frame::new(vec(center), Vec3::Z, Vec3::X)?;
    Ok(primitive::sphere(&frame, radius, "sphere")?)
}

/// The cylinder with base center `base`, axis `axis` (its length is the
/// height), and radius `radius`.
pub fn cylinder(base: [f64; 3], axis: [f64; 3], radius: f64) -> Result<Solid> {
    let axis = vec(axis);
    let height = axis.norm();
    let frame = frame(vec(base), axis)?;
    Ok(primitive::cylinder(&frame, radius, height, "cylinder")?)
}

/// The cone (frustum) with base center `base`, axis `axis` (its length is the
/// height), base radius `radius1` and top radius `radius2`.
pub fn cone(base: [f64; 3], axis: [f64; 3], radius1: f64, radius2: f64) -> Result<Solid> {
    let axis = vec(axis);
    let height = axis.norm();
    let frame = frame(vec(base), axis)?;
    Ok(primitive::cone(&frame, radius1, radius2, height, "cone")?)
}

/// The ring torus about the line through `center` along `axis`, with centre
/// circle radius `major` and tube radius `minor`.
pub fn torus(center: [f64; 3], axis: [f64; 3], major: f64, minor: f64) -> Result<Solid> {
    let frame = frame(vec(center), vec(axis))?;
    Ok(primitive::torus(&frame, major, minor, "torus")?)
}

/// A planar face bounded by the closed polygon through `points`.
///
/// The points must be coplanar; the face faces the side the loop runs
/// counter-clockwise about.
pub fn planar_polygon(points: &[[f64; 3]]) -> Result<Solid> {
    if points.len() < 3 {
        return Err(SpringrepError::Kernel(springrep::Error::InvalidInput(
            "a polygon face needs at least three points".into(),
        )));
    }
    let pts: Vec<Vec3> = points.iter().map(|p| vec(*p)).collect();
    let mut spans = Vec::with_capacity(pts.len());
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        if a.dist(b) <= 1.0e-12 {
            continue;
        }
        spans.push(Span::line(a, b)?);
    }
    if spans.len() < 3 {
        return Err(SpringrepError::Kernel(springrep::Error::InvalidInput(
            "a polygon face needs at least three distinct corners".into(),
        )));
    }
    Ok(sheet::fill(&spans, "face")?)
}

/// The planar rectangle spanned by `u_dir`/`v_dir` from `origin`, over the
/// parameter rectangle `[u0, u1] x [v0, v1]`.
pub fn planar_rect(
    origin: [f64; 3],
    u_dir: [f64; 3],
    v_dir: [f64; 3],
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
) -> Result<Solid> {
    let o = vec(origin);
    let u = vec(u_dir);
    let v = vec(v_dir);
    let corners = [
        arr(o + u * u0 + v * v0),
        arr(o + u * u1 + v * v0),
        arr(o + u * u1 + v * v1),
        arr(o + u * u0 + v * v1),
    ];
    planar_polygon(&corners)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::measure;

    #[test]
    fn a_box_spans_its_corner_and_size() {
        let box_ = box_solid([1.0, 2.0, 3.0], [2.0, 3.0, 4.0]).expect("box builds");
        let bb = measure::bounding_box(&box_).expect("a box has a bbox");
        assert!((bb.0[0] - 1.0).abs() < 1.0e-9);
        assert!((bb.1[0] - 3.0).abs() < 1.0e-9);
        assert!((bb.0[2] - 3.0).abs() < 1.0e-9);
        assert!((bb.1[2] - 7.0).abs() < 1.0e-9);
        assert!((measure::volume(&box_) - 24.0).abs() < 1.0e-6);
    }

    #[test]
    fn a_sphere_has_the_expected_volume() {
        let sphere_ = sphere([0.0, 0.0, 0.0], 2.0).expect("sphere builds");
        let expected = 4.0 / 3.0 * std::f64::consts::PI * 8.0;
        assert!((measure::volume(&sphere_) - expected).abs() / expected < 1.0e-6);
    }

    #[test]
    fn a_cylinder_along_an_arbitrary_axis_has_the_expected_volume() {
        let cylinder_ = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 5.0], 2.0).expect("cylinder builds");
        let expected = std::f64::consts::PI * 4.0 * 5.0;
        assert!((measure::volume(&cylinder_) - expected).abs() / expected < 1.0e-6);
    }

    #[test]
    fn a_planar_rectangle_is_a_sheet() {
        let face = planar_rect(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            0.0,
            2.0,
            0.0,
            3.0,
        )
        .expect("rect builds");
        assert_eq!(face.face_ids().count(), 1);
        assert!(face.solid_ids().next().is_none(), "a sheet has no solid");
    }

    #[test]
    fn a_degenerate_polygon_is_refused() {
        assert!(planar_polygon(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]).is_err());
    }
}
