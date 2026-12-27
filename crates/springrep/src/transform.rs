//! Rigid and affine transforms over springrep solids.

use springrep::edit::{Affine, affine};
use springrep::math::{Transform, Vec3};

use crate::{Result, Solid, SpringrepError};

fn vec(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// Translate `shape` by `delta`.
pub fn translate(shape: &Solid, delta: [f64; 3]) -> Result<Solid> {
    let mut out = shape.clone();
    out.transform(&Transform::translation(vec(delta)));
    Ok(out)
}

/// Rotate `shape` about the line through `origin` along `axis` by `angle`
/// radians.
pub fn rotate(shape: &Solid, origin: [f64; 3], axis: [f64; 3], angle: f64) -> Result<Solid> {
    let mut out = shape.clone();
    out.transform(&Transform::rotation(vec(origin), vec(axis), angle));
    Ok(out)
}

/// Scale `shape` about `pivot` by `(sx, sy, sz)` along the world axes.
pub fn scale(shape: &Solid, pivot: [f64; 3], sx: f64, sy: f64, sz: f64) -> Result<Solid> {
    let m = [[sx, 0.0, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz]];
    let p = vec(pivot);
    let a = Affine { m, t: Vec3::ZERO };
    let t = p - a.vector(p);
    Ok(affine(shape, &Affine { m, t })?)
}

/// Mirror `shape` across the plane `n . x + d = 0`.
pub fn mirror(shape: &Solid, normal: [f64; 3], d: f64) -> Result<Solid> {
    let n = vec(normal).unit().ok_or_else(|| {
        SpringrepError::Kernel(springrep::Error::InvalidInput(
            "a zero-length mirror plane normal".into(),
        ))
    })?;
    let d = d / vec(normal).norm();
    // Reflection across the plane: x' = x - 2 (n . x + d) n.
    let m = [
        [1.0 - 2.0 * n.x * n.x, -2.0 * n.x * n.y, -2.0 * n.x * n.z],
        [-2.0 * n.y * n.x, 1.0 - 2.0 * n.y * n.y, -2.0 * n.y * n.z],
        [-2.0 * n.z * n.x, -2.0 * n.z * n.y, 1.0 - 2.0 * n.z * n.z],
    ];
    Ok(affine(
        shape,
        &Affine {
            m,
            t: n * (-2.0 * d),
        },
    )?)
}
