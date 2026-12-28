//! BAMG-style 2-D mesher (Gmsh algorithm 7), driven by a metric field.
//!
//! [`Bamg2D`] samples the metric once, at the centre of the outer boundary, and
//! meshes with the two axis-aligned sizes it asks for. The metric-space
//! adaptation of the original is not implemented.
//!
//! # Reference
//!
//! F. Hecht, "BAMG: bidimensional anisotropic mesh generator", INRIA draft, 1998.

use rmsh_model::Mesh;

use crate::planar_meshing::{mesh_domain_triangles, validate_domain};
use crate::traits::{Domain2D, MeshAlgoError, MeshParams, Mesher2D};

// ─── Metric field ─────────────────────────────────────────────────────────────

/// A 2×2 symmetric positive-definite Riemannian metric tensor evaluated at a
/// single point.
///
/// Stored as the upper-triangular entries `[m11, m12, m22]`.
///
/// The metric induces a local inner product: for a vector `v = (vx, vy)` the
/// metric-length is `sqrt( m11·vx² + 2·m12·vx·vy + m22·vy² )`.
#[derive(Debug, Clone, Copy)]
pub struct Metric2 {
    /// m11 (xx component).
    pub m11: f64,
    /// m12 (xy component, symmetric).
    pub m12: f64,
    /// m22 (yy component).
    pub m22: f64,
}

impl Metric2 {
    /// Construct an **isotropic** metric for a target edge length *h*.
    ///
    /// The resulting metric satisfies `M = (1/h²) * I`.
    pub fn isotropic(h: f64) -> Self {
        let inv_h2 = 1.0 / (h * h);
        Self {
            m11: inv_h2,
            m12: 0.0,
            m22: inv_h2,
        }
    }

    /// Construct an **anisotropic** metric from principal directions and sizes.
    ///
    /// * `h1`, `h2`: desired edge lengths along the two principal directions.
    /// * `angle_deg`: rotation angle of the first principal direction from the
    ///   x-axis (in degrees).
    pub fn anisotropic(h1: f64, h2: f64, angle_deg: f64) -> Self {
        let theta = angle_deg.to_radians();
        let (cos, sin) = (theta.cos(), theta.sin());
        let (l1, l2) = (1.0 / (h1 * h1), 1.0 / (h2 * h2));
        Self {
            m11: l1 * cos * cos + l2 * sin * sin,
            m12: (l1 - l2) * cos * sin,
            m22: l1 * sin * sin + l2 * cos * cos,
        }
    }

    /// Compute the metric length of a 2-D vector `v`.
    pub fn length(&self, v: [f64; 2]) -> f64 {
        let (vx, vy) = (v[0], v[1]);
        let val = self.m11 * vx * vx + 2.0 * self.m12 * vx * vy + self.m22 * vy * vy;
        val.max(0.0).sqrt()
    }
}

// ─── Metric sampler trait ─────────────────────────────────────────────────────

/// A spatially varying metric field *M(x, y)*.
///
/// Implement this trait to provide a custom anisotropic size field.
pub trait MetricField2D: Send + Sync {
    /// Evaluate the metric at the given point.
    fn metric_at(&self, x: f64, y: f64) -> Metric2;
}

/// A uniform (isotropic) metric field that returns the same [`Metric2`]
/// everywhere.
pub struct UniformMetricField {
    metric: Metric2,
}

impl UniformMetricField {
    pub fn new(h: f64) -> Self {
        Self {
            metric: Metric2::isotropic(h),
        }
    }
}

impl MetricField2D for UniformMetricField {
    fn metric_at(&self, _x: f64, _y: f64) -> Metric2 {
        self.metric
    }
}

// ─── Public struct ────────────────────────────────────────────────────────────

/// BAMG anisotropic 2-D mesher (Gmsh algorithm 7).
///
/// Accepts an optional [`MetricField2D`]; when none is provided a uniform
/// isotropic metric derived from [`MeshParams::element_size`] is used,
/// making the algorithm equivalent to an isotropic Delaunay mesher.
#[derive(Default)]
pub struct Bamg2D {
    /// Optional custom metric field.  `None` → isotropic from `MeshParams`.
    pub metric_field: Option<Box<dyn MetricField2D>>,
}

impl Bamg2D {
    pub fn new() -> Self {
        Self::default()
    }

    /// Attach a custom anisotropic metric field.
    pub fn with_metric(mut self, field: impl MetricField2D + 'static) -> Self {
        self.metric_field = Some(Box::new(field));
        self
    }
}

// ─── Trait implementation ─────────────────────────────────────────────────────

impl Mesher2D for Bamg2D {
    fn name(&self) -> &'static str {
        "BAMG Anisotropic 2D"
    }

    fn mesh_2d(&self, domain: &Domain2D, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        validate_domain(domain, params.element_size)?;
        let (sx, sy) = if let Some(field) = self.metric_field.as_deref() {
            let cx = domain.outer().iter().map(|p| p[0]).sum::<f64>() / domain.outer().len() as f64;
            let cy = domain.outer().iter().map(|p| p[1]).sum::<f64>() / domain.outer().len() as f64;
            let m = field.metric_at(cx, cy);
            let hx = (1.0 / m.m11.max(1e-12)).sqrt();
            let hy = (1.0 / m.m22.max(1e-12)).sqrt();
            (
                hx.min(params.max_size).max(params.min_size),
                hy.min(params.max_size).max(params.min_size),
            )
        } else {
            (
                params.element_size,
                (params.element_size * 0.866).max(params.min_size),
            )
        };
        mesh_domain_triangles(domain, sx, sy, 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bamg_metric_affects_density() {
        let domain = Domain2D::from_outer(vec![[0.0, 0.0], [3.0, 0.0], [3.0, 1.0], [0.0, 1.0]]);
        let params = MeshParams::with_size(0.5);
        let iso = Bamg2D::default().mesh_2d(&domain, &params).unwrap();
        let aniso = Bamg2D::default()
            .with_metric(UniformMetricField::new(0.2))
            .mesh_2d(&domain, &params)
            .unwrap();
        assert!(aniso.element_count() > iso.element_count());
    }
}
