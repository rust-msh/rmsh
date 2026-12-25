//! Per-run timing and mesh-quality metrics.

use serde::{Deserialize, Serialize};

use rmsh_algo::{inspect_volume_mesh, tet_quality_stats, tri_quality_stats};
use rmsh_model::Mesh;

/// The quality summary of one mesh, dimension-appropriate.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Quality {
    /// Triangles (2-D) or tetrahedra (3-D).
    pub elements: usize,
    /// 2-D: the smallest interior angle, degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_angle_deg: Option<f64>,
    /// 3-D: the smallest dihedral angle, degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_dihedral_deg: Option<f64>,
    /// The 95th percentile circumradius / shortest-edge ratio.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p95_radius_edge: Option<f64>,
    /// 3-D: the fraction of sliver-like tetrahedra.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sliver_fraction: Option<f64>,
    /// 2-D: the total triangle area.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_area: Option<f64>,
}

impl Quality {
    /// Measure `mesh` as a 2-D or 3-D mesh.
    pub fn measure(mesh: &Mesh, dim: u8) -> Self {
        if dim == 2 {
            let s = tri_quality_stats(mesh);
            Quality {
                elements: s.triangle_count,
                min_angle_deg: Some(s.min_angle_deg),
                min_dihedral_deg: None,
                p95_radius_edge: Some(s.p95_radius_edge),
                sliver_fraction: None,
                total_area: Some(s.total_area),
            }
        } else {
            let s = tet_quality_stats(mesh);
            Quality {
                elements: s.tet_count,
                min_angle_deg: None,
                min_dihedral_deg: Some(s.min_dihedral_deg),
                p95_radius_edge: Some(s.p95_radius_edge),
                sliver_fraction: Some(s.sliver_fraction),
                total_area: None,
            }
        }
    }
}

/// The complete metrics of one (case, implementation) run.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RunMetrics {
    /// The fastest repetition, milliseconds.
    pub time_min_ms: f64,
    /// The median repetition, milliseconds.
    pub time_median_ms: f64,
    pub nodes: usize,
    pub elements: usize,
    pub quality: Quality,
    /// The measured area or volume.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub measured: Option<f64>,
    /// The relative error against the analytic target.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<f64>,
}

/// Measure a mesh and combine it with its timing.
pub fn measure(
    mesh: &Mesh,
    dim: u8,
    expected: f64,
    time_min_ms: f64,
    time_median_ms: f64,
) -> RunMetrics {
    let quality = Quality::measure(mesh, dim);
    let measured = if dim == 2 {
        quality.total_area
    } else {
        Some(inspect_volume_mesh(mesh).volume)
    };
    let error = measured.map(|m| (m - expected).abs() / expected);
    RunMetrics {
        time_min_ms,
        time_median_ms,
        nodes: mesh.nodes.len(),
        elements: quality.elements,
        quality,
        measured,
        error,
    }
}

/// The min and median of a non-empty timing sample.
pub fn min_median(times: &[f64]) -> (f64, f64) {
    let mut sorted = times.to_vec();
    sorted.sort_by(f64::total_cmp);
    let min = sorted[0];
    let median = if sorted.len() % 2 == 1 {
        sorted[sorted.len() / 2]
    } else {
        let a = sorted[sorted.len() / 2 - 1];
        let b = sorted[sorted.len() / 2];
        (a + b) * 0.5
    };
    (min, median)
}
