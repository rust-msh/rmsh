//! Shared test geometry, mesh quality statistics and quality gates, used by the
//! regression tests (`tests/corpus.rs`), the benchmark and the meshers' quality
//! gate.
//!
//! [`QualityGate::roadmap_hard_gate`] is the target for volume meshes: minimum
//! dihedral angle ≥ 5°, p95 radius-edge ratio ≤ 2.0, at most 0.1% slivers.

use glam::DVec3;

use rmsh_model::{Element, ElementType, Mesh, Node};

use crate::geometry_source::{GeometryHit, GeometrySource};
use crate::mesh_quality_2d::min_angle_deg;
use crate::traits::Domain2D;
use crate::vec2::{dist, orient};

// ─── geometry helpers ─────────────────────────────────────────────────────────

/// CCW square ring with `segs_per_side` segments per side.
pub fn square_ring(half: f64, segs_per_side: usize) -> Vec<[f64; 2]> {
    let mut ring = Vec::with_capacity(segs_per_side * 4);
    let side = 2.0 * half;
    for k in 0..segs_per_side {
        let t = side * k as f64 / segs_per_side as f64;
        ring.push([-half + t, -half]);
    }
    for k in 0..segs_per_side {
        let t = side * k as f64 / segs_per_side as f64;
        ring.push([half, -half + t]);
    }
    for k in 0..segs_per_side {
        let t = side * k as f64 / segs_per_side as f64;
        ring.push([half - t, half]);
    }
    for k in 0..segs_per_side {
        let t = side * k as f64 / segs_per_side as f64;
        ring.push([-half, half - t]);
    }
    ring
}

/// A regular n-gon ring approximating a circle (clockwise when `cw` —
/// the hole-ring orientation [`Domain2D::with_hole`] consumes).
pub fn circle_ring(radius: f64, n: usize, cw: bool) -> Vec<[f64; 2]> {
    (0..n)
        .map(|k| {
            let t = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
            let t = if cw { -t } else { t };
            [radius * t.cos(), radius * t.sin()]
        })
        .collect()
}

/// Distance from a point to the nearest point of the radius-1 rim circle
/// at the origin (the plate family's feature).
pub fn rim_distance(p: [f64; 2]) -> f64 {
    let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
    if rho <= 0.0 {
        return 1.0;
    }
    (rho - 1.0).abs()
}

/// The analytic rim geometry source behind the graded prescription: a
/// radius-`radius` circle in the z=0 plane answering closest hits
/// everywhere and principal curvatures 1/r within `delta` of the rim,
/// None beyond.
#[derive(Debug, Clone)]
pub struct RimGeometrySource {
    pub radius: f64,
    pub delta: f64,
}

impl GeometrySource for RimGeometrySource {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit> {
        let rho = (query.x * query.x + query.y * query.y).sqrt();
        let point = if rho <= 0.0 {
            DVec3::new(self.radius, 0.0, 0.0)
        } else {
            let scale = self.radius / rho;
            DVec3::new(query.x * scale, query.y * scale, 0.0)
        };
        let normal = DVec3::new(point.x / self.radius, point.y / self.radius, 0.0);
        Some(GeometryHit {
            point,
            normal,
            uv: [point.y.atan2(point.x), 0.0],
        })
    }

    fn principal_curvatures(&self, query: DVec3) -> Option<[f64; 2]> {
        let hit = self.closest_hit(query)?;
        let d = query.distance(hit.point);
        if d <= self.delta {
            Some([1.0 / self.radius, 1.0 / self.radius])
        } else {
            None
        }
    }
}

/// The plate-with-hole corpus domain: ±5 square outer (6 segments per
/// side), radius-1 5-gon hole.
pub fn plate_with_hole_domain() -> Domain2D {
    Domain2D::from_outer(square_ring(5.0, 6)).with_hole(circle_ring(1.0, 5, true))
}

/// The concave L polygon (area 3.0) for the CDT family.
pub fn l_shape_polygon() -> Vec<[f64; 2]> {
    vec![
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ]
}

/// A quad-faced axis-aligned box surface (the 3-D families' input form).
pub fn box_surface(lo: [f64; 3], hi: [f64; 3]) -> Mesh {
    let mut mesh = Mesh::new();
    let corner_ids = [
        (1u64, [lo[0], lo[1], lo[2]]),
        (2, [hi[0], lo[1], lo[2]]),
        (3, [hi[0], hi[1], lo[2]]),
        (4, [lo[0], hi[1], lo[2]]),
        (5, [lo[0], lo[1], hi[2]]),
        (6, [hi[0], lo[1], hi[2]]),
        (7, [hi[0], hi[1], hi[2]]),
        (8, [lo[0], hi[1], hi[2]]),
    ];
    for (id, xyz) in corner_ids {
        mesh.add_node(Node::new(id, xyz[0], xyz[1], xyz[2]));
    }
    // outward-oriented quad faces (the multi-material classification and
    // the 3-D meshers consume the orientation)
    let faces: [(u64, Vec<u64>); 6] = [
        (1, vec![1, 4, 3, 2]), // z = lo (outward -z)
        (2, vec![5, 6, 7, 8]), // z = hi (outward +z)
        (3, vec![1, 2, 6, 5]), // y = lo (outward -y)
        (4, vec![2, 3, 7, 6]), // x = hi (outward +x)
        (5, vec![3, 4, 8, 7]), // y = hi (outward +y)
        (6, vec![4, 1, 5, 8]), // x = lo (outward -x)
    ];
    for (id, nodes) in faces {
        mesh.add_element(Element::new(id, ElementType::Quad4, nodes));
    }
    mesh
}

/// The nested-cubes multi-material fixture: unit outer cube, side-0.75
/// cavity at [0.1, 0.85]³ (volumes 0.578125 / 0.421875 exactly).
pub fn nested_cubes_surfaces() -> (Mesh, Mesh) {
    (
        box_surface([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        box_surface([0.1, 0.1, 0.1], [0.85, 0.85, 0.85]),
    )
}

// ─── quality statistics ───────────────────────────────────────────────────────

/// The 95th percentile of `values` (nearest-rank).
pub fn p95(mut values: Vec<f64>) -> f64 {
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    if values.is_empty() {
        return f64::INFINITY;
    }
    let idx = ((values.len() - 1) as f64 * 0.95).round() as usize;
    values[idx]
}

/// 2-D triangle-mesh quality: count, worst interior angle, the p95
/// circumradius/shortest-edge ratio (equilateral = 1/sqrt(3) ~ 0.577 —
/// as in the comparison with Gmsh), and the total area.
#[derive(Debug, Clone, PartialEq)]
pub struct TriQualityStats {
    pub triangle_count: usize,
    pub min_angle_deg: f64,
    pub p95_radius_edge: f64,
    pub total_area: f64,
}

/// Triangle-mesh quality over the `Triangle3` skeleton (degenerate
/// triangles count at angle 0 / infinite ratio — they are exactly what
/// the gate must catch).
pub fn tri_quality_stats(mesh: &Mesh) -> TriQualityStats {
    let pos = |id: u64| {
        let n = mesh.nodes.get(&id).expect("triangle node exists");
        [n.position.x, n.position.y]
    };
    let mut min_angle = f64::INFINITY;
    let mut ratios = Vec::new();
    let mut total_area = 0.0;
    let mut count = 0usize;
    for elem in &mesh.elements {
        if elem.etype != ElementType::Triangle3 || elem.node_ids.len() != 3 {
            continue;
        }
        let a = pos(elem.node_ids[0]);
        let b = pos(elem.node_ids[1]);
        let c = pos(elem.node_ids[2]);
        count += 1;
        min_angle = min_angle.min(min_angle_deg(a, b, c));
        let area2 = orient(a, b, c).abs();
        total_area += area2 * 0.5;
        let (la, lb, lc) = (dist(b, c), dist(c, a), dist(a, b));
        let l_min = la.min(lb).min(lc).max(1e-15);
        let circumradius = (la * lb * lc) / (2.0 * area2.max(1e-15));
        ratios.push(circumradius / l_min);
    }
    TriQualityStats {
        triangle_count: count,
        min_angle_deg: if min_angle.is_finite() {
            min_angle
        } else {
            0.0
        },
        p95_radius_edge: p95(ratios),
        total_area,
    }
}

pub use crate::mesh_optimize::{
    TetMeshQualityStats as TetQualityStats, mesh_quality_stats as tet_quality_stats,
    radius_edge_ratio_tet as tet_radius_edge_ratio,
};

// ─── gates ────────────────────────────────────────────────────────────────────

/// A quality gate over [`TetQualityStats`]. The ROADMAP hard gate is the
/// post-optimization target; families that do not meet it yet pin their
/// measured baseline as the regression bound and report the distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QualityGate {
    pub min_dihedral_deg: f64,
    pub p95_radius_edge: f64,
    pub max_sliver_fraction: f64,
}

impl QualityGate {
    /// The ROADMAP §1 post-optimization hard gate (5° / 2.0 / 0.1%).
    pub fn roadmap_hard_gate() -> Self {
        QualityGate {
            min_dihedral_deg: 5.0,
            p95_radius_edge: 2.0,
            max_sliver_fraction: 1.0e-3,
        }
    }

    /// The violated bounds, empty when the gate holds.
    pub fn violations(&self, stats: &TetQualityStats) -> Vec<String> {
        let mut out = Vec::new();
        if !matches!(
            stats.min_dihedral_deg.partial_cmp(&self.min_dihedral_deg),
            Some(std::cmp::Ordering::Greater | std::cmp::Ordering::Equal)
        ) {
            out.push(format!(
                "min dihedral {:.3} deg < gate {:.3}",
                stats.min_dihedral_deg, self.min_dihedral_deg
            ));
        }
        if !matches!(
            stats.p95_radius_edge.partial_cmp(&self.p95_radius_edge),
            Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
        ) {
            out.push(format!(
                "p95 radius-edge {:.3} > gate {:.3}",
                stats.p95_radius_edge, self.p95_radius_edge
            ));
        }
        if !matches!(
            stats.sliver_fraction.partial_cmp(&self.max_sliver_fraction),
            Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
        ) {
            out.push(format!(
                "sliver fraction {:.5} > gate {:.5}",
                stats.sliver_fraction, self.max_sliver_fraction
            ));
        }
        out
    }
}

/// One-line quality report for a run log or benchmark table.
pub fn format_tet_stats(name: &str, stats: &TetQualityStats) -> String {
    format!(
        "{name}: tets={}, min_dihedral={:.3} deg, p95_radius_edge={:.3}, sliver_frac={:.5}",
        stats.tet_count, stats.min_dihedral_deg, stats.p95_radius_edge, stats.sliver_fraction
    )
}

/// One-line quality report for a 2-D family.
pub fn format_tri_stats(name: &str, stats: &TriQualityStats) -> String {
    format!(
        "{name}: tris={}, min_angle={:.3} deg, p95_radius_edge={:.3}, area={:.6}",
        stats.triangle_count, stats.min_angle_deg, stats.p95_radius_edge, stats.total_area
    )
}
