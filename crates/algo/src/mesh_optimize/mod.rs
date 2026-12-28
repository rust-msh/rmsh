//! 3-D volume mesh quality: measures and local optimization passes, the 3-D
//! sibling of `crate::mesh_quality_2d`.
//!
//! # Measures (per tetrahedron)
//!
//! | measure | regular tetrahedron | degenerate |
//! |---|---|---|
//! | minimum dihedral angle (`min_dihedral_deg_tet`) | 70.53° | 0 |
//! | radius-edge ratio `R / l_min` (`radius_edge_ratio_tet`) | 0.6124 | `+∞` |
//! | scaled Jacobian (`scaled_jacobian_tet`) | 0.7071 | 0 |
//! | longest edge / inscribed diameter (`aspect_ratio_tet`) | 2.449 | `+∞` |
//!
//! A tetrahedron is a *sliver* when its minimum dihedral is below 6° and its
//! radius-edge ratio above 1.8 (`is_sliver_tet`).
//!
//! # Passes
//!
//! Every pass keeps all signed volumes positive and compares the worst
//! tetrahedron before and after by the pair (configured metric, radius-edge
//! ratio).
//!
//! * **Edge collapse** (`edge_collapse_pass`): short edges, under the link
//!   condition and a minimum-angle floor. A boundary endpoint survives; an
//!   edge with both ends on the boundary is kept.
//! * **2-3 swap** and **3-2 flip** (`edge_swap_pass`,
//!   `edge_removal_pass_3_2`): valid when the new (or removed) edge pierces
//!   the triangle it is exchanged with.
//! * **Edge removal** (`edge_removal_pass`): rings of four to seven
//!   tetrahedra get the best triangulation of their link polygon.
//! * **Node relocation** (`relocate_candidate_for_node`): a line search
//!   along each axis for free nodes whose star has a poor angle.
//!
//! There is no node insertion: splitting a poor tetrahedron makes its parts
//! worse. Input boundary edges are frozen, so the long face diagonals of a
//! coarsely triangulated box keep the p95 radius-edge ratio high whatever the
//! passes do.
//!
//! # Driver
//!
//! [`MeshQualityOptimizer::optimize_with_params`] runs rounds of collapse,
//! swaps and relocation until a round changes nothing or the worst
//! tetrahedron stops improving. Node ids are preserved, elements renumbered
//! `1..n`. The input must hold nothing but tetrahedra of non-zero volume.
//!
//! # Reference
//!
//! V. Parthasarathy, C. Graichen, K. Haber, "A comparison of element quality
//! measures", *Int. J. Numer. Methods Eng.* 36, 1993.
//! H. de Cougny, M. Shephard, "Parallel refinement and coarsening of
//! tetrahedral meshes", *Int. J. Numer. Methods Eng.* 41, 1998 (link
//! condition).
//! P.-L. George, H. Borouchaki, "Back to Edge Flips in 3 Dimensions",
//! *Proc. 12th Int. Meshing Roundtable*, 2003.
//! C. Geuzaine, J.-F. Remacle, "Gmsh", *Int. J. Numer. Methods Eng.* 79, 2009.

mod edge_removal;

pub(crate) use edge_removal::edge_removal_pass;

use std::collections::HashSet;

use rayon::prelude::*;
use rmsh_model::{Element, ElementType, Mesh, Node};

use crate::tet_mesh::{Tet, TetMesh};
use crate::traits::{MeshAlgoError, MeshOptimizer, MeshParams, OptimizeParams};
use crate::vec3::{cross, dist, dot, norm, sub};

// ─── Quality measures ─────────────────────────────────────────────────────────

/// Absolute volume epsilon for "zero-volume / degenerate" classification.
pub(crate) const VOL_EPS: f64 = 1e-15;

/// Signed volume of a tetrahedron: `((a-d) · ((b-d) × (c-d))) / 6`.
///
/// Positive for one orientation, negative for the reverse; the inversion
/// guard of every pass.
pub fn signed_volume_tet(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let ad = sub(a, d);
    let bd = sub(b, d);
    let cd = sub(c, d);
    dot(ad, cross(bd, cd)) / 6.0
}

/// Minimum dihedral angle of a tetrahedron over its 6 edges (degrees).
pub fn min_dihedral_deg_tet(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    // Every dihedral angle lies between two of the four faces; with the unit
    // normals `n` all outward (or all inward) its cosine is `-n_i . n_j`. The
    // smallest angle has the largest cosine, so one `acos` serves them all.
    let (ab, ac, ad) = (sub(b, a), sub(c, a), sub(d, a));
    let mut n = [
        cross(ab, ac),
        cross(ac, ad),
        cross(ad, ab),
        cross(sub(d, b), sub(c, b)),
    ];
    for v in &mut n {
        let l = norm(*v);
        if l < 1e-15 {
            return 0.0; // a degenerate face
        }
        *v = v.map(|x| x / l);
    }
    let mut min_dot = f64::INFINITY;
    for i in 0..4 {
        for j in (i + 1)..4 {
            min_dot = min_dot.min(dot(n[i], n[j]));
        }
    }
    (-min_dot).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Solve a 3x3 linear system by Gaussian elimination with partial pivoting.
fn solve_3x3(rows: [([f64; 3], f64); 3]) -> Option<[f64; 3]> {
    let mut a = rows.map(|([x, y, z], rhs)| [x, y, z, rhs]);
    for col in 0..3 {
        let mut pivot = col;
        for r in (col + 1)..3 {
            if a[r][col].abs() > a[pivot][col].abs() {
                pivot = r;
            }
        }
        if a[pivot][col].abs() < 1e-15 {
            return None;
        }
        if pivot != col {
            a.swap(pivot, col);
        }
        let inv = 1.0 / a[col][col];
        for j in col..4 {
            a[col][j] *= inv;
        }
        for r in 0..3 {
            if r == col {
                continue;
            }
            let f = a[r][col];
            for j in col..4 {
                a[r][j] -= f * a[col][j];
            }
        }
    }

    Some([a[0][3], a[1][3], a[2][3]])
}

/// Circumcentre of a tetrahedron; `None` when it is degenerate.
pub(crate) fn tetra_circumcenter([a, b, c, d]: [[f64; 3]; 4]) -> Option<[f64; 3]> {
    let row = |p| (sub(p, a), 0.5 * (dot(p, p) - dot(a, a)));
    solve_3x3([row(b), row(c), row(d)])
}

/// Radius-edge ratio `R / l_min`: circumsphere radius over the shortest edge.
///
/// `+INF` when the circumsphere does not exist (degenerate tet) or the
/// shortest edge is zero.
pub fn radius_edge_ratio_tet(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let pts = [a, b, c, d];
    let mut lmin = f64::MAX;
    for i in 0..4 {
        for j in (i + 1)..4 {
            let e = sub(pts[i], pts[j]);
            lmin = lmin.min(dot(e, e));
        }
    }
    let lmin = lmin.sqrt();
    if lmin < VOL_EPS {
        return f64::INFINITY;
    }
    match tetra_circumcenter([a, b, c, d]) {
        Some(cc) => dist(cc, a) / lmin,
        None => f64::INFINITY,
    }
}

/// A tetrahedron is a sliver when it is flat (minimum dihedral below 6 degrees)
/// and its radius-edge ratio exceeds 1.8.
pub fn is_sliver_tet(min_dihedral_deg: f64, radius_edge: f64) -> bool {
    min_dihedral_deg < 6.0 && radius_edge > 1.8
}

/// Scaled Jacobian (Knupp): the minimum over the 4 vertices of
/// `det(J_v) / (|e1||e2||e3|)` = `6V / (|e1||e2||e3|)` with the three edges
/// at that vertex. Zero for degenerate input.
pub fn scaled_jacobian_tet(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let vol6 = signed_volume_tet(a, b, c, d).abs() * 6.0;
    if vol6 <= VOL_EPS {
        return 0.0;
    }
    let pts = [a, b, c, d];
    let mut sj = f64::MAX;
    for v in 0..4 {
        let mut lens = [0.0; 3];
        for (k, w) in [(0, 1), (0, 2), (0, 3)].iter().enumerate() {
            let i = (v + w.0) % 4;
            let j = (v + w.1) % 4;
            lens[k] = norm(sub(pts[i], pts[j]));
        }
        if lens.iter().any(|&l| l < VOL_EPS) {
            return 0.0;
        }
        sj = sj.min(vol6 / (lens[0] * lens[1] * lens[2]));
    }
    sj
}

/// Aspect ratio: longest edge / (2 · inradius), `r_in = 3V / A_total`.
/// `+INF` for degenerate input.
pub fn aspect_ratio_tet(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let vol = signed_volume_tet(a, b, c, d).abs();
    if vol <= VOL_EPS {
        return f64::INFINITY;
    }
    let area = triangle_area3d(a, b, c)
        + triangle_area3d(a, b, d)
        + triangle_area3d(a, c, d)
        + triangle_area3d(b, c, d);
    if area <= VOL_EPS {
        return f64::INFINITY;
    }
    let r_in = 3.0 * vol / area;
    let pts = [a, b, c, d];
    let mut lmax: f64 = 0.0;
    for i in 0..4 {
        for j in (i + 1)..4 {
            lmax = lmax.max(norm(sub(pts[i], pts[j])));
        }
    }
    lmax / (2.0 * r_in)
}

/// Area of a 3-D triangle (half the cross-product norm).
fn triangle_area3d(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    norm(cross(sub(b, a), sub(c, a))) * 0.5
}

/// The quality score of one tetrahedron, in "goodness" polarity: **higher is
/// always better**, so badness-type measures enter negated.
fn tet_goodness_points(
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
    metric: QualityMetric,
) -> f64 {
    match metric {
        QualityMetric::MinAngle => min_dihedral_deg_tet(a, b, c, d),
        QualityMetric::RadiusEdgeRatio => -radius_edge_ratio_tet(a, b, c, d),
        QualityMetric::ScaledJacobian => scaled_jacobian_tet(a, b, c, d),
        QualityMetric::AspectRatio => -aspect_ratio_tet(a, b, c, d),
    }
}

/// Lexicographic quality tuple of an affected tet set: `(worst primary
/// goodness, worst secondary goodness)` where the secondary is the negative
/// of the worst (largest) radius-edge ratio — unless the metric is itself
/// radius-edge, in which case the secondary is the minimum dihedral.
/// `None` when a tet has no positive volume.
fn affected_quality(tm: &TetMesh, tets: &[[u32; 4]], metric: QualityMetric) -> Option<(f64, f64)> {
    worst_quality(tets.iter().map(|&t| tm.points(t)), metric)
}

/// [`affected_quality`] over the corner positions.
fn worst_quality(
    tets: impl Iterator<Item = [[f64; 3]; 4]>,
    metric: QualityMetric,
) -> Option<(f64, f64)> {
    if metric == QualityMetric::MinAngle {
        return worst_angle_and_ratio(tets);
    }
    let mut primary = f64::MAX;
    let mut secondary = f64::MAX;
    for pts in tets {
        if signed_volume_tet(pts[0], pts[1], pts[2], pts[3]) <= VOL_EPS {
            return None;
        }
        primary = primary.min(tet_goodness_points(pts[0], pts[1], pts[2], pts[3], metric));
        secondary = secondary.min(match metric {
            QualityMetric::RadiusEdgeRatio => min_dihedral_deg_tet(pts[0], pts[1], pts[2], pts[3]),
            _ => -radius_edge_ratio_tet(pts[0], pts[1], pts[2], pts[3]),
        });
    }
    Some((primary, secondary))
}

/// The [`QualityMetric::MinAngle`] tuple `(minimum dihedral, -maximum
/// radius-edge ratio)`: the relocation search evaluates little else, so the
/// volume, the angles and the circumradius of a tet share their cross
/// products, and the roots and the `acos` are taken once, of the extremes.
fn worst_angle_and_ratio(tets: impl Iterator<Item = [[f64; 3]; 4]>) -> Option<(f64, f64)> {
    let mut max_cos = f64::NEG_INFINITY;
    let mut max_ratio2 = f64::NEG_INFINITY;
    for [a, b, c, d] in tets {
        let (ab, ac, ad) = (sub(b, a), sub(c, a), sub(d, a));
        let (bc, bd, cd) = (sub(c, b), sub(d, b), sub(d, c));
        // the face normals, all outward or all inward
        let n = [cross(ab, ac), cross(ac, ad), cross(ad, ab), cross(bd, bc)];
        let det = dot(ab, n[1]); // minus six times the signed volume
        if -det / 6.0 <= VOL_EPS {
            return None;
        }
        let len = n.map(norm);
        for i in 0..4 {
            for j in (i + 1)..4 {
                let area2 = len[i] * len[j];
                let cos = if area2 > 0.0 {
                    -dot(n[i], n[j]) / area2
                } else {
                    1.0
                };
                max_cos = max_cos.max(cos);
            }
        }
        // the circumcentre relative to `a`, times `2 det`
        let (ab2, ac2, ad2) = (dot(ab, ab), dot(ac, ac), dot(ad, ad));
        let r = [0, 1, 2].map(|k| ab2 * n[1][k] + ac2 * n[2][k] + ad2 * n[0][k]);
        let shortest2 = [ac2, ad2, dot(bc, bc), dot(bd, bd), dot(cd, cd)]
            .into_iter()
            .fold(ab2, f64::min);
        max_ratio2 = max_ratio2.max(dot(r, r) / (4.0 * det * det * shortest2));
    }
    if max_cos == f64::NEG_INFINITY {
        return Some((f64::MAX, f64::MAX)); // no tets
    }
    Some((
        max_cos.clamp(-1.0, 1.0).acos().to_degrees(),
        -max_ratio2.sqrt(),
    ))
}

/// Strict lexicographic improvement of a quality tuple (both components are
/// goodness values: higher is better).
fn quality_tuple_better(new: (f64, f64), old: (f64, f64)) -> bool {
    (new.0 > old.0 + 1e-6) || ((new.0 - old.0).abs() <= 1e-6 && new.1 > old.1 + 1e-9)
}

/// The relative quality gain below which a node stays where it is.
const MIN_GAIN: f64 = 0.003;

/// An improvement worth a relocation: a relative gain of [`MIN_GAIN`] in the
/// primary, or in the secondary while the primary holds. Accepting anything
/// smaller keeps the nodes creeping forever, and with them every sweep at
/// full cost.
fn quality_tuple_gains(new: (f64, f64), old: (f64, f64)) -> bool {
    let gain = |new: f64, old: f64| new - old > MIN_GAIN * old.abs();
    gain(new.0, old.0) || (quality_tuple_holds(new, old) && gain(new.1, old.1))
}

/// Hold-or-improve: the primary may not degrade (beyond slack), and when it
/// is not strictly improving the secondary may not degrade either.
fn quality_tuple_holds(new: (f64, f64), old: (f64, f64)) -> bool {
    new.0 >= old.0 - 1e-6 && (new.0 > old.0 + 1e-6 || new.1 >= old.1 - 1e-9)
}

/// Sliver-relaxed acceptance (also used by `local_flips`): the secondary
/// (radius-edge) must improve strongly (>= 30% reduction of the worst
/// ratio) while the primary degrades by at most 30% of its magnitude. This
/// unlocks flips over corner-to-corner boundary diagonals that no strictly
/// improving local move can touch.
fn quality_tuple_sliver_relaxed(new: (f64, f64), old: (f64, f64)) -> bool {
    if old.1 >= f64::MAX / 2.0 || new.1 >= f64::MAX / 2.0 {
        return false;
    }
    // secondary holds -max_ratio: improvement means new.1 > old.1
    let ratio_old = -old.1;
    let ratio_new = -new.1;
    ratio_new < ratio_old * 0.7 && new.0 >= old.0 - 0.3 * old.0.abs()
}

// ─── Aggregate stats ──────────────────────────────────────────────────────────

/// Aggregate quality statistics of a tetrahedral mesh.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TetMeshQualityStats {
    /// Minimum dihedral angle over all tets (degrees).
    pub min_dihedral_deg: f64,
    /// 95th percentile of the radius-edge ratio distribution.
    pub p95_radius_edge: f64,
    /// Fraction of sliver-like tets (`is_sliver_tet`).
    pub sliver_fraction: f64,
    /// Number of valid (positive-volume) tets.
    pub tet_count: usize,
}

impl TetMeshQualityStats {
    /// From the minimum dihedral angle and radius-edge ratio of every tet.
    pub(crate) fn from_shapes(shapes: impl IntoIterator<Item = (f64, f64)>) -> Self {
        let mut min_dihedral = f64::INFINITY;
        let mut ratios = Vec::new();
        let mut slivers = 0usize;
        for (dihedral, ratio) in shapes {
            min_dihedral = min_dihedral.min(dihedral);
            ratios.push(ratio);
            slivers += usize::from(is_sliver_tet(dihedral, ratio));
        }
        let tet_count = ratios.len();
        if tet_count == 0 {
            return Self {
                min_dihedral_deg: 0.0,
                p95_radius_edge: f64::INFINITY,
                sliver_fraction: 1.0,
                tet_count,
            };
        }
        Self {
            min_dihedral_deg: min_dihedral,
            p95_radius_edge: crate::corpus::p95(ratios),
            sliver_fraction: slivers as f64 / tet_count as f64,
            tet_count,
        }
    }
}

/// The minimum dihedral angle and radius-edge ratio of `e`; `None` when it is
/// no tetrahedron, misses a node, or has no volume.
pub(crate) fn tet_shape(mesh: &Mesh, e: &Element) -> Option<(f64, f64)> {
    if e.etype != ElementType::Tetrahedron4 || e.node_ids.len() != 4 {
        return None;
    }
    let mut pts = [[0.0; 3]; 4];
    for (p, id) in pts.iter_mut().zip(&e.node_ids) {
        let node = mesh.nodes.get(id)?;
        *p = [node.position.x, node.position.y, node.position.z];
    }
    let [a, b, c, d] = pts;
    (signed_volume_tet(a, b, c, d).abs() >= VOL_EPS).then(|| {
        (
            min_dihedral_deg_tet(a, b, c, d),
            radius_edge_ratio_tet(a, b, c, d),
        )
    })
}

/// Compute [`TetMeshQualityStats`] over the tetrahedra of `mesh` with volume.
pub fn mesh_quality_stats(mesh: &Mesh) -> TetMeshQualityStats {
    TetMeshQualityStats::from_shapes(mesh.elements.iter().filter_map(|e| tet_shape(mesh, e)))
}

// ─── Metric / config ──────────────────────────────────────────────────────────

/// The quality measure used to score elements and guide optimization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum QualityMetric {
    /// Minimum dihedral angle over the 6 edges of the tet, in degrees.
    /// Range `(0°, 70.5288°]` for the regular tetrahedron. (For 2-D triangles
    /// the corresponding measure set lives in `crate::mesh_quality_2d`.)
    #[default]
    MinAngle,

    /// Radius-edge ratio `R / l_min` (3-D only).
    ///
    /// Regular tet: `sqrt(6)/4 ≈ 0.6124`. Degenerate tet → `+∞`. Badness-type:
    /// lower is better.
    RadiusEdgeRatio,

    /// Scaled Jacobian (Knupp): min over vertices of `6V/(|e1||e2||e3|)`.
    /// Regular tet: `1/sqrt(2) ≈ 0.7071`. Inverted element < 0 (0 after the
    /// driver's degenerate guard).
    ScaledJacobian,

    /// Aspect ratio: longest edge / inscribed sphere diameter.
    /// Regular tet: `sqrt(6) ≈ 2.449`. Badness-type: lower is better.
    AspectRatio,
}

// ─── Enabled operations ───────────────────────────────────────────────────────

/// Controls which local mesh-modification operators are active and the
/// thresholds they use. See the module docs for the pass contracts.
#[derive(Debug, Clone)]
pub struct OptimizeConfig {
    /// Quality measure to maximise.
    pub metric: QualityMetric,

    /// Allow 2-3 edge swaps across interior faces (bistellar flips).
    pub edge_swap: bool,

    /// Allow quality-gated node relocation (volume-weighted Laplacian).
    pub laplacian_smooth: bool,

    /// Allow edge collapse of short edges.
    pub edge_collapse: bool,

    /// Quality cutoff in the natural units of [`Self::metric`]: the collapse
    /// quality floor derives from it (`clamp(threshold/10, 0.5°, 5°)`).
    /// For `MinAngle` this is the dihedral angle in degrees (default 20°:
    /// tets with min dihedral below 20° count as poor). For `RadiusEdgeRatio`
    /// / `AspectRatio` it is the badness cutoff (above = poor); for
    /// `ScaledJacobian` it is in scaled-Jacobian units.
    pub threshold: f64,

    /// Edge-length collapse threshold. `0.0` (default) = automatic:
    /// `MeshParams::min_size` when mesh params are available via
    /// [`MeshQualityOptimizer::optimize_with_params`], otherwise `0.5 ×` the
    /// mean edge length of the mesh.
    pub collapse_threshold: f64,
}

impl Default for OptimizeConfig {
    fn default() -> Self {
        Self {
            metric: QualityMetric::MinAngle,
            edge_swap: true,
            laplacian_smooth: true,
            edge_collapse: true,
            threshold: 20.0, // degrees
            collapse_threshold: 0.0,
        }
    }
}

// ─── Run statistics ───────────────────────────────────────────────────────────

/// Counters of the operations a single optimize run accepted.
///
/// Every mesh change is accounted for by exactly one counter, so tests can
/// pin the identity
/// `nodes_after == nodes_before - collapses` and
/// `elements_after == elements_before + face_swaps_2_3 - edge_flips_3_2
///  + tets_added_by_removal - tets_removed_by_collapse`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OptimizeStats {
    /// Rounds actually executed (before early stop).
    pub rounds: usize,
    /// Edge collapses accepted (one node removed per collapse).
    pub collapses: usize,
    /// Tets deleted by collapses (the edge rings).
    pub tets_removed_by_collapse: usize,
    /// 2-3 swaps accepted (net +1 tet each).
    pub face_swaps_2_3: usize,
    /// 3-2 edge flips accepted (net -1 tet each).
    pub edge_flips_3_2: usize,
    /// Edges with a ring of four to seven tets removed.
    pub edge_removals: usize,
    /// Tets those removals added (a ring of `n` becomes `2 (n - 2)`).
    pub tets_added_by_removal: usize,
    /// Nodes whose position changed in relocation passes.
    pub relocations_accepted: usize,
}

// ─── Public struct ────────────────────────────────────────────────────────────

/// General 3-D mesh quality optimizer.
///
/// Runs collapse → swap → relocation rounds over the
/// compact tet-mesh representation, every operation acceptance-gated by the
/// configured [`QualityMetric`]. See the module docs for the pass contracts.
#[derive(Debug, Clone, Default)]
pub struct MeshQualityOptimizer {
    /// Configuration controlling which operations are active.
    pub config: OptimizeConfig,
}

impl MeshQualityOptimizer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_config(mut self, config: OptimizeConfig) -> Self {
        self.config = config;
        self
    }

    /// Optimize `mesh`, taking the round count from
    /// [`MeshParams::optimize_passes`] and the collapse threshold from
    /// [`MeshParams::min_size`] (unless [`OptimizeConfig::collapse_threshold`]
    /// overrides it). Returns the accepted-operation statistics.
    pub fn optimize_with_params(
        &self,
        mesh: &mut Mesh,
        params: &OptimizeParams,
        mesh_params: &MeshParams,
    ) -> Result<OptimizeStats, MeshAlgoError> {
        self.run(
            mesh,
            params,
            mesh_params.optimize_passes,
            mesh_params.min_size,
        )
    }

    fn run(
        &self,
        mesh: &mut Mesh,
        params: &OptimizeParams,
        rounds: u32,
        min_size: f64,
    ) -> Result<OptimizeStats, MeshAlgoError> {
        let metric = self.config.metric;
        optimize_rounds(
            mesh,
            &self.config,
            params,
            rounds,
            min_size,
            |tm, incidence, free| {
                relocate_until_stable(tm, incidence, metric, |tm, state| {
                    relocate_pass(tm, free, metric, state)
                })
            },
        )
    }
}

/// The rounds of [`MeshQualityOptimizer`], shared with the parallel
/// optimization layer of `hxt_3d`, which supplies its own `relocate` (called
/// once per round with the free nodes; returns the number of moves).
pub(crate) fn optimize_rounds(
    mesh: &mut Mesh,
    config: &OptimizeConfig,
    params: &OptimizeParams,
    rounds: u32,
    min_size: f64,
    mut relocate: impl FnMut(&mut TetMesh, &Incidence, &[u32]) -> usize,
) -> Result<OptimizeStats, MeshAlgoError> {
    let mut stats = OptimizeStats::default();
    if rounds == 0 {
        return Ok(stats);
    }
    check_tet_mesh(mesh)?;
    let mut tm = TetMesh::from_mesh(mesh);
    normalize_orientations(&mut tm)?;
    let incidence = &mut Incidence::new(&tm);

    let metric = config.metric;
    let floor_deg = (config.threshold * 0.1).clamp(0.5, 5.0);
    let collapse_threshold = if config.collapse_threshold > 0.0 {
        config.collapse_threshold
    } else if min_size > 0.0 {
        min_size
    } else {
        0.5 * mean_edge_length(&tm, incidence)
    };

    let mut worst = mesh_worst_quality_tuple(&tm, metric);
    for round in 1..=rounds as usize {
        stats.rounds = round;
        let before = stats;
        if config.edge_collapse {
            let out = edge_collapse_pass(
                &mut tm,
                incidence,
                |a, b| dist(a, b) < collapse_threshold,
                floor_deg,
                config.threshold,
            );
            stats.collapses += out.collapses;
            stats.tets_removed_by_collapse += out.tets_removed;
        }
        if config.edge_swap {
            stats.face_swaps_2_3 += edge_swap_pass(&mut tm, incidence, metric);
            stats.edge_flips_3_2 += edge_removal_pass_3_2(&mut tm, incidence, metric);
            let out = edge_removal_pass(&mut tm, incidence, metric);
            stats.edge_removals += out.removals;
            stats.tets_added_by_removal += out.tets_added;
        }
        if config.laplacian_smooth {
            let free = free_nodes(incidence, params.move_boundary_nodes);
            stats.relocations_accepted += relocate(&mut tm, incidence, &free);
        }

        let now = mesh_worst_quality_tuple(&tm, metric);
        let stalled =
            now.0 - worst.0 < params.tolerance && now.1 - worst.1 < params.tolerance * 1e-3;
        worst = now;
        if stats == before || stalled {
            break;
        }
    }

    write_back(&tm, mesh);
    Ok(stats)
}

/// Repeat the relocation `sweep` until no node moves (at most eight times).
/// Returns the number of moves.
pub(crate) fn relocate_until_stable(
    tm: &mut TetMesh,
    incidence: &Incidence,
    metric: QualityMetric,
    mut sweep: impl FnMut(&mut TetMesh, &mut Relocation) -> usize,
) -> usize {
    let mut state = Relocation::new(tm, incidence, metric);
    let mut total = 0;
    for _ in 0..8 {
        let moved = sweep(tm, &mut state);
        total += moved;
        if moved == 0 {
            break;
        }
    }
    total
}

// ─── Trait implementation ─────────────────────────────────────────────────────

impl MeshOptimizer for MeshQualityOptimizer {
    fn name(&self) -> &'static str {
        "Mesh Quality Optimizer"
    }

    fn optimize(&self, mesh: &mut Mesh, params: &OptimizeParams) -> Result<(), MeshAlgoError> {
        self.run(mesh, params, params.iterations, 0.0).map(|_| ())
    }
}

// ─── TetMesh plumbing ─────────────────────────────────────────────────────────

/// Re-orient every tet to positive signed volume; error on zero-volume tets.
/// Zero is relative to the tet's own size where that is small: a sound tet
/// with edges of `1e-5` has a volume of about [`VOL_EPS`].
///
/// Returns the number of tets whose node order was flipped.
pub(crate) fn normalize_orientations(tm: &mut TetMesh) -> Result<usize, MeshAlgoError> {
    let mut flipped = 0usize;
    for tet in &mut tm.tets {
        let a = tm.nodes[tet.nodes[0] as usize];
        let b = tm.nodes[tet.nodes[1] as usize];
        let c = tm.nodes[tet.nodes[2] as usize];
        let d = tm.nodes[tet.nodes[3] as usize];
        let v = signed_volume_tet(a, b, c, d);
        let longest = [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)]
            .iter()
            .map(|&(p, q)| dist(p, q))
            .fold(0.0, f64::max);
        let eps = VOL_EPS * longest.powi(3).min(1.0);
        if v < -eps {
            tet.nodes.swap(2, 3);
            flipped += 1;
        } else if v <= eps {
            return Err(MeshAlgoError::Generation(format!(
                "degenerate (zero-volume) tetrahedron with nodes {:?}",
                tet.nodes
            )));
        }
    }
    Ok(flipped)
}

/// Fails unless `mesh` consists of tetrahedra.
pub(crate) fn check_tet_mesh(mesh: &Mesh) -> Result<(), MeshAlgoError> {
    if mesh.elements.is_empty() {
        return Err(MeshAlgoError::InvalidInput(
            "volume optimizer requires tetrahedral elements; mesh has none".to_string(),
        ));
    }
    for e in &mesh.elements {
        if e.etype != ElementType::Tetrahedron4 || e.node_ids.len() != 4 {
            return Err(MeshAlgoError::InvalidInput(format!(
                "volume optimizer requires a pure Tetrahedron4 mesh; element {} is {:?}",
                e.id, e.etype
            )));
        }
    }
    Ok(())
}

/// Replace the nodes and elements of `mesh` by those of `tm`.
pub(crate) fn write_back(tm: &TetMesh, mesh: &mut Mesh) {
    let mut rebuilt = tetmesh_to_mesh_referenced(tm);
    rebuilt.physical_names = std::mem::take(&mut mesh.physical_names);
    rebuilt.periodic = std::mem::take(&mut mesh.periodic);
    *mesh = rebuilt;
}

/// Convert back to a public `Mesh`, dropping orphan nodes (no tet references
/// them — collapse leftovers) and renumbering elements `1..n`. Node IDs are
/// preserved.
fn tetmesh_to_mesh_referenced(tm: &TetMesh) -> Mesh {
    let mut referenced = vec![false; tm.nodes.len()];
    for tet in &tm.tets {
        for &n in &tet.nodes {
            referenced[n as usize] = true;
        }
    }
    let mut mesh = Mesh::new();
    for (i, coord) in tm.nodes.iter().enumerate() {
        if !referenced[i] {
            continue;
        }
        mesh.add_node(Node::new(tm.node_ids[i], coord[0], coord[1], coord[2]));
    }
    for (elem_id, tet) in tm.tets.iter().enumerate() {
        mesh.add_element(Element::new(
            (elem_id + 1) as u64,
            ElementType::Tetrahedron4,
            vec![
                tm.node_ids[tet.nodes[0] as usize],
                tm.node_ids[tet.nodes[1] as usize],
                tm.node_ids[tet.nodes[2] as usize],
                tm.node_ids[tet.nodes[3] as usize],
            ],
        ));
    }
    mesh
}

/// Free nodes for relocation: all referenced nodes, minus the boundary set
/// unless `move_boundary` allows moving boundary nodes.
pub(crate) fn free_nodes(incidence: &Incidence, move_boundary: bool) -> Vec<u32> {
    (0..incidence.of_node.len() as u32)
        .filter(|&n| !incidence.tets_of(n).is_empty())
        .filter(|&n| move_boundary || !incidence.on_boundary(n))
        .collect()
}

/// The six edges of a tetrahedron as sorted keys.
fn tet_edges([a, b, c, d]: [u32; 4]) -> [[u32; 2]; 6] {
    [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]].map(|[a, b]| [a.min(b), a.max(b)])
}

/// Which tetrahedra are worth changing the connectivity for: those with an angle
/// below [`FLIP_ANGLE_DEG`] or a radius-edge ratio above [`FLIP_RATIO`] (Gmsh has
/// an `OptimizeThreshold` too), or all of them when the metric is not the angle.
fn poor_tets(tm: &TetMesh, metric: QualityMetric) -> Vec<bool> {
    let good = |t: &Tet| {
        worst_angle_and_ratio(std::iter::once(tm.points(t.nodes)))
            .is_some_and(|(angle, ratio)| angle >= FLIP_ANGLE_DEG && -ratio <= FLIP_RATIO)
    };
    tm.tets
        .par_iter()
        .map(|t| metric != QualityMetric::MinAngle || !good(t))
        .collect()
}

/// The edges of the poor tetrahedra, sorted.
fn poor_edges(tm: &TetMesh, metric: QualityMetric) -> Vec<[u32; 2]> {
    let mut edges: Vec<[u32; 2]> = tm
        .tets
        .iter()
        .zip(poor_tets(tm, metric))
        .filter(|(_, poor)| *poor)
        .flat_map(|(t, _)| tet_edges(t.nodes))
        .collect();
    edges.par_sort_unstable();
    edges.dedup();
    edges
}

/// Mean edge length over the unique edges.
fn mean_edge_length(tm: &TetMesh, incidence: &Incidence) -> f64 {
    let lengths: Vec<f64> = incidence
        .edges(tm)
        .into_par_iter()
        .map(|[a, b]| dist(tm.nodes[a as usize], tm.nodes[b as usize]))
        .collect();
    lengths.iter().sum::<f64>() / lengths.len().max(1) as f64
}

/// Global worst lexicographic quality tuple over all tets — the driver's
/// convergence signal.
fn mesh_worst_quality_tuple(tm: &TetMesh, metric: QualityMetric) -> (f64, f64) {
    tm.tets
        .par_chunks(4096)
        .map(|tets| worst_quality(tets.iter().map(|t| tm.points(t.nodes)), metric))
        .try_reduce(
            || (f64::MAX, f64::MAX),
            |a, b| Some((a.0.min(b.0), a.1.min(b.1))),
        )
        .unwrap_or((f64::MAX, f64::MAX))
}

/// Node → incident tets, kept current through the topology edits of all passes
/// so that every candidate costs its star instead of a scan of the whole mesh.
///
/// It owns the edits: they reproduce the `swap_remove` / `push` order of the
/// tet table exactly.
pub(crate) struct Incidence {
    of_node: Vec<Vec<u32>>,
    /// Whether the node is on a face of a single tet. No pass changes that.
    boundary: Vec<bool>,
}

impl Incidence {
    pub(crate) fn new(tm: &TetMesh) -> Self {
        let mut valence = vec![0usize; tm.nodes.len()];
        for n in tm.tets.iter().flat_map(|t| t.nodes) {
            valence[n as usize] += 1;
        }
        let mut of_node: Vec<Vec<u32>> = valence.into_iter().map(Vec::with_capacity).collect();
        for (ti, tet) in tm.tets.iter().enumerate() {
            for &n in &tet.nodes {
                of_node[n as usize].push(ti as u32);
            }
        }
        let mut out = Self {
            boundary: vec![false; of_node.len()],
            of_node,
        };
        let open: Vec<[u32; 3]> = (0..tm.tets.len() as u32)
            .into_par_iter()
            .flat_map_iter(|ti| (0..4).map(move |fi| (ti, fi)))
            .filter(|&(ti, fi)| out.across(tm, ti, fi).is_none())
            .map(|(ti, fi)| tm.face_nodes(ti as usize, fi))
            .collect();
        for n in open.into_iter().flatten() {
            out.boundary[n as usize] = true;
        }
        out
    }

    pub(crate) fn on_boundary(&self, x: u32) -> bool {
        self.boundary[x as usize]
    }

    /// The tet on the other side of face `fi` of `ti`.
    fn across(&self, tm: &TetMesh, ti: u32, fi: usize) -> Option<u32> {
        let face = tm.face_nodes(ti as usize, fi);
        let fewest = face.into_iter().min_by_key(|&n| self.tets_of(n).len())?;
        let mut others = self.tets_of(fewest).iter().copied().filter(|&t| {
            let nodes = &tm.tets[t as usize].nodes;
            t != ti && face.iter().all(|n| nodes.contains(n))
        });
        others.next().filter(|_| others.next().is_none())
    }

    /// The edges of the mesh as sorted `[min, max]` keys in ascending order.
    fn edges(&self, tm: &TetMesh) -> Vec<[u32; 2]> {
        (0..self.of_node.len() as u32)
            .into_par_iter()
            .flat_map_iter(|a| {
                let mut ends: Vec<u32> = (self.tets_of(a).iter())
                    .flat_map(|&t| tm.tets[t as usize].nodes)
                    .filter(|&b| b > a)
                    .collect();
                ends.sort_unstable();
                ends.dedup();
                ends.into_iter().map(move |b| [a, b])
            })
            .collect()
    }

    pub(crate) fn tets_of(&self, x: u32) -> &[u32] {
        &self.of_node[x as usize]
    }

    /// The tets containing every node of `nodes`, in ascending index order.
    fn tets_with(&self, tm: &TetMesh, nodes: &[u32]) -> Vec<u32> {
        let Some(fewest) = nodes.iter().min_by_key(|&&n| self.tets_of(n).len()) else {
            return Vec::new();
        };
        let mut out: Vec<u32> = self
            .tets_of(*fewest)
            .iter()
            .copied()
            .filter(|&ti| {
                let tet = &tm.tets[ti as usize].nodes;
                nodes.iter().all(|n| tet.contains(n))
            })
            .collect();
        out.sort_unstable();
        out
    }

    /// Nodes sharing a tet with `x`, excluding `x` itself.
    fn neighbors(&self, tm: &TetMesh, x: u32) -> HashSet<u32> {
        self.tets_of(x)
            .iter()
            .flat_map(|&ti| tm.tets[ti as usize].nodes)
            .filter(|&n| n != x)
            .collect()
    }

    /// Remove `tets` (ascending), highest index first, each by `swap_remove`.
    fn remove(&mut self, tm: &mut TetMesh, tets: &[u32]) {
        for &ti in tets.iter().rev() {
            for n in tm.tets[ti as usize].nodes {
                self.of_node[n as usize].retain(|&t| t != ti);
            }
            let last = tm.tets.len() as u32 - 1;
            if ti != last {
                for n in tm.tets[last as usize].nodes {
                    for t in &mut self.of_node[n as usize] {
                        if *t == last {
                            *t = ti;
                        }
                    }
                }
            }
            tm.tets.swap_remove(ti as usize);
        }
    }

    fn push(&mut self, tm: &mut TetMesh, nodes: [u32; 4]) {
        let ti = tm.tets.len() as u32;
        for n in nodes {
            self.of_node[n as usize].push(ti);
        }
        tm.tets.push(Tet { nodes });
    }

    /// Retarget every reference to `from` at `to` (no tet may hold both).
    fn merge(&mut self, tm: &mut TetMesh, from: u32, to: u32) {
        let moved = std::mem::take(&mut self.of_node[from as usize]);
        for &ti in &moved {
            for n in &mut tm.tets[ti as usize].nodes {
                if *n == from {
                    *n = to;
                }
            }
        }
        self.of_node[to as usize].extend(moved);
    }
}

// ─── Pass 1: edge collapse ────────────────────────────────────────────────────

/// Outcome of one collapse pass.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct CollapseOutcome {
    pub(crate) collapses: usize,
    pub(crate) tets_removed: usize,
}

/// Collapse every edge that `is_short` whose merge passes the link
/// condition and the geometric gates. Sweeps repeat until no collapse is
/// accepted (cap 16).
pub(crate) fn edge_collapse_pass(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    is_short: impl Fn([f64; 3], [f64; 3]) -> bool + Sync,
    floor_deg: f64,
    target_deg: f64,
) -> CollapseOutcome {
    let mut out = CollapseOutcome::default();
    for _sweep in 0..16 {
        let mut short = incidence.edges(tm);
        short = (short.into_par_iter())
            .filter(|&[u, v]| is_short(tm.nodes[u as usize], tm.nodes[v as usize]))
            .collect();
        let mut accepted = 0usize;

        for [u, v] in short {
            // Current edge ring: all tets containing both endpoints. A
            // manifold interior edge has a ring of >= 3 tets.
            let ring = incidence.tets_with(tm, &[u, v]);
            if ring.len() < 3 {
                continue;
            }
            let ub = incidence.on_boundary(u);
            let vb = incidence.on_boundary(v);
            if ub && vb {
                // Both endpoints on the boundary: never collapsed (v1
                // documented limitation — keeps the domain boundary intact).
                continue;
            }
            // Survivor choice: the boundary endpoint when there is exactly
            // one; otherwise the higher-valence endpoint (tie: lower index).
            let (keep, remove) = if ub {
                (u, v)
            } else if vb {
                (v, u)
            } else {
                let cu = incidence.tets_of(u).len();
                let cv = incidence.tets_of(v).len();
                if cu > cv || (cu == cv && u < v) {
                    (u, v)
                } else {
                    (v, u)
                }
            };

            // Link condition (vertex-link form): the common neighbours of the
            // endpoints must be exactly the apex set of the ring.
            let n_keep = incidence.neighbors(tm, keep);
            let n_remove = incidence.neighbors(tm, remove);
            let common: HashSet<u32> = n_keep.intersection(&n_remove).copied().collect();
            let mut apexes: HashSet<u32> = HashSet::new();
            for &ti in &ring {
                for &n in tm.tets[ti as usize].nodes.iter() {
                    if n != keep && n != remove {
                        apexes.insert(n);
                    }
                }
            }
            if common != apexes {
                continue;
            }

            // Geometric simulation: every tet the merge retargets (contains
            // `remove`, outside the ring) must keep positive volume and at
            // least `floor_deg` minimum dihedral.
            // Beyond the floor it must not undo what the other passes gained:
            // below `target_deg` the merge may not be worse than what it
            // replaces. (`keep`'s own tets do not change.)
            let before = incidence
                .tets_of(remove)
                .iter()
                .map(|&ti| {
                    let [a, b, c, d] = tm.tets[ti as usize].nodes.map(|n| tm.nodes[n as usize]);
                    min_dihedral_deg_tet(a, b, c, d)
                })
                .fold(target_deg, f64::min);
            let bound = floor_deg.max(before);
            let ok = incidence
                .tets_of(remove)
                .iter()
                .filter(|ti| !ring.contains(ti))
                .all(|&ti| {
                    let nodes = tm.tets[ti as usize].nodes;
                    let [a, b, c, d] =
                        nodes.map(|n| tm.nodes[if n == remove { keep } else { n } as usize]);
                    signed_volume_tet(a, b, c, d) > VOL_EPS
                        && min_dihedral_deg_tet(a, b, c, d) >= bound
                });
            if !ok {
                continue;
            }

            // Apply: delete the ring, retarget `remove` → `keep`.
            incidence.remove(tm, &ring);
            incidence.merge(tm, remove, keep);
            accepted += 1;
            out.tets_removed += ring.len();
        }
        out.collapses += accepted;
        if accepted == 0 {
            break;
        }
    }
    out
}

// ─── Pass 2: 2-3 edge swap ────────────────────────────────────────────────────

/// Validity of the 2-3 flip: the segment between the two apexes must strictly
/// pierce the interior of the removed shared face (the new edge lies inside
/// the union of the two tets). Direct segment-triangle form of the
/// in-circumsphere predicate; `false` for coplanar / grazing configurations.
/// Shared with `crate::local_flips::optimize_local_face_flips`, whose 2-3 and
/// 3-2 candidate loops must apply the same bistellar validity condition.
pub(crate) fn segment_pierces_triangle(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> bool {
    let n = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]));
    let ln = norm(n);
    if ln < 1e-15 {
        return false;
    }
    let d0 = dot(sub(p, tri[0]), n);
    let d1 = dot(sub(q, tri[0]), n);
    if d0 * d1 >= 0.0 {
        return false; // same side (or touching the plane): no strict piercing
    }
    let t = d0 / (d0 - d1);
    let hit = [
        p[0] + t * (q[0] - p[0]),
        p[1] + t * (q[1] - p[1]),
        p[2] + t * (q[2] - p[2]),
    ];
    // Barycentric coordinates of `hit` in the triangle (Cramer form).
    let v0 = sub(tri[1], tri[0]);
    let v1 = sub(tri[2], tri[0]);
    let v2 = sub(hit, tri[0]);
    let d00 = dot(v0, v0);
    let d01 = dot(v0, v1);
    let d11 = dot(v1, v1);
    let d20 = dot(v2, v0);
    let d21 = dot(v2, v1);
    let den = d00 * d11 - d01 * d01;
    if den.abs() < 1e-30 {
        return false;
    }
    let bc_u = (d11 * d20 - d01 * d21) / den;
    let bc_v = (d00 * d21 - d01 * d20) / den;
    const INSIDE_EPS: f64 = 1e-12;
    bc_u > INSIDE_EPS && bc_v > INSIDE_EPS && bc_u + bc_v < 1.0 - INSIDE_EPS
}

/// Locate the current tets sharing `face` (as a node set), one containing
/// `apex_a`, the other `apex_b`. Returns their indices or `None`.
fn find_face_pair(
    tm: &TetMesh,
    incidence: &Incidence,
    face: [u32; 3],
    apex_a: u32,
    apex_b: u32,
) -> Option<(u32, u32)> {
    let mut ti = None;
    let mut tj = None;
    for i in incidence.tets_with(tm, &face) {
        let nodes = &tm.tets[i as usize].nodes;
        if nodes.contains(&apex_a) {
            ti = Some(i);
        } else if nodes.contains(&apex_b) {
            tj = Some(i);
        }
        if ti.is_some() && tj.is_some() {
            break;
        }
    }
    match (ti, tj) {
        (Some(a), Some(b)) => Some((a, b)),
        _ => None,
    }
}

/// 2-3 swap pass: up to 8 sweeps over the interior faces; each face shared by
/// exactly two tets is swapped for its opposite edge when that strictly
/// improves the worst affected-tet goodness.
pub(crate) fn edge_swap_pass(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    metric: QualityMetric,
) -> usize {
    let mut swaps = 0usize;
    for _sweep in 0..8 {
        let poor = poor_tets(tm, metric);
        // Candidate snapshot (deterministic: tet index, then face index).
        let mut faces: Vec<(u32, u32, usize)> = (0..tm.tets.len() as u32)
            .into_par_iter()
            .filter(|&ti| poor[ti as usize])
            .flat_map_iter(|ti| (0..4).map(move |fi| (ti, fi)))
            .filter_map(|(ti, fi)| {
                let tj = incidence.across(tm, ti, fi)?;
                if ti < tj {
                    return Some((ti, tj, fi));
                }
                let face = tm.face_nodes(ti as usize, fi);
                let nodes = &tm.tets[tj as usize].nodes;
                let fj = nodes.iter().position(|n| !face.contains(n))?;
                Some((tj, ti, fj))
            })
            .collect();
        faces.par_sort_unstable_by_key(|&(ti, _, fi)| (ti, fi));
        faces.dedup();
        let candidates: Vec<([u32; 3], u32, u32)> = (faces.into_iter())
            .filter_map(|(ti, tj, fi)| {
                let face = tm.face_nodes(ti as usize, fi);
                let apex_a = tm.tets[ti as usize].nodes[fi];
                let other = tm.tets[tj as usize].nodes;
                let apex_b = other.into_iter().find(|n| !face.contains(n))?;
                Some((face, apex_a, apex_b))
            })
            .collect();

        let mut any = false;
        for (face, apex_a, apex_b) in candidates {
            if apex_a == apex_b {
                continue;
            }
            // Re-locate the pair in the current (churned) mesh.
            let Some((ti, tj)) = find_face_pair(tm, incidence, face, apex_a, apex_b) else {
                continue;
            };
            let pa = tm.nodes[apex_a as usize];
            let pb = tm.nodes[apex_b as usize];
            let tri = [
                tm.nodes[face[0] as usize],
                tm.nodes[face[1] as usize],
                tm.nodes[face[2] as usize],
            ];
            if !segment_pierces_triangle(pa, pb, tri) {
                continue;
            }
            // Build the three replacement tets around edge (apex_a, apex_b),
            // each normalized to positive orientation.
            let mut new_tets = [[0u32; 4]; 3];
            let mut valid = true;
            for k in 0..3 {
                let mut t = [apex_a, apex_b, face[k], face[(k + 1) % 3]];
                let a = tm.nodes[t[0] as usize];
                let b = tm.nodes[t[1] as usize];
                let c = tm.nodes[t[2] as usize];
                let d = tm.nodes[t[3] as usize];
                let vol = signed_volume_tet(a, b, c, d);
                if vol < 0.0 {
                    t.swap(2, 3);
                } else if vol <= VOL_EPS {
                    valid = false;
                    break;
                }
                new_tets[k] = t;
            }
            if !valid {
                continue;
            }
            // Acceptance: strict lexicographic improvement of the affected
            // set, or the sliver-relaxed gate (strong radius-edge reduction
            // with bounded primary regression) for corner-diagonal slivers.
            let old_set = [tm.tets[ti as usize].nodes, tm.tets[tj as usize].nodes];
            let Some(old_q) = affected_quality(tm, &old_set, metric) else {
                continue;
            };
            let Some(new_q) = affected_quality(tm, &new_tets, metric) else {
                continue;
            };
            if quality_tuple_better(new_q, old_q) || quality_tuple_sliver_relaxed(new_q, old_q) {
                incidence.remove(tm, &[ti.min(tj), ti.max(tj)]);
                for t in new_tets {
                    incidence.push(tm, t);
                }
                swaps += 1;
                any = true;
            }
        }
        if !any {
            break;
        }
    }
    swaps
}

// ─── Pass 2b: 3-2 edge flip (edge removal) ────────────────────────────────────

/// 3-2 edge flip pass: every interior edge shared by exactly three tets
/// `(u,v,a)`-ring is removed, replacing the three tets with the pair
/// `(a,b,c,u)` + `(a,b,c,v)` over the opposite face, when the affected-set
/// quality tuple strictly improves (or passes the sliver-relaxed gate). This
/// completes the bistellar flip family named in the module docs — the 2-3
/// pass alone cannot remove edges. Returns the number of flips.
pub(crate) fn edge_removal_pass_3_2(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    metric: QualityMetric,
) -> usize {
    let mut flips = 0usize;
    for _sweep in 0..8 {
        let candidates = poor_edges(tm, metric);
        let mut any = false;
        for [u, v] in candidates {
            // Re-derive the ring in the current (churned) mesh; the three
            // opposite vertices must be distinct and pairwise connected by
            // the shared faces (i.e. they form the opposite triangle).
            let ring_tets = incidence.tets_with(tm, &[u, v]);
            if ring_tets.len() != 3 {
                continue;
            }
            let ring: Vec<[u32; 4]> = ring_tets
                .iter()
                .map(|&ti| tm.tets[ti as usize].nodes)
                .collect();
            let mut opposite: Vec<u32> = Vec::new();
            for nodes in &ring {
                let opp: Vec<u32> = nodes
                    .iter()
                    .copied()
                    .filter(|&n| n != u && n != v)
                    .collect();
                if opp.len() != 2 {
                    opposite.clear();
                    break;
                }
                opposite.push(opp[0]);
                opposite.push(opp[1]);
            }
            if opposite.len() != 6 {
                continue;
            }
            opposite.sort_unstable();
            opposite.dedup();
            if opposite.len() != 3 {
                continue;
            }
            let [a, b, c] = [opposite[0], opposite[1], opposite[2]];
            if a == u || a == v || b == u || b == v || c == u || c == v {
                continue;
            }
            // Bistellar 3-2 validity: the removed edge must pierce the
            // interior of the opposite triangle, so that the bipyramid
            // (a,b,c,u,v) is decomposed exactly — the replacement preserves
            // the union of the three ring tets.
            let pu = tm.nodes[u as usize];
            let pv = tm.nodes[v as usize];
            let tri = [
                tm.nodes[a as usize],
                tm.nodes[b as usize],
                tm.nodes[c as usize],
            ];
            if !segment_pierces_triangle(pu, pv, tri) {
                continue;
            }
            let mut new_tets = [[a, b, c, u], [a, b, c, v]];
            let mut valid = true;
            for t in new_tets.iter_mut() {
                let pts = t.map(|n| tm.nodes[n as usize]);
                let vol = signed_volume_tet(pts[0], pts[1], pts[2], pts[3]);
                if vol < 0.0 {
                    t.swap(2, 3);
                } else if vol <= VOL_EPS {
                    valid = false;
                    break;
                }
            }
            if !valid {
                continue;
            }
            let old_set = ring;
            let Some(old_q) = affected_quality(tm, &old_set, metric) else {
                continue;
            };
            let Some(new_q) = affected_quality(tm, &new_tets, metric) else {
                continue;
            };
            if quality_tuple_better(new_q, old_q) || quality_tuple_sliver_relaxed(new_q, old_q) {
                incidence.remove(tm, &ring_tets);
                for t in new_tets {
                    incidence.push(tm, t);
                }
                flips += 1;
                any = true;
            }
        }
        if !any {
            break;
        }
    }
    flips
}

// ─── Pass 3: node relocation ──────────────────────────────────────────────────

/// One golden-section maximization of `f` over `[lo, hi]` (unimodal
/// assumption; ratio 0.618 — the `optimizeMeshGRegion` search scheme). Ten
/// iterations place the node within 1% of the bracket; the following sweeps
/// search again from there, so a finer line search only costs time.
fn golden_max<F: Fn(f64) -> f64>(f: F, lo: f64, hi: f64) -> f64 {
    const PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - PHI * (b - a);
    let mut d = a + PHI * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..10 {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - PHI * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + PHI * (b - a);
            fd = f(d);
        }
    }
    (a + b) * 0.5
}

/// A node whose tetrahedra all have dihedral angles of at least this many
/// degrees is not relocated: the search takes most of the optimizer's time, and
/// on such stars it has next to nothing to gain.
const GOOD_ANGLE_DEG: f64 = 30.0;
/// Flips are cheaper than relocation, and are tried up to a larger angle: with 30
/// degrees here too, small meshes stay visibly worse.
const FLIP_ANGLE_DEG: f64 = 40.0;
/// The radius-edge ratio the quality gate allows at the 95th percentile.
const FLIP_RATIO: f64 = 2.0;

/// The position a free node should move to: a golden-section search along each
/// axis over the quality of its star (as in Gmsh `optimizeMeshGRegion`). `None`
/// when there is nothing to gain or a tet would invert. Reads only `star`, the
/// tets of `v`.
pub(crate) fn relocate_candidate_for_node(
    tm: &TetMesh,
    star: &[u32],
    v: u32,
    metric: QualityMetric,
) -> Option<[f64; 3]> {
    // in ascending order, whatever the edits did to the list
    let mut tets = star.to_vec();
    tets.sort_unstable();
    let star_nodes: Vec<[u32; 4]> = tets.iter().map(|&ti| tm.tets[ti as usize].nodes).collect();
    let base_q = affected_quality(tm, &star_nodes, metric)?;
    if metric == QualityMetric::MinAngle && base_q.0 >= GOOD_ANGLE_DEG {
        return None;
    }

    // Local search bracket: half the mean star edge length (the star's
    // own scale, so the search cannot jump across neighbouring nodes).
    let pv = tm.nodes[v as usize];
    let mut h = 0.0f64;
    let mut hcount = 0usize;
    for &nodes in &star_nodes {
        for &n in nodes.iter() {
            if n != v {
                h += norm(sub(tm.nodes[n as usize], pv));
                hcount += 1;
            }
        }
    }
    if hcount == 0 {
        return None;
    }
    h *= 0.5 / hcount as f64;
    if h <= 0.0 {
        return None;
    }

    // Star quality at a trial position: `None` when any star tet would
    // invert (signalled as the worst possible objective).
    let corners: Vec<([[f64; 3]; 4], usize)> = star_nodes
        .iter()
        .filter_map(|nodes| {
            let k = nodes.iter().position(|&n| n == v)?;
            Some((nodes.map(|n| tm.nodes[n as usize]), k))
        })
        .collect();
    let quality_at = |p: [f64; 3]| -> (f64, f64) {
        let moved = corners.iter().map(|&(mut pts, k)| {
            pts[k] = p;
            pts
        });
        worst_quality(moved, metric).unwrap_or((f64::MIN, f64::MIN))
    };

    // Per-axis line search, starting from the current position. The
    // search objective is a bounded scalarization of the lexicographic
    // tuple — squashed primary + 1e-3 · squashed secondary — so the
    // search actively improves the radius-edge leg wherever the primary
    // is flat, while the primary always dominates (both squashes map to
    // (-1, 1); the weight gap cannot be bridged by the secondary leg).
    let squash = |x: f64| x / (1.0 + x.abs());
    let objective = |p: [f64; 3]| -> f64 {
        let (q0, q1) = quality_at(p);
        squash(q0) + 1.0e-3 * squash(q1)
    };
    let mut best = pv;
    let mut best_q = quality_at(best);
    for axis in 0..3 {
        let lo = best[axis] - h;
        let hi = best[axis] + h;
        let t = golden_max(
            |x| {
                let mut p = best;
                p[axis] = x;
                objective(p)
            },
            lo,
            hi,
        );
        let mut p = best;
        p[axis] = t;
        let q = quality_at(p);
        if q.0 > best_q.0 || ((q.0 - best_q.0).abs() <= 1e-6 && q.1 > best_q.1) {
            best = p;
            best_q = q;
        }
    }

    if best != pv && quality_tuple_gains(best_q, base_q) {
        Some(best)
    } else {
        None
    }
}

/// The state the relocation sweeps of one round share: the nodes worth
/// evaluating. The candidate of a node depends on its star only, so a node that
/// stayed is skipped until a neighbour moves.
pub(crate) struct Relocation<'a> {
    pub(crate) incidence: &'a Incidence,
    active: Vec<bool>,
}

impl<'a> Relocation<'a> {
    /// Start with the nodes that [`relocate_candidate_for_node`] does not skip.
    pub(crate) fn new(tm: &TetMesh, incidence: &'a Incidence, metric: QualityMetric) -> Self {
        let angle = |t: &Tet| worst_angle_and_ratio(std::iter::once(tm.points(t.nodes)));
        let movable: Vec<u32> = (tm.tets.par_iter())
            .filter(|t| {
                metric != QualityMetric::MinAngle
                    || angle(t).is_none_or(|(angle, _)| angle < GOOD_ANGLE_DEG)
            })
            .flat_map_iter(|t| t.nodes)
            .collect();
        let mut active = vec![false; tm.nodes.len()];
        for n in movable {
            active[n as usize] = true;
        }
        Self { incidence, active }
    }

    pub(crate) fn is_active(&self, v: u32) -> bool {
        self.active[v as usize]
    }

    /// Record the evaluation of `v`, moving it when there is a candidate.
    /// Returns whether it moved.
    pub(crate) fn commit(&mut self, tm: &mut TetMesh, v: u32, candidate: Option<[f64; 3]>) -> bool {
        let Some(p) = candidate else {
            self.active[v as usize] = false;
            return false;
        };
        tm.nodes[v as usize] = p;
        for &t in self.incidence.tets_of(v) {
            for n in tm.tets[t as usize].nodes {
                self.active[n as usize] = true;
            }
        }
        true
    }
}

/// Relocation pass: every active free node evaluated through
/// `relocate_candidate_for_node`; accepted moves committed immediately in
/// ascending node order. Returns the number of nodes whose position changed.
fn relocate_pass(
    tm: &mut TetMesh,
    free: &[u32],
    metric: QualityMetric,
    state: &mut Relocation,
) -> usize {
    let mut moved = 0usize;
    for &v in free {
        if state.is_active(v) {
            let candidate = relocate_candidate_for_node(tm, state.incidence.tets_of(v), v, metric);
            moved += usize::from(state.commit(tm, v, candidate));
        }
    }
    moved
}

#[cfg(test)]
mod tests;
