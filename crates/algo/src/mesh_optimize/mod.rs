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
//! * **Node insertion** (`node_insertion_pass`): only in `Hxt3D` with the
//!   quality gate, for the few poor tetrahedra the other passes leave. A new
//!   node replaces the tetrahedra around an interior edge.
//!
//! Input boundary edges are frozen, so the long face diagonals of a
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
mod node_insertion;
mod shape;

pub(crate) use edge_removal::edge_removal_pass;

use std::collections::HashSet;

use rayon::prelude::*;
use rmsh_model::{Element, ElementType, Mesh};

use crate::tet_mesh::{Tet, TetMesh};
use crate::traits::{MeshAlgoError, MeshOptimizer, MeshParams, OptimizeParams};
use crate::vec3::{cross, dist, dot, norm, sub};
use node_insertion::node_insertion_pass;
use shape::{Base, Extremes, WIDTH, qualities};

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
pub(crate) fn affected_quality(
    tm: &TetMesh,
    tets: &[[u32; 4]],
    metric: QualityMetric,
) -> Option<(f64, f64)> {
    worst_quality(tets.iter().map(|&t| tm.points(t)), metric)
}

/// The [`affected_quality`] of one tet.
pub(crate) type TetQuality = Option<(f64, f64)>;

/// The [`TetQuality`] of each of `tets`.
fn write_qualities(
    nodes: &[[f64; 3]],
    tets: &[Tet],
    metric: QualityMetric,
    out: &mut [TetQuality],
) {
    let points = |tet: &Tet| tet.nodes.map(|n| nodes[n as usize]);
    if metric == QualityMetric::MinAngle {
        qualities(tets.len(), |t| points(&tets[t]), out);
    } else {
        for (tet, out) in tets.iter().zip(out) {
            *out = worst_quality([points(tet)].into_iter(), metric);
        }
    }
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
/// radius-edge ratio)`.
fn worst_angle_and_ratio(tets: impl Iterator<Item = [[f64; 3]; 4]>) -> Option<(f64, f64)> {
    let mut tets = tets.map(shape::quality);
    tets.try_fold((f64::MAX, f64::MAX), |worst, quality| {
        let (angle, ratio) = quality?;
        Some((worst.0.min(angle), worst.1.min(ratio)))
    })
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
    pub(crate) fn from_shapes(shapes: impl ParallelIterator<Item = (f64, f64)>) -> Self {
        let shapes: Vec<(f64, f64)> = shapes.collect();
        let angles = shapes.par_iter().map(|s| s.0);
        let min_dihedral = angles.reduce(|| f64::INFINITY, f64::min);
        let slivers = (shapes.par_iter().filter(|s| is_sliver_tet(s.0, s.1))).count();
        let ratios: Vec<f64> = shapes.par_iter().map(|s| s.1).collect();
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
    shape_of(pts)
}

/// [`tet_shape`] of the corner positions.
fn shape_of([a, b, c, d]: [[f64; 3]; 4]) -> Option<(f64, f64)> {
    (signed_volume_tet(a, b, c, d).abs() >= VOL_EPS).then(|| {
        (
            min_dihedral_deg_tet(a, b, c, d),
            radius_edge_ratio_tet(a, b, c, d),
        )
    })
}

/// Compute [`TetMeshQualityStats`] over the tetrahedra of `mesh` with volume.
pub fn mesh_quality_stats(mesh: &Mesh) -> TetMeshQualityStats {
    TetMeshQualityStats::from_shapes(mesh.elements.par_iter().filter_map(|e| tet_shape(mesh, e)))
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
        if rounds == 0 {
            return Ok(OptimizeStats::default());
        }
        check_tet_mesh(mesh)?;
        let mut tets = TetMesh::from_mesh(mesh);
        let (stats, _) = optimize_rounds(
            &mut tets,
            &self.config,
            params,
            rounds,
            min_size,
            0.0,
            |tm, incidence, free| {
                relocate_until_stable(tm, incidence, |tm, state| relocate_pass(tm, free, state))
            },
        )?;
        write_back(&tets, mesh);
        Ok(stats)
    }
}

/// The quality of a tet without a volume, below that of any other.
const NO_VOLUME: (f64, f64) = (0.0, -1e30);

/// How often [`optimize_rounds`] inserts nodes.
const MAX_INSERTIONS: usize = 3;

/// It inserts at most one node for this many tets. About ten tets surround a new
/// node; where needles of the surface cause many bad angles, more nodes would
/// raise the p95 radius-edge ratio.
const TETS_PER_INSERTED_NODE: usize = 200;

/// The tets whose quality is computed in one go.
const TETS_PER_TASK: usize = 1 << 10;

/// The rounds of [`MeshQualityOptimizer`], shared with the parallel
/// optimization layer of `hxt_3d`, which supplies its own `relocate` (called
/// once per round with the free nodes; returns the number of moves). Also returns
/// the quality of every tet, as from [`affected_quality`].
///
/// With `insert_below` above 0 the mesh may have tets without a volume, and where
/// angles below that many degrees are left in the end, nodes are inserted. The
/// statistics do not count them.
pub(crate) fn optimize_rounds(
    tm: &mut TetMesh,
    config: &OptimizeConfig,
    params: &OptimizeParams,
    rounds: u32,
    min_size: f64,
    insert_below: f64,
    mut relocate: impl FnMut(&mut TetMesh, &mut Incidence, &[u32]) -> usize,
) -> Result<(OptimizeStats, Vec<TetQuality>), MeshAlgoError> {
    let mut stats = OptimizeStats::default();
    let mut quality = vec![None; tm.tets.len()];
    let nodes = &tm.nodes;
    let chunks = tm.tets.par_chunks_mut(TETS_PER_TASK);
    chunks
        .zip(quality.par_chunks_mut(TETS_PER_TASK))
        .try_for_each(|(tets, quality)| {
            for tet in &mut *tets {
                let result = orient(nodes, tet);
                if insert_below <= 0.0 {
                    result?;
                }
            }
            write_qualities(nodes, tets, config.metric, quality);
            if insert_below > 0.0 {
                for q in quality.iter_mut().filter(|q| q.is_none()) {
                    *q = Some(NO_VOLUME);
                }
            }
            Ok::<_, MeshAlgoError>(())
        })?;
    let mut state = Incidence::with_quality(tm, config.metric, quality);
    let incidence = &mut state;

    let metric = config.metric;
    let floor_deg = (config.threshold * 0.1).clamp(0.5, 5.0);
    let collapse_threshold = if config.collapse_threshold > 0.0 {
        config.collapse_threshold
    } else if min_size > 0.0 || !config.edge_collapse {
        min_size
    } else {
        0.5 * mean_edge_length(tm, incidence)
    };

    let mut worst = incidence.worst_quality();
    let mut rounds_left = rounds;
    let mut insertions_left = if insert_below > 0.0 {
        MAX_INSERTIONS
    } else {
        0
    };
    let mut nodes_left = tm.tets.len().div_ceil(TETS_PER_INSERTED_NODE);
    loop {
        if rounds_left == 0 {
            if insertions_left == 0 {
                break;
            }
            let count = node_insertion_pass(tm, incidence, insert_below, min_size, nodes_left);
            if count == 0 {
                break;
            }
            nodes_left -= count;
            insertions_left -= 1;
            rounds_left = 1;
            worst = incidence.worst_quality();
        }
        rounds_left -= 1;
        stats.rounds += 1;
        let before = stats;
        if config.edge_collapse {
            let out = edge_collapse_pass(
                tm,
                incidence,
                |a, b| dist(a, b) < collapse_threshold,
                floor_deg,
                config.threshold,
            );
            stats.collapses += out.collapses;
            stats.tets_removed_by_collapse += out.tets_removed;
        }
        if config.edge_swap {
            incidence.find_bad(tm);
            stats.face_swaps_2_3 += edge_swap_pass(tm, incidence, metric);
            stats.edge_flips_3_2 += edge_removal_pass_3_2(tm, incidence, metric);
            let out = edge_removal_pass(tm, incidence, metric);
            stats.edge_removals += out.removals;
            stats.tets_added_by_removal += out.tets_added;
        }
        if config.laplacian_smooth {
            let free = free_nodes(incidence, params.move_boundary_nodes);
            stats.relocations_accepted += relocate(tm, incidence, &free);
        }

        let now = incidence.worst_quality();
        let stalled =
            now.0 - worst.0 < params.tolerance && now.1 - worst.1 < params.tolerance * 1e-3;
        worst = now;
        if stats == before || stalled {
            rounds_left = 0;
        }
    }
    Ok((stats, state.quality))
}

/// Repeat the relocation `sweep` until no node moves (at most eight times).
/// Returns the number of moves.
pub(crate) fn relocate_until_stable(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    mut sweep: impl FnMut(&mut TetMesh, &mut Relocation) -> usize,
) -> usize {
    let mut state = Relocation::new(tm, incidence);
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
///
/// Returns the number of tets whose node order was flipped.
pub(crate) fn normalize_orientations(tm: &mut TetMesh) -> Result<usize, MeshAlgoError> {
    let nodes = &tm.nodes;
    (tm.tets.par_iter_mut())
        .map(|tet| orient(nodes, tet).map(usize::from))
        .try_reduce(|| 0, |a, b| Ok(a + b))
}

/// Give `tet` a positive volume; an error when it has none. Zero is relative to
/// its own size where that is small: a sound tet with edges of `1e-5` has a
/// volume of about [`VOL_EPS`]. Returns whether the node order was flipped.
fn orient(nodes: &[[f64; 3]], tet: &mut Tet) -> Result<bool, MeshAlgoError> {
    let [a, b, c, d] = tet.nodes.map(|n| nodes[n as usize]);
    let v = signed_volume_tet(a, b, c, d);
    if v > VOL_EPS {
        return Ok(false);
    }
    let longest = [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)]
        .iter()
        .map(|&(p, q)| dist(p, q))
        .fold(0.0, f64::max);
    let eps = VOL_EPS * longest.powi(3).min(1.0);
    if v < -eps {
        tet.nodes.swap(2, 3);
        Ok(true)
    } else if v <= eps {
        Err(MeshAlgoError::Generation(format!(
            "degenerate (zero-volume) tetrahedron with nodes {:?}",
            tet.nodes
        )))
    } else {
        Ok(false)
    }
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
    let mut rebuilt = tm.to_mesh();
    rebuilt.physical_names = std::mem::take(&mut mesh.physical_names);
    rebuilt.periodic = std::mem::take(&mut mesh.periodic);
    *mesh = rebuilt;
}

/// Free nodes for relocation: all referenced nodes, minus the boundary set
/// unless `move_boundary` allows moving boundary nodes.
pub(crate) fn free_nodes(incidence: &Incidence, move_boundary: bool) -> Vec<u32> {
    (0..incidence.of_node.len() as u32)
        .into_par_iter()
        .filter(|&n| !incidence.tets_of(n).is_empty())
        .filter(|&n| move_boundary || !incidence.on_boundary(n))
        .collect()
}

/// The six edges of a tetrahedron as sorted keys.
fn tet_edges([a, b, c, d]: [u32; 4]) -> [[u32; 2]; 6] {
    [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]].map(|[a, b]| [a.min(b), a.max(b)])
}

/// The passes that change the connectivity.
#[derive(Clone, Copy)]
enum Pass {
    Collapse,
    Swap,
    Flip,
    Removal,
}

/// Replace the tetrahedra around edges (`K` = 2) or on both sides of faces
/// (`K` = 3), in up to eight sweeps. `parts` lists the edges or faces of a
/// tetrahedron; those of the poor ones are tried in ascending order. `plan`
/// returns what should replace the tetrahedra that hold all nodes of its
/// argument, and may depend on nothing but these.
///
/// The plans of a sweep are made in parallel and carried out one after the
/// other. Where an earlier one changed the tetrahedra, the plan is made again
/// with the others of its kind, so that the result does not depend on the
/// threads.
///
/// Returns the number of replacements and the tetrahedra gained.
fn replace_sweeps<const K: usize, const N: usize>(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    pass: Pass,
    parts: impl Fn([u32; 4]) -> [[u32; K]; N] + Sync,
    plan: impl Fn(&TetMesh, &Incidence, [u32; K]) -> Option<Vec<[u32; 4]>> + Sync,
) -> (usize, isize) {
    const MAX_SWEEPS: usize = 8;
    let before = tm.tets.len() as isize;
    let mut count = 0;
    for _ in 0..MAX_SWEEPS {
        // The tetrahedra of a part changed only if they did at all its nodes.
        let since = incidence.begin_sweep(pass);
        let is_touched = |n: &u32| incidence.changed[*n as usize] >= since;
        let mut keys = incidence.parts_since(tm, since, |ti, keys| {
            if incidence.is_poor(tm, ti as usize) {
                for key in parts(tm.tets[ti as usize].nodes) {
                    if key.iter().all(is_touched) {
                        keys.push(key);
                    }
                }
            }
        });
        let done = count;
        while !keys.is_empty() {
            let plans: Vec<Option<Vec<[u32; 4]>>> = keys
                .par_iter()
                .map(|&key| plan(tm, incidence, key))
                .collect();
            incidence.clock += 1;
            let mut overtaken = Vec::new();
            for (key, planned) in keys.into_iter().zip(plans) {
                let changed = |&n: &u32| incidence.changed[n as usize] == incidence.clock;
                if key.iter().all(changed) {
                    overtaken.push(key);
                } else if let Some(new) = planned {
                    let old = incidence.tets_with(tm, &key);
                    incidence.remove(tm, &old);
                    for tet in new {
                        incidence.push(tm, tet);
                    }
                    count += 1;
                }
            }
            keys = overtaken;
        }
        if count == done {
            break;
        }
    }
    (count, tm.tets.len() as isize - before)
}

/// Whether to replace tetrahedra of the quality `old` by `new`: a strict
/// improvement of the worst one, or the sliver-relaxed gate (strong radius-edge
/// reduction with bounded primary regression) for corner-diagonal slivers.
fn is_gain(tm: &TetMesh, old: (f64, f64), new: &[[u32; 4]], metric: QualityMetric) -> bool {
    affected_quality(tm, new, metric)
        .is_some_and(|new| quality_tuple_better(new, old) || quality_tuple_sliver_relaxed(new, old))
}

/// `tet` with a positive volume; `None` when it is flat.
fn oriented(tm: &TetMesh, mut tet: [u32; 4]) -> Option<[u32; 4]> {
    let [a, b, c, d] = tm.points(tet);
    let volume = signed_volume_tet(a, b, c, d);
    if volume < 0.0 {
        tet.swap(2, 3);
    } else if volume <= VOL_EPS {
        return None;
    }
    Some(tet)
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

/// A pseudo-random odd number for every node (the finalizer of SplitMix64).
#[inline]
fn scramble(n: u32) -> u64 {
    let x = (u64::from(n) + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    (x ^ (x >> 31)) | 1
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
    metric: QualityMetric,
    /// When a tet of each node last changed. A pass has nothing to gain where
    /// nothing changed since its last sweep.
    changed: Vec<u32>,
    /// The number of sweeps begun, of all passes.
    clock: u32,
    /// When each [`Pass`] began its last sweep.
    last_sweep: [u32; 4],
    /// The quality of each tet, as from [`worst_quality`]: most tets never
    /// change, and every pass asks for the poor ones.
    quality: Vec<TetQuality>,
    /// Whether the node had a tet with an angle below [`GOOD_ANGLE_DEG`] or a
    /// ratio above [`FLIP_RATIO`] when the round began. Empty when no tet had.
    near_bad: Vec<bool>,
}

impl Incidence {
    pub(crate) fn new(tm: &TetMesh, metric: QualityMetric) -> Self {
        let mut quality = vec![None; tm.tets.len()];
        (tm.tets.par_chunks(TETS_PER_TASK))
            .zip(quality.par_chunks_mut(TETS_PER_TASK))
            .for_each(|(tets, quality)| write_qualities(&tm.nodes, tets, metric, quality));
        Self::with_quality(tm, metric, quality)
    }

    /// `quality` holds the [`affected_quality`] of each tet.
    fn with_quality(tm: &TetMesh, metric: QualityMetric, quality: Vec<TetQuality>) -> Self {
        // Each thread reads all tets and fills the lists of its own nodes.
        let share = (tm.nodes.len().div_ceil(rayon::current_num_threads())).max(1);
        let mut of_node: Vec<Vec<u32>> = vec![Vec::new(); tm.nodes.len()];
        // The two sides of an inner face cancel out: the random numbers of the
        // faces at a node leave nothing when all of them have two.
        let mut faces = vec![0u64; tm.nodes.len()];
        let chunks = of_node
            .par_chunks_mut(share)
            .zip(faces.par_chunks_mut(share));
        chunks.enumerate().for_each(|(chunk, (lists, faces))| {
            let first = chunk * share;
            let own = |n: u32| (n as usize).wrapping_sub(first);
            let mut valence = vec![0u32; lists.len()];
            for n in tm.tets.iter().flat_map(|t| t.nodes) {
                if let Some(count) = valence.get_mut(own(n)) {
                    *count += 1;
                }
            }
            for (list, count) in lists.iter_mut().zip(valence) {
                list.reserve_exact(count as usize);
            }
            for (ti, tet) in tm.tets.iter().enumerate() {
                if tet.nodes.iter().all(|&n| own(n) >= lists.len()) {
                    continue;
                }
                let [a, b, c, d] = tet.nodes.map(scramble);
                let [ab, ac, ad] = [b, c, d].map(|x| a.wrapping_mul(x));
                let (bc, bd, cd) = (b.wrapping_mul(c), b.wrapping_mul(d), c.wrapping_mul(d));
                let around = [bc ^ bd ^ cd, ac ^ ad ^ cd, ab ^ ad ^ bd, ab ^ ac ^ bc];
                for (n, around) in tet.nodes.into_iter().zip(around) {
                    if let Some(list) = lists.get_mut(own(n)) {
                        list.push(ti as u32);
                        faces[own(n)] ^= around;
                    }
                }
            }
        });
        let boundary = faces.into_iter().map(|odd| odd != 0).collect();
        Self {
            near_bad: Vec::new(),
            changed: vec![0; of_node.len()],
            clock: 0,
            last_sweep: [0; 4],
            of_node,
            boundary,
            metric,
            quality,
        }
    }

    /// The quality of the tets of `v`, computed anew.
    fn star_quality(&self, tm: &TetMesh, v: u32) -> Vec<TetQuality> {
        let tets: Vec<Tet> = (self.tets_of(v).iter())
            .map(|&t| tm.tets[t as usize])
            .collect();
        let mut quality = vec![None; tets.len()];
        write_qualities(&tm.nodes, &tets, self.metric, &mut quality);
        quality
    }

    /// Begin a sweep of `pass`. Returns when its last one began.
    fn begin_sweep(&mut self, pass: Pass) -> u32 {
        self.clock += 1;
        std::mem::replace(&mut self.last_sweep[pass as usize], self.clock)
    }

    /// What `list` adds for the tets that changed since the sweep `since`, in
    /// ascending order without repetition. It is also called for tets that did
    /// not change.
    fn parts_since<const K: usize>(
        &self,
        tm: &TetMesh,
        since: u32,
        list: impl Fn(u32, &mut Vec<[u32; K]>) + Sync,
    ) -> Vec<[u32; K]> {
        /// Nodes or tets per unit of parallel work.
        const CHUNK: usize = 1 << 13;
        let nodes = 0..self.changed.len() as u32;
        let touched: Vec<u32> = nodes
            .into_par_iter()
            .filter(|&n| self.changed[n as usize] >= since)
            .collect();
        // a tet comes up once for each of its touched nodes
        let lists: Vec<Vec<[u32; K]>> = if touched.len() < self.changed.len() / 8 {
            (touched.par_chunks(CHUNK))
                .map(|nodes| {
                    let mut found = Vec::new();
                    for &t in nodes.iter().flat_map(|&n| self.tets_of(n)) {
                        list(t, &mut found);
                    }
                    found
                })
                .collect()
        } else {
            (tm.tets.par_chunks(CHUNK).enumerate())
                .map(|(chunk, tets)| {
                    let mut found = Vec::new();
                    for i in 0..tets.len() {
                        list((chunk * CHUNK + i) as u32, &mut found);
                    }
                    found
                })
                .collect()
        };
        let mut found = lists.concat();
        // (one number is faster to compare than an array)
        let key = |part: &[u32; K]| part.iter().fold(0u128, |key, &n| key << 32 | u128::from(n));
        found.par_sort_unstable_by_key(key);
        found.dedup();
        found
    }

    /// Make room for a node inside the domain, with the next free index.
    fn add_node(&mut self) {
        self.of_node.push(Vec::new());
        self.boundary.push(false);
        self.changed.push(self.clock);
        if !self.near_bad.is_empty() {
            self.near_bad.push(false);
        }
    }

    fn touch(&mut self, nodes: [u32; 4]) {
        for n in nodes {
            self.changed[n as usize] = self.clock;
        }
    }

    /// The worst quality of `tets`; `None` when one has no positive volume.
    fn quality_of(&self, tets: &[u32]) -> Option<(f64, f64)> {
        tets.iter().try_fold((f64::MAX, f64::MAX), |worst, &t| {
            let (angle, ratio) = self.quality[t as usize]?;
            Some((worst.0.min(angle), worst.1.min(ratio)))
        })
    }

    /// The worst quality of all tets — the driver's convergence signal.
    fn worst_quality(&self) -> (f64, f64) {
        (self.quality.par_iter().copied())
            .try_reduce(
                || (f64::MAX, f64::MAX),
                |a, b| Some((a.0.min(b.0), a.1.min(b.1))),
            )
            .unwrap_or((f64::MAX, f64::MAX))
    }

    /// Whether the quality has an angle below `angle` or a radius-edge ratio above
    /// [`FLIP_RATIO`].
    fn is_below(quality: TetQuality, angle: f64) -> bool {
        quality.is_none_or(|(a, ratio)| a < angle || -ratio > FLIP_RATIO)
    }

    /// Note the nodes of the bad tets.
    fn find_bad(&mut self, tm: &TetMesh) {
        let bad: Vec<u32> = (tm.tets.par_iter().zip(&self.quality))
            .filter(|(_, quality)| Self::is_below(**quality, GOOD_ANGLE_DEG))
            .flat_map_iter(|(t, _)| t.nodes)
            .collect();
        self.near_bad.clear();
        if bad.is_empty() {
            return;
        }
        self.near_bad.resize(self.of_node.len(), false);
        for n in bad {
            self.near_bad[n as usize] = true;
        }
    }

    /// Whether a tet is worth changing the connectivity for: it is bad, or it is
    /// below [`FLIP_ANGLE_DEG`] and next to a bad one, or no tet is bad, or the
    /// metric is not the angle.
    fn is_poor(&self, tm: &TetMesh, ti: usize) -> bool {
        self.metric != QualityMetric::MinAngle
            || Self::is_below(self.quality[ti], GOOD_ANGLE_DEG)
            || (Self::is_below(self.quality[ti], FLIP_ANGLE_DEG)
                && (tm.tets[ti].nodes.iter())
                    .any(|&n| self.near_bad.get(n as usize).is_none_or(|&bad| bad)))
    }

    pub(crate) fn on_boundary(&self, x: u32) -> bool {
        self.boundary[x as usize]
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
        let mut out = Vec::with_capacity(8); // rarely more around an edge
        for &t in self.tets_of(*fewest) {
            let [a, b, c, d] = tm.tets[t as usize].nodes;
            if (nodes.iter()).all(|&n| (n == a) | (n == b) | (n == c) | (n == d)) {
                out.push(t);
            }
        }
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
            self.touch(tm.tets[ti as usize].nodes);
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
            self.quality.swap_remove(ti as usize);
        }
    }

    fn push(&mut self, tm: &mut TetMesh, nodes: [u32; 4]) {
        let ti = tm.tets.len() as u32;
        for n in nodes {
            self.of_node[n as usize].push(ti);
        }
        self.touch(nodes);
        tm.tets.push(Tet { nodes });
        self.quality
            .push(affected_quality(tm, &[nodes], self.metric));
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
            let nodes = tm.tets[ti as usize].nodes;
            self.quality[ti as usize] = affected_quality(tm, &[nodes], self.metric);
            self.touch(nodes);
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
        // An edge that was kept is kept again unless a tet at one end changed.
        let since = incidence.begin_sweep(Pass::Collapse);
        let short = incidence.parts_since(tm, since, |t, short| {
            for [u, v] in tet_edges(tm.tets[t as usize].nodes) {
                if is_short(tm.nodes[u as usize], tm.nodes[v as usize]) {
                    short.push([u, v]);
                }
            }
        });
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

/// 2-3 swap pass: a face shared by exactly two tets is swapped for its opposite
/// edge when that improves the worst affected tet. Returns the number of swaps.
pub(crate) fn edge_swap_pass(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    metric: QualityMetric,
) -> usize {
    let faces = |[a, b, c, d]: [u32; 4]| {
        [[b, c, d], [a, c, d], [a, b, d], [a, b, c]].map(|mut face| {
            face.sort_unstable();
            face
        })
    };
    let plan = |tm: &TetMesh, incidence: &Incidence, face: [u32; 3]| {
        let sides = incidence.tets_with(tm, &face);
        let &[s, t] = sides.as_slice() else {
            return None;
        };
        let apex = |t: u32| (tm.tets[t as usize].nodes.into_iter()).find(|n| !face.contains(n));
        let (p, q) = (apex(s)?, apex(t)?);
        let at = |n: u32| tm.nodes[n as usize];
        if p == q || !segment_pierces_triangle(at(p), at(q), face.map(at)) {
            return None;
        }
        let [a, b, c] = face;
        let new = [
            oriented(tm, [p, q, a, b])?,
            oriented(tm, [p, q, b, c])?,
            oriented(tm, [p, q, c, a])?,
        ];
        is_gain(tm, incidence.quality_of(&sides)?, &new, metric).then(|| new.to_vec())
    };
    replace_sweeps(tm, incidence, Pass::Swap, faces, plan).0
}

// ─── Pass 2b: 3-2 edge flip (edge removal) ────────────────────────────────────

/// 3-2 edge flip pass: an interior edge of exactly three tets is removed,
/// leaving two tets on both sides of the opposite triangle, when that improves
/// the worst affected tet. Returns the number of flips.
pub(crate) fn edge_removal_pass_3_2(
    tm: &mut TetMesh,
    incidence: &mut Incidence,
    metric: QualityMetric,
) -> usize {
    let plan = |tm: &TetMesh, incidence: &Incidence, [u, v]: [u32; 2]| {
        let ring = incidence.tets_with(tm, &[u, v]);
        if ring.len() != 3 {
            return None;
        }
        let mut opposite: Vec<u32> = (ring.iter())
            .flat_map(|&t| tm.tets[t as usize].nodes)
            .filter(|&n| n != u && n != v)
            .collect();
        opposite.sort_unstable();
        opposite.dedup();
        let &[a, b, c] = opposite.as_slice() else {
            return None;
        };
        // The edge must pierce the opposite triangle, or the two tets would not
        // fill the same space.
        let at = |n: u32| tm.nodes[n as usize];
        if !segment_pierces_triangle(at(u), at(v), [a, b, c].map(at)) {
            return None;
        }
        let new = [oriented(tm, [a, b, c, u])?, oriented(tm, [a, b, c, v])?];
        is_gain(tm, incidence.quality_of(&ring)?, &new, metric).then(|| new.to_vec())
    };
    replace_sweeps(tm, incidence, Pass::Flip, tet_edges, plan).0
}

// ─── Pass 3: node relocation ──────────────────────────────────────────────────

/// One golden-section maximization of `f` over `[lo, hi]` (unimodal
/// assumption; ratio 0.618 — the `optimizeMeshGRegion` search scheme). Ten
/// iterations place the node within 1% of the bracket; the following sweeps
/// search again from there, so a finer line search only costs time.
///
/// The second argument of `f` is the value to beat: where it is out of reach, `f`
/// may return any smaller number, because the lesser of two values is dropped.
fn golden_max(mut f: impl FnMut(f64, f64) -> f64, lo: f64, hi: f64) -> f64 {
    const PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - PHI * (b - a);
    let mut d = a + PHI * (b - a);
    let mut fc = f(c, f64::NEG_INFINITY);
    let mut fd = f(d, fc);
    for _ in 0..10 {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - PHI * (b - a);
            fc = f(c, fd);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + PHI * (b - a);
            fd = f(d, fc);
        }
    }
    (a + b) * 0.5
}

/// A node whose tetrahedra all have dihedral angles of at least this many
/// degrees is not relocated: the search takes most of the optimizer's time, and
/// on such stars it has next to nothing to gain.
const GOOD_ANGLE_DEG: f64 = 30.0;
/// Flips are cheaper than relocation, and are tried up to a larger angle: with 30
/// degrees here too, small meshes stay visibly worse. This makes room for the bad
/// tetrahedra, so it is only done next to them, or when there are none.
const FLIP_ANGLE_DEG: f64 = 40.0;
/// The radius-edge ratio the quality gate allows at the 95th percentile.
const FLIP_RATIO: f64 = 2.0;

/// The position a free node should move to: a golden-section search along each
/// axis over the quality of its star (as in Gmsh `optimizeMeshGRegion`). `None`
/// when there is nothing to gain or a tet would invert. Reads only the tets of
/// `v`.
fn relocate_candidate_for_node(tm: &TetMesh, incidence: &Incidence, v: u32) -> Option<[f64; 3]> {
    let metric = incidence.metric;
    let base_q = incidence.quality_of(incidence.tets_of(v))?;
    if metric == QualityMetric::MinAngle && base_q.0 >= GOOD_ANGLE_DEG {
        return None;
    }
    // in ascending order, whatever the edits did to the list
    let mut tets = incidence.tets_of(v).to_vec();
    tets.sort_unstable();
    let star: Vec<([[f64; 3]; 4], usize)> = (tets.iter())
        .filter_map(|&t| {
            let nodes = tm.tets[t as usize].nodes;
            Some((tm.points(nodes), nodes.iter().position(|&n| n == v)?))
        })
        .collect();
    let (best, best_q) = best_position(&star, metric)?;
    (best != tm.nodes[v as usize] && quality_tuple_gains(best_q, base_q)).then_some(best)
}

/// The best position the search finds for the node that the tets of `star` share,
/// and their quality then. Each tet comes with the place of the node in it.
/// `None` when the node has no room to move.
fn best_position(
    star: &[([[f64; 3]; 4], usize)],
    metric: QualityMetric,
) -> Option<([f64; 3], (f64, f64))> {
    // Local search bracket: half the mean star edge length (the star's
    // own scale, so the search cannot jump across neighbouring nodes).
    let &(first, k) = star.first()?;
    let pv = first[k];
    let mut h = 0.0f64;
    let mut hcount = 0usize;
    for (points, k) in star {
        for (i, &p) in points.iter().enumerate() {
            if i != *k {
                h += norm(sub(p, pv));
                hcount += 1;
            }
        }
    }
    h *= 0.5 / hcount as f64;
    if h <= 0.0 {
        return None;
    }

    // Star quality at a trial position: `None` when any star tet would
    // invert (signalled as the worst possible objective).
    let mut bases: Vec<Base<WIDTH>> = if metric == QualityMetric::MinAngle {
        let base = |&([a, b, c, d], k): &([[f64; 3]; 4], usize)| {
            [[b, d, c], [c, d, a], [d, b, a], [a, b, c]][k]
        };
        // (the last tets fill the last block up)
        (star.chunks(WIDTH))
            .map(|tets| Base::new(std::array::from_fn(|i| base(&tets[i.min(tets.len() - 1)]))))
            .collect()
    } else {
        Vec::new()
    };
    // Below the angle `least` the exact quality does not matter. The block that
    // tells moves to the front, as it is likely to tell the next time too.
    let mut quality_at = |p: [f64; 3], least: f64| -> (f64, f64) {
        if !bases.is_empty() {
            let limit = shape::cos_limit(least);
            let mut worst = Extremes::NONE;
            let fails = |base| worst.add(base, p).is_none() || worst.cos > limit;
            if let Some(i) = bases.iter().position(fails) {
                bases.swap(0, i);
                return (f64::MIN, f64::MIN);
            }
            return worst.quality();
        }
        let moved = star.iter().map(|&(mut pts, k)| {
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
    let objective = |(q0, q1): (f64, f64)| squash(q0) + 1.0e-3 * squash(q1);
    let mut best = pv;
    let mut best_q = quality_at(best, 0.0);
    for axis in 0..3 {
        let at = |x: f64| {
            let mut p = best;
            p[axis] = x;
            p
        };
        let search = |x: f64, beat: f64| {
            // No radius-edge ratio is below 0.612, that of the regular
            // tetrahedron, so the secondary lowers the objective by this much.
            let primary = beat + 1.0e-3 * 0.379;
            let least = if primary > 0.0 && metric == QualityMetric::MinAngle {
                primary / (1.0 - primary)
            } else {
                0.0
            };
            objective(quality_at(at(x), least))
        };
        let p = at(golden_max(search, best[axis] - h, best[axis] + h));
        let q = quality_at(p, best_q.0 - 1e-6);
        if q.0 > best_q.0 || ((q.0 - best_q.0).abs() <= 1e-6 && q.1 > best_q.1) {
            best = p;
            best_q = q;
        }
    }
    Some((best, best_q))
}

/// The state the relocation sweeps of one round share: the nodes worth
/// evaluating. The candidate of a node depends on its star only, so a node that
/// stayed is skipped until a neighbour moves.
pub(crate) struct Relocation<'a> {
    pub(crate) incidence: &'a mut Incidence,
    active: Vec<bool>,
    /// The nodes that became active since [`Self::take_active`], and perhaps
    /// some that no longer are.
    queue: Vec<u32>,
    /// Scratch space for the colouring, `u32::MAX` at every node.
    pub(crate) colors: Vec<u32>,
}

impl<'a> Relocation<'a> {
    /// Start with the nodes that [`relocate_candidate_for_node`] does not skip.
    pub(crate) fn new(tm: &TetMesh, incidence: &'a mut Incidence) -> Self {
        let movable: Vec<u32> = (tm.tets.par_iter().zip(&incidence.quality))
            .filter(|(_, quality)| {
                incidence.metric != QualityMetric::MinAngle
                    || quality.is_none_or(|(angle, _)| angle < GOOD_ANGLE_DEG)
            })
            .flat_map_iter(|(t, _)| t.nodes)
            .collect();
        let mut state = Self {
            incidence,
            active: vec![false; tm.nodes.len()],
            queue: Vec::new(),
            colors: vec![u32::MAX; tm.nodes.len()],
        };
        for n in movable {
            state.activate(n);
        }
        state
    }

    fn activate(&mut self, v: u32) {
        if !std::mem::replace(&mut self.active[v as usize], true) {
            self.queue.push(v);
        }
    }

    /// The active nodes in ascending order, none of which stays active.
    pub(crate) fn take_active(&mut self) -> Vec<u32> {
        let mut nodes = std::mem::take(&mut self.queue);
        nodes.sort_unstable();
        nodes.retain(|&v| std::mem::take(&mut self.active[v as usize]));
        nodes
    }

    /// Evaluate `nodes`, no two of which share a tet, and move those with
    /// something to gain. Returns their number.
    pub(crate) fn relocate(&mut self, tm: &mut TetMesh, nodes: &[u32]) -> usize {
        /// Evaluating this many nodes is worth a task (up to 10 µs each).
        const CHUNK: usize = 8;
        let evaluate = |incidence: &Incidence, v: u32| {
            let p = relocate_candidate_for_node(tm, incidence, v);
            p.map(|p| (v, p))
        };
        let moves: Vec<(u32, [f64; 3])> = (nodes.par_iter().with_min_len(CHUNK))
            .filter_map(|&v| evaluate(self.incidence, v))
            .collect();
        for &v in nodes {
            self.active[v as usize] = false;
        }
        for &(v, p) in &moves {
            tm.nodes[v as usize] = p;
        }
        let stars: Vec<Vec<TetQuality>> = (moves.par_iter().with_min_len(CHUNK))
            .map(|&(v, _)| self.incidence.star_quality(tm, v))
            .collect();
        for (&(v, _), star) in moves.iter().zip(stars) {
            for (i, quality) in star.into_iter().enumerate() {
                let t = self.incidence.tets_of(v)[i] as usize;
                self.incidence.quality[t] = quality;
                self.incidence.touch(tm.tets[t].nodes);
                for n in tm.tets[t].nodes {
                    self.activate(n);
                }
            }
        }
        moves.len()
    }
}

/// Relocation pass: every active one of the `free` nodes evaluated in turn;
/// moves are carried out immediately, in ascending node order. Returns the number
/// of nodes whose position changed.
fn relocate_pass(tm: &mut TetMesh, free: &[u32], state: &mut Relocation) -> usize {
    (free.iter())
        .filter(|&&v| state.active[v as usize] && state.relocate(tm, &[v]) > 0)
        .count()
}

#[cfg(test)]
mod tests;
