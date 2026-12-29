//! HXT 3-D mesher (Gmsh algorithm 10): parallel point insertion followed by a
//! parallel version of the volume optimizer.
//!
//! With the quality gate the domain is filled at the element size by
//! `delaunay_refine::Mesher::fill`. Without it, without the optimizer, or when
//! that mesh is poor, the points come from the [`Delaunay3D`] pipeline.
//!
//! The optimizer runs the node relocation of [`crate::mesh_optimize`] in
//! parallel: the nodes are coloured so that no two of a colour
//! share a tetrahedron, each colour is evaluated in parallel, and the accepted
//! moves are applied in ascending node order. The passes that change the
//! connectivity are the serial ones.
//!
//! An evaluation reads positions only, and a move cannot affect another node
//! of its colour, so the result is bit-identical for any number of threads. It
//! differs from the serial optimizer, which applies each move at once.
//!
//! # Reference
//!
//! C. Marot, J. Pellegrini, J.-F. Remacle, "One machine, one minute, three billion
//! tetrahedra", *Int. J. Numer. Meth. Engng.* 117(9), 2019.

use rayon::prelude::*;
use rmsh_model::Mesh;

use crate::corpus::QualityGate;
use crate::delaunay_3d::{Delaunay3D, candidate_is_better, check_mesh_params, quality_score};
use crate::delaunay_refine;
use crate::mesh_optimize::{
    Incidence, OptimizeConfig, OptimizeStats, Relocation, TetMeshQualityStats, TetQuality,
    check_tet_mesh, optimize_rounds, relocate_until_stable, signed_volume_tet, write_back,
};
use crate::tet_mesh::{Tet, TetMesh};
use crate::tetrahedralize3d::CentroidStarMesher3D;
use crate::traits::{MeshAlgoError, MeshParams, Mesher3D, OptimizeParams};

/// Delaunay mesher with a parallel optimizer (Gmsh algorithm 10); see the
/// module docs.
#[derive(Debug, Clone)]
pub struct Hxt3D {
    /// Threads of the optimizer; `0` (default) uses all logical cores.
    pub num_threads: usize,

    /// Start from [`Delaunay3D`] (default) instead of the unrefined
    /// [`CentroidStarMesher3D`] seed.
    pub enable_refinement: bool,

    /// Fill the domain at the element size, and return the [`Delaunay3D`] mesh,
    /// optimized or not, only when it is better than a poor result.
    /// Defaults to `false`.
    pub quality_gate: bool,
}

impl Default for Hxt3D {
    fn default() -> Self {
        Self {
            num_threads: 0,
            enable_refinement: true,
            quality_gate: false,
        }
    }
}

/// What a run of the parallel optimizer did.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct HxtParallelOptimizeStats {
    /// The operations accepted.
    pub ops: OptimizeStats,
    /// The most colours that a relocation sweep needed (`0` when none ran).
    pub colors_used: usize,
    /// Threads of the pool the optimizer ran on.
    pub thread_pool_size: usize,
}

impl HxtParallelOptimizeStats {
    fn new() -> Self {
        Self {
            thread_pool_size: rayon::current_num_threads(),
            ..Self::default()
        }
    }
}

impl Hxt3D {
    pub fn new() -> Self {
        Self::default()
    }

    /// Enable [`Self::quality_gate`], also for the Delaunay base mesh.
    pub fn with_quality_gate(mut self) -> Self {
        self.quality_gate = true;
        self
    }

    /// Run the optimizer on one thread.
    pub fn single_threaded(mut self) -> Self {
        self.num_threads = 1;
        self
    }

    /// Optimize a tetrahedral mesh like
    /// [`crate::mesh_optimize::MeshQualityOptimizer::optimize_with_params`],
    /// with parallel node relocation.
    pub fn parallel_optimize_mesh(
        &self,
        mesh: &mut Mesh,
        config: &OptimizeConfig,
        params: &OptimizeParams,
        mesh_params: &MeshParams,
    ) -> Result<HxtParallelOptimizeStats, MeshAlgoError> {
        if mesh_params.optimize_passes == 0 {
            return self.on_threads(|| Ok(HxtParallelOptimizeStats::new()));
        }
        check_tet_mesh(mesh)?;
        let mut tets = TetMesh::from_mesh(mesh);
        let (stats, _) = self.optimize_tets(&mut tets, config, params, mesh_params, 0.0)?;
        write_back(&tets, mesh);
        Ok(stats)
    }

    fn optimize_tets(
        &self,
        tets: &mut TetMesh,
        config: &OptimizeConfig,
        params: &OptimizeParams,
        mesh_params: &MeshParams,
        insert_below: f64,
    ) -> Result<(HxtParallelOptimizeStats, Vec<TetQuality>), MeshAlgoError> {
        let (rounds, min_size) = (mesh_params.optimize_passes, mesh_params.min_size);
        self.on_threads(|| {
            let mut stats = HxtParallelOptimizeStats::new();
            let colors = &mut stats.colors_used;
            let (ops, quality) = optimize_rounds(
                tets,
                config,
                params,
                rounds,
                min_size,
                insert_below,
                |tm, incidence, free| {
                    relocate_until_stable(tm, incidence, |tm, state| {
                        let groups = color_groups(tm, free, state);
                        *colors = groups.len().max(*colors);
                        groups.iter().map(|nodes| state.relocate(tm, nodes)).sum()
                    })
                },
            )?;
            stats.ops = ops;
            Ok((stats, quality))
        })
    }

    /// Run `f` on a pool of [`Self::num_threads`].
    fn on_threads<T: Send>(
        &self,
        f: impl FnOnce() -> Result<T, MeshAlgoError> + Send,
    ) -> Result<T, MeshAlgoError> {
        if self.num_threads == 0 {
            return f();
        }
        rayon::ThreadPoolBuilder::new()
            .num_threads(self.num_threads)
            .build()
            .map_err(|e| MeshAlgoError::Generation(format!("rayon thread pool: {e}")))?
            .install(f)
    }
}

impl Mesher3D for Hxt3D {
    fn name(&self) -> &'static str {
        "HXT Parallel Delaunay 3D"
    }

    fn mesh_3d(&self, surface: &Mesh, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        // Without the optimizer the filled mesh would keep its slivers.
        if self.quality_gate && self.enable_refinement && params.optimize_passes > 0 {
            /// Smallest dihedral angle at which no other mesh is tried.
            const GOOD_ANGLE_DEG: f64 = 15.0;
            /// Angles below this one are worth new nodes.
            const INSERT_BELOW_DEG: f64 = 25.0;
            let good = QualityGate {
                min_dihedral_deg: GOOD_ANGLE_DEG,
                ..QualityGate::roadmap_hard_gate()
            };
            check_mesh_params(params)?;
            let size = params.element_size.min(params.max_size);
            let is_good = |quality: Vec<TetQuality>| {
                let shapes =
                    (quality.into_par_iter().flatten_iter()).map(|(angle, ratio)| (angle, -ratio));
                let stats = TetMeshQualityStats::from_shapes(shapes);
                good.violations(&stats).is_empty()
            };
            let fill = || {
                let (mut tets, first_new) = delaunay_refine::Mesher::fill(surface, size)
                    .map_err(MeshAlgoError::Generation)?;
                let (config, optimize) = Default::default();
                let (_, quality) =
                    self.optimize_tets(&mut tets, &config, &optimize, params, INSERT_BELOW_DEG)?;
                let mut ok = is_good(quality);
                if !ok {
                    // more rounds cost less than another mesh
                    let (_, quality) = self.optimize_tets(
                        &mut tets,
                        &config,
                        &optimize,
                        params,
                        INSERT_BELOW_DEG,
                    )?;
                    ok = is_good(quality);
                }
                restore(&mut tets, surface, first_new)?;
                Ok::<_, MeshAlgoError>((tets.to_mesh(), ok))
            };
            return match fill() {
                Ok((mesh, true)) => Ok(mesh),
                Ok((mesh, false)) => match self.graded(surface, params) {
                    Ok(other) if !candidate_is_better(&mesh, &other, size) => Ok(other),
                    _ => Ok(mesh),
                },
                Err(_) => self.graded(surface, params),
            };
        }
        self.graded(surface, params)
    }
}

impl Hxt3D {
    /// [`Self::parallel_optimize_mesh`] with the default settings.
    fn optimize(
        &self,
        mesh: &mut Mesh,
        params: &MeshParams,
    ) -> Result<HxtParallelOptimizeStats, MeshAlgoError> {
        self.parallel_optimize_mesh(
            mesh,
            &OptimizeConfig::default(),
            &OptimizeParams::default(),
            params,
        )
    }

    /// Mesh with [`Delaunay3D`], whose elements grow away from the surface as
    /// their shape allows, and optimize.
    fn graded(&self, surface: &Mesh, params: &MeshParams) -> Result<Mesh, MeshAlgoError> {
        let base = if self.enable_refinement {
            let delaunay = Delaunay3D {
                quality_gate: self.quality_gate,
                ..Delaunay3D::default()
            };
            delaunay.mesh_3d(surface, params)?
        } else {
            CentroidStarMesher3D.mesh_3d(surface, params)?
        };
        let mut mesh = base.clone();
        let optimized = self.optimize(&mut mesh, params);
        if self.quality_gate && (optimized.is_err() || quality_score(&mesh) < quality_score(&base))
        {
            return Ok(base);
        }
        optimized.map(|_| mesh)
    }
}

/// Put the nodes of the surface, which `fill` perturbs, back in their place: those
/// with ids below `first_new`.
fn restore(tets: &mut TetMesh, surface: &Mesh, first_new: u64) -> Result<(), MeshAlgoError> {
    for (id, p) in tets.node_ids.iter().zip(&mut tets.nodes) {
        if *id < first_new {
            let node = &surface.nodes[id];
            *p = [node.position.x, node.position.y, node.position.z];
        }
    }
    let nodes = &tets.nodes;
    let is_sound = |tet: &Tet| {
        let [a, b, c, d] = tet.nodes.map(|n| nodes[n as usize]);
        signed_volume_tet(a, b, c, d) > 0.0
    };
    if tets.tets.par_iter().all(is_sound) {
        Ok(())
    } else {
        Err(MeshAlgoError::Generation(
            "a tetrahedron on the surface has no volume".to_string(),
        ))
    }
}

/// Color `nodes` so that no two of a color share a tetrahedron: their
/// relocation evaluations are independent. The others get `u32::MAX`.
///
/// Greedy first-fit in the given order.
fn color_node_adjacency(tm: &TetMesh, incidence: &Incidence, nodes: &[u32], colors: &mut [u32]) {
    const NONE: u32 = u32::MAX;
    // the last node with a neighbour of the colour
    let mut seen_by: Vec<u32> = Vec::new();
    for &v in nodes {
        for &t in incidence.tets_of(v) {
            for n in tm.tets[t as usize].nodes {
                if colors[n as usize] != NONE {
                    seen_by[colors[n as usize] as usize] = v;
                }
            }
        }
        let color = seen_by.iter().position(|&n| n != v);
        colors[v as usize] = color.unwrap_or_else(|| {
            seen_by.push(NONE);
            seen_by.len() - 1
        }) as u32;
    }
}

/// The active ones of the `free` nodes (ascending) by colour.
fn color_groups(tm: &TetMesh, free: &[u32], state: &mut Relocation) -> Vec<Vec<u32>> {
    let mut active = state.take_active();
    active.retain(|v| free.binary_search(v).is_ok());
    let colors = &mut state.colors;
    color_node_adjacency(tm, state.incidence, &active, colors);
    let mut groups = Vec::new();
    for v in active {
        let color = std::mem::replace(&mut colors[v as usize], u32::MAX) as usize;
        if color >= groups.len() {
            groups.resize(color + 1, Vec::new());
        }
        groups[color].push(v);
    }
    groups
}

/// The same as [`crate::mesh_optimize::mesh_quality_stats`], which is parallel
/// too.
pub fn parallel_mesh_quality_stats(mesh: &Mesh) -> TetMeshQualityStats {
    crate::mesh_optimize::mesh_quality_stats(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::delaunay_3d::Delaunay3D;
    use crate::mesh_optimize::{
        MeshQualityOptimizer, QualityMetric, mesh_quality_stats, signed_volume_tet,
    };
    use crate::traits::Mesher3D;
    use rmsh_model::{Element, ElementType, Mesh, Node};

    fn box_surface(lx: f64, ly: f64, lz: f64) -> Mesh {
        let mut mesh = Mesh::new();
        for (id, xyz) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [lx, 0.0, 0.0]),
            (3, [lx, ly, 0.0]),
            (4, [0.0, ly, 0.0]),
            (5, [0.0, 0.0, lz]),
            (6, [lx, 0.0, lz]),
            (7, [lx, ly, lz]),
            (8, [0.0, ly, lz]),
        ] {
            mesh.add_node(Node::new(id, xyz[0], xyz[1], xyz[2]));
        }
        for (id, nodes) in [
            (1, vec![1, 2, 3, 4]),
            (2, vec![5, 6, 7, 8]),
            (3, vec![1, 2, 6, 5]),
            (4, vec![2, 3, 7, 6]),
            (5, vec![3, 4, 8, 7]),
            (6, vec![4, 1, 5, 8]),
        ] {
            mesh.add_element(Element::new(id, ElementType::Quad4, nodes));
        }
        mesh
    }

    fn cube_surface() -> Mesh {
        box_surface(1.0, 1.0, 1.0)
    }

    /// Mesh the closed surface with the sequential Delaunay pipeline (the
    /// insertion phase Hxt3D delegates to) — the shared input for the
    /// serial-vs-parallel acceptance comparisons.
    fn delaunay_volume(surface: &Mesh, size: f64) -> Mesh {
        Delaunay3D::default()
            .mesh_3d(surface, &MeshParams::with_size(size))
            .unwrap()
    }

    /// Bit-exact mesh equality: node coordinate bits (sorted by node id) and
    /// the element connectivity sequence. The v1 determinism contract of the
    /// parallel optimization layer is that same input + same config produce
    /// bit-identical output for any `num_threads`.
    fn meshes_bit_identical(a: &Mesh, b: &Mesh) -> bool {
        if a.nodes.len() != b.nodes.len() || a.elements.len() != b.elements.len() {
            return false;
        }
        let mut na: Vec<_> = a
            .nodes
            .iter()
            .map(|(id, n)| {
                (
                    *id,
                    n.position.x.to_bits(),
                    n.position.y.to_bits(),
                    n.position.z.to_bits(),
                )
            })
            .collect();
        na.sort_unstable_by_key(|e| e.0);
        let mut nb: Vec<_> = b
            .nodes
            .iter()
            .map(|(id, n)| {
                (
                    *id,
                    n.position.x.to_bits(),
                    n.position.y.to_bits(),
                    n.position.z.to_bits(),
                )
            })
            .collect();
        nb.sort_unstable_by_key(|e| e.0);
        if na != nb {
            return false;
        }
        a.elements
            .iter()
            .zip(&b.elements)
            .all(|(ea, eb)| ea.etype == eb.etype && ea.node_ids == eb.node_ids)
    }

    fn tet_coords(mesh: &Mesh, ids: &[u64; 4]) -> Option<[[f64; 3]; 4]> {
        let mut pts = [[0.0; 3]; 4];
        for (k, id) in ids.iter().enumerate() {
            let node = mesh.nodes.get(id)?;
            pts[k] = [node.position.x, node.position.y, node.position.z];
        }
        Some(pts)
    }

    /// Domain-preservation invariant: total tet volume.
    fn total_tet_volume(mesh: &Mesh) -> f64 {
        mesh.elements
            .iter()
            .filter(|e| e.etype == ElementType::Tetrahedron4 && e.node_ids.len() == 4)
            .filter_map(|e| {
                let ids = [e.node_ids[0], e.node_ids[1], e.node_ids[2], e.node_ids[3]];
                tet_coords(mesh, &ids)
            })
            .map(|p| signed_volume_tet(p[0], p[1], p[2], p[3]).abs())
            .sum()
    }

    #[test]
    fn hxt_3d_generates_mesh() {
        let mesh = Hxt3D::default()
            .mesh_3d(&cube_surface(), &MeshParams::with_size(0.4))
            .unwrap();
        assert!(mesh.elements_by_dimension(3).len() > 0);
    }

    // ── HXT rayon-parallel optimization layer ──────────────────────

    #[test]
    fn node_coloring_is_valid_deterministic_and_pinned_on_box_fixture() {
        let surface = cube_surface();
        let volume = delaunay_volume(&surface, 0.4);
        let tm = TetMesh::from_mesh(&volume);
        let incidence = Incidence::new(&tm, QualityMetric::MinAngle);
        let nodes: Vec<u32> = (0..tm.nodes.len() as u32).collect();
        let color = || {
            let mut colors = vec![u32::MAX; nodes.len()];
            color_node_adjacency(&tm, &incidence, &nodes, &mut colors);
            colors
        };
        let colors = color();
        assert_eq!(colors.len(), tm.nodes.len());
        // Validity: endpoints of every tet edge carry different colors, so a
        // color class is an independent set — relocations inside one class
        // touch disjoint stars.
        for tet in &tm.tets {
            for i in 0..4 {
                for j in (i + 1)..4 {
                    assert_ne!(
                        colors[tet.nodes[i] as usize], colors[tet.nodes[j] as usize],
                        "edge ({}, {}) is monochromatic",
                        tet.nodes[i], tet.nodes[j]
                    );
                }
            }
        }
        // Determinism of the coloring itself.
        assert_eq!(colors, color());
        let used = colors.iter().copied().max().unwrap_or(0) + 1;
        eprintln!("box fixture node-adjacency colors: {used}");
        assert_eq!(used, 7, "measured box-fixture color count drifted");
    }

    #[test]
    fn parallel_quality_stats_bit_match_serial() {
        for (name, (lx, ly, lz), size) in [
            ("cube", (1.0, 1.0, 1.0), 0.4),
            ("stretched", (1.8, 1.1, 0.9), 0.38),
        ] {
            let volume = delaunay_volume(&box_surface(lx, ly, lz), size);
            let serial = mesh_quality_stats(&volume);
            let par = parallel_mesh_quality_stats(&volume);
            eprintln!(
                "{name}: serial(min={:.6}, p95={:.6}, sliver={:.6}, n={}) parallel(min={:.6}, p95={:.6}, sliver={:.6}, n={})",
                serial.min_dihedral_deg,
                serial.p95_radius_edge,
                serial.sliver_fraction,
                serial.tet_count,
                par.min_dihedral_deg,
                par.p95_radius_edge,
                par.sliver_fraction,
                par.tet_count,
            );
            assert_eq!(serial.tet_count, par.tet_count);
            assert_eq!(
                serial.min_dihedral_deg.to_bits(),
                par.min_dihedral_deg.to_bits()
            );
            assert_eq!(
                serial.p95_radius_edge.to_bits(),
                par.p95_radius_edge.to_bits()
            );
            assert_eq!(
                serial.sliver_fraction.to_bits(),
                par.sliver_fraction.to_bits()
            );
        }
    }

    /// Parity acceptance: the parallel pipeline matches or beats the serial
    /// optimizer on the box/stretched/slender fixture family.
    ///
    /// Measured contract (bit-deterministic pipeline, values stable):
    ///
    /// * **box** (input min 5.625, p95 8.855): serial(min 21.403, p95
    ///   3.639, sliver 0) vs parallel(min 22.279, p95 2.989, sliver 0). The
    ///   color-class ordering of the batch commits differs from the serial
    ///   sweep's index ordering, so the descent reaches a different local
    ///   optimum, here a better one. Pinned as
    ///   `>= serial - 1.0 deg` and `<= 1.1 * serial`; both paths lift the
    ///   input min from 5.6 deg by more than 3x.
    /// * **stretched** (input min 0.176, p95 1204.910): min and p95 equal to
    ///   serial (min 0.176, p95 1204.910).
    /// * **slender**: min and p95 equal to serial (0.069 deg / 56547.622),
    ///   with fewer slivers.
    #[test]
    fn parallel_pipeline_matches_serial_optimizer_on_box() {
        let (q_in, q_ser, q_par, stats) = serial_vs_parallel(1.0, 1.0, 1.0, 0.4);
        eprintln!(
            "box parity: input(min={:.3}, p95={:.3}) serial(min={:.3}, p95={:.3}, sliver={:.4}, n={}) parallel(min={:.3}, p95={:.3}, sliver={:.4}, n={}) stats={stats:?}",
            q_in.min_dihedral_deg,
            q_in.p95_radius_edge,
            q_ser.min_dihedral_deg,
            q_ser.p95_radius_edge,
            q_ser.sliver_fraction,
            q_ser.tet_count,
            q_par.min_dihedral_deg,
            q_par.p95_radius_edge,
            q_par.sliver_fraction,
            q_par.tet_count
        );
        // Non-degradation vs the un-optimized input (the serial optimizer's
        // own pinning style), on both axes.
        assert!(q_par.min_dihedral_deg >= q_in.min_dihedral_deg);
        assert!(q_par.p95_radius_edge <= q_in.p95_radius_edge);
        // Radius-edge: within the ordering cost of
        // serial (measured 2.989 against 3.639).
        assert!(
            q_par.p95_radius_edge <= 1.1 * q_ser.p95_radius_edge,
            "box: parallel p95 {:.3} > 1.1 * serial {:.3}",
            q_par.p95_radius_edge,
            q_ser.p95_radius_edge
        );
        assert!(
            (q_par.p95_radius_edge - 2.989).abs() < 0.05,
            "box: pinned parallel p95 drifted to {}",
            q_par.p95_radius_edge
        );
        // Min dihedral: within the measured ordering-cost band of serial
        // (measured delta +0.876 deg) and pinned near the measured value.
        assert!(
            q_par.min_dihedral_deg >= q_ser.min_dihedral_deg - 1.0,
            "box: parallel min dihedral {:.3} fell >1 deg below serial {:.3}",
            q_par.min_dihedral_deg,
            q_ser.min_dihedral_deg
        );
        assert!(
            (q_par.min_dihedral_deg - 22.279).abs() < 0.05,
            "box: pinned parallel min dihedral drifted to {}",
            q_par.min_dihedral_deg
        );
        assert_eq!(q_par.sliver_fraction, 0.0);
    }

    #[test]
    fn parallel_pipeline_matches_serial_optimizer_on_stretched_box() {
        let (q_in, q_ser, q_par, stats) = serial_vs_parallel(1.8, 1.1, 0.9, 0.38);
        eprintln!(
            "stretched parity: input(min={:.3}, p95={:.3}) serial(min={:.3}, p95={:.3}, sliver={:.4}, n={}) parallel(min={:.3}, p95={:.3}, sliver={:.4}, n={}) stats={stats:?}",
            q_in.min_dihedral_deg,
            q_in.p95_radius_edge,
            q_ser.min_dihedral_deg,
            q_ser.p95_radius_edge,
            q_ser.sliver_fraction,
            q_ser.tet_count,
            q_par.min_dihedral_deg,
            q_par.p95_radius_edge,
            q_par.sliver_fraction,
            q_par.tet_count
        );
        // Bit-equal to serial on all three axes (measured).
        assert!(q_par.min_dihedral_deg >= q_ser.min_dihedral_deg);
        assert!(q_par.min_dihedral_deg >= q_in.min_dihedral_deg);
        assert!(q_par.p95_radius_edge <= q_ser.p95_radius_edge);
        assert!(q_par.p95_radius_edge <= q_in.p95_radius_edge);
        assert!(q_par.sliver_fraction <= q_ser.sliver_fraction);
        assert!(
            (q_par.p95_radius_edge - 1204.910).abs() < 1.0,
            "stretched: pinned parallel p95 drifted to {}",
            q_par.p95_radius_edge
        );
    }

    #[test]
    fn parallel_pipeline_matches_serial_optimizer_on_slender_box() {
        let (q_in, q_ser, q_par, stats) = serial_vs_parallel(3.2, 0.55, 0.45, 0.26);
        eprintln!(
            "slender parity: input(min={:.3}, p95={:.3}) serial(min={:.3}, p95={:.3}, sliver={:.4}, n={}) parallel(min={:.3}, p95={:.3}, sliver={:.4}, n={}) stats={stats:?}",
            q_in.min_dihedral_deg,
            q_in.p95_radius_edge,
            q_ser.min_dihedral_deg,
            q_ser.p95_radius_edge,
            q_ser.sliver_fraction,
            q_ser.tet_count,
            q_par.min_dihedral_deg,
            q_par.p95_radius_edge,
            q_par.sliver_fraction,
            q_par.tet_count
        );
        // Min and radius-edge bit-equal to serial (measured).
        assert!(q_par.min_dihedral_deg >= q_ser.min_dihedral_deg - 1e-9);
        assert!(q_par.p95_radius_edge <= q_ser.p95_radius_edge);
        assert!(
            (q_par.p95_radius_edge - 56547.622).abs() < 1.0,
            "slender: pinned parallel p95 drifted to {}",
            q_par.p95_radius_edge
        );
        // Fewer slivers than serial (45 of 93 tets against 52 of 94).
        let ser_count = (q_ser.sliver_fraction * q_ser.tet_count as f64).round() as usize;
        let par_count = (q_par.sliver_fraction * q_par.tet_count as f64).round() as usize;
        assert!(
            par_count <= ser_count,
            "slender: parallel sliver count {par_count} > serial {ser_count}"
        );
        assert!(q_par.sliver_fraction <= q_ser.sliver_fraction + 0.01);
    }

    #[test]
    fn parallel_optimize_is_bit_deterministic_across_thread_counts() {
        let surface = box_surface(1.8, 1.1, 0.9);
        let params = MeshParams::with_size(0.38);
        let volume = delaunay_volume(&surface, 0.38);

        let mut run_a = volume.clone();
        Hxt3D::default()
            .parallel_optimize_mesh(
                &mut run_a,
                &OptimizeConfig::default(),
                &OptimizeParams::default(),
                &params,
            )
            .unwrap();
        let mut run_b = volume.clone();
        Hxt3D::default()
            .parallel_optimize_mesh(
                &mut run_b,
                &OptimizeConfig::default(),
                &OptimizeParams::default(),
                &params,
            )
            .unwrap();
        let mut run_c = volume.clone();
        Hxt3D::default()
            .single_threaded()
            .parallel_optimize_mesh(
                &mut run_c,
                &OptimizeConfig::default(),
                &OptimizeParams::default(),
                &params,
            )
            .unwrap();

        assert!(
            meshes_bit_identical(&run_a, &run_b),
            "two all-core runs differ"
        );
        assert!(
            meshes_bit_identical(&run_a, &run_c),
            "single-thread run differs from all-core run"
        );
    }

    #[test]
    fn parallel_pipeline_constructs_the_requested_pool() {
        let surface = box_surface(3.2, 0.55, 0.45);
        let params = MeshParams::with_size(0.26);
        let mut mesh = delaunay_volume(&surface, 0.26);
        let hxt = Hxt3D {
            num_threads: 4,
            ..Default::default()
        };
        let stats = hxt
            .parallel_optimize_mesh(
                &mut mesh,
                &OptimizeConfig::default(),
                &OptimizeParams::default(),
                &params,
            )
            .unwrap();
        assert_eq!(stats.thread_pool_size, 4);
    }

    #[test]
    fn hxt_mesh_3d_is_bit_deterministic_end_to_end() {
        let surface = cube_surface();
        let params = MeshParams::with_size(0.4);
        let a = Hxt3D::default().mesh_3d(&surface, &params).unwrap();
        let b = Hxt3D::default().mesh_3d(&surface, &params).unwrap();
        assert!(meshes_bit_identical(&a, &b));
    }

    /// Shared serial-vs-parallel comparison: mesh the box, optimize one clone
    /// with the serial [`MeshQualityOptimizer`], another with the HXT
    /// parallel pipeline, return the input and both optimized quality stats.
    fn serial_vs_parallel(
        lx: f64,
        ly: f64,
        lz: f64,
        size: f64,
    ) -> (
        crate::mesh_optimize::TetMeshQualityStats,
        crate::mesh_optimize::TetMeshQualityStats,
        crate::mesh_optimize::TetMeshQualityStats,
        HxtParallelOptimizeStats,
    ) {
        let surface = box_surface(lx, ly, lz);
        let params = MeshParams::with_size(size);
        let volume = delaunay_volume(&surface, size);
        let q_in = mesh_quality_stats(&volume);

        let mut serial = volume.clone();
        MeshQualityOptimizer::new()
            .optimize_with_params(&mut serial, &OptimizeParams::default(), &params)
            .unwrap();
        let q_ser = mesh_quality_stats(&serial);

        let mut par = volume.clone();
        let stats = Hxt3D::default()
            .parallel_optimize_mesh(
                &mut par,
                &OptimizeConfig::default(),
                &OptimizeParams::default(),
                &params,
            )
            .unwrap();
        let q_par = mesh_quality_stats(&par);

        // Domain preservation on both paths.
        assert!((total_tet_volume(&serial) - lx * ly * lz).abs() < 1e-6);
        assert!((total_tet_volume(&par) - lx * ly * lz).abs() < 1e-6);
        (q_in, q_ser, q_par, stats)
    }
}
