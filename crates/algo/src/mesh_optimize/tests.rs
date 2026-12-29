//! Unit and acceptance tests for the 3-D volume quality optimizer.

use super::*;
use crate::delaunay_3d::Delaunay3D;
use crate::traits::Mesher3D;
use rmsh_model::Node;

// ── fixtures ──

fn boundary_node_set(tm: &TetMesh) -> HashSet<u32> {
    let incidence = Incidence::new(tm, QualityMetric::MinAngle);
    (0..tm.nodes.len() as u32)
        .filter(|&n| incidence.on_boundary(n))
        .collect()
}

/// Regular tetrahedron with unit edge (height sqrt(2/3)).
fn regular_tet_points() -> [[f64; 3]; 4] {
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.5 * 3.0f64.sqrt(), 0.0],
        [0.5, 3.0f64.sqrt() / 6.0, (2.0f64 / 3.0).sqrt()],
    ]
}

/// Build a TetMesh from raw nodes + elements; normalize orientations.
pub(super) fn build_tm(nodes: &[(u64, [f64; 3])], elems: &[(u64, [u64; 4])]) -> TetMesh {
    let mut mesh = Mesh::new();
    for (id, p) in nodes {
        mesh.add_node(Node::new(*id, p[0], p[1], p[2]));
    }
    for (id, n) in elems {
        mesh.add_element(Element::new(
            *id,
            ElementType::Tetrahedron4,
            n.iter().copied().collect(),
        ));
    }
    let mut tm = TetMesh::from_mesh(&mesh);
    normalize_orientations(&mut tm).expect("fixture tets are non-degenerate");
    tm
}

/// The 4-tet star: big tetrahedron (nodes 1-4) split by interior node 5.
fn star_mesh(inner: [f64; 3]) -> Mesh {
    let mut mesh = Mesh::new();
    for (id, p) in [
        (1u64, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, inner),
    ] {
        mesh.add_node(Node::new(id, p[0], p[1], p[2]));
    }
    for (id, n) in [
        (1u64, [5u64, 2, 3, 4]),
        (2, [5, 1, 3, 4]),
        (3, [5, 1, 2, 4]),
        (4, [5, 1, 2, 3]),
    ] {
        mesh.add_element(Element::new(
            id,
            ElementType::Tetrahedron4,
            n.iter().copied().collect(),
        ));
    }
    mesh
}

pub(super) fn assert_all_positive(tm: &TetMesh) {
    for tet in &tm.tets {
        let pts = tet.nodes.map(|n| tm.nodes[n as usize]);
        assert!(
            signed_volume_tet(pts[0], pts[1], pts[2], pts[3]) > VOL_EPS,
            "tet {:?} lost positive volume",
            tet.nodes
        );
    }
}

pub(super) fn tm_min_dihedral(tm: &TetMesh) -> f64 {
    tm.tets
        .iter()
        .map(|t| {
            let pts = t.nodes.map(|n| tm.nodes[n as usize]);
            min_dihedral_deg_tet(pts[0], pts[1], pts[2], pts[3])
        })
        .fold(f64::MAX, f64::min)
}

// ── quality measures ──

#[test]
fn min_dihedral_regular_tet_is_arccos_third() {
    let [a, b, c, d] = regular_tet_points();
    let got = min_dihedral_deg_tet(a, b, c, d);
    assert!((got - 70.52877936550931).abs() < 1e-9, "got {got}");
}

#[test]
fn radius_edge_regular_tet_is_sqrt6_over_4() {
    let [a, b, c, d] = regular_tet_points();
    let got = radius_edge_ratio_tet(a, b, c, d);
    let want = 6.0f64.sqrt() / 4.0;
    assert!((got - want).abs() < 1e-9, "got {got}, want {want}");
}

#[test]
fn radius_edge_degenerate_tet_is_infinite() {
    let got = radius_edge_ratio_tet(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 1.0, 0.0],
        [0.25, 0.5, 0.0],
    );
    assert!(got.is_infinite());
}

#[test]
fn scaled_jacobian_regular_tet_is_inv_sqrt2() {
    let [a, b, c, d] = regular_tet_points();
    let got = scaled_jacobian_tet(a, b, c, d);
    assert!(
        (got - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-9,
        "got {got}"
    );
}

#[test]
fn aspect_ratio_regular_tet_is_sqrt6() {
    let [a, b, c, d] = regular_tet_points();
    let got = aspect_ratio_tet(a, b, c, d);
    assert!((got - 6.0f64.sqrt()).abs() < 1e-9, "got {got}");
}

#[test]
fn signed_volume_tracks_orientation() {
    let [a, b, c, d] = regular_tet_points();
    // (a, c, b, d) is the positively-oriented ordering for this fixture.
    let pos = signed_volume_tet(a, c, b, d);
    let neg = signed_volume_tet(a, c, d, b);
    assert!(pos > 0.0 && neg < 0.0 && (pos + neg).abs() < 1e-12);
}

#[test]
fn sliver_definition_matches_regression_fixture() {
    assert!(is_sliver_tet(5.0, 2.0));
    assert!(!is_sliver_tet(7.0, 2.0), "dihedral leg fails");
    assert!(!is_sliver_tet(5.0, 1.5), "radius-edge leg fails");
    let [a, b, c, d] = regular_tet_points();
    assert!(!is_sliver_tet(
        min_dihedral_deg_tet(a, b, c, d),
        radius_edge_ratio_tet(a, b, c, d)
    ));
}

#[test]
fn goodness_polarity_is_uniform_higher_is_better() {
    let [a, b, c, d] = regular_tet_points();
    let bad = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.02, 0.0],
        [0.5, 0.01, 0.05],
    ];
    for metric in [
        QualityMetric::MinAngle,
        QualityMetric::RadiusEdgeRatio,
        QualityMetric::ScaledJacobian,
        QualityMetric::AspectRatio,
    ] {
        let g_good = tet_goodness_points(a, b, c, d, metric);
        let g_bad = tet_goodness_points(bad[0], bad[1], bad[2], bad[3], metric);
        assert!(
            g_good > g_bad,
            "{metric:?}: good {g_good} should outrank bad {g_bad}"
        );
    }
}

// ── 2-3 edge swap ──

/// Two tets sharing face (1,2,3): a flat cap above (node 4) and a tall
/// tet below (node 5). The 2-3 swap replaces the pair with three tets
/// around edge (4,5).
fn sliver_pair_tm() -> TetMesh {
    build_tm(
        &[
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [0.5, 0.9, 0.0]),
            (4, [0.5, 0.3, 0.1]),
            (5, [0.5, 0.3, -1.5]),
        ],
        &[(1, [1, 2, 3, 4]), (2, [1, 2, 3, 5])],
    )
}

#[test]
fn swap_pass_fixes_sliver_pair() {
    let mut tm = sliver_pair_tm();
    let before = tm_min_dihedral(&tm);
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let swaps = edge_swap_pass(&mut tm, incidence, QualityMetric::MinAngle);
    let after = tm_min_dihedral(&tm);
    eprintln!(
        "swap_pass sliver pair: before={before:.6} after={after:.6} swaps={swaps} tets={}",
        tm.tets.len()
    );
    assert_eq!(swaps, 1, "one 2-3 swap expected");
    assert_eq!(tm.tets.len(), 3, "2 tets become 3");
    assert!(after > before, "swap must improve the min dihedral");
    assert_all_positive(&tm);
}

#[test]
fn swap_pass_rejects_non_piercing_edge() {
    // Both apexes on the SAME side of the shared face: the segment
    // cannot pierce the face interior, so the swap is invalid.
    let mut tm = build_tm(
        &[
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [0.5, 0.9, 0.0]),
            (4, [0.5, 0.3, 0.1]),
            (5, [0.5, 0.31, 0.2]),
        ],
        &[(1, [1, 2, 3, 4]), (2, [1, 2, 3, 5])],
    );
    let before_count = tm.tets.len();
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let swaps = edge_swap_pass(&mut tm, incidence, QualityMetric::MinAngle);
    assert_eq!(swaps, 0, "non-piercing swap must be rejected");
    assert_eq!(tm.tets.len(), before_count);
}

#[test]
fn edge_removal_3_2_flips_the_three_tet_fan() {
    // A proper closed 3-tet fan around edge (1,2) piercing the opposite
    // triangle (3,4,5): the 3-2 replaces the fan with the bipyramid pair
    // and preserves the union volume exactly.
    let mut tm = build_tm(
        &[
            (1, [0.45, 0.4, 0.7]),
            (2, [0.55, 0.5, -0.7]),
            (3, [0.0, 0.0, 0.0]),
            (4, [1.0, 0.0, 0.0]),
            (5, [0.5, 0.9, 0.0]),
        ],
        &[(1, [1, 2, 3, 4]), (2, [1, 2, 4, 5]), (3, [1, 2, 5, 3])],
    );
    let before = tm_min_dihedral(&tm);
    let vol_before = tm
        .tets
        .iter()
        .map(|t| {
            let pts = t.nodes.map(|n| tm.nodes[n as usize]);
            signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs()
        })
        .sum::<f64>();
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let flips = edge_removal_pass_3_2(&mut tm, incidence, QualityMetric::MinAngle);
    let after = tm_min_dihedral(&tm);
    let vol_after = tm
        .tets
        .iter()
        .map(|t| {
            let pts = t.nodes.map(|n| tm.nodes[n as usize]);
            signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs()
        })
        .sum::<f64>();
    eprintln!(
        "3-2 fan: before={before:.6} after={after:.6} flips={flips} tets={} vol {vol_before:.9} -> {vol_after:.9}",
        tm.tets.len()
    );
    assert_eq!(flips, 1, "the fan edge should be removable");
    assert_eq!(tm.tets.len(), 2, "3 tets become 2");
    assert!(after > before, "3-2 flip must improve the min dihedral");
    assert!(
        (vol_before - vol_after).abs() < 1e-12,
        "3-2 must preserve the union volume"
    );
    assert_all_positive(&tm);
}

#[test]
fn edge_removal_3_2_rejects_non_piercing_edge() {
    // The near-degenerate fan whose edge does NOT pierce the opposite
    // triangle: the replacement would change the union, so it is
    // rejected even though it would "improve" the element shapes.
    let mut tm = build_tm(
        &[
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [0.5, 0.001, 0.0]),
            (4, [0.5, 0.0, 0.001]),
            (5, [0.5, 0.8, 0.8]),
        ],
        &[(1, [1, 2, 3, 4]), (2, [1, 2, 4, 5]), (3, [1, 2, 3, 5])],
    );
    let vol_before = tm
        .tets
        .iter()
        .map(|t| {
            let pts = t.nodes.map(|n| tm.nodes[n as usize]);
            signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs()
        })
        .sum::<f64>();
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let flips = edge_removal_pass_3_2(&mut tm, incidence, QualityMetric::MinAngle);
    assert_eq!(flips, 0, "non-piercing 3-2 must be rejected");
    assert_eq!(tm.tets.len(), 3);
    let vol_after = tm
        .tets
        .iter()
        .map(|t| {
            let pts = t.nodes.map(|n| tm.nodes[n as usize]);
            signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs()
        })
        .sum::<f64>();
    assert!((vol_before - vol_after).abs() < 1e-12);
}

// ── node relocation ──

fn star_tm(inner: [f64; 3]) -> TetMesh {
    build_tm(
        &[
            (1, [0.0, 0.0, 0.0]),
            (2, [1.0, 0.0, 0.0]),
            (3, [0.0, 1.0, 0.0]),
            (4, [0.0, 0.0, 1.0]),
            (5, inner),
        ],
        &[
            (1, [5, 2, 3, 4]),
            (2, [5, 1, 3, 4]),
            (3, [5, 1, 2, 4]),
            (4, [5, 1, 2, 3]),
        ],
    )
}

#[test]
fn relocation_improves_bad_interior_node() {
    let mut tm = star_tm([0.06, 0.05, 0.04]);
    let before = tm_min_dihedral(&tm);
    let pos_before = tm.nodes[4];
    let free = vec![4u32]; // compact index of node id 5
    let moved = {
        let incidence = Incidence::new(&tm, QualityMetric::MinAngle);
        let mut state = Relocation::new(&tm, &incidence);
        relocate_pass(&mut tm, &free, QualityMetric::MinAngle, &mut state)
    };
    let after = tm_min_dihedral(&tm);
    let pos_after = tm.nodes[4];
    eprintln!(
        "relocation: before={before:.6} after={after:.6} moved={moved} pos {pos_before:?} -> {pos_after:?}"
    );
    assert_eq!(moved, 1, "the interior node should move");
    assert!(after > before, "relocation must improve the min dihedral");
    assert_all_positive(&tm);
}

#[test]
fn relocation_never_moves_boundary_nodes() {
    let mut tm = star_tm([0.25, 0.25, 0.25]);
    let bnd = boundary_node_set(&tm);
    assert!(!bnd.contains(&4), "node id 5 (compact 4) is interior");
    assert_eq!(bnd.len(), 4, "the four big-tet corners are boundary");
    let free = free_nodes(&Incidence::new(&tm, QualityMetric::MinAngle), false);
    assert_eq!(free, vec![4u32], "only the interior node is free");
    let corners_before: Vec<[f64; 3]> = (0..4).map(|i| tm.nodes[i]).collect();
    let _ = {
        let incidence = Incidence::new(&tm, QualityMetric::MinAngle);
        let mut state = Relocation::new(&tm, &incidence);
        relocate_pass(&mut tm, &free, QualityMetric::MinAngle, &mut state)
    };
    for (i, p) in corners_before.iter().enumerate() {
        assert_eq!(tm.nodes[i], *p, "boundary corner {i} moved");
    }
}

// ── edge collapse ──

#[test]
fn collapse_merges_short_edge_into_boundary_endpoint() {
    // Interior node 5 sits ~0.02 from boundary corner 1: edge (1,5) is
    // short; the boundary endpoint 1 survives.
    let mut tm = star_tm([0.02, 0.01, 0.01]);
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let out = edge_collapse_pass(&mut tm, incidence, |a, b| dist(a, b) < 0.15, 2.0, 20.0);
    eprintln!(
        "collapse: collapses={} tets_removed={} final_tets={}",
        out.collapses,
        out.tets_removed,
        tm.tets.len()
    );
    assert_eq!(out.collapses, 1);
    assert_eq!(out.tets_removed, 3, "the 3-tet ring is deleted");
    assert_eq!(tm.tets.len(), 1, "only the big tet survives");
    assert_all_positive(&tm);
    let survivor = tm.tets[0].nodes;
    assert!(survivor.contains(&0), "boundary endpoint kept");
    assert!(!survivor.contains(&4), "collapsed endpoint removed");
}

#[test]
fn collapse_skips_both_boundary_edges() {
    // A 3-tet fan around a short edge (1,2) whose BOTH endpoints are on
    // the boundary (every node of this open fan lies on a boundary face):
    // never collapsed (documented v1 limitation), even though the ring
    // size and length threshold would allow it.
    let mut tm = build_tm(
        &[
            (1, [0.0, 0.0, 0.0]),
            (2, [0.05, 0.0, 0.0]),
            (3, [0.5, 0.001, 0.0]),
            (4, [0.5, 0.0, 0.001]),
            (5, [0.5, 0.8, 0.8]),
        ],
        &[(1, [1, 2, 3, 4]), (2, [1, 2, 4, 5]), (3, [1, 2, 3, 5])],
    );
    assert_eq!(boundary_node_set(&tm).len(), 5, "all nodes are boundary");
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let out = edge_collapse_pass(&mut tm, incidence, |a, b| dist(a, b) < 0.5, 2.0, 20.0);
    assert_eq!(out.collapses, 0, "both-boundary short edge must be skipped");
    assert_eq!(tm.tets.len(), 3);
}

#[test]
fn collapse_respects_length_threshold() {
    let mut tm = star_tm([0.02, 0.01, 0.01]);
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let out = edge_collapse_pass(&mut tm, incidence, |a, b| dist(a, b) < 1e-6, 2.0, 20.0);
    assert_eq!(out.collapses, 0, "edge above threshold is not collapsed");
    assert_eq!(tm.tets.len(), 4);
}

// ── driver ──

#[test]
fn driver_end_to_end_star_counts_consistent() {
    let mut mesh = star_mesh([0.06, 0.05, 0.04]);
    let nodes_before = mesh.node_count();
    let elems_before = mesh.element_count();
    let params = OptimizeParams::default();
    let mp = MeshParams::with_size(0.5);
    let stats = MeshQualityOptimizer::new()
        .optimize_with_params(&mut mesh, &params, &mp)
        .expect("optimize succeeds");
    eprintln!("driver star stats: {stats:?}");
    // Identity: every mesh change is accounted for by one counter.
    assert_eq!(
        mesh.node_count() as i64,
        nodes_before as i64 - stats.collapses as i64
    );
    assert_eq!(
        mesh.element_count() as i64,
        elems_before as i64 + stats.face_swaps_2_3 as i64 - stats.edge_flips_3_2 as i64
            + stats.tets_added_by_removal as i64
            - stats.tets_removed_by_collapse as i64
    );
    assert!(stats.relocations_accepted >= 1, "bad interior node moved");
    for e in &mesh.elements {
        let ids = [e.node_ids[0], e.node_ids[1], e.node_ids[2], e.node_ids[3]];
        let pts = crate::delaunay_3d::tet_points(&mesh, &ids).unwrap();
        assert!(signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs() > VOL_EPS);
    }
}

#[test]
fn driver_rejects_non_tet_mesh() {
    let mut mesh = Mesh::new();
    for (id, p) in [
        (1u64, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [1.0, 1.0, 0.0]),
    ] {
        mesh.add_node(Node::new(id, p[0], p[1], p[2]));
    }
    mesh.add_element(Element::new(1, ElementType::Quad4, vec![1, 2, 3, 4]));
    let err = MeshQualityOptimizer::new()
        .optimize(&mut mesh, &OptimizeParams::default())
        .expect_err("surface mesh must be rejected");
    assert!(matches!(err, MeshAlgoError::InvalidInput(_)), "{err:?}");
}

#[test]
fn driver_rejects_zero_volume_tet() {
    let mut mesh = Mesh::new();
    for (id, p) in [
        (1u64, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [2.0, 0.0, 0.0]),
        (4, [0.5, 0.0, 0.0]),
    ] {
        mesh.add_node(Node::new(id, p[0], p[1], p[2]));
    }
    mesh.add_element(Element::new(1, ElementType::Tetrahedron4, vec![1, 2, 3, 4]));
    let err = MeshQualityOptimizer::new()
        .optimize(&mut mesh, &OptimizeParams::default())
        .expect_err("flat tet must be rejected");
    assert!(matches!(err, MeshAlgoError::Generation(_)), "{err:?}");
}

#[test]
fn driver_zero_rounds_is_a_noop() {
    let mut mesh = star_mesh([0.25, 0.25, 0.25]);
    let nodes_before = mesh.node_count();
    let mp = MeshParams {
        optimize_passes: 0,
        ..MeshParams::with_size(0.5)
    };
    let stats = MeshQualityOptimizer::new()
        .optimize_with_params(&mut mesh, &OptimizeParams::default(), &mp)
        .unwrap();
    assert_eq!(stats, OptimizeStats::default());
    assert_eq!(mesh.node_count(), nodes_before);
}

// ── acceptance fixtures: Delaunay3D box family, before vs after ──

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

/// Mesh the box with Delaunay3D, optimize, print and return both stats.
fn optimize_fixture(
    lx: f64,
    ly: f64,
    lz: f64,
    size: f64,
) -> (TetMeshQualityStats, TetMeshQualityStats, OptimizeStats) {
    let surface = box_surface(lx, ly, lz);
    let params = MeshParams::with_size(size);
    let volume = Delaunay3D::default().mesh_3d(&surface, &params).unwrap();
    let before = mesh_quality_stats(&volume);
    let mut mesh = volume;
    let stats = MeshQualityOptimizer::new()
        .optimize_with_params(&mut mesh, &OptimizeParams::default(), &params)
        .expect("optimize succeeds on mesher output");
    let after = mesh_quality_stats(&mesh);
    // Domain preservation (the invariant that would have caught the
    // pre-gate union corruption): the optimized tets must fill the
    // box exactly.
    assert!(
        (mesh_total_volume(&mesh) - lx * ly * lz).abs() < 1e-6,
        "fixture {lx}x{ly}x{lz}: total volume {} drifted from {}",
        mesh_total_volume(&mesh),
        lx * ly * lz
    );
    eprintln!(
        "fixture {lx}x{ly}x{lz}: before(min={:.3}, p95={:.3}, sliver={:.4}, n={}) \
after(min={:.3}, p95={:.3}, sliver={:.4}, n={}) stats={stats:?}",
        before.min_dihedral_deg,
        before.p95_radius_edge,
        before.sliver_fraction,
        before.tet_count,
        after.min_dihedral_deg,
        after.p95_radius_edge,
        after.sliver_fraction,
        after.tet_count,
    );
    (before, after, stats)
}

/// Total volume of a mesh's tets (the domain-preservation invariant).
fn mesh_total_volume(mesh: &Mesh) -> f64 {
    let mut sum = 0.0;
    for e in &mesh.elements {
        if e.etype != ElementType::Tetrahedron4 {
            continue;
        }
        let ids = [e.node_ids[0], e.node_ids[1], e.node_ids[2], e.node_ids[3]];
        if let Ok(pts) = crate::delaunay_3d::tet_points(mesh, &ids) {
            sum += signed_volume_tet(pts[0], pts[1], pts[2], pts[3]).abs();
        }
    }
    sum
}

#[test]
fn fixture_box_delaunay_optimize_improves_quality() {
    let (surface_mesh, optimized, stats) = {
        let surface = box_surface(1.0, 1.0, 1.0);
        let params = MeshParams::with_size(0.4);
        let meshed = Delaunay3D::default().mesh_3d(&surface, &params).unwrap();
        let mut m = meshed.clone();
        let s = MeshQualityOptimizer::new()
            .optimize_with_params(&mut m, &OptimizeParams::default(), &params)
            .expect("optimize succeeds");
        (meshed, m, s)
    };
    let before = mesh_quality_stats(&surface_mesh);
    let after = mesh_quality_stats(&optimized);
    eprintln!(
        "box deltas: dmin={:+.6} dp95={:+.6} dsliver={:+.6} stats={stats:?}",
        after.min_dihedral_deg - before.min_dihedral_deg,
        after.p95_radius_edge - before.p95_radius_edge,
        after.sliver_fraction - before.sliver_fraction,
    );
    // Domain preservation: the optimized mesh still fills the box.
    assert!(
        (mesh_total_volume(&optimized) - 1.0).abs() < 1e-9,
        "box volume drifted to {}",
        mesh_total_volume(&optimized)
    );
    assert!(
        after.min_dihedral_deg >= before.min_dihedral_deg,
        "box: min dihedral must not degrade"
    );
    assert!(
        after.min_dihedral_deg >= 5.0,
        "min dihedral {:.3} < 5",
        after.min_dihedral_deg
    );
    // The p95 radius-edge ratio (8.855 before) cannot reach 2.0 here: the bad
    // tetrahedra hang on corner-to-corner diagonals of the fixed surface.
    assert!(
        after.p95_radius_edge <= before.p95_radius_edge,
        "box: p95 radius-edge must not degrade"
    );
    // Of the symmetric choices on this box rounding decides; stay well below
    // the start with any of them.
    assert!(
        after.p95_radius_edge < 5.0,
        "box: p95 radius-edge is {}",
        after.p95_radius_edge
    );
    // Slivers eliminated.
    assert_eq!(after.sliver_fraction, 0.0);
}

#[test]
fn fixture_stretched_box_delaunay_optimize_improves_quality() {
    let (before, after, _) = optimize_fixture(1.8, 1.1, 0.9, 0.38);
    eprintln!(
        "stretched deltas: dmin={:+.6} dp95={:+.6} dsliver={:+.6}",
        after.min_dihedral_deg - before.min_dihedral_deg,
        after.p95_radius_edge - before.p95_radius_edge,
        after.sliver_fraction - before.sliver_fraction,
    );
    assert!(after.min_dihedral_deg.is_finite() && after.p95_radius_edge.is_finite());
    // The worst (boundary-locked) element holds; radius-edge improves.
    assert!(after.min_dihedral_deg >= before.min_dihedral_deg);
    assert!(after.p95_radius_edge <= before.p95_radius_edge);
    assert!((after.p95_radius_edge - 1204.910).abs() < 1.0);
    // The count, not the fraction: collapses remove sound tets as well (17 of
    // 66 before, 16 of 59 after).
    let count = |q: &TetMeshQualityStats| (q.sliver_fraction * q.tet_count as f64).round();
    assert!(count(&after) <= count(&before));
}

#[test]
fn segment_pierces_triangle_gate_pins() {
    // Geometry pins for the shared bistellar validity gate, on exactly
    // the fixture coordinates used by the flip tests (moved here from
    // tet_mesh when the flip optimizer retired into delaunay_3d).
    let pa = [0.0, 0.0, 0.0];
    let pb = [1.0, 0.0, 0.0];
    // Non-piercing fan: triangle (3,4,5) in plane x = 0.5; the segment
    // crosses at (0.5, 0, 0), outside the triangle.
    let tri_miss = [[0.5, 0.001, 0.0], [0.5, 0.0, 0.001], [0.5, 0.8, 0.8]];
    assert!(!segment_pierces_triangle(pa, pb, tri_miss));
    // Corrected fan: crossing point strictly inside the triangle.
    let tri_hit = [
        [0.5, -0.002, -0.001],
        [0.5, -0.001, -0.002],
        [0.5, 0.8, 0.8],
    ];
    assert!(segment_pierces_triangle(pa, pb, tri_hit));
    // 2-3 sibling case: both apices on the SAME side of the face plane
    // (segment endpoint on the plane counts as grazing, not piercing).
    let above_a = [0.5, 0.2, 0.4];
    let above_b = [0.5, 0.3, 0.5];
    assert!(!segment_pierces_triangle(above_a, above_b, tri_hit));
    // Endpoint exactly on the triangle plane: no strict piercing.
    let on_plane = [0.5, 0.1, 0.2];
    assert!(!segment_pierces_triangle(pa, on_plane, tri_hit));
}

#[test]
fn inverted_tets_do_not_change_the_boundary() {
    // Two of the four star tets are stored inverted.
    let tm = star_tm([0.25, 0.25, 0.25]);
    assert_eq!(boundary_node_set(&tm), HashSet::from([0, 1, 2, 3]));
}

#[test]
fn normalization_accepts_a_small_sound_tet_and_rejects_a_flat_one() {
    let tet = |z: f64, s: f64| {
        let mut mesh = Mesh::new();
        for (id, p) in [
            (1u64, [0.0, 0.0, 0.0]),
            (2, [s, 0.0, 0.0]),
            (3, [0.0, s, 0.0]),
            (4, [0.2 * s, 0.3 * s, z * s]),
        ] {
            mesh.add_node(Node::new(id, p[0], p[1], p[2]));
        }
        mesh.add_element(Element::new(1, ElementType::Tetrahedron4, vec![1, 2, 3, 4]));
        normalize_orientations(&mut TetMesh::from_mesh(&mesh))
    };
    assert!(tet(1.0, 1.0e-6).is_ok(), "volume 1.7e-19, but sound");
    assert!(tet(1.0e-17, 1.0).is_err());
    assert!(tet(1.0e-17, 1.0e-6).is_err());
}

#[test]
fn quality_tuples_prefer_the_better_radius_edge() {
    // (min dihedral, -radius-edge): both are goodness values
    let (worse, better) = ((20.0, -3.0), (20.0, -1.5));
    assert!(quality_tuple_better(better, worse) && !quality_tuple_better(worse, better));
    assert!(quality_tuple_holds(better, worse) && !quality_tuple_holds(worse, better));
}

#[test]
fn the_fused_quality_kernel_matches_the_single_measures() {
    // deterministic pseudo-random tets, in both orientations
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut unit = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut sound, mut inverted) = (0, 0);
    for _ in 0..2_000 {
        let [a, b, c, d] = [(); 4].map(|_| [(); 3].map(|_| unit()));
        let fused = worst_angle_and_ratio([[a, b, c, d]].into_iter());
        let volume = signed_volume_tet(a, b, c, d);
        assert_eq!(fused.is_some(), volume > VOL_EPS);
        let Some((angle, ratio)) = fused else {
            inverted += 1;
            continue;
        };
        if volume < 1.0e-5 {
            continue; // the two circumcentre solvers differ in conditioning
        }
        sound += 1;
        assert!((angle - min_dihedral_deg_tet(a, b, c, d)).abs() < 1.0e-6);
        let expected = -radius_edge_ratio_tet(a, b, c, d);
        assert!((ratio - expected).abs() < 1.0e-6 * expected.abs());
    }
    assert!(sound > 500 && inverted > 500, "{sound} / {inverted}");
}

/// Few changes are looked up from their nodes, many in the whole mesh.
#[test]
fn a_sweep_lists_the_parts_of_all_changed_tets() {
    // a row of separate tetrahedra
    let count = 40u64;
    let corners = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let nodes: Vec<(u64, [f64; 3])> = (0..count)
        .flat_map(|t| (0..4).map(move |k| (t, k)))
        .map(|(t, k)| {
            let [x, y, z] = corners[k as usize];
            (4 * t + k + 1, [x + 2.0 * t as f64, y, z])
        })
        .collect();
    let tets: Vec<(u64, [u64; 4])> = (0..count)
        .map(|t| (t + 1, [1, 2, 3, 4].map(|k| 4 * t + k)))
        .collect();
    let tm = build_tm(&nodes, &tets);
    let incidence = &mut Incidence::new(&tm, QualityMetric::MinAngle);
    let list = |incidence: &Incidence, since| {
        let parts = incidence.parts_since(&tm, since, |t, parts| {
            let nodes = tm.tets[t as usize].nodes.into_iter();
            let changed = nodes.filter(|&n| incidence.changed[n as usize] >= since);
            parts.extend(changed.map(|n| [n]));
        });
        parts.concat()
    };
    for changed in [3usize, 30] {
        incidence.begin_sweep(Pass::Swap);
        let mut expected = Vec::new();
        for tet in &tm.tets[..changed] {
            incidence.touch(tet.nodes);
            expected.extend(tet.nodes);
        }
        expected.sort_unstable();
        assert_eq!(list(incidence, incidence.clock), expected);
    }
    assert_eq!(list(incidence, 0).len(), tm.nodes.len());
}

#[test]
fn relocation_sweeps_settle() {
    let mut tm = star_tm([0.06, 0.05, 0.04]);
    let incidence = Incidence::new(&tm, QualityMetric::MinAngle);
    let mut state = Relocation::new(&tm, &incidence);
    let sweeps = (0..100)
        .take_while(|_| relocate_pass(&mut tm, &[4], QualityMetric::MinAngle, &mut state) > 0)
        .count();
    assert!((1..100).contains(&sweeps), "{sweeps} sweeps moved the node");
    assert!(!state.is_active(4), "a settled node is not evaluated again");
}
#[test]
fn solve_3x3_identity_system() {
    let result = solve_3x3([
        ([1.0, 0.0, 0.0], 3.0),
        ([0.0, 1.0, 0.0], 5.0),
        ([0.0, 0.0, 1.0], 7.0),
    ]);
    let sol = result.expect("identity system has unique solution");
    assert!((sol[0] - 3.0).abs() < 1e-12);
    assert!((sol[1] - 5.0).abs() < 1e-12);
    assert!((sol[2] - 7.0).abs() < 1e-12);
}

#[test]
fn solve_3x3_general_system() {
    // 2x + y + z = 4, x + 3y + z = 7, x + y + 4z = 9 → x=0.4, y=1.8, z=1.8
    let result = solve_3x3([
        ([2.0, 1.0, 1.0], 4.0),
        ([1.0, 3.0, 1.0], 7.0),
        ([1.0, 1.0, 4.0], 9.0),
    ]);
    let sol = result.expect("general system should have solution");
    // Verify A*x = b.
    let residual_0 = (2.0 * sol[0] + sol[1] + sol[2] - 4.0).abs();
    let residual_1 = (sol[0] + 3.0 * sol[1] + sol[2] - 7.0).abs();
    let residual_2 = (sol[0] + sol[1] + 4.0 * sol[2] - 9.0).abs();
    assert!(residual_0 < 1e-10, "row 0 residual={residual_0}");
    assert!(residual_1 < 1e-10, "row 1 residual={residual_1}");
    assert!(residual_2 < 1e-10, "row 2 residual={residual_2}");
}

#[test]
fn solve_3x3_singular_returns_none() {
    // Rows 0 and 1 are identical → rank-deficient.
    let result = solve_3x3([
        ([1.0, 2.0, 3.0], 6.0),
        ([1.0, 2.0, 3.0], 6.0),
        ([0.0, 0.0, 1.0], 1.0),
    ]);
    assert!(result.is_none(), "singular system should return None");
}
