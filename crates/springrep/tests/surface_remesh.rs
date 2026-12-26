//! End-to-end tests for the per-face parametric surface remesher.

use std::f64::consts::PI;

use rmsh_algo::MeshParams;
use rmsh_model::Mesh;
use rmsh_springrep::{RemeshOptions, primitives, surface_remesh, volume_mesh_remeshed};

/// Every undirected edge is shared by exactly two triangles.
fn is_closed(mesh: &Mesh) -> bool {
    use std::collections::HashMap;
    let mut edges: HashMap<(u64, u64), u32> = HashMap::new();
    for element in &mesh.elements {
        let ids = &element.node_ids;
        if ids.len() != 3 {
            continue;
        }
        for k in 0..3 {
            let a = ids[k];
            let b = ids[(k + 1) % 3];
            let key = if a < b { (a, b) } else { (b, a) };
            *edges.entry(key).or_insert(0) += 1;
        }
    }
    !edges.is_empty() && edges.values().all(|&count| count == 2)
}

/// The signed enclosed volume of a triangle surface (divergence theorem).
fn surface_volume(mesh: &Mesh) -> f64 {
    let point = |id: &u64| {
        let n = &mesh.nodes[id];
        [n.position.x, n.position.y, n.position.z]
    };
    let mut volume = 0.0;
    for element in &mesh.elements {
        if element.node_ids.len() != 3 {
            continue;
        }
        let a = point(&element.node_ids[0]);
        let b = point(&element.node_ids[1]);
        let c = point(&element.node_ids[2]);
        let cross = [
            b[1] * c[2] - b[2] * c[1],
            b[2] * c[0] - b[0] * c[2],
            b[0] * c[1] - b[1] * c[0],
        ];
        volume += (a[0] * cross[0] + a[1] * cross[1] + a[2] * cross[2]) / 6.0;
    }
    volume.abs()
}

#[test]
fn box_remesh_is_closed_and_preserves_volume() {
    let solid = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
    let (surface, report) =
        surface_remesh(&solid, &RemeshOptions::with_size(0.4)).expect("remesh succeeds");
    assert!(
        !report.whole_surface_fallback,
        "unexpected fallback: {report:?}"
    );
    assert!(is_closed(&surface), "remeshed box is not closed");
    assert!((surface_volume(&surface) - 1.0).abs() < 1.0e-2);
}

#[test]
fn box_volume_mesh_from_the_remeshed_surface_conserves_volume() {
    let solid = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
    let mesh = volume_mesh_remeshed(
        &solid,
        &MeshParams::with_size(0.4),
        &RemeshOptions::with_size(0.4),
    )
    .expect("volume meshing succeeds");
    let report = rmsh_algo::inspect_volume_mesh(&mesh);
    assert!(report.tet_count > 0);
    assert!(
        report.volume_error(1.0) < 0.02,
        "volume {} vs 1",
        report.volume
    );
}

#[test]
fn sphere_remesh_strategies_are_closed_and_preserve_volume() {
    use rmsh_springrep::SphereStrategy;
    let solid = primitives::sphere([0.0, 0.0, 0.0], 1.0).expect("sphere builds");
    let expected = 4.0 / 3.0 * PI;
    for strategy in [
        SphereStrategy::Auto,
        SphereStrategy::CubeSphere,
        SphereStrategy::BandCaps,
        SphereStrategy::EquatorSplit,
    ] {
        let options = RemeshOptions::with_size(0.4).with_sphere_strategy(strategy);
        let (surface, report) =
            surface_remesh(&solid, &options).unwrap_or_else(|e| panic!("{strategy:?}: {e}"));
        assert!(
            !report.whole_surface_fallback,
            "{strategy:?} fell back: {report:?}"
        );
        assert!(is_closed(&surface), "{strategy:?} is not closed");
        let error = (surface_volume(&surface) - expected).abs() / expected;
        assert!(error < 0.08, "{strategy:?} volume error {error}");
    }
}

#[test]
fn cylinder_remesh_is_closed() {
    let solid =
        primitives::cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 2.0], 0.5).expect("cylinder builds");
    let (surface, _report) =
        surface_remesh(&solid, &RemeshOptions::with_size(0.3)).expect("remesh succeeds");
    assert!(is_closed(&surface), "remeshed cylinder is not closed");
}

#[test]
fn torus_remesh_is_closed() {
    let solid = primitives::torus([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 0.3)
        .expect("torus builds");
    let (surface, _report) =
        surface_remesh(&solid, &RemeshOptions::with_size(0.3)).expect("remesh succeeds");
    assert!(is_closed(&surface), "remeshed torus is not closed");
}
