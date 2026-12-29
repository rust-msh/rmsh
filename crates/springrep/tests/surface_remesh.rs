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

/// The smallest corner angle of a triangle surface, in degrees.
fn min_corner_angle(surface: &rmsh_model::Mesh) -> f64 {
    let mut smallest = 180.0_f64;
    for e in &surface.elements {
        let p: Vec<_> = e
            .node_ids
            .iter()
            .map(|n| surface.nodes[n].position)
            .collect();
        for i in 0..3 {
            let (u, v) = (p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]);
            let cos = u.dot(&v) / (u.norm() * v.norm());
            smallest = smallest.min(cos.clamp(-1.0, 1.0).acos().to_degrees());
        }
    }
    smallest
}

#[test]
fn sphere_bands_stay_well_shaped_at_the_poles() {
    use rmsh_springrep::SphereStrategy;
    // the pole caps used to be fans of one needle per equator segment, the
    // sharper the finer the mesh (5.7 degrees at size 0.1)
    let solid = primitives::sphere([0.5, -1.0, 2.0], 2.0).expect("sphere builds");
    for strategy in [SphereStrategy::BandCaps, SphereStrategy::EquatorSplit] {
        for size in [0.8, 0.4, 0.2] {
            let options = RemeshOptions::with_size(size).with_sphere_strategy(strategy);
            let (surface, _) = surface_remesh(&solid, &options).expect("remesh succeeds");
            assert!(is_closed(&surface), "{strategy:?} at {size} is not closed");
            let angle = min_corner_angle(&surface);
            assert!(angle > 25.0, "{strategy:?} at {size}: {angle:.1} degrees");
            for node in surface.nodes.values() {
                let p = node.position;
                let r = ((p.x - 0.5).powi(2) + (p.y + 1.0).powi(2) + (p.z - 2.0).powi(2)).sqrt();
                assert!((r - 2.0).abs() < 1e-9, "node off the sphere: {r}");
            }
        }
    }
}

#[test]
fn volume_mesh_respects_the_element_size() {
    use rmsh_algo::{Delaunay3D, MeshParams, Mesher3D};
    use rmsh_springrep::SphereStrategy;
    // joining every surface triangle to the centre gives good angles but
    // elements as long as the radius
    let solid = primitives::sphere([0.0, 0.0, 0.0], 1.0).expect("sphere builds");
    let options = RemeshOptions::with_size(0.4).with_sphere_strategy(SphereStrategy::BandCaps);
    let (surface, _) = surface_remesh(&solid, &options).expect("remesh succeeds");
    let mesh = Delaunay3D::new()
        .with_quality_gate()
        .mesh_3d(&surface, &MeshParams::with_size(0.4))
        .expect("meshes");
    assert!(
        mesh.elements.len() > surface.elements.len() * 3 / 2,
        "{} tets",
        mesh.elements.len()
    );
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
    let solid =
        primitives::torus([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 0.3).expect("torus builds");
    let (surface, _report) =
        surface_remesh(&solid, &RemeshOptions::with_size(0.3)).expect("remesh succeeds");
    assert!(is_closed(&surface), "remeshed torus is not closed");
}

#[test]
fn planar_faces_with_fine_rims_have_no_needles() {
    // the rim of a small hole or a thin cylinder is much finer than the face
    let block = primitives::box_solid([-1.0, -1.0, 0.0], [2.0, 2.0, 0.5]).unwrap();
    let hole = primitives::cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 3.0], 0.05).unwrap();
    let drilled = rmsh_springrep::boolean::difference(&block, &hole).unwrap();
    let thin = primitives::cylinder([0.0; 3], [0.0, 0.0, 1.0], 0.1).unwrap();
    for (name, solid) in [("drilled block", drilled), ("thin cylinder", thin)] {
        let (surface, report) =
            surface_remesh(&solid, &RemeshOptions::with_size(0.3)).expect("remesh succeeds");
        assert!(is_closed(&surface), "{name} is not closed");
        assert!(!report.whole_surface_fallback, "{name} fell back");
        let angle = min_corner_angle(&surface);
        assert!(angle > 30.0, "{name}: {angle:.1} degrees");
    }
}

#[test]
fn volume_meshes_are_optimized_by_default() {
    use rmsh_algo::{MeshParams, inspect_volume_mesh};
    let block = primitives::box_solid([-1.0, -1.0, 0.0], [2.0, 2.0, 0.5]).unwrap();
    let hole = primitives::cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 3.0], 0.3).unwrap();
    let solid = rmsh_springrep::boolean::difference(&block, &hole).unwrap();
    let (surface, _) = surface_remesh(&solid, &RemeshOptions::with_size(0.3)).unwrap();
    let mesh = rmsh_algo::volume_mesh_from_surface(&surface, &MeshParams::with_size(0.3)).unwrap();
    let report = inspect_volume_mesh(&mesh);
    // 6 degrees without the optimizer
    assert!(report.min_dihedral_deg > 15.0, "{report:?}");
    assert!(report.p95_radius_edge < 2.0, "{report:?}");
    // the surface, and with it the volume, is kept
    assert!((report.volume - surface_volume(&surface)).abs() < 1e-9);
    assert!(surface.nodes.keys().all(|id| mesh.nodes.contains_key(id)));
}

#[test]
fn no_flat_tetrahedra_are_left_along_a_curved_surface() {
    let torus = primitives::torus([0.0; 3], [0.0, 0.0, 1.0], 1.0, 0.3).unwrap();
    // 5.9 and 7.8 degrees without node insertion
    for h in [0.1306, 0.1399] {
        let (surface, _) = surface_remesh(&torus, &RemeshOptions::with_size(h)).unwrap();
        let mesh =
            rmsh_algo::volume_mesh_from_surface(&surface, &MeshParams::with_size(h)).unwrap();
        let report = rmsh_algo::inspect_volume_mesh(&mesh);
        assert!(report.min_dihedral_deg > 20.0, "{h}: {report:?}");
        assert!((report.volume - surface_volume(&surface)).abs() < 1e-9);
        assert!(surface.nodes.keys().all(|id| mesh.nodes.contains_key(id)));
    }
}

#[test]
fn a_plate_thinner_than_the_elements_keeps_its_volume() {
    let plate = primitives::box_solid([0.0; 3], [1.0, 0.7, 0.06]).unwrap();
    // four nodes on opposite faces are often coplanar here
    for h in [0.04, 0.123, 0.1313] {
        let (surface, _) = surface_remesh(&plate, &RemeshOptions::with_size(h)).unwrap();
        let mesh =
            rmsh_algo::volume_mesh_from_surface(&surface, &MeshParams::with_size(h)).unwrap();
        let report = rmsh_algo::inspect_volume_mesh(&mesh);
        assert!(
            (report.volume / 0.042 - 1.0).abs() < 1e-9,
            "{h}: {report:?}"
        );
        assert!(report.min_dihedral_deg > 20.0, "{h}: {report:?}");
    }
}

#[test]
fn a_sphere_is_filled_at_the_element_size() {
    let sphere = primitives::sphere([0.0; 3], 0.6).unwrap();
    // The fallback, with larger elements inside, has a ratio of 1.26 for both. It
    // was used because of a tetrahedron without a volume, and of long ones.
    for h in [0.0645, 0.1055] {
        let (surface, _) = surface_remesh(&sphere, &RemeshOptions::with_size(h)).unwrap();
        let mesh =
            rmsh_algo::volume_mesh_from_surface(&surface, &MeshParams::with_size(h)).unwrap();
        let report = rmsh_algo::inspect_volume_mesh(&mesh);
        assert!(report.min_dihedral_deg > 20.0, "{h}: {report:?}");
        assert!(report.p95_radius_edge < 1.2, "{h}: {report:?}");
        assert!((report.volume - surface_volume(&surface)).abs() < 1e-9);
    }
}

#[test]
fn the_default_sizing_does_not_depend_on_the_units() {
    let count = |k: f64| {
        let torus = primitives::torus([0.0; 3], [0.0, 0.0, 1.0], k, 0.35 * k).unwrap();
        let (surface, _) = surface_remesh(&torus, &RemeshOptions::with_size(0.3 * k)).unwrap();
        surface.elements.len() as f64
    };
    let unit = count(1.0);
    for k in [0.01, 100.0] {
        assert!((count(k) / unit - 1.0).abs() < 0.05, "scale {k}");
    }
}

#[test]
fn an_open_sheet_is_meshed_at_the_requested_size() {
    let l = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 2.0, 0.0],
    ];
    let sheet = primitives::planar_polygon(&l).unwrap();
    let (surface, report) = surface_remesh(&sheet, &RemeshOptions::with_size(0.2)).unwrap();
    assert!(!report.whole_surface_fallback && report.fallback.is_empty());
    let point = |id: &u64| surface.nodes[id].position;
    let mut area = 0.0;
    for t in &surface.elements {
        let [a, b, c] = [0, 1, 2].map(|k| point(&t.node_ids[k]));
        area += (b - a).cross(&(c - a)).norm() / 2.0;
        assert!((b - a).norm().max((c - b).norm()).max((a - c).norm()) < 0.4);
    }
    assert!((area - 3.0).abs() < 1e-9, "{area}");
}
