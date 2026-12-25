//! Downstream consumability pins for the shared body -> surface mesh walk
//! (`rmsh_model::surface_mesh`, re-exported from `rcad-core`): the walked
//! surface mesh feeds rmsh's closed-surface tetrahedralizer directly and
//! round-trips through the rmsh-io MSH writer. These tests live on the rmsh
//! side because they consume rmsh crates; the conversion itself stays
//! rcad-side.

use rmsh_model::surface_mesh;

use crate::test_support::unit_box_body;

/// The walked surface mesh feeds rmsh-algo's closed-surface
/// tetrahedralizer directly.
#[test]
fn walked_box_mesh_feeds_the_tetrahedralizer() {
    let body = unit_box_body();
    let mesh = surface_mesh(&body);
    let volume = rmsh_algo::tetrahedralize_closed_surface(&mesh)
        .expect("the walked box mesh tetrahedralizes");
    assert!(
        volume.elements.iter().any(|e| e.dimension() == 3),
        "the volume mesh carries tetrahedra"
    );
}

/// The walked mesh round-trips through the rmsh-io MSH writer.
#[test]
fn walked_box_mesh_round_trips_through_the_msh_writer() {
    let body = unit_box_body();
    let mesh = surface_mesh(&body);
    let mut bytes = Vec::new();
    rmsh_io::write_msh_v2(&mut bytes, &mesh).expect("the mesh writes as MSH v2");
    let parsed = rmsh_io::load_msh_from_bytes(&bytes).expect("the written file parses");
    assert_eq!(parsed.nodes.len(), mesh.nodes.len());
    assert_eq!(parsed.elements.len(), mesh.elements.len());
}
