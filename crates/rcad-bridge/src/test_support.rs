//! Test-only fixtures shared by the bridge modules (compiled under cfg(test)
//! only — never part of the published crate surface).

use std::sync::{Arc, RwLock};

use glam::DVec3;
use rcad_kernel::topo_shape::Shape;
use rcad_kernel::topods::{BRep, TShape};
use rcad_tess::b_rep_mesh::facade::IncrementalMesh;

/// A unit box [0,1]^3 BRep tessellated through the open-source
/// `IncrementalMesh` facade, returned shared because the mesher keeps its
/// own handle while running. The walk under test only READS triangulations;
/// the mounting happens here.
pub fn meshed_unit_box() -> Arc<RwLock<BRep>> {
    let brep = unit_box_brep();
    // The solid root occurrence: make_box_brep records it (BRep::roots), so
    // the mesher's shape walk reads the recorded handle directly.
    let solid = brep
        .roots
        .iter()
        .find(|s| matches!(s.data.as_ref(), TShape::Solid(_)))
        .cloned()
        .expect("the box carries a solid root");

    let shared: Arc<RwLock<BRep>> = Arc::new(RwLock::new(brep));
    // The `incmesh shape 0.1` DRAW mapping: linear deflection 0.1, not
    // relative, angular deflection 0.5 rad, single-threaded (the facade's
    // OCCT constructor defaults).
    let meshed =
        IncrementalMesh::perform_with_deflection(shared.clone(), &solid, 0.1, false, 0.5, false);
    assert!(meshed.is_done(), "IncrementalMesh::Perform is done");
    shared
}

/// A fresh (untessellated) unit box [0,1]^3 BRep for the geometry-source
/// queries: they project onto the face surfaces and need no triangulation.
pub fn unit_box_brep() -> BRep {
    rcad_modeling::make_box_brep(DVec3::ZERO, DVec3::X, DVec3::Y, 1.0, 1.0, 1.0)
        .expect("the unit box builds")
}
