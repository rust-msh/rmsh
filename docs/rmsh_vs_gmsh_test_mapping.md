# RMSH Test Cases vs GMSH Mapping Table

> Historical note (2026-12-28): this table predates the kernel-decoupling refactor. Some paths no longer exist — STEP I/O lives in `rmsh-springrep`'s `step` module, there is no `crates/renderer`, and the current module map is in the mdBook architecture page. The table is kept for traceability.

## Overview

rmsh (Rust Mesh) is a Rust mesh generation and optimization framework whose algorithm system, file formats, Python API, and topological classification are all designed around the GMSH ecosystem. This document uses **GMSH functional dimensions** as the thread and maps the corresponding rmsh test cases item by item.

| GMSH functional domain | rmsh module | Mapping relationship |
|---|---|---|
| 2D mesh algorithms | `crates/algo/src/` | Algorithm number 1:1 mapping |
| 3D mesh algorithms | `crates/algo/src/` | Algorithm number 1:1 mapping |
| Mesh optimization | `crates/algo/src/` | Algorithms ported from GMSH source |
| MSH file format | `crates/io/src/msh.rs` | v2.2/v4.1 full read/write |
| STEP I/O | `crates/io/src/step.rs` | gmsh_strict compatibility mode |
| Python API | `crates/py/src/lib.rs` | API signatures imitated 1:1 |
| Element type ID | `crates/model/src/element.rs` | `from_gmsh_type_id()` |
| Topological classification | `crates/geo/src/classify.rs` | Ported from `classifyFaces` |
| Rendering style | `crates/renderer/src/scene.rs` | GMSH default color scheme |

---

## 1. 2D Mesh Algorithms (GMSH Mesh.Algorithm)

| GMSH algorithm no. | GMSH name | rmsh module | rmsh test function | Test content |
|---|---|---|---|---|
| 1 | MeshAdapt | `mesh_adapt_2d.rs` | `mesh_adapt_handles_square_with_hole` | Local edge split/collapse/swap on a square domain with a hole |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `frontal_delaunay_handles_l_shape` | Advancing front on an L-shaped domain |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `frontal_delaunay_handles_rectangle` | Advancing front on a rectangular domain |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `frontal_delaunay_handles_hole_domain` | Advancing front on a square domain with a hole |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `bowyer_watson_insertion_adds_local_triangles` | Point-by-point insertion verification |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `segment_intersection_detects_crossing` | Segment intersection detection |
| 6 | Frontal-Delaunay | `frontal_delaunay_2d.rs` | `frontal_quality_stays_close_to_planar_fallback` | Mesh quality degradation fallback |
| 7 | BAMG | `bamg_2d.rs` | `bamg_metric_affects_density` | Isotropic metric controls density |
| 9/11 | Quad Paving | `quad_paving_2d.rs` | `quad_paving_rectangle_produces_quads` | Quadrilateral generation on a rectangular domain |

**GMSH reference source**: `meshGFaceDelaunayInsertion.cpp`, `Mesh/meshGFaceQuadqs.cpp`

---

## 2. 3D Mesh Algorithms (GMSH Mesh.Algorithm3D)

| GMSH algorithm no. | GMSH name | rmsh module | rmsh test function | Test content |
|---|---|---|---|---|
| 1 | Delaunay | `delaunay_3d.rs` | `delaunay3d_name_is_stable` | Module identity |
| 1 | Delaunay | `delaunay_3d.rs` | `delaunay3d_mesh_flow_runs` | Complete cube mesh pipeline |
| 1 | Delaunay | `delaunay_3d.rs` | `delaunay3d_respects_mesh_size_density` | Mesh size density response |
| 1 | Delaunay | `delaunay_3d.rs` | `delaunay3d_rejects_bad_mesh_params` | Invalid parameter rejection |
| 1 | Delaunay | `delaunay_3d.rs` | `delaunay3d_rejects_invalid_algo_params` | Invalid algorithm parameter rejection |
| 1 | Delaunay | `delaunay_3d.rs` | `validate_params_accepts_default_configuration` | Default configuration validation |
| 1 | Delaunay | `delaunay_3d.rs` | `circumsphere_and_in_sphere_work_for_regular_tet` | Circumsphere/in-sphere test |
| 1 | Delaunay | `delaunay_3d.rs` | `radius_edge_ratio_is_finite_*` / `*_known_value` | Radius-edge ratio computation |
| 1 | Delaunay | `delaunay_3d.rs` | `local_flip_pass_activates_on_edge_fan` | Edge-fan local flip |
| 1 | Delaunay | `delaunay_3d.rs` | `refinement_produces_more_elements_than_seed` | Delaunay refinement produces more elements |
| 1 | Delaunay | `delaunay_3d.rs` | 3 `solve_3x3_*` | 3x3 linear system solver |
| 1 | Delaunay | `delaunay_3d.rs` | `tetra_centroid_is_average_of_four_nodes` | Tetrahedron centroid |
| 4 | Frontal 3D | `frontal_3d.rs` | `frontal_3d_generates_mesh` | Advancing front 3D on a cube |
| 10 | HXT | `hxt_3d.rs` | `hilbert_index_progresses_along_diagonal` | Hilbert sorting index |
| 10 | HXT | `hxt_3d.rs` | `hxt_3d_generates_mesh` | Cube HXT parallel mesh |
| 7 | MMG3D | `mmg_remesh.rs` | `classify_edges_buckets_metric_lengths` | Edge length classification |
| 7 | MMG3D | `mmg_remesh.rs` | `mmg_remesh_generates_volume_mesh` | Cube MMG3D mesh |

**GMSH reference source**: `Mesh/meshGRegion.cpp`

---

## 3. Basic 3D Mesh Generation (Centroid Star / Fallback Scheme)

Not an independent GMSH algorithm; serves as a seed for advanced algorithms or a degenerate fallback.

| rmsh module | rmsh test function | Test content |
|---|---|---|
| `tetrahedralize3d.rs` | `tetrahedralize_cube_surface` | Cube closed surface → 12 tetrahedra |
| `tetrahedralize3d.rs` | `centroid_star_mesher_trait_path_works` | Trait interface path |
| `tetrahedralize3d.rs` | `centroid_star_mesher_rejects_invalid_params` | Invalid parameter rejection |
| `tetrahedralize3d.rs` | `tetrahedralize_rejects_empty_input` | Empty input rejection |
| `tetrahedralize3d.rs` | `tetrahedralize_reports_missing_nodes_*` | Missing node report |
| `tetrahedralize3d.rs` | `tetrahedralize_rejects_degenerate_generated_tets` | Degenerate tetrahedron rejection |
| `tetrahedralize3d.rs` | `collect_boundary_polygons_*` (2) | Boundary polygon collection |
| `tetrahedralize3d.rs` | `centroid_of_nodes_*` (2) | Node centroid computation |
| `tetrahedralize3d.rs` | `tetra_signed_volume6_*` (2) | Tetrahedron signed volume |
| `tetrahedralize3d.rs` | `output_volume_sum_equals_cube_volume` | Volume sum = 1.0 |
| `tetrahedralize3d.rs` | `every_node_used_in_at_least_one_tet` | No isolated nodes |
| `tetrahedralize3d.rs` | `no_degenerate_tets_in_cube_output` | No degenerate tetrahedra |
| `tetrahedralize3d.rs` | `element_count_is_correct_for_cube` | Element count validation |

---

## 4. Bowyer-Watson 2D Delaunay (Basic Triangulation)

| rmsh module | rmsh test function | Corresponding GMSH concept |
|---|---|---|
| `triangulate2d.rs` | `unit_square_delaunay` | GMSH basic Delaunay triangulation |
| `triangulate2d.rs` | `mesh_unit_square` | `gmsh.model.mesh.generate(2)` |
| `triangulate2d.rs` | `mesh_l_shape` | Non-convex domain triangulation |
| `triangulate2d.rs` | `mesh_polygon_produces_planar_2d_mesh` | Planar 2D mesh constraint |
| `triangulate2d.rs` | `mesh_rejects_bad_inputs` | Invalid input rejection |
| `triangulate2d.rs` | `point_in_polygon` | GMSH `getBoundary` point inclusion test |
| `triangulate2d.rs` | `fewer_than_three_points_returns_empty` | Degenerate input |
| `triangulate2d.rs` | `exactly_three_points_gives_one_triangle` | Minimal input |
| `triangulate2d.rs` | `all_output_indices_are_valid` | Index validity |
| `triangulate2d.rs` | `no_degenerate_triangles_in_output` | No zero-area triangles |
| `triangulate2d.rs` | `no_duplicate_triangles_in_output` | No duplicate triangles |
| `triangulate2d.rs` | `all_input_points_appear_in_output_*` | All input points are used |
| `triangulate2d.rs` | `finer_mesh_size_produces_more_elements` | Mesh density response (corresponds to `Mesh.MeshSizeFactor`) |
| `triangulate2d.rs` | `mesh_polygon_all_centroids_inside_polygon` | Element containment validation |

---

## 5. Mesh Optimization

### Laplacian Smoothing

| rmsh module | rmsh test function | Corresponding GMSH |
|---|---|---|
| `laplacian_smooth.rs` | `smooth_does_not_change_node_count` | `Mesh.Smoothing` = 1 |
| `laplacian_smooth.rs` | `smooth_does_not_change_element_count` | `Mesh.Smoothing` = 1 |
| `laplacian_smooth.rs` | `smooth_does_not_move_boundary_nodes_by_default` | Boundary nodes unchanged |
| `laplacian_smooth.rs` | `smooth_returns_ok_on_empty_mesh` | Empty mesh stability |
| `laplacian_smooth.rs` | `uniform_smooth_on_regular_grid_converges` | Regular grid convergence |
| `laplacian_smooth.rs` | `uniform_smooth_with_omega_zero_point_five_keeps_nodes_inside_domain` | Relaxation factor ω=0.5 |
| `laplacian_smooth.rs` | `cotangent_variant_returns_not_implemented` | Cotangent weighted variant (not implemented) |
| `laplacian_smooth.rs` | `taubin_variant_returns_not_implemented` | Taubin variant (not implemented) |

**GMSH reference source**: `Mesh/qualityMeasures.cpp`

### TetMesh Flips

| rmsh module | rmsh test function | Corresponding GMSH |
|---|---|---|
| `tet_mesh.rs` | `round_trip_conversion` | TetMesh ↔ Mesh conversion |
| `tet_mesh.rs` | `neighbor_table_two_tets` / `three_tets` | Neighbor table construction |
| `tet_mesh.rs` | `apply_2to3_produces_three_tets` | 2→3 flip |
| `tet_mesh.rs` | `apply_3to2_produces_two_tets` | 3→2 flip |
| `tet_mesh.rs` | `tetmesh_flip_activates_on_edge_fan` | Edge-fan flip activation |
| `tet_mesh.rs` | `quality_parity_with_mesh_version` | Aggregate quality metrics |
| `tet_mesh.rs` | `quality_parity_with_mesh_version` | min_dihedral / sliver_fraction / max_radius_edge |

### Mesh Quality Optimizer (not yet implemented)

| rmsh module | GMSH reference | Status |
|---|---|---|
| `mesh_optimize.rs` | `Mesh/qualityMeasures.cpp`, `Mesh/meshGRegionDelaunayInsertion.cpp` | **Skeleton only, not implemented** |

### Quality Regression Tests

| rmsh test file | rmsh test function | Corresponding GMSH scenario |
|---|---|---|
| `tests/mesher3d_quality_regression.rs` | `mesher3d_quality_baseline_cube` | Cube Delaunay/Frontal/HXT quality baseline |
| `tests/mesher3d_quality_regression.rs` | `mesher3d_quality_baseline_stretched_box` | Stretched box Frontal ≥ Delaunay quality |
| `tests/mesher3d_quality_regression.rs` | `mesher3d_quality_slender_box_edge_pressure` | Slender box edge pressure test |

---

## 6. MSH File I/O (GMSH Native Format)

| rmsh module | rmsh test function | GMSH format |
|---|---|---|
| `crates/io/src/msh.rs` | `test_parse_simple_msh_v4` | MSH v4.1 ASCII parsing |
| `crates/io/src/msh.rs` | `test_parse_simple_msh_v2` | MSH v2.2 ASCII parsing |
| `crates/io/src/msh.rs` | `test_parse_msh_v4_sets_entity_as_physical_tag` | MSH v4 entity tag → physical |
| `crates/io/src/msh.rs` | `test_load_msh_from_bytes_binary_v2` | MSH v2.2 binary parsing |
| `crates/io/src/msh.rs` | `test_load_msh_from_bytes_binary_v2_first_block_type_10` | Binary v2 high-order triangle (type 10) |
| `crates/io/src/msh.rs` | `test_load_msh_from_bytes_binary_v2_type_10_then_type_12` | Binary v2 multiple element blocks |
| `crates/io/src/msh.rs` | `test_load_msh_from_bytes_binary_v2_preserves_unknown_high_order_elements` | Binary v2 unknown high-order type (type 118) |
| `crates/io/src/msh.rs` | `test_write_roundtrip_msh_v2` | MSH v2 write + read back |
| `crates/io/src/msh.rs` | `test_write_roundtrip_msh_v4` | MSH v4 write + read back |
| `crates/io/src/msh.rs` | `test_save_msh_v4_to_path_and_load_msh_from_path_roundtrip` | MSH v4 file I/O round trip |
| `crates/io/src/msh.rs` | `test_load_msh_from_path_reports_io_error_for_missing_file` | Missing file error |

**Corresponding GMSH**: `gmsh.model.mesh.write("file.msh")` / `gmsh.open("file.msh")`

---

## 7. STEP I/O and GMSH Strict Mode

| rmsh test function | Corresponding GMSH feature | Verified content |
|---|---|---|
| `step.rs:parse_simple_tetra_faceted_brep` | GMSH import STEP | Tetrahedron B-Rep parsing |
| `step.rs:roundtrip_write_then_parse` | GMSH export STEP | Write + re-parse |
| `step.rs:write_empty_mesh_fails` | — | Empty mesh error handling |
| `step.rs:parse_generated_step_test_file` | GMSH read STEP file | Real STEP file parsing |
| `step.rs:save_and_reload_step_file` | GMSH file I/O | Temporary file round trip |
| `step.rs:write_brep_default_protocol_is_ap214` | GMSH `Mesh.StepProtocol=AP214` | Default AP214 protocol |
| `step.rs:write_brep_ap242_with_color_emits_style_chain` | GMSH STEP color export | AP242 color entities |
| `step.rs:strict_selection_keeps_face_edges_and_curved_standalone_edges_only` | `STEP.GmshStrict=1` | Strict mode edge selection |
| `step.rs:strict_normalize_fills_missing_line_curve_on_face_edge` | `STEP.GmshStrict=1` | Strict mode fills missing curves |
| `step.rs:strict_normalize_drops_degenerate_no_curve_wire_edges` | `STEP.GmshStrict=1` | Strict mode drops degenerate edges |

**Python-side strict mode tests** (correspond to GMSH `gmsh.model.occ.importShapes` / `gmsh.write`):

| rmsh test function | Compared GMSH script | GMSH entity verification |
|---|---|---|
| `py::lib.rs:strict_cylinder_emits_cylindrical_surface_and_seam_curve` | `export_each_3d_step_gmsh.py` | 3 ADVANCED_FACE, 1 CYLINDRICAL_SURFACE, ≥1 SEAM_CURVE |
| `py::lib.rs:strict_frustum_cone_emits_conical_side_and_three_faces` | `export_each_3d_step_gmsh.py` | 3 ADVANCED_FACE, 1 CONICAL_SURFACE, 3 EDGE_CURVE, no triangulation |
| `py::lib.rs:strict_standalone_line_emits_wireframe_curve_set` | `export_each_3d_step_gmsh.py` | GEOMETRIC_CURVE_SET |
| `py::lib.rs:strict_standalone_spline_emits_bspline_curve` | `export_each_3d_step_gmsh.py` | B_SPLINE_CURVE_WITH_KNOTS |
| `py::lib.rs:step_protocol_uses_default_option_value` | GMSH `Mesh.StepProtocol` | Default AP214 |
| `py::lib.rs:option_default_number_accepts_geometry_lines_alias` | GMSH `Geometry.Lines` | Option alias compatibility |
| `py::lib.rs:estimate_mesh_characteristic_size_uses_bbox_diagonal` | GMSH `Mesh.MeshSizeFactor` | Bounding box diagonal/20 |

**Additional Python-side comparison cases** (script-level, not unit tests):

| Script path | Comparison target | Purpose |
|---|---|---|
| `crates/py/examples/gmsh_step_baseline.py` | `gmsh` Python package | Generate GMSH STEP baseline |
| `crates/py/examples/compare_rmsh_gmsh_strict_step_entities.py` | rmsh vs gmsh | STEP entity count comparison |
| `crates/py/examples/export_each_3d_step_gmsh.py` | GMSH export | Per-3D-primitive GMSH baseline |
| `crates/py/examples/export_each_3d_step_rmsh_gmsh_strict.py` | rmsh vs gmsh | Per-3D-primitive strict mode comparison |
| `crates/py/examples/rmsh_to_gmsh_viewer_pipeline.py` | rmsh → GMSH rewrite | Pipeline compatibility |
| `crates/py/examples/compare_boolean_api_contract_rmsh_gmsh.py` | rmsh vs gmsh | Boolean API signature consistency |
| `crates/py/examples/compare_boolean_ops_rmsh_gmsh_step_entities.py` | rmsh vs gmsh | Boolean STEP entity count |
| `crates/py/examples/compare_cut_min_rmsh_gmsh_step_entities.py` | rmsh vs gmsh | Cut-min operation STEP comparison |
| `crates/py/examples/boolean_ops_to_step_gmsh.py` | GMSH boolean + STEP | GMSH boolean baseline |
| `crates/py/examples/boolean_ops_to_step.py` | rmsh boolean + STEP | rmsh boolean comparison |
| `crates/py/examples/meshing_algorithms.py` | GMSH full algorithm coverage | 2D/3D algorithms 1/4/5/6/7/8/9/10 |
| `crates/py/examples/tutorials.py` | GMSH official tutorials t1-t17 | API signature item-by-item correspondence |

---

## 8. Element Type Mapping (GMSH Element Type ID)

| rmsh test function | Test content | GMSH ID range |
|---|---|---|
| `element.rs:unknown_high_order_types_have_correct_dimension` | High-order type dimensions (ID 8-14) | ID 8-14 |
| `element.rs:unknown_volume_families_expose_canonical_faces_and_edges` | Volume element face/edge canonicals | tet/hex/prism/pyramid families |
| `element.rs:all_element_types_have_correct_dimension` | All type dimensions enumerated | ID 1-7, 15 + high-order |
| `element.rs:element_dimension_aligns_with_node_count` | Node count → dimension consistency | All |

**GMSH Element Type mapping table** (excerpted from `element.rs:from_gmsh_type_id`):

| GMSH ID | GMSH name | rmsh ElementType | Dimension |
|---|---|---|---|
| 15 | POINT | Point1 | 0 |
| 1 | LINE | Line2 | 1 |
| 2 | TRIANGLE | Triangle3 | 2 |
| 3 | QUAD | Quad4 | 2 |
| 4 | TETRAHEDRON | Tetrahedron4 | 3 |
| 5 | HEXAHEDRON | Hexahedron8 | 3 |
| 6 | PRISM | Prism6 | 3 |
| 7 | PYRAMID | Pyramid5 | 3 |
| 8-14, 16+ | High-order types | Unknown(id) | Inferred by family |

---

## 9. Topological Classification (GMSH classifyFaces)

| rmsh module | rmsh test function | Corresponding GMSH source |
|---|---|---|
| `geo/src/classify.rs` | `volumes_connected_by_full_face_form_one_topovolume` | `classifyFaces` full-face adjacency merge |
| `geo/src/classify.rs` | `volumes_touching_at_single_node_stay_separate` | `classifyFaces` point-contact separation |
| `geo/src/classify.rs` | `pure_line_and_point_mesh_generates_edges_and_vertices` | `classifyFaces` 1D/0D classification |
| `model/src/topology.rs` | `geometric_entities_have_correct_dimensions` | GMSH GVertex/GEdge/GFace/GRegion |
| `model/src/topology.rs` | `geometric_model_contains_all_dimensions` | GMSH GModel multi-dimension containment |
| `model/src/topology.rs` | `dimension_containment_relationships` | GMSH topological entity structure |

**GMSH reference**: `classifyFaces` dihedral-angle classification algorithm

---

## 10. End-to-End Pipeline (STEP → Mesh → MSH → GMSH Round Trip)

| rmsh test function | Pipeline steps | GMSH compatibility verification |
|---|---|---|
| `tetrahedralize3d.rs:step_mesh_can_be_saved_as_gmsh_v2_and_v4_after_3d_meshing` | STEP → CentroidStar3D → MSH v2/v4 → read back | Node/element count consistency |
| `viewer/src/app.rs:viewer_step_to_3d_meshing_gmsh_roundtrip` | STEP → topological classification → 3D mesh → MSH v2/v4 → read back | Node/element count consistency |
| `viewer/src/app.rs:viewer_step_to_3d_meshing_via_centroid_star_trait_roundtrip` | STEP → CentroidStar3D → MSH v4 → read back | Node/element count consistency |
| `viewer/src/app.rs:viewer_step_to_3d_meshing_via_delaunay_trait_roundtrip` | STEP → Delaunay3D → MSH v2 → read back | Node/element count consistency |
| `viewer/src/app.rs:viewer_step_to_3d_meshing_via_delaunay_respects_size` | STEP → Delaunay3D two size levels | Coarse/fine mesh distinction |

---

## 11. Option System (GMSH Option Keys)

rmsh implements a GMSH-style option key system; the current alignment status is recorded in [GMSH_OPTIONS_REFERENCE.md](../GMSH_OPTIONS_REFERENCE.md).

| GMSH option key | rmsh status | Test coverage |
|---|---|---|
| `Mesh.Algorithm` | **Critical** | `meshing_algorithms.py` full coverage 1/5/6/7/8/9 |
| `Mesh.Algorithm3D` | **Critical** | `meshing_algorithms.py` full coverage 1/4/10 |
| `Mesh.MeshSizeFactor` | **Critical** | element_size parameter tests for each algorithm |
| `Mesh.Smoothing` | **High** | `laplacian_smooth.rs` 14 tests |
| `Geometry.Tolerance` | **Critical** | Geometric tolerance |
| `STEP.GmshStrict` | **rmsh extension** | `step.rs` strict mode tests |
| `STEP.Protocol` | **rmsh extension** | AP214 / AP242 protocol selection |

---

## 12. Rendering and Visualization

| rmsh component | GMSH correspondence | Detail |
|---|---|---|
| `renderer/src/scene.rs` - default color | GMSH light steel blue surface + orange nodes | Color scheme copied 1:1 |
| `renderer/src/scene.rs` - gradient background | GMSH dark theme | Gradient background style |
| `viewer/src/app.rs` - scale bar | GMSH ruler drawing | Algorithm ported |

---

## Summary Statistics

| Category | rmsh test function count | Corresponding GMSH concept count |
|---|---|---|
| 2D mesh algorithms | 8 | 4 (algo 1/6/7/9) |
| 3D mesh algorithms | 19 | 4 (algo 1/4/7/10) |
| Centroid Star (fallback) | 18 | — |
| Bowyer-Watson 2D | 14 | 1 (Delaunay) |
| Mesh optimization + quality | 20 | 2 (Smooth / Quality) |
| MSH file I/O | 11 | 2 (v2.2 / v4.1) |
| STEP I/O + strict mode | 12 | 1 (gmsh_strict) |
| Element type mapping | 4 | 8 (GMSH type ID families) |
| Topological classification | 6 | 1 (classifyFaces) |
| End-to-end pipeline | 5 | 1 (STEP→Mesh→MSH) |
| Python API + comparison scripts | 19 scripts + 8 unit tests | 1 (gmsh Python API) |
| **Total** | **~108 test functions + ~19 scripts** | **~20 GMSH functional domains** |
