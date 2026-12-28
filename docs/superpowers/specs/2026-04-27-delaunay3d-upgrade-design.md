# Phase 1: Delaunay3D Core Upgrade Design

## Goal

Upgrade `Delaunay3D` from the current "CentroidStar seed + heuristic tetrahedron splitting" to a true **Bowyer-Watson 3D incremental insertion + Shewchuk refinement**, so that it can produce high-quality constrained Delaunay tetrahedral meshes for non-convex/complex closed surfaces.

## Current State

How the current `crates/algo/src/delaunay_3d.rs` (~1930 lines) actually works:

1. `mesh_3d()` → `CentroidStarMesher3D` generates a seed mesh
2. `refine_bad_tetrahedra()` → finds the worst tetrahedra, inserts points inside (centroid/barycentric/circumcenter blend), splits 1 tet into 4
3. `optimize_local_face_flips()` → 2-3 / 3-2 / 4-4 local flips (**production-grade implementation already exists, reuse directly**)

**Missing capabilities:**
- No empty-sphere property maintenance; not a true Delaunay
- No Bowyer-Watson cavity search and point-by-point connection
- No constrained boundary recovery (edges/faces)
- No circumcenter insertion refinement
- Only improves quality by splitting individual bad tets, which is inefficient and weakly controls quality

## New Architecture

```
Phase 1: Bowyer-Watson 3D incremental insertion
  1a. Build a super-tetrahedron from boundary points
  1b. Point-by-point insertion: locate → cavity search → delete cavity → connect new point
  1c. Remove the super-tetrahedron and adjacent elements
  1d. Output: point-set Delaunay tetrahedralization

Phase 2: Constrained boundary recovery
  2a. Edge recovery (flip first, Steiner points on failure)
  2b. Face recovery (edge swap first, Steiner points on failure)

Phase 3: Shewchuk refinement + Sliver elimination
  3a. Priority queue: process the tetrahedron with the largest ρ each time
  3b. Insert circumcenter → local Delaunay recovery
  3c. Out-of-domain circumcenter rejection + face marking
  3d. Reuse the existing optimize_local_face_flips to eliminate slivers
```

## File Changes

| File | Operation | Responsibility |
|---|---|---|
| `crates/algo/src/delaunay_3d.rs` | **Rewrite** | Public API (`Delaunay3D` struct, `Mesher3D` impl), pipeline orchestration |
| `crates/algo/src/delaunay_core.rs` | **New** | Internal data structures (`TetMesh`), Bowyer-Watson insertion, cavity search, neighbor management |
| `crates/algo/src/boundary_recovery.rs` | **New** | Edge recovery, face recovery, Steiner point insertion |
| `crates/algo/src/geometry.rs` | **New** | Extract geometric primitives from `delaunay_3d.rs` (circumsphere, in_sphere, dihedral, volume, etc.), eliminate duplicate definitions |

`delaunay_3d.rs` will retain:
- The `Delaunay3D` public struct (API unchanged)
- The `Mesher3D` trait impl (API unchanged)
- Transitional compatibility wrappers for the existing refinement helper functions

## Internal Data Structures

```rust
// delaunay_core.rs

struct Tet {
    nodes: [u32; 4],       // indices of vertices in TetMesh.nodes
    neighbors: [u32; 4],   // neighbor tet indices of the four faces (the opposite vertex of face i is nodes[i])
                           // u32::MAX (= 0xFFFF_FFFF) means a boundary face
}

struct TetMesh {
    nodes: Vec<[f64; 3]>,          // all node coordinates
    tets: Vec<Tet>,                 // all tetrahedra
    node_to_surface_id: HashMap<u32, u64>,  // maps internal nodes to external node_id
}

impl TetMesh {
    fn bounding_box(&self) -> ([f64; 3], [f64; 3]);
    fn find_containing_tet(&self, p: [f64; 3], seed: u32) -> Option<u32>;
    fn collect_cavity(&self, start_tet: u32, p: [f64; 3]) -> Vec<u32>;
    fn cavity_boundary_faces(&self, cavity: &[u32]) -> Vec<[u32; 3]>;
    fn insert_point(&mut self, p: [f64; 3], surface_id: u64);
    fn remove_tets(&mut self, indices: &[u32]);
    fn update_neighbors(&mut self);
}
```

## Phase 1 Key Operations

### 1a. Point Location (walk)

Start from a random seed. For the 4 faces of the current tet: if `orient3d(face[0], face[1], face[2], point) < -eps` (point is outside the face), cross that face into the neighbor. Terminate at the tet where point is inside all faces. On degeneracy, choose the first positively oriented face.

### 1b. Cavity Search (BFS)

BFS starting from the tet containing point p: for every face of the current tet, if `in_sphere_test(opposite_node, face[0], face[1], face[2], p) > 0`, enqueue that face's neighbor. All collected tets form the cavity.

### 1c. Connect New Point

The outer boundary faces of the cavity = faces that appear exactly once in the cavity. Each outer face `[a, b, c]` + new point p → new tet. Neighbors are rebuilt in the update phase via face matching.

### 1d. Super-tetrahedron

After computing the bounding box, expand by the diagonal d: place vertices at `±10d` to ensure the super-tetrahedron contains all input points. Deletion phase: mark all tets containing any super-tetrahedron vertex.

### Precision

- Use f64 + epsilon 1e-12
- Degenerate four-point cases (coplanar/collinear) are handled by Shewchuk's `orient3d` adaptive exact predicate
- Tets with volume ≈ 0 are eliminated in the refinement phase

## Phase 2 Key Operations

### Edge Recovery

1. Detection: for each edge in the input boundary faces, check whether it corresponds to an edge of some tet in TetMesh
2. For each missing edge: trace the sequence of faces crossed by the segment
3. Try 2-3 / 3-2 flips on these faces to eliminate the intersections
4. If flips fail → insert a Steiner point at the intersection
5. Maximum flip attempts: 8

### Face Recovery

1. Detection: check whether each boundary face exists in TetMesh
2. For a missing face: collect the edges crossing that face
3. For each piercing edge: try an edge swap (3 tets → 2 tets) to eliminate it
4. If the face still does not appear after all piercing edges are eliminated → insert a Steiner point inside the face

## Phase 3 Key Operations

### Bad Tet Priority Queue

```
std::collections::BinaryHeap<BadTet>
// BadTet = (tet_index, ρ_score)
// Max-heap → always process the worst tet
```

After each circumcenter insertion, only re-enqueue the affected tets (those adjacent to the new point).

### Circumcenter Insertion

`circumsphere(a,b,c,d) → (center, radius)` already has a production-grade implementation, reuse directly. The insertion itself reuses Phase 1's `insert_point`, guaranteeing local Delaunay recovery.

### Out-of-Domain Rejection

For each circumcenter:
1. Check whether it lies inside the closed domain defined by the input boundary surface (ray casting + face half-spaces)
2. If outside the domain, mark the corresponding face as "rejected" and do not try again
3. If the circumcenters of all adjacent faces are rejected, use the centroid instead of the circumcenter for that tet

### Termination Condition

```
while queue not empty:
    if all tets have ρ < ρ_max: break
    if iteration count > max_iter: break
```

ρ_max defaults to 2.0 (Shewchuk guarantees termination); the std::env::var debug switch is retained.

### Reuse

`optimize_local_face_flips` (~1300 lines) — the existing 2-3/3-2/4-4 flip implementation — runs an additional 2-4 times after refinement to eliminate residual slivers. This function is driven by face/edge mappings and does not depend on the Delaunay property, so it is fully compatible with the new Delaunay pipeline.

## Geometry Extraction

Create a new `geometry.rs`, extracting the following duplicate definitions from `delaunay_3d.rs` and `frontal_3d.rs`:

| Function | Source | Purpose |
|---|---|---|
| `circumsphere` | delaunay_3d.rs | Bowyer-Watson, circumcenter |
| `in_sphere_test` | delaunay_3d.rs | Cavity search |
| `radius_edge_ratio` / `radius_edge_ratio_points` | delaunay_3d.rs | Refinement |
| `dihedral` / `min_dihedral_points` | delaunay_3d.rs, frontal_3d.rs (duplicated) | Quality assessment |
| `tetra_volume` | delaunay_3d.rs, frontal_3d.rs (duplicated) | Degeneracy detection |
| `solve_3x3` | delaunay_3d.rs, frontal_3d.rs (duplicated) | circumsphere |
| `point_in_tetrahedron` | delaunay_3d.rs, frontal_3d.rs (duplicated) | Location |
| `select_refinement_point` + cascaded functions | delaunay_3d.rs | Reusable |

Delete the original duplicate definitions and reference `geometry.rs` uniformly.

## Test Strategy

| Level | Content | File |
|---|---|---|
| Unit test | Each geometric primitive: regular tet, degenerate tet, boundary conditions | `geometry.rs` |
| Unit test | TetMesh operations: insertion, deletion, neighbor update, cavity search | `delaunay_core.rs` |
| Integration test | Bowyer-Watson 3D: random point set → verify empty-sphere property | `delaunay_core.rs` |
| Integration test | Boundary recovery: edges and triangles of each cube face | `boundary_recovery.rs` |
| Regression test | Retain all existing 25 tests (API compatibility) | `delaunay_3d.rs` |
| Quality regression | Cube/stretched box/slender box → quality metrics (existing) | `mesher3d_quality_regression.rs` |
| New quality test | **Raise thresholds**: min_dihedral > 5°, p95_radius_edge < 5.0, sliver_frac < 0.15 | `mesher3d_quality_regression.rs` |

## Risks and Countermeasures

| Risk | Countermeasure |
|---|---|
| Boundary recovery does not converge on some geometries | Limit flip attempts + Steiner point insertion, degrade to the existing fallback |
| Circumcenter insertion causes an explosion in the number of tetrahedra | Shewchuk's termination theory guarantees ρ_max ≥ 2.0 terminates; add a max_insertions hard cap |
| Floating-point precision causes inconsistent empty-sphere judgments | Introduce symbolic perturbation to handle coplanar/co-spherical degeneracies; epsilon is configurable |
| Existing API users are affected | The public signatures of the `Delaunay3D` struct and `Mesher3D` impl are unchanged; new fields are compatible via `Default` |
| Performance degradation (the new pipeline may be slower) | Walk point location O(n½) vs the original O(1) centroid selection; acceptable for typical inputs (10³~10⁵ points) |

## Dependencies and Serialization

This Phase does not depend on modifications to other algorithms. It improves the quality of `Delaunay3D`, so `Frontal3D`, `Hxt3D`, and `MmgRemesh`, which depend on it, naturally benefit (they all call `Delaunay3D`).

In subsequent Phases:
- **Frontal3D**: replace the current "just call Delaunay3D + post-processing" with a true advancing front + Bowyer-Watson local insertion
- **Hxt3D**: add Hilbert sorting + Rayon parallelism on top of Delaunay3D (independent transformation)
- **MmgRemesh**: overlay metric-field-driven local operations on the Delaunay3D mesh
