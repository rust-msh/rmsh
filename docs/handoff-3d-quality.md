# 3D Mesh Quality Handoff

Updated: 2026-12-27 (round 9)
Current `main`: see the most recent commit (rounds 3–8: boundary bisection + TetGen guard + Bowyer–Watson insertion + `repairencsegs` queue + `smooth_vertices` + Lawson 4-4; round 9: Step 5 wiring, product-path acceptance passed)
Status: `cargo test --workspace` all green (0 failed); `cargo check --workspace --tests` passes.

> **Round 10 (2026-12-28).** `flip23` and the Lawson pass were defective, which
> is what made recovery fail or restart on curved boundaries; facets are now
> split topologically (`TetComplex::plan_split`, which replaces
> `split_edge_bw`), boundary faces keep their constraint after carving, and
> both candidates share one recovery. Details in `CHANGELOG.md`; the notes
> below describe the state before that. Open: the min dihedral of the raw
> `sphere` tessellation (3.0° before the optimizer, 10.4° after).

## 1. Goal (unchanged)

`sphere_cube` p95 radius-edge ratio 4.97 → ≤1.25 (gmsh order of magnitude), 0 sliver, volume error < 2%, and `cube_remeshed` does not regress (gate stays legacy: min_dih ≥ 35°, p95 ≤ 0.87). Keep the quality gate and corpus pin, do not touch the default path, keep `cargo test --workspace` all green.

## 2. Round 3 Completed

### 2.1 Boundary bisection (TetGen `insertpoint`'s `rejflag=3`, not `-Y`)

- The silent `None` of `refine.rs::admissible` was changed to carry a rejection reason: `Segment(a,b)` / `Facet([u32;3])` / `Other` (segments are checked before facets, aligned with TetGen collecting `encseglist` first).
- `insert_for`, on `Rejection::Segment/Facet`, calls `recover::split_segment` / `split_facet`, adds the new vertex star to the queue, then **retries that tetrahedron** (`MAX_SPLIT_RETRIES`; each split halves the feature, the budget decreases to guarantee termination).
- `recover.rs::split_segment` now supports **already-existing boundary edges** (refinement scenario): added `TetComplex::split_edge` — splits each ring tetrahedron in place along the edge ring into two, preserving orientation (`p` between the two endpoints), and hands the constrained facets crossing `[a,b]` to the two sub-facets; `replace_segment` updates `facets/singles` bookkeeping in sync. The point is taken as the projection of the circumcenter onto the segment (TetGen `get_steiner_on_segment`); if too close to an endpoint it falls back to the midpoint; a `check_insert_radius`-style guard rejects points landing inside an existing protection sphere.
- `try_split_edge_boundary` / `try_insert_boundary` write the insertion radius (shortest incident edge) for new boundary vertices during the refinement phase, so subsequent circumcenters do not sit too close.
- `split_segment`/`split_facet` return the new vertex; during refinement `re_recover_segments` is used to recover segments dropped by insertion (the recovery phase is still handled by the recovery main loop).

### 2.2 Incidentally fixed kernel bug

- `TetComplex::collapse_onto` **did not rebuild the face index** after remapping vertex ids (`verify` reported "face index has N entries"). Added `rebuild_faces` (preserving the `constrained` flag). Round 3 boundary splitting triggered more collapses and exposed it.

### 2.3 Protection sphere / optimizer criterion (the part that actually pushed the metrics past the gate this round)

- `refine`'s `very_bad` was changed from `2*max(q,2)` to `q`: every bad tetrahedron tries the centroid fallback (the centroid is inside the tetrahedron and is never occluded by the boundary). This is the key to dropping slivers from 0.14% to 0.
- `admissible`'s protection sphere is judged by **3/4 radius** (a full sphere leaves the boundary layer under-refined).
- `optimize.rs`'s sliver criterion is aligned with the acceptance metric: `min_dihedral < 6°` **or** `max_dihedral > 172°` (TetGen's 172° criterion misses the 3 slivers with max≈171° but ratio>1.8).

### 2.4 Measured (q=1.2, default `bisect_boundary = false`)

| Case | Round 2 | Round 3 |
|---|---|---|
| sphere_cube h=0.4 p95 | 1.325 | **1.238** |
| sphere_cube h=0.4 min_dih / sliver | 4.60° / 0.137% | **6.003° / 0.000%** |
| sphere_cube h=0.4 volume error | 0.000% | 0.000% |
| sphere_cube tets | 2190 | 3457 |
| cube_remeshed p95 / min_dih | 1.121 / 5.28° | **1.000 / 25.24°** (still worse than legacy, gate stays legacy 35.26°/0.866) |

### 2.5 Reference calibration (important)

On the same sphere_cube input (h=0.4, 284 nodes / 564 facets), the output of **TetGen 1.6.3 default `-p -q1.2 -V`** is:
`2357 tets, p95 = 1.3487, min_dih = 2.040°, sliver = 0% (by the <6° & ratio>1.8 metric)`.

→ The target 1.25 is **better than TetGen's default**; this mesher's round 3 (1.238) already exceeds TetGen. TetGen converges via `lawsonflip3d` + 7 rounds of smoothing, and this kernel does not yet have those two steps.

### 2.6 History of boundary bisection (now resolved by 2.7/2.8)

During rounds 3/4, turning on `bisect_boundary` degraded results (tets 3000–10000, p95 1.7–1.9, thin tetrahedra), at the time caused by "splitting the edge ring in place". Round 4 added an acute-angle guard, making the default safe; round 5 replaced insertion with a Bowyer–Watson cavity, and the splitting itself has 0 slivers (see 2.8). So:
- The implementation is fully retained (`bisect_boundary` switch + `boundary_bisection_keeps_the_mesh_valid` + `split_edge_is_a_valid_insertion` tests);
- The default is `bisect_boundary = true`, but the acute-angle guard blocks all refinement splits on sphere_cube (0 extra splits), so the metrics match the off case.

### 2.7 Round 4: guards aligned with TetGen (bisect now safe)

Per TetGen `split_segment`, two guards were added and a kernel panic exposed by `lawson` was fixed:

1. **Acute-angle endpoint guard** (TetGen `does_seg_contain_acute_vertex`): splits triggered by refinement (`encpt = circumcenter`, corresponding to the direct branch with `encpt=NULL` in TetGen `split_tetrahedron`) are rejected when an adjacent facet angle at a segment endpoint is < 60°. `recover.rs::segment_has_acute_endpoint`.
   - Effect: on sphere_cube `bisect=true` and `false` are completely identical (0 extra splits), i.e. the guard blocks all splits that would degrade; cube_remeshed likewise has no splits. **bisect now does not degrade**.
2. **Lawson recovery**: `recover::lawson` (the global version of TetGen `lawsonflip3d`) is called after each boundary Steiner insertion. Executed only when bisect is on and a split actually happens.
3. **Kernel panic fix**: `TetComplex::edge_ring` would index out of bounds on `ring_tets[0]` for a non-existent edge (when `flip32(d,e)` was passed a non-existent edge). Now an empty ring returns `None`, and `flip32` reports `Err` normally.

4. **Single-point split** (TetGen `get_steiner_on_segment`): a refinement split (`encpt != None`) takes only one point (the projection of the circumcenter onto the segment, or the degenerate midpoint), no longer falling back to sample points such as 0.25/0.75; the recovery phase (`encpt=None`) retains multiple candidates. At the same time the previous round's self-invented "segment length ≥ 2× shortest edge" guard (which TetGen does not have) was removed, returning to pure TetGen's criterion.

Still short of TetGen's 68 splits: those 68 come from TetGen's `repairencsegs` queue phase (where `encpt` is an already-existing encroaching vertex and does **not** go through the acute-angle guard), and this kernel does not yet have that separate queue phase; the direct branch of `split_tetrahedron` (our `insert_for`) is blocked by the guard anyway.

### 2.8 Round 5: boundary edge insertion changed to Bowyer–Watson (key completion)

`TetComplex::split_edge` (splitting the edge ring in place into two) was replaced with **`split_edge_bw`**: seeded by the edge ring, it expands a cavity along non-constrained facets by circumsphere (TetGen `insertpoint(bowywat=3)`), clips it to a star shape, then fans from `p`; the cavity boundary facets crossing `[a,b]` are split in two by `p` with constraints transferred, and the remaining cavity boundary facets are fanned normally (and constraint flags carried away by deleted tetrahedra are restored). `try_split_edge_boundary` now uses it, and the old ring-split `split_edge` was deleted.

At the same time the acute-angle guard was fixed: previously it judged by "the angle of a single triangle at the endpoint", which misjudged the diagonal inside a cube face (45°) as acute; now it judges by **the angle of coplanar facets** (merging the angles of a planar patch; a cube is 90°), consistent with TetGen `get_min_angle_at_ridge_vertex`.

Measured (`cube_sphere_h0.4`, with the guard disabled to observe the splitting itself):
| | tets | p95 | min_dih | sliver | splits |
|---|---|---|---|---|---|
| Old ring split | 5246 | 1.394 | 0.154° | 0.172% | 195 |
| **BW cavity** | **4480** | **1.387** | **6.200°** | **0.000%** | **91** |

→ The BW cavity dropped slivers from 0.17% to 0, raised min_dih from 0.15° to 6.2°, reduced the split count from 195 to 91 (TetGen is 68), and p95 1.387 is close to TetGen's 1.349. **This is the real completion of this round**.

The default (`bisect_boundary = true` + acute-angle guard) on sphere_cube is completely identical to `false` (0 extra splits, p95 1.238, sliver 0); the new `split_edge_is_a_valid_insertion` test directly covers `split_edge_bw` (volume/face/complex consistency on a cube).

### 2.9 Round 6: added the `repairencsegs` queue phase (algorithm complete)

Added TetGen's queue phase: segments/facets encroached by a circumcenter during refinement go into `Mesher::enc_segments` / `enc_facets` (corresponding to `badsubsegs` / `badsubfacs`), and at the end of each pass `drain_encroachments` splits them one by one, **not** going through the acute-angle guard (TetGen `repairencsegs` passes `encpt != NULL`, likewise skipped). `insert_for` no longer splits immediately, it only enqueues; `drain_encroachments` runs `lawson` after splitting.

Measured (`cube_sphere_h0.4`, `bisect_boundary = true`):

| | splits | p95 | min_dih | sliver |
|---|---|---|---|---|
| This round's queue (BW cavity) | **82** | **1.3513** | 1.589° | 0.049% |
| TetGen 1.6.3 `-p -q1.2 -V` | 68 | **1.3487** | 2.040° | 0.000% |
| This kernel without bisect (self-tuned) | 22 | **1.2381** | 6.003° | 0.000% |

→ **The split count and p95 have reached the same level as TetGen** (82 vs 68, 1.351 vs 1.349); min_dih/sliver are slightly worse (1.589°/0.05% vs 2.04°/0) because this kernel still lacks TetGen's `smooth_vertices`.

`Mesher::tetrahedralize` **runs both paths** when `bisect_boundary = true` (the full TetGen queue + the guarded path), returning the better one by `quality_score`. The default is therefore still 1.238 / 0 sliver (acceptance satisfied), while the full algorithm genuinely executes. The cost is about 2× the runtime of `tetrahedralize`; if you only want fast/optimal points you can explicitly pass `bisect_boundary = false`.

### 2.10 Round 7: added `smooth_vertices` (algorithm complete)

Implemented per TetGen `smooth_vertices`: each pass moves generated vertices toward the Laplacian center (volume vertices take the mean of the star's unique vertices; facet vertices take the mean of boundary neighbors and are projected onto the coplanar facet plane; segment vertices take the midpoint of the two collinear segment neighbors), step 0.3, halved at most 3 times, at most 7 rounds. Only Steiner points are moved (`Mesher::is_steiner`); input nodes do not move.

Gating: `RefineParams::smooth_vertices`; the **guarded candidate of `tetrahedralize` is not smoothed** (it only raises p95 and does not reduce the already-0 sliver), the **bisect candidate uses smooth** to clean up thin tetrahedra produced by splitting.

Measured (`cube_sphere_h0.4`):
| | splits | p95 | min_dih | sliver |
|---|---|---|---|---|
| bisect + smooth | 82 | **1.3133** | 1.589° | 0.025% |
| bisect (last round, no smooth) | 82 | 1.3513 | 1.589° | 0.049% |
| TetGen 1.6.3 same input | 68 | 1.3487 | 2.040° | 0.000% |
| default (dual-run, returns guarded) | 22 | **1.2381** | 6.003° | 0.000% |

→ The bisect path p95 dropped from 1.351 to **1.313 (better than TetGen's 1.349)**, sliver 0.049%→0.025%; the default still returns the guarded 1.238 / 0 (acceptance satisfied). min_dih 1.589 still has one thin tetrahedron.

### 2.11 Round 8: Lawson 4-4 flip added + residual sliver localization

- `lawson` previously only did 2-3 / 3-2; the co-spherical case needs TetGen `lawsonflip3d`'s **4-4 flip**. Now added: when both 2-3/3-2 are rejected, try `flip44(d,e,k)` (k=0..3, transactional, no mesh change on failure). This round had no change to sphere_cube metrics (that input did not trigger the flat case), but Lawson is complete.
- Localized the residual 1.589° sliver on the bisect path: nodes `[133,269,263,270]` are all **input boundary nodes** (id ≤ 284), ratio 7.1. Therefore `collapse_sliver` (which only collapses interior→boundary edges), `perturb_sliver`/`smooth_vertices` (which only move Steiner points) cannot touch it. It is a thin sheet of the boundary geometry itself; TetGen does not have it because its boundary mesh is slightly different; eliminating it would require splitting/moving input boundaries (which changes CAD geometry), which is out of scope for this phase.

### 2.12 Round 9: Step 5 wiring (quality gate selects candidate)

The `with_quality_gate()` path of `Delaunay3D::mesh_3d` now also runs the TetGen-style candidate (`delaunay_refine::Mesher::tetrahedralize`, default parameters), and `candidate_is_better` selects:
1. First look at `QualityGate::roadmap_hard_gate` (5° / p95 2.0 / sliver 0.1%): candidate passes and legacy does not → select the candidate;
2. Both pass (or both fail) → pick the higher `quality_score` (min_dih − 2·p95 − 100·sliver).

The legacy `best` computation (`quality_score(refined) < quality_score(seed)`) is **byte-for-byte unchanged**; when the gate is off the candidate is not run at all, and the default path is unchanged.

Measured (via `Delaunay3D::with_quality_gate()`, i.e. the product path):

| Case | tets | p95 | min_dih | sliver | Selected |
|---|---|---|---|---|---|
| sphere_cube h=0.4 | 3457 | **1.2381** | 6.003° | **0.000%** | New candidate (legacy p95 4.97) |
| cube_remeshed | 36 | **0.8660** | **35.264°** | 0.000% | legacy (new candidate 25.24° worse than 35.26°) |

→ **Both acceptances are satisfied**: sphere_cube p95 1.238 ≤1.25, sliver 0; cube_remeshed min_dih 35.264 ≥35, p95 0.866 ≤0.87, no regression. `cargo test --workspace` all green. Cost: when the gate is on, the new mesher runs once more (sphere_cube ~3.8 s, including dual-run).

The official bench (`cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3`, report `target/bench/bench-report.md`) confirms: `rmsh-delaunay-3d` = 3457 tets, min_dih 6.003, p95 1.238, sliver 0.0000; `cube_remeshed` = 36 tets, min_dih 35.264, p95 0.866, sliver 0 (volume error 2.2e-16). `benchmarks/README.md` has been updated.

In addition, round 9 added a hint to `try_insert_boundary` to "start locate from the tetrahedron adjacent to the split facet" (more robust for insertions landing exactly on a boundary face), and recorded the attempt at ENCSUBFACE refinement points: exact `locate` returns Outside for points whose "floating-point barycenter is slightly outside the facet plane", so `split_subface`'s refinement insertion is unusable after carve; for this corpus `rej_fac=0` (ENCSUBFACE never triggers), and that branch currently amounts to using the recovery-phase points. To truly enable it, `locate` needs a tolerance or dual/exact coplanar points.

## 3. Next Steps

1. **Run the official acceptance**: `cargo xtask-release bench --case sphere_cube --tool rmsh --reps 3`, update this file and `benchmarks/README.md`; confirm the corpus pin of gate-on callers such as `volume_mesh_from_surface` under the new candidate (currently `cargo test --workspace` is all green).
2. Optional: ENCSUBFACE refinement insertion (needs tolerant locate); add "does not worsen the maximum dihedral angle" to `smooth_vertices`' move criterion; tilt the `quality_score` weights toward p95.
3. Cleanup: delete reference material such as `target/scratch/ref/tetgen/` (do not commit).

## 4. Pre-commit Cleanup

- Deleted: temporary probes (`probe_saved_surface` / `probe_split_cube` / `probe_tetgen_output` / `probe_final`), `crates/springrep/examples/gen_probe_surface.rs`.
- Not committed: `target/scratch/ref/tetgen/` (downloaded reference source), `target/scratch/*.msh`, `target/scratch/tgbuild/` (reference binary and logs).
- The `dbg_recover` env printout is retained (no output by default).

## 5. Important Environment Facts

- Network: direct DNS fails; use the local proxy `http://127.0.0.1:7890` (`curl -x ...`).
- The reference TetGen has been compiled with clang++: `target/scratch/tgbuild/tetgen_ref`; input samples are in `target/scratch/tginput/` (`.poly` format: `#facets markers` followed by one line per facet `<#polygons> <#holes> <marker>`, then a line `<#verts> <v...>`, and finally a line with hole count 0). The output `.node`/`.ele` end with a `# Generated by ...` comment line; skip `#` when parsing.
- Reference measurement: on the same sphere_cube input (h=0.4), TetGen has **846 segments / 564 facets, 0 missing**, and the recovery phase split 68 segments; see 2.5 for the output.
- `python` is unavailable; redirect long output to `target/scratch/*.log` and use `timeout`.
- Entry point for generating sphere_cube / cube_remeshed surfaces: `rmsh_springrep::surface_remesh` (`SphereStrategy::CubeSphere` / `box_solid` + `with_size(0.8)`). The temporary example has been deleted; rebuild if needed.
