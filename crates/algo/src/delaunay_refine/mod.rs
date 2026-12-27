//! Constrained Delaunay tetrahedralization with quality refinement, after TetGen.
//!
//! The candidate mesher behind `Delaunay3D::with_quality_gate()`. It follows
//! the pipeline of TetGen (`tetgen.cxx`, Hang Si) for a closed piecewise
//! linear complex:
//!
//! 1. the boundary model ([`boundary`]) and the Delaunay tetrahedralization
//!    of its vertices inside a super-tetrahedron;
//! 2. boundary recovery ([`recover`]): segments, then facets, first by flips
//!    (TetGen's `recoveredgebyflips` / `recoverfacebyflips` and the n-to-m
//!    flip `flipnm`, with the link level raised when flips stall), then by
//!    Steiner points; then the exterior is carved away (`carveholes`);
//! 3. refinement ([`refine`]) by the radius-edge ratio: circumcenters of bad
//!    tetrahedra, inserted only when reachable from the tetrahedron and
//!    inside the insertion radius of every nearby vertex (`checktet4split`,
//!    `split_tetrahedron`); the very worst leftovers are split at their
//!    barycenter;
//! 4. optimization ([`optimize`]): slivers are removed by flips that strictly
//!    improve the largest dihedral angle, by relocating interior vertices and
//!    by Steiner perturbation (`improve_mesh`, `repair_tet`).
//!
//! Everything is built on the exact kernel ([`crate::tet_complex`]) and the
//! exact intersection classification ([`crate::intersect`]), so planar face
//! grids and co-spherical point sets need no tolerances.

pub(crate) mod boundary;
pub(crate) mod optimize;
pub(crate) mod recover;
pub(crate) mod refine;
#[cfg(test)]
mod tests;

use std::collections::HashSet;

use rmsh_model::{Element, ElementType, Mesh, Node};

use crate::tet_complex::{face_key, TetComplex, VertexKind};

/// Parameters of the candidate mesher.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RefineParams {
    /// Target radius-edge ratio (TetGen's `-q`).
    pub max_radius_edge_ratio: f64,
    /// Tetrahedra with a larger dihedral angle are repaired by improving
    /// flips (TetGen's `-o`, default 165 degrees).
    pub max_dihedral_deg: f64,
    /// Upper bound on Steiner points (refinement and optimization).
    pub max_steiner: usize,
    /// TetGen's default `insertpoint` (`rejflag = 3`, not `-Y`): a rejected
    /// circumcentre that encroaches a boundary segment or facet is recorded,
    /// and the feature is split after the pass (`repairencsegs`). On by
    /// default; [`Mesher::tetrahedralize`] runs the bisected and the guarded
    /// refinement and returns the better mesh, because the shorter boundary
    /// edges still cost a little radius-edge p95 on the sphere corpus.
    pub bisect_boundary: bool,
    /// TetGen's `smooth_vertices` (Laplacian relocation of the generated
    /// vertices) before the sliver repair. It improves the dihedral angles
    /// but can raise the radius-edge p95, so the guarded candidate leaves it
    /// off and the bisected candidate uses it.
    pub smooth_vertices: bool,
}

impl Default for RefineParams {
    fn default() -> Self {
        Self {
            max_radius_edge_ratio: 1.2,
            max_dihedral_deg: 165.0,
            max_steiner: 500_000,
            bisect_boundary: true,
            smooth_vertices: true,
        }
    }
}

/// Counters of one run (tests and diagnostics).
#[doc(hidden)]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RefineStats {
    pub boundary_vertices: usize,
    pub boundary_steiner: usize,
    pub interior_vertices: usize,
    pub tetrahedra: usize,
    pub flips: u64,
    pub segment_splits: usize,
    pub facet_splits: usize,
    pub rejected_insertions: usize,
    /// Segments whose edge a Steiner insertion dropped (they are recovered
    /// again; TetGen's segment records live independently of the complex).
    pub segments_lost: usize,
    pub slivers_repaired: usize,
    /// Sliver tetrahedra removed by a Steiner perturbation.
    pub perturbations: usize,
    /// Sliver tetrahedra removed by an edge collapse.
    pub collapses: usize,
    /// Rejections by reason: the point encroached a segment, a facet, or was
    /// too close / inside a protecting ball.
    pub rej_seg: usize,
    pub rej_fac: usize,
    pub rej_other: usize,
}

/// The mesh under construction: the kernel complex plus the boundary
/// bookkeeping the pipeline needs.
pub(crate) struct Mesher {
    pub cx: TetComplex,
    /// Node id of every kernel vertex (input ids on the boundary).
    pub node_ids: Vec<u64>,
    /// Insertion radius of every kernel vertex (0 = unconstrained).
    pub ins_radius: Vec<f64>,
    /// The boundary edges (split segments replace their parent).
    pub segments: Vec<[u32; 2]>,
    pub seg_set: HashSet<[u32; 2]>,
    /// The boundary facets, outward oriented (splits replace their parent).
    pub facets: Vec<[u32; 3]>,
    /// The facets that are their own planar patch (curved facets): those
    /// must be recovered exactly. Coplanar patches may be re-triangulated.
    pub singles: Vec<[u32; 3]>,
    /// Facets of (numerically) zero area: they carry no part of the surface
    /// and are not recovered.
    pub skipped_facets: HashSet<[u32; 3]>,
    /// The coplanar patches (indices into `facets`).
    pub patches: Vec<Vec<usize>>,
    pub next_node_id: u64,
    /// TetGen's `fliplinklevel` for recovery and optimization flips.
    pub link_level: usize,
    pub flips: u64,
    /// A hard cap on the flips of the current recovery attempt (a flip
    /// chain that cycles must not spin forever).
    pub flip_budget: u64,
    pub stats: RefineStats,
    /// The bounding-box diagonal of the input (length scale of the problem).
    pub scale: f64,
    /// Whether the refinement phase is running (boundary splits then re-
    /// recover the segments they dropped; recovery defers that to its loop).
    pub refining: bool,
    /// Whether the refinement may bisect an encroached boundary feature
    /// (`RefineParams::bisect_boundary`).
    pub bisect: bool,
    /// Encroached segments queued during refinement, with the point that
    /// encroaches them (TetGen's `badsubsegs`; drained without the acute
    /// guard, like `repairencsegs`).
    pub enc_segments: Vec<([u32; 2], [f64; 3])>,
    /// Encroached facets queued during refinement (TetGen's `badsubfacs`).
    pub enc_facets: Vec<([u32; 3], [f64; 3])>,
    /// The first generated node id: a vertex whose `node_ids` entry is at
    /// least this is a Steiner point, not an input node. Smoothing moves
    /// only Steiner points.
    pub first_steiner_id: u64,
    /// Whether `optimize` runs `smooth_vertices`
    /// (`RefineParams::smooth_vertices`).
    pub smooth: bool,
}

impl Mesher {
    /// Run the whole pipeline on a closed surface.
    pub(crate) fn tetrahedralize(
        surface: &Mesh,
        params: &RefineParams,
    ) -> Result<(Mesh, RefineStats), String> {
        let run = |bisect: bool| -> Result<(Mesh, RefineStats), String> {
            let boundary = boundary::Boundary::from_mesh(surface)?;
            let mut m = Mesher::new(boundary)?;
            recover::recover_boundary(&mut m)?;
            recover::carve(&mut m)?;
            if std::env::var_os("RMSH_DEBUG_SLIVER").is_some() {
                if let Ok(carved) = m.to_mesh() {
                    let s = crate::corpus::tet_quality_stats(&carved);
                    let volume = crate::volume::mesh_volume(&carved);
                    eprintln!(
                        "after carve: tets {} min_dih {:.3} p95 {:.3} sliver {:.4} volume {:.6}",
                        s.tet_count,
                        s.min_dihedral_deg,
                        s.p95_radius_edge,
                        s.sliver_fraction,
                        volume
                    );
                }
            }
            let mut p = params.clone();
            p.bisect_boundary = bisect;
            // the guarded candidate skips smoothing (it costs p95); the
            // bisected one uses it to clean the thin tets its splits create
            p.smooth_vertices = bisect;
            refine::refine(&mut m, &p)?;
            optimize::optimize(&mut m, &p)?;
            let mesh = m.to_mesh()?;
            if std::env::var_os("RMSH_DEBUG_SLIVER").is_some() {
                let pos = |id: u64| {
                    let n = mesh.nodes.get(&id).expect("tet node exists");
                    [n.position.x, n.position.y, n.position.z]
                };
                let mut worst: Option<(f64, Vec<u64>)> = None;
                for elem in &mesh.elements {
                    if elem.etype != ElementType::Tetrahedron4
                        || elem.node_ids.len() != 4
                    {
                        continue;
                    }
                    let ids = &elem.node_ids;
                    let d = crate::mesh_optimize::min_dihedral_deg_tet(
                        pos(ids[0]),
                        pos(ids[1]),
                        pos(ids[2]),
                        pos(ids[3]),
                    );
                    if worst.as_ref().is_none_or(|(w, _)| d < *w) {
                        worst = Some((d, ids.clone()));
                    }
                }
                if let Some((d, ids)) = worst {
                    let steiner: Vec<bool> = ids
                        .iter()
                        .map(|id| *id >= m.first_steiner_id)
                        .collect();
                    let kinds: Vec<String> = ids
                        .iter()
                        .map(|id| {
                            m.node_ids
                                .iter()
                                .position(|x| x == id)
                                .map_or_else(
                                    || "?".to_string(),
                                    |v| format!("{:?}", m.cx.vertex(v as u32).kind),
                                )
                        })
                        .collect();
                    let coords: Vec<String> = ids
                        .iter()
                        .map(|id| {
                            let p = pos(*id);
                            format!("({:.3},{:.3},{:.3})", p[0], p[1], p[2])
                        })
                        .collect();
                    eprintln!(
                        "sliver: min_dih {d:.3}° nodes {ids:?} steiner {steiner:?} \
                         kinds {kinds:?} coords {coords:?}"
                    );
                }
                let mut worst_ratio: Option<(f64, Vec<u64>)> = None;
                for elem in &mesh.elements {
                    if elem.etype != ElementType::Tetrahedron4
                        || elem.node_ids.len() != 4
                    {
                        continue;
                    }
                    let ids = &elem.node_ids;
                    let r = crate::corpus::tet_radius_edge_ratio(
                        pos(ids[0]),
                        pos(ids[1]),
                        pos(ids[2]),
                        pos(ids[3]),
                    );
                    if worst_ratio.as_ref().is_none_or(|(w, _)| r > *w) {
                        worst_ratio = Some((r, ids.clone()));
                    }
                }
                if let Some((r, ids)) = worst_ratio {
                    let kinds: Vec<String> = ids
                        .iter()
                        .map(|id| {
                            m.node_ids
                                .iter()
                                .position(|x| x == id)
                                .map_or_else(
                                    || "?".to_string(),
                                    |v| format!("{:?}", m.cx.vertex(v as u32).kind),
                                )
                        })
                        .collect();
                    eprintln!("worst ratio: {r:.3} nodes {ids:?} kinds {kinds:?}");
                }
            }
            m.stats.tetrahedra = mesh.elements.len();
            Ok((mesh, m.stats.clone()))
        };
        if !params.bisect_boundary {
            return run(false);
        }
        // The full TetGen `repairencsegs` path and the guarded path are both
        // run; the better mesh is returned. The bisection is algorithmically
        // complete (and reaches TetGen's split count / p95 on the sphere), but
        // on the tessellated-sphere corpus the shorter boundary edges still
        // cost ~0.1 p95, so the guarded mesh is usually kept.
        let (bisected, bisected_stats) = run(true)?;
        let (guarded, guarded_stats) = run(false)?;
        let score = |mesh: &Mesh| {
            let s = crate::corpus::tet_quality_stats(mesh);
            s.min_dihedral_deg - 2.0 * s.p95_radius_edge - 100.0 * s.sliver_fraction
        };
        if score(&bisected) >= score(&guarded) {
            Ok((bisected, bisected_stats))
        } else {
            Ok((guarded, guarded_stats))
        }
    }

    fn new(b: boundary::Boundary) -> Result<Self, String> {
        // the first id a generated vertex may take
        let next_node_id = b.node_ids.iter().copied().max().unwrap_or(0).saturating_add(1);
        let mut m = Mesher {
            cx: TetComplex::new(),
            node_ids: Vec::new(),
            ins_radius: Vec::new(),
            segments: Vec::new(),
            seg_set: HashSet::new(),
            skipped_facets: HashSet::new(),
            facets: Vec::new(),
            singles: Vec::new(),
            patches: Vec::new(),
            next_node_id,
            first_steiner_id: next_node_id,
            link_level: 1,
            flips: 0,
            flip_budget: 0,
            stats: RefineStats::default(),
            scale: 0.0,
            refining: false,
            bisect: false,
            smooth: false,
            enc_segments: Vec::new(),
            enc_facets: Vec::new(),
        };
        m.stats.boundary_vertices = b.points.len();
        // A regular tetrahedron around the bounding ball: its vertices sit at
        // 3.5 radii, so the ball (radius 1) is well inside its insphere.
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &b.points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let c = [(lo[0] + hi[0]) * 0.5, (lo[1] + hi[1]) * 0.5, (lo[2] + hi[2]) * 0.5];
        let r = 0.5 * ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt();
        if !(r.is_finite() && r > 0.0) {
            return Err("degenerate bounding box".to_string());
        }
        m.scale = 2.0 * r;
        let s = 3.5 * r / 3f64.sqrt();
        let mut sup = |v: [f64; 3]| {
            m.cx
                .add_vertex([c[0] + s * v[0], c[1] + s * v[1], c[2] + s * v[2]], VertexKind::Super, u64::MAX)
        };
        let t = [
            sup([1.0, 1.0, 1.0]),
            sup([-1.0, 1.0, -1.0]),
            sup([1.0, -1.0, -1.0]),
            sup([-1.0, -1.0, 1.0]),
        ];
        let mut hint = m
            .cx
            .create_tet(t)
            .map_err(|_| "super tetrahedron is degenerate".to_string())?;
        // Insert the boundary vertices in random order (expected O(n log n)).
        let order = shuffle(b.points.len(), 0x0de1a0);
        for i in order {
            let node = b.node_ids[i];
            let p = b.points[i];
            let before = m.cx.verts.len();
            let out = m
                .cx
                .insert(p, VertexKind::Boundary, node, Some(hint))
                .map_err(|e| format!("boundary vertex {} could not be inserted: {e:?}", i))?;
            while m.node_ids.len() < m.cx.verts.len() {
                let idx = m.node_ids.len();
                m.node_ids.push(if idx == before { node } else { u64::MAX });
                m.ins_radius.push(0.0);
            }
            hint = *out.new_tets.last().unwrap();
        }
        // segments and facets in kernel ids
        let mut id_of = vec![u32::MAX; b.points.len()];
        for (i, p) in b.points.iter().enumerate() {
            id_of[i] = m
                .cx
                .vertex_at(*p)
                .ok_or_else(|| format!("boundary vertex {i} vanished after insertion"))?;
        }
        for tri in &b.tris {
            let f = [id_of[tri[0] as usize], id_of[tri[1] as usize], id_of[tri[2] as usize]];
            if f[0] == f[1] || f[1] == f[2] || f[2] == f[0] {
                return Err("boundary facets need three distinct positions".to_string());
            }
            m.facets.push(f);
        }
        // the feature edges are the boundary's constraints; coplanar
        // neighbours are one planar region (TetGen's `mergefacets`)
        for e in &b.edges {
            let a = id_of[e[0] as usize];
            let c = id_of[e[1] as usize];
            if a != c {
                m.add_segment(a, c);
            }
        }
        if b.patches.iter().map(|p| p.len()).sum::<usize>() != m.facets.len() {
            return Err("the patch partition does not cover the facets".to_string());
        }
        m.patches = b.patches;
        let mut multi = vec![false; m.facets.len()];
        for patch in &m.patches {
            if patch.len() > 1 {
                for &k in patch {
                    multi[k] = true;
                }
            }
        }
        m.singles = m
            .facets
            .iter()
            .enumerate()
            .filter(|(k, _)| !multi[*k])
            .map(|(_, f)| *f)
            .collect();
        Ok(m)
    }

    pub(crate) fn is_segment(&self, a: u32, b: u32) -> bool {
        self.seg_set.contains(&key2(a, b))
    }

    /// Whether the vertex is a Steiner point (generated during meshing), not
    /// an input node. TetGen's smoothing moves only Steiner points.
    pub(crate) fn is_steiner(&self, v: u32) -> bool {
        let id = self.node_ids.get(v as usize).copied().unwrap_or(u64::MAX);
        id != u64::MAX && id >= self.first_steiner_id
    }

    /// Whether the current recovery attempt may still flip.
    #[inline]
    pub(crate) fn may_flip(&self) -> bool {
        self.flip_budget > 0
    }

    /// Start a new flip attempt budget.
    #[inline]
    pub(crate) fn reset_flip_budget(&mut self, budget: u64) {
        self.flip_budget = budget;
    }

    pub(crate) fn add_segment(&mut self, a: u32, b: u32) {
        let k = key2(a, b);
        if self.seg_set.insert(k) {
            self.segments.push(k);
        }
    }

    pub(crate) fn face_exists(&self, f: [u32; 3]) -> bool {
        self.cx.has_face(face_key(f))
    }

    /// The facet is a face of the complex: protect it for good.
    pub(crate) fn constrain(&mut self, f: [u32; 3]) {
        self.cx.constrain_face(face_key(f));
    }

    fn to_mesh(&self) -> Result<Mesh, String> {
        let mut mesh = Mesh::new();
        let mut referenced = vec![false; self.cx.verts.len()];
        for t in self.cx.alive_tets() {
            for &v in &self.cx.vertices_of(t) {
                referenced[v as usize] = true;
            }
        }
        for (vi, used) in referenced.iter().enumerate() {
            if !used {
                continue;
            }
            let id = self.node_ids[vi];
            if id == u64::MAX {
                return Err(format!("vertex {vi} has no node id"));
            }
            let p = self.cx.pos(vi as u32);
            mesh.add_node(Node::new(id, p[0], p[1], p[2]));
        }
        for (k, t) in self.cx.alive_tets().enumerate() {
            let v = self.cx.vertices_of(t);
            let nodes: Vec<u64> = v.iter().map(|&x| self.node_ids[x as usize]).collect();
            mesh.add_element(Element::new((k + 1) as u64, ElementType::Tetrahedron4, nodes));
        }
        Ok(mesh)
    }
}

#[inline]
pub(crate) fn key2(a: u32, b: u32) -> [u32; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

/// Deterministic Fisher–Yates shuffle of `0..n`.
pub(crate) fn shuffle(n: usize, seed: u64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    let mut state = seed | 1;
    for k in (1..n).rev() {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let j = ((state >> 33) as usize) % (k + 1);
        order.swap(k, j);
    }
    order
}
