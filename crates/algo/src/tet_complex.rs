//! A tetrahedral complex with exact-predicate structural primitives.
//!
//! This is the kernel behind the constrained Delaunay pipeline
//! (`crate::delaunay_refine`): a slot-stable table of positively oriented
//! tetrahedra with their neighbours and vertex stars, plus the local operations the
//! pipeline is built from:
//!
//! * **Bowyer–Watson insertion** ([`TetComplex::insert`]): the cavity is the
//!   connected set of tetrahedra whose OPEN circumball contains the point
//!   (exact [`insphere`], reached through unconstrained faces only). With
//!   every stored tetrahedron positively oriented and exact predicates, a
//!   point strictly inside the complex is strictly on the cavity's side of
//!   every cavity boundary face whenever the triangulation is weakly Delaunay
//!   (the lifting-map argument: a boundary face and its outside tetrahedron
//!   are both lower facets, and the point is strictly below the first plane
//!   only). The kernel still verifies every boundary face and otherwise
//!   prunes the cavity back to its star-shaped part or refuses, so an
//!   insertion never creates an inverted or overlapping tetrahedron.
//! * **explicit-cavity insertion**
//!   ([`TetComplex::insert_in_cavity`]): the same validation over a caller
//!   prescribed cavity — the facet-split primitive of boundary recovery.
//! * **bistellar flips** ([`TetComplex::flip23`], [`TetComplex::flip32`]),
//!   each gated by exact orientation tests.
//! * **vertex relocation** ([`TetComplex::move_vertex`]), gated by the star
//!   staying positively oriented.
//!
//! # Acceptance rule for a cavity boundary face
//!
//! A face is listed as seen from the cavity tetrahedron (outward oriented).
//! With `o = orient3d(face, p)`:
//!
//! | `o`   | live tetrahedron across | verdict |
//! |-------|-------------------------|---------|
//! | `-1`  | any                     | accepted: `p` is on the cavity's side, the new tetrahedron `(face, p)` refills the cavity |
//! | `+1`  | yes                     | rejected: the new tetrahedron would overlap the neighbour |
//! | `+1`  | no (hull face)          | accepted: `p` lies beyond the hull, the new tetrahedron extends the complex |
//! | `0`   | yes                     | rejected |
//! | `0`   | no, unconstrained       | accepted only if `p` lies strictly inside the face: the face is split |
//! | `0`   | yes, constrained        | only in `insert_in_cavity`: the facet is split and its constraint moves to the three sub-faces |
//!
//! A constrained face always keeps its two tetrahedra apart: [`TetComplex::insert`]
//! reduces the cavity to `p`'s side of its plane (or splits it when `p` lies
//! exactly on it), and no flip removes a constrained face.
//!
//! Degeneracies are first-class citizens: an exactly coplanar or co-spherical
//! configuration yields an exact zero, the cavity excludes the tie, and the
//! result is a valid — though not unique — weakly Delaunay triangulation (no
//! flat tetrahedron is ever created, because a zero orientation is refused).
//! After a pruned cavity the triangulation is still valid but may no longer
//! be weakly Delaunay; the refinement loop re-examines every tetrahedron it
//! created.
//!
//! Tetrahedron ids are never reused (tombstones keep vertex stars simple);
//! every structural change is a delete + create, so [`TetComplex::verify`]
//! can rebuild the whole index from scratch and compare.

use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hasher};

use crate::predicates::{insphere, orient2d_sign, orient3d};
use crate::vec3::{cross, dist, dot, sub};

pub(crate) type TetId = u32;
pub(crate) const NO_TET: TetId = u32::MAX;

/// A vertex's role in the pipeline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum VertexKind {
    /// Vertex of the big bounding tetrahedron (removed with its tetrahedra).
    Super,
    /// Vertex on the domain boundary (input or Steiner).
    Boundary,
    /// Vertex strictly inside the domain.
    Interior,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Vertex {
    pub p: [f64; 3],
    pub kind: VertexKind,
}

/// Per-tetrahedron quality cache (recomputed on creation and relocation).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct TetQuality {
    pub circumradius: f64,
    pub shortest_edge: f64,
}

impl TetQuality {
    /// Circumradius over shortest edge (regular tetrahedron: `sqrt(6)/4`).
    #[inline]
    pub(crate) fn radius_edge(&self) -> f64 {
        if self.shortest_edge > 0.0 {
            self.circumradius / self.shortest_edge
        } else {
            f64::INFINITY
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct TetRec {
    /// Four vertices, positively oriented.
    pub v: [u32; 4],
    /// The tetrahedron across the face opposite each vertex, or [`NO_TET`].
    adjacent: [TetId; 4],
    /// Bit `i`: face `i` is constrained. Both tetrahedra of a face agree.
    constrained: u8,
    pub alive: bool,
    pub q: TetQuality,
}

/// A kernel failure. Every variant leaves the complex untouched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TetError {
    /// An exact predicate exceeded its arithmetic range.
    Arithmetic,
    /// The operation is not valid in the current complex.
    Invalid,
    /// The point coincides with an existing vertex.
    Duplicate,
    /// The point is outside the complex.
    Outside,
}

type TetResult<T> = Result<T, TetError>;

/// What an insertion did.
#[derive(Debug, Clone)]
pub(crate) struct Inserted {
    pub vertex: u32,
    pub new_tets: Vec<TetId>,
}

/// A validated insertion cavity (see [`TetComplex::plan_insertion`]).
#[derive(Debug, Clone)]
pub(crate) struct InsertPlan {
    /// The cavity, in breadth-first order.
    pub(crate) cavity: Vec<TetId>,
}

/// A validated edge or face split (see [`TetComplex::plan_split`]).
#[derive(Debug, Clone)]
pub(crate) struct SplitPlan {
    /// The vertices of the split edge or face.
    feature: Vec<u32>,
    p: [f64; 3],
    /// The tetrahedra the split replaces.
    pub(crate) cavity: Vec<TetId>,
    /// The faces joined to the new vertex, one per new tetrahedron.
    pub(crate) fan: Vec<[u32; 3]>,
    split_constrained: Vec<[u32; 3]>,
}

/// How the ray from a vertex toward another vertex leaves the star of the
/// first one (see [`TetComplex::find_direction`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Direction {
    /// The ray runs along the edge to the target vertex: the edge exists.
    Vert(TetId, u32),
    /// The ray leaves the tetrahedron through the interior of its face
    /// opposite the vertex.
    Face(TetId, usize),
    /// The ray leaves the tetrahedron exactly through its edge `[u, v]`
    /// (both vertices of the face opposite the vertex).
    Edge(TetId, [u32; 2]),
}

/// Where [`TetComplex::locate`] found a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Location {
    /// Strictly inside, or on the boundary, of this tetrahedron.
    Inside(TetId),
    /// Beyond a face that has no neighbour (outside the complex).
    Outside,
}

/// The tetrahedra around an edge, in order along its link.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct EdgeRing {
    /// `tets[k]` contains the link vertices `link[k]` and `link[k + 1]`
    /// (the last one wraps to `link[0]` when `closed`).
    pub tets: Vec<TetId>,
    pub link: Vec<u32>,
    pub closed: bool,
}

// ─── Index plumbing ───────────────────────────────────────────────────────────

/// Multiply-rotate hasher for the small fixed-size integer keys of the index
/// (lookup-only maps: nothing ever iterates them in a result-bearing order).
#[derive(Default, Clone, Copy)]
pub(crate) struct FastHasher(u64);

impl Hasher for FastHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn write_u8(&mut self, i: u8) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
}

pub(crate) type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FastHasher>>;
pub(crate) type FastSet<K> = HashSet<K, BuildHasherDefault<FastHasher>>;

/// The sorted key of a face.
#[inline]
pub(crate) fn face_key(f: [u32; 3]) -> [u32; 3] {
    let mut k = f;
    k.sort_unstable();
    k
}

// ─── Floating-point geometry (quality cache, candidate constructions) ────────

/// Circumcentre of a tetrahedron (`None` when the four points are coplanar
/// to working precision).
pub(crate) fn circumcenter(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> Option<[f64; 3]> {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ad = sub(d, a);
    let denom = 2.0 * dot(ab, cross(ac, ad));
    if !denom.is_finite() || denom.abs() <= 1.0e-300 {
        return None;
    }
    let num = [
        dot(ab, ab) * (ac[1] * ad[2] - ac[2] * ad[1])
            + dot(ac, ac) * (ad[1] * ab[2] - ad[2] * ab[1])
            + dot(ad, ad) * (ab[1] * ac[2] - ab[2] * ac[1]),
        dot(ab, ab) * (ac[2] * ad[0] - ac[0] * ad[2])
            + dot(ac, ac) * (ad[2] * ab[0] - ad[0] * ab[2])
            + dot(ad, ad) * (ab[2] * ac[0] - ab[0] * ac[2]),
        dot(ab, ab) * (ac[0] * ad[1] - ac[1] * ad[0])
            + dot(ac, ac) * (ad[0] * ab[1] - ad[1] * ab[0])
            + dot(ad, ad) * (ab[0] * ac[1] - ab[1] * ac[0]),
    ];
    Some([
        a[0] + num[0] / denom,
        a[1] + num[1] / denom,
        a[2] + num[2] / denom,
    ])
}

/// The quality cache of one tetrahedron.
pub(crate) fn tet_quality(p: [[f64; 3]; 4]) -> TetQuality {
    let mut lmin = f64::MAX;
    for i in 0..4 {
        for j in (i + 1)..4 {
            lmin = lmin.min(dist(p[i], p[j]));
        }
    }
    let circumradius = match circumcenter(p[0], p[1], p[2], p[3]) {
        Some(c) => dist(c, p[0]),
        None => f64::INFINITY,
    };
    TetQuality {
        circumradius,
        shortest_edge: lmin,
    }
}

/// The largest of the six dihedral angles, along the edges the public
/// helper enumerates for the smallest one.
fn max_dihedral_deg(p: [[f64; 3]; 4]) -> f64 {
    max_dihedral_cos(p).acos().to_degrees()
}

/// The cosine of the largest dihedral angle (the smallest of the six
/// cosines). TetGen's sliver measure and the acceptance test of an
/// "improving" flip both use it.
pub(crate) fn max_dihedral_cos(p: [[f64; 3]; 4]) -> f64 {
    dihedral_cosines(p).iter().copied().fold(1.0, f64::min)
}

pub(crate) fn dihedral_cosines(p: [[f64; 3]; 4]) -> [f64; 6] {
    let (a, b, c, d) = (p[0], p[1], p[2], p[3]);
    let mut out = [1.0; 6];
    let edges = [
        (a, b, c, d),
        (a, c, b, d),
        (a, d, b, c),
        (b, c, a, d),
        (b, d, a, c),
        (c, d, a, b),
    ];
    for (k, &(e0, e1, r, s)) in edges.iter().enumerate() {
        let w = sub(e1, e0);
        let u = cross(w, sub(r, e0));
        let v = cross(w, sub(s, e0));
        let lu = dot(u, u).sqrt();
        let lv = dot(v, v).sqrt();
        out[k] = if lu > 0.0 && lv > 0.0 {
            (dot(u, v) / (lu * lv)).clamp(-1.0, 1.0)
        } else {
            -1.0
        };
    }
    out
}

/// Whether coplanar point `p` lies strictly inside triangle `(a, b, c)`
/// (exact 2-D orientation after dropping the dominant normal axis).
fn strictly_inside_triangle(tri: [[f64; 3]; 3], p: [f64; 3]) -> bool {
    let n = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]));
    let axis = if n[0].abs() >= n[1].abs() && n[0].abs() >= n[2].abs() {
        0
    } else if n[1].abs() >= n[2].abs() {
        1
    } else {
        2
    };
    let drop = |q: [f64; 3]| -> [f64; 2] {
        match axis {
            0 => [q[1], q[2]],
            1 => [q[0], q[2]],
            _ => [q[0], q[1]],
        }
    };
    let (a, b, c, q) = (drop(tri[0]), drop(tri[1]), drop(tri[2]), drop(p));
    let s0 = orient2d_sign(a, b, c);
    if s0 == 0 {
        return false;
    }
    orient2d_sign(a, b, q) == s0 && orient2d_sign(b, c, q) == s0 && orient2d_sign(c, a, q) == s0
}

// ─── The complex ──────────────────────────────────────────────────────────────

#[derive(Debug, Clone)]
pub(crate) struct TetComplex {
    pub verts: Vec<Vertex>,
    tets: Vec<TetRec>,
    /// The faces with a single live tetrahedron. A constrained face that lost
    /// both stays as [`NO_TET`]: the operation that deleted them fills the
    /// same solid again and re-creates the face.
    open: FastMap<[u32; 3], TetId>,
    /// Vertex -> tetrahedron ids (dead ids are tombstones).
    stars: Vec<Vec<TetId>>,
    star_tombstones: usize,
    /// Exact vertex positions, for duplicate detection.
    positions: FastMap<[u64; 3], u32>,
    /// Visit marks for cavity searches (`marks[t] == epoch`).
    marks: Vec<u32>,
    epoch: u32,
    alive: usize,
}

impl Default for TetComplex {
    fn default() -> Self {
        Self::new()
    }
}

impl TetComplex {
    pub(crate) fn new() -> Self {
        TetComplex {
            verts: Vec::new(),
            tets: Vec::new(),
            open: FastMap::default(),
            stars: Vec::new(),
            star_tombstones: 0,
            positions: FastMap::default(),
            marks: Vec::new(),
            epoch: 0,
            alive: 0,
        }
    }

    /// The complex of the given vertices and tetrahedra. These are positively
    /// oriented, and come with the tetrahedron across the face opposite each
    /// vertex.
    pub(crate) fn from_parts(
        vertices: impl Iterator<Item = ([f64; 3], VertexKind)>,
        tets: impl Iterator<Item = ([u32; 4], [Option<TetId>; 4])>,
    ) -> Self {
        let mut out = Self::new();
        for (p, kind) in vertices {
            out.add_vertex(p, kind);
        }
        for (id, (v, adjacent)) in tets.enumerate() {
            let id = id as TetId;
            out.tets.push(TetRec {
                v,
                adjacent: adjacent.map(|t| t.unwrap_or(NO_TET)),
                constrained: 0,
                alive: true,
                q: tet_quality(v.map(|x| out.pos(x))),
            });
            for (i, x) in v.into_iter().enumerate() {
                out.stars[x as usize].push(id);
                if adjacent[i].is_none() {
                    out.open.insert(face_key(out.face(id, i)), id);
                }
            }
        }
        out.alive = out.tets.len();
        out.marks = vec![0; out.alive];
        out
    }

    // ── vertices ──

    /// Register a vertex (no tetrahedron refers to it yet).
    pub(crate) fn add_vertex(&mut self, p: [f64; 3], kind: VertexKind) -> u32 {
        let id = self.verts.len() as u32;
        self.verts.push(Vertex { p, kind });
        self.stars.push(Vec::new());
        self.positions
            .insert([p[0].to_bits(), p[1].to_bits(), p[2].to_bits()], id);
        id
    }

    #[inline]
    pub(crate) fn pos(&self, v: u32) -> [f64; 3] {
        self.verts[v as usize].p
    }

    #[inline]
    pub(crate) fn vertex(&self, v: u32) -> &Vertex {
        &self.verts[v as usize]
    }

    /// Whether some vertex has exactly the position `p`.
    pub(crate) fn has_position(&self, p: [f64; 3]) -> bool {
        self.positions
            .contains_key(&[p[0].to_bits(), p[1].to_bits(), p[2].to_bits()])
    }

    /// The distance from `p` to the nearest vertex (`None` when empty).
    pub(crate) fn nearest_vertex_distance(&self, p: [f64; 3]) -> Option<f64> {
        let mut best = f64::MAX;
        for v in &self.verts {
            let d = sub(v.p, p);
            best = best.min(dot(d, d));
        }
        (best.is_finite()).then(|| best.sqrt())
    }

    // ── tetrahedra ──

    #[inline]
    pub(crate) fn is_alive(&self, t: TetId) -> bool {
        self.tets[t as usize].alive
    }

    pub(crate) fn alive_count(&self) -> usize {
        self.alive
    }

    /// Every live tetrahedron, in id order.
    pub(crate) fn alive_tets(&self) -> impl Iterator<Item = TetId> + '_ {
        self.tets
            .iter()
            .enumerate()
            .filter(|(_, t)| t.alive)
            .map(|(i, _)| i as TetId)
    }

    /// The id the next tetrahedron will take. Ids are never reused, so
    /// [`TetComplex::alive_tets_from`] of it lists what a change created.
    pub(crate) fn next_tet(&self) -> TetId {
        self.tets.len() as TetId
    }

    /// Every live tetrahedron with an id of at least `first`, in id order.
    pub(crate) fn alive_tets_from(&self, first: TetId) -> impl Iterator<Item = TetId> + '_ {
        (first..self.next_tet()).filter(|&t| self.is_alive(t))
    }

    #[inline]
    pub(crate) fn quality(&self, t: TetId) -> TetQuality {
        self.tets[t as usize].q
    }

    /// The smallest and the largest dihedral angle in degrees (the largest
    /// is TetGen's sliver measure).
    pub(crate) fn dihedral_range(&self, t: TetId) -> (f64, f64) {
        let p = self.points(t);
        let min = crate::mesh_optimize::min_dihedral_deg_tet(p[0], p[1], p[2], p[3]);
        (min, max_dihedral_deg(p))
    }

    #[inline]
    pub(crate) fn vertices_of(&self, t: TetId) -> [u32; 4] {
        self.tets[t as usize].v
    }

    /// The four vertex positions of a tetrahedron.
    #[inline]
    pub(crate) fn points(&self, t: TetId) -> [[f64; 3]; 4] {
        let v = self.tets[t as usize].v;
        [
            self.verts[v[0] as usize].p,
            self.verts[v[1] as usize].p,
            self.verts[v[2] as usize].p,
            self.verts[v[3] as usize].p,
        ]
    }

    /// Face `i` (opposite vertex `i`), OUTWARD oriented for a positively
    /// oriented tetrahedron: the cyclic order for even `i`, the swapped one
    /// for odd `i` (the apex sits on the `-` side).
    #[inline]
    pub(crate) fn face(&self, t: TetId, i: usize) -> [u32; 3] {
        let v = self.tets[t as usize].v;
        if i % 2 == 0 {
            [v[(i + 1) % 4], v[(i + 2) % 4], v[(i + 3) % 4]]
        } else {
            [v[(i + 1) % 4], v[(i + 3) % 4], v[(i + 2) % 4]]
        }
    }

    #[inline]
    pub(crate) fn face_points(&self, f: [u32; 3]) -> [[f64; 3]; 3] {
        [
            self.verts[f[0] as usize].p,
            self.verts[f[1] as usize].p,
            self.verts[f[2] as usize].p,
        ]
    }

    /// A live tetrahedron with the face, and the face's index in it.
    fn find_face(&self, key: [u32; 3]) -> Option<(TetId, usize)> {
        let v = key
            .into_iter()
            .min_by_key(|&v| self.stars[v as usize].len())?;
        self.star(v).find_map(|t| {
            let quad = self.tets[t as usize].v;
            key.iter().all(|x| quad.contains(x)).then(|| {
                let i = quad.iter().position(|x| !key.contains(x));
                (t, i.expect("a tetrahedron has four distinct vertices"))
            })
        })
    }

    /// The (up to two) live tetrahedra sharing a face, the older one first.
    pub(crate) fn face_tets(&self, key: [u32; 3]) -> (Option<TetId>, Option<TetId>) {
        match self.find_face(key) {
            Some((t, i)) => match self.face_neighbor(t, i) {
                Some(nb) => (Some(t.min(nb)), Some(t.max(nb))),
                None => (Some(t), None),
            },
            None => (None, None),
        }
    }

    pub(crate) fn has_face(&self, key: [u32; 3]) -> bool {
        self.find_face(key).is_some()
    }

    /// Whether the face with these vertices is constrained. Where the
    /// tetrahedron is at hand, [`Self::face_constrained`] is a plain read.
    pub(crate) fn is_constrained(&self, key: [u32; 3]) -> bool {
        self.find_face(key)
            .is_some_and(|(t, i)| self.face_constrained(t, i))
    }

    /// Whether face `i` of `t` is constrained.
    #[inline]
    pub(crate) fn face_constrained(&self, t: TetId, i: usize) -> bool {
        self.tets[t as usize].constrained >> i & 1 != 0
    }

    /// Flag an existing face as constrained: insertion cavities do not cross
    /// it, flips do not remove it.
    pub(crate) fn constrain_face(&mut self, key: [u32; 3]) {
        if let Some((t, i)) = self.find_face(key) {
            self.tets[t as usize].constrained |= 1 << i;
            if let Some(nb) = self.face_neighbor(t, i) {
                let j = self.index_of(nb, t);
                self.tets[nb as usize].constrained |= 1 << j;
            }
        }
    }

    /// The live tetrahedron across face `i` of `t`, if any.
    #[inline]
    pub(crate) fn face_neighbor(&self, t: TetId, i: usize) -> Option<TetId> {
        let nb = self.tets[t as usize].adjacent[i];
        (nb != NO_TET).then_some(nb)
    }

    /// The face of `t` its neighbour `nb` is across.
    #[inline]
    fn index_of(&self, t: TetId, nb: TetId) -> usize {
        let adjacent = &self.tets[t as usize].adjacent;
        adjacent
            .iter()
            .position(|&x| x == nb)
            .expect("adjacency is mutual")
    }

    /// Live tetrahedra around vertex `v`, in id order.
    pub(crate) fn star(&self, v: u32) -> impl Iterator<Item = TetId> + '_ {
        self.stars[v as usize]
            .iter()
            .copied()
            .filter(move |&t| self.tets[t as usize].alive)
    }

    pub(crate) fn has_edge(&self, a: u32, b: u32) -> bool {
        self.star(a).any(|t| self.tets[t as usize].v.contains(&b))
    }

    /// The tetrahedra around edge `(a, b)`, ordered along the link (`None`
    /// when the edge does not exist or its link is not a single cycle/path).
    pub(crate) fn edge_ring(&self, a: u32, b: u32) -> Option<EdgeRing> {
        let mut ring_tets = Vec::new();
        for t in self.star(a) {
            if self.tets[t as usize].v.contains(&b) {
                ring_tets.push(t);
            }
        }
        // no tetrahedron contains the edge: not an edge of the complex
        if ring_tets.is_empty() {
            return None;
        }
        let others = |t: TetId| -> [u32; 2] {
            let mut o = [0u32; 2];
            let mut n = 0;
            for x in self.tets[t as usize].v {
                if x != a && x != b {
                    o[n] = x;
                    n += 1;
                }
            }
            o
        };
        // the link edges; rings are short, so a scan beats a map
        let links: Vec<[u32; 2]> = ring_tets.iter().map(|&t| others(t)).collect();
        let mut ends: Vec<u32> = Vec::new();
        for &x in links.iter().flatten() {
            match links.iter().filter(|l| l.contains(&x)).count() {
                1 => ends.push(x),
                2 => {}
                _ => return None, // non-manifold link
            }
        }
        ends.sort_unstable();
        let closed = ends.is_empty();
        if !closed && ends.len() != 2 {
            return None;
        }
        let tets_of = |x: u32, prev: Option<TetId>| -> Option<TetId> {
            (ring_tets.iter().zip(&links))
                .find(|&(&t, l)| l.contains(&x) && Some(t) != prev)
                .map(|(&t, _)| t)
        };
        let mut tets: Vec<TetId> = Vec::with_capacity(ring_tets.len());
        let mut link: Vec<u32> = Vec::with_capacity(ring_tets.len() + 1);
        let (first, start_link) = if closed {
            let first = ring_tets[0];
            (first, others(first)[0])
        } else {
            (tets_of(ends[0], None)?, ends[0])
        };
        tets.push(first);
        link.push(start_link);
        let [x0, y0] = others(first);
        let mut cur = if x0 == start_link { y0 } else { x0 };
        loop {
            if closed && cur == start_link {
                break;
            }
            link.push(cur);
            if !closed && cur == ends[1] {
                break;
            }
            let next = tets_of(cur, tets.last().copied())?;
            tets.push(next);
            if tets.len() > ring_tets.len() {
                return None;
            }
            let [u, v] = others(next);
            cur = if u == cur { v } else { u };
        }
        if tets.len() != ring_tets.len() {
            return None;
        }
        Some(EdgeRing { tets, link, closed })
    }

    /// The closed ring around edge `(a, b)` with its link ordered like
    /// TetGen's `abtets`: `tets[k]` has the link pair `(link[k], link[k+1])`
    /// and `orient3d(a, b, link[k], link[k + 1]) < 0` (counter-clockwise
    /// about `a -> b` by the right-hand rule). `None` for an open or
    /// inconsistent ring.
    pub(crate) fn ring_ccw(&self, a: u32, b: u32) -> Option<EdgeRing> {
        let ring = self.edge_ring(a, b)?;
        if !ring.closed {
            return None;
        }
        let n = ring.link.len();
        if n < 3 {
            return None;
        }
        let (pa, pb) = (self.pos(a), self.pos(b));
        let mut sign = 0;
        for k in 0..n {
            let s = orient3d(
                pa,
                pb,
                self.pos(ring.link[k]),
                self.pos(ring.link[(k + 1) % n]),
            )?;
            if s == 0 || (sign != 0 && s != sign) {
                return None;
            }
            sign = s;
        }
        if sign < 0 {
            return Some(ring);
        }
        let mut link: Vec<u32> = ring.link.clone();
        link.reverse();
        let tets: Vec<TetId> = (0..n)
            .map(|k| {
                ring.tets
                    .iter()
                    .copied()
                    .find(|&t| {
                        let v = self.vertices_of(t);
                        v.contains(&link[k]) && v.contains(&link[(k + 1) % n])
                    })
                    .unwrap()
            })
            .collect();
        Some(EdgeRing {
            tets,
            link,
            closed: true,
        })
    }

    // ── structural changes ──

    /// Create a positively oriented tetrahedron; refuses a non-positive
    /// orientation (exactly) or a repeated vertex.
    pub(crate) fn create_tet(&mut self, v: [u32; 4]) -> TetResult<TetId> {
        if v[0] == v[1]
            || v[0] == v[2]
            || v[0] == v[3]
            || v[1] == v[2]
            || v[1] == v[3]
            || v[2] == v[3]
        {
            return Err(TetError::Invalid);
        }
        let p = [
            self.verts[v[0] as usize].p,
            self.verts[v[1] as usize].p,
            self.verts[v[2] as usize].p,
            self.verts[v[3] as usize].p,
        ];
        match orient3d(p[0], p[1], p[2], p[3]) {
            Some(1) => {}
            Some(_) => return Err(TetError::Invalid),
            None => return Err(TetError::Arithmetic),
        }
        let id = self.tets.len() as TetId;
        self.tets.push(TetRec {
            v,
            adjacent: [NO_TET; 4],
            constrained: 0,
            alive: true,
            q: tet_quality(p),
        });
        self.marks.push(0);
        self.alive += 1;
        self.link(id);
        for x in v {
            self.stars[x as usize].push(id);
        }
        Ok(id)
    }

    /// Join the faces of `t` to the open faces they coincide with, taking
    /// over their constraints.
    fn link(&mut self, t: TetId) {
        for i in 0..4 {
            match self.open.entry(face_key(self.face(t, i))) {
                Entry::Vacant(slot) => {
                    slot.insert(t);
                }
                Entry::Occupied(mut slot) if *slot.get() == NO_TET => {
                    slot.insert(t);
                    self.tets[t as usize].constrained |= 1 << i;
                }
                Entry::Occupied(slot) => {
                    let (key, nb) = slot.remove_entry();
                    let rec = &mut self.tets[nb as usize];
                    let j = (0..4).find(|&j| !key.contains(&rec.v[j]));
                    let j = j.expect("a tetrahedron has four distinct vertices");
                    debug_assert_eq!(rec.adjacent[j], NO_TET);
                    rec.adjacent[j] = t;
                    let constrained = rec.constrained >> j & 1;
                    self.tets[t as usize].adjacent[i] = nb;
                    self.tets[t as usize].constrained |= constrained << i;
                }
            }
        }
    }

    /// Undo [`Self::link`].
    fn unlink(&mut self, t: TetId) {
        for i in 0..4 {
            let key = face_key(self.face(t, i));
            if let Some(nb) = self.face_neighbor(t, i) {
                let j = self.index_of(nb, t);
                self.tets[nb as usize].adjacent[j] = NO_TET;
                self.open.insert(key, nb);
            } else if self.face_constrained(t, i) {
                self.open.insert(key, NO_TET);
            } else {
                self.open.remove(&key);
            }
        }
        self.tets[t as usize].adjacent = [NO_TET; 4];
        self.tets[t as usize].constrained = 0;
    }

    fn delete_tet(&mut self, t: TetId) {
        debug_assert!(self.tets[t as usize].alive);
        self.unlink(t);
        self.tets[t as usize].alive = false;
        self.alive -= 1;
        self.star_tombstones += 4;
        if self.star_tombstones > 2 * (self.alive * 4) + 64 {
            self.rebuild_stars();
        }
    }

    /// Forget a constrained face an operation replaced for good (split, or
    /// flipped inside its surface patch).
    fn release_face(&mut self, key: [u32; 3]) {
        if self.open.get(&key) == Some(&NO_TET) {
            self.open.remove(&key);
        }
    }

    fn rebuild_stars(&mut self) {
        for s in &mut self.stars {
            s.clear();
        }
        for (i, rec) in self.tets.iter().enumerate() {
            if rec.alive {
                for x in rec.v {
                    self.stars[x as usize].push(i as TetId);
                }
            }
        }
        self.star_tombstones = 0;
    }

    /// Delete tetrahedra (exterior removal).
    pub(crate) fn delete_tets(&mut self, list: &[TetId]) {
        for &t in list {
            if self.tets[t as usize].alive {
                self.delete_tet(t);
            }
        }
    }

    // ── point location ──

    /// Locate `p` by a visibility walk from `hint`. The walk stops at a face
    /// without a neighbour; because the walk is only guaranteed to find the
    /// containing tetrahedron in a convex domain, that case falls back to a
    /// brute-force search, which reports [`Location::Outside`] when `p` is
    /// truly outside.
    pub(crate) fn locate(&self, p: [f64; 3], hint: Option<TetId>) -> TetResult<Location> {
        let mut current = match hint {
            Some(t) if (t as usize) < self.tets.len() && self.tets[t as usize].alive => t,
            _ => match self.alive_tets().next() {
                Some(t) => t,
                None => return Err(TetError::Invalid),
            },
        };
        let cap = 256 + 4 * self.alive;
        for _ in 0..cap {
            let mut moved = false;
            for i in 0..4 {
                let fp = self.face_points(self.face(current, i));
                match orient3d(fp[0], fp[1], fp[2], p) {
                    Some(1) => match self.face_neighbor(current, i) {
                        Some(nb) => {
                            current = nb;
                            moved = true;
                            break;
                        }
                        None => return self.locate_bruteforce(p),
                    },
                    Some(_) => {}
                    None => return Err(TetError::Arithmetic),
                }
            }
            if !moved {
                return Ok(Location::Inside(current));
            }
        }
        self.locate_bruteforce(p)
    }

    fn locate_bruteforce(&self, p: [f64; 3]) -> TetResult<Location> {
        for t in self.alive_tets() {
            let mut inside = true;
            for i in 0..4 {
                let fp = self.face_points(self.face(t, i));
                if orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)? == 1 {
                    inside = false;
                    break;
                }
            }
            if inside {
                return Ok(Location::Inside(t));
            }
        }
        Ok(Location::Outside)
    }

    /// Find how the ray `a -> b` leaves the star of `a` (TetGen's
    /// `finddirection`): the tetrahedron of the star whose solid angle at
    /// `a` contains the ray, and whether the ray then crosses the interior
    /// of its opposite face, exactly one of that face's edges, or runs
    /// along an edge of the star. `b` must be a vertex distinct from `a`.
    /// Exact: a ray in a face plane of the star is reported as an edge hit.
    pub(crate) fn find_direction(&self, a: u32, b: u32) -> TetResult<Direction> {
        let q = self.pos(b);
        let classify = |t: TetId| -> TetResult<Option<Direction>> {
            let v = self.vertices_of(t);
            let k = (0..4).find(|&i| v[i] == a).ok_or(TetError::Invalid)?;
            let link = self.face(t, k);
            if link.contains(&b) {
                return Ok(Some(Direction::Vert(t, b)));
            }
            let mut s = [0i32; 4];
            let mut beyond = None;
            for i in 0..4 {
                if i == k {
                    continue;
                }
                let fp = self.face_points(self.face(t, i));
                s[i] = orient3d(fp[0], fp[1], fp[2], q).ok_or(TetError::Arithmetic)?;
                if s[i] > 0 && beyond.is_none() {
                    beyond = Some(i);
                }
            }
            if beyond.is_some() {
                return Ok(None);
            }
            let zeros: Vec<usize> = (0..4).filter(|&i| i != k && s[i] == 0).collect();
            Ok(Some(match zeros.as_slice() {
                [] => Direction::Face(t, k),
                [i] => {
                    // face i contains a and the two link vertices other than v[i]
                    let others: Vec<u32> = link.iter().copied().filter(|&x| x != v[*i]).collect();
                    Direction::Edge(t, [others[0], others[1]])
                }
                [i, j] => Direction::Vert(t, v[6 - k - i - j]),
                _ => return Err(TetError::Invalid),
            }))
        };
        let cap = 64 + 4 * self.stars[a as usize].len();
        let mut t = self.star(a).next().ok_or(TetError::Invalid)?;
        for _ in 0..cap {
            match classify(t)? {
                Some(d) => return Ok(d),
                None => {
                    // move across the first face the target is beyond
                    let v = self.vertices_of(t);
                    let k = (0..4).find(|&i| v[i] == a).ok_or(TetError::Invalid)?;
                    let mut next = None;
                    for i in 0..4 {
                        if i == k {
                            continue;
                        }
                        let fp = self.face_points(self.face(t, i));
                        if orient3d(fp[0], fp[1], fp[2], q).ok_or(TetError::Arithmetic)? == 1 {
                            next = Some(i);
                            break;
                        }
                    }
                    let i = next.ok_or(TetError::Invalid)?;
                    t = self.face_neighbor(t, i).ok_or(TetError::Invalid)?;
                }
            }
        }
        // cyclic walk: fall back to a full scan of the star
        for t in self.star(a) {
            if let Some(d) = classify(t)? {
                return Ok(d);
            }
        }
        Err(TetError::Invalid)
    }

    // ── insertion ──

    #[inline]
    fn in_circumball(&self, t: TetId, p: [f64; 3]) -> TetResult<bool> {
        let q = self.points(t);
        match insphere(q[0], q[1], q[2], q[3], p) {
            Some(1) => Ok(true),
            Some(_) => Ok(false),
            None => Err(TetError::Arithmetic),
        }
    }

    /// Insert a vertex strictly inside the complex (or exactly on an
    /// unconstrained face without a neighbour, which is then split).
    ///
    /// The cavity is the strict Bowyer–Watson cavity from the containing
    /// tetrahedron, reduced to `p`'s side of every constrained face (a
    /// constrained face with `p` exactly on it is split) and pruned until
    /// every boundary face passes the acceptance rule (module docs); the
    /// containing tetrahedron is never pruned.
    #[cfg(test)]
    pub(crate) fn insert(
        &mut self,
        p: [f64; 3],
        kind: VertexKind,
        hint: Option<TetId>,
    ) -> TetResult<Inserted> {
        if self.has_position(p) {
            return Err(TetError::Duplicate);
        }
        let plan = self.plan_insertion(p, hint)?;
        self.commit_insertion(p, kind, &plan)
    }

    /// The insertion cavity of `p` (steps 1–3 below), leaving the complex
    /// untouched: the caller may inspect it (e.g. reject a point that would
    /// create a short edge) before [`TetComplex::commit_insertion`].
    pub(crate) fn plan_insertion(
        &mut self,
        p: [f64; 3],
        hint: Option<TetId>,
    ) -> TetResult<InsertPlan> {
        let start = match self.locate(p, hint)? {
            Location::Inside(t) => t,
            Location::Outside => return Err(TetError::Outside),
        };
        // 1. The strict cavity: connected, through unconstrained faces, set
        //    of tetrahedra whose open circumball contains p.
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.marks.fill(0);
            self.epoch = 1;
        }
        let epoch = self.epoch;
        self.marks[start as usize] = epoch;
        let mut cavity = Vec::new();
        let mut queue = VecDeque::new();
        queue.push_back(start);
        while let Some(t) = queue.pop_front() {
            cavity.push(t);
            for i in 0..4 {
                if self.face_constrained(t, i) {
                    continue;
                }
                let Some(nb) = self.face_neighbor(t, i) else {
                    continue;
                };
                if self.marks[nb as usize] == epoch {
                    continue;
                }
                if self.in_circumball(nb, p)? {
                    self.marks[nb as usize] = epoch;
                    queue.push_back(nb);
                }
            }
        }
        // 2. A constrained face keeps its two tetrahedra apart. Unless `p`
        //    lies exactly on it (then it is split, see `fan`), the cavity
        //    keeps only the tetrahedra on `p`'s side of the face's plane.
        let mut will_split: HashSet<[u32; 3]> = HashSet::new();
        loop {
            let mut plane: Option<([[f64; 3]; 3], i32)> = None;
            'search: for &t in &cavity {
                for i in 0..4 {
                    let key = face_key(self.face(t, i));
                    if !self.face_constrained(t, i) || will_split.contains(&key) {
                        continue;
                    }
                    if !self
                        .face_neighbor(t, i)
                        .is_some_and(|nb| self.marks[nb as usize] == epoch)
                    {
                        continue;
                    }
                    let fp = self.face_points(self.face(t, i));
                    match orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)? {
                        0 => {
                            will_split.insert(key);
                        }
                        o => {
                            plane = Some((fp, o));
                            break 'search;
                        }
                    }
                }
            }
            let Some((fp, side)) = plane else {
                break;
            };
            let mut dropped: HashSet<TetId> = HashSet::new();
            for &t in &cavity {
                let beyond = self
                    .points(t)
                    .iter()
                    .any(|q| orient3d(fp[0], fp[1], fp[2], *q) == Some(-side));
                if beyond {
                    if t == start {
                        return Err(TetError::Invalid);
                    }
                    dropped.insert(t);
                }
            }
            for &t in &dropped {
                self.marks[t as usize] = 0;
            }
            cavity.retain(|t| !dropped.contains(t));
        }
        // 3. Prune to the star-shaped part.
        loop {
            let mut bad: Vec<TetId> = Vec::new();
            for &t in &cavity {
                for i in 0..4 {
                    let nb = self.face_neighbor(t, i);
                    if nb.is_some_and(|nb| self.marks[nb as usize] == epoch) {
                        continue; // interior to the cavity
                    }
                    if !self.face_accepted(t, i, p)? {
                        bad.push(t);
                        break;
                    }
                }
            }
            if bad.is_empty() {
                break;
            }
            if bad.contains(&start) {
                return Err(TetError::Invalid);
            }
            let pruned: HashSet<TetId> = bad.into_iter().collect();
            cavity.retain(|t| {
                if pruned.contains(t) {
                    self.marks[*t as usize] = 0;
                    false
                } else {
                    true
                }
            });
            if cavity.is_empty() {
                return Err(TetError::Invalid);
            }
        }
        for &t in &cavity {
            self.marks[t as usize] = 0;
        }
        Ok(InsertPlan { cavity })
    }

    /// Whether the planned insertion of `p` would split a constrained face
    /// other than `except`: one interior to the cavity, or one on its
    /// boundary with `p` in its plane.
    pub(crate) fn splits_constrained_face(
        &self,
        p: [f64; 3],
        plan: &InsertPlan,
        except: Option<[u32; 3]>,
    ) -> bool {
        let inside: HashSet<TetId> = plan.cavity.iter().copied().collect();
        plan.cavity.iter().any(|&t| {
            (0..4).any(|i| {
                let face = self.face(t, i);
                let key = face_key(face);
                if !self.face_constrained(t, i) || Some(key) == except {
                    return false;
                }
                let fp = self.face_points(face);
                self.face_neighbor(t, i)
                    .is_some_and(|nb| inside.contains(&nb))
                    || orient3d(fp[0], fp[1], fp[2], p) == Some(0)
            })
        })
    }

    /// Replace the planned cavity by the fan from the new vertex `p` (every
    /// planned tetrahedron must still be alive).
    pub(crate) fn commit_insertion(
        &mut self,
        p: [f64; 3],
        kind: VertexKind,
        plan: &InsertPlan,
    ) -> TetResult<Inserted> {
        if self.has_position(p) {
            return Err(TetError::Duplicate);
        }
        if plan.cavity.is_empty() {
            return Err(TetError::Invalid);
        }
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.marks.fill(0);
            self.epoch = 1;
        }
        let epoch = self.epoch;
        for &t in &plan.cavity {
            if !self.is_alive(t) {
                return Err(TetError::Invalid);
            }
            self.marks[t as usize] = epoch;
        }
        self.fan(p, kind, &plan.cavity, epoch)
    }

    /// Insert a vertex over a caller-prescribed cavity (every tetrahedron
    /// live). The same acceptance rule is applied to every boundary face,
    /// without pruning: one rejected face refuses the whole insertion. A
    /// constrained face interior to the cavity requires `p` exactly on it
    /// and is then split — the facet-split primitive of boundary recovery.
    #[cfg(test)]
    pub(crate) fn insert_in_cavity(
        &mut self,
        p: [f64; 3],
        kind: VertexKind,
        cavity: &[TetId],
    ) -> TetResult<Inserted> {
        if self.has_position(p) {
            return Err(TetError::Duplicate);
        }
        if cavity.is_empty() {
            return Err(TetError::Invalid);
        }
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.marks.fill(0);
            self.epoch = 1;
        }
        let epoch = self.epoch;
        for &t in cavity {
            if !self.is_alive(t) {
                return Err(TetError::Invalid);
            }
            self.marks[t as usize] = epoch;
        }
        for &t in cavity {
            for i in 0..4 {
                let face = self.face(t, i);
                let nb = self.face_neighbor(t, i);
                if nb.is_some_and(|nb| self.marks[nb as usize] == epoch) {
                    // interior to the cavity: admissible only as a facet
                    // split (p exactly on the constrained face)
                    if self.face_constrained(t, i) {
                        let fp = self.face_points(face);
                        if orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)? != 0 {
                            for &u in cavity {
                                self.marks[u as usize] = 0;
                            }
                            return Err(TetError::Invalid);
                        }
                    }
                    continue;
                }
                if !self.face_accepted(t, i, p)? {
                    for &u in cavity {
                        self.marks[u as usize] = 0;
                    }
                    return Err(TetError::Invalid);
                }
            }
        }
        self.fan(p, kind, cavity, epoch)
    }

    /// The acceptance rule of the module docs for face `i` of the
    /// cavity tetrahedron `t`. A constrained
    /// face without a neighbour is a domain boundary: the complex never
    /// extends across it.
    fn face_accepted(&self, t: TetId, i: usize, p: [f64; 3]) -> TetResult<bool> {
        let fp = self.face_points(self.face(t, i));
        let nb = self.face_neighbor(t, i);
        let o = orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)?;
        Ok(match o {
            -1 => true,
            1 => nb.is_none() && !self.face_constrained(t, i),
            _ => nb.is_none() && strictly_inside_triangle(fp, p),
        })
    }

    /// Replace the marked cavity by the fan from the new vertex `p`. A
    /// constrained face interior to the cavity (both tetrahedra marked, `p`
    /// exactly on it) is split and its constraint moves to the three
    /// sub-faces; every boundary face keeps its entry, hence its flag.
    fn fan(
        &mut self,
        p: [f64; 3],
        kind: VertexKind,
        cavity: &[TetId],
        epoch: u32,
    ) -> TetResult<Inserted> {
        let mut fan: Vec<[u32; 3]> = Vec::with_capacity(cavity.len() * 2 + 4);
        let mut split_keys: HashSet<[u32; 3]> = HashSet::new();
        let mut split_constrained: Vec<[u32; 3]> = Vec::new();
        for &t in cavity {
            for i in 0..4 {
                let face = self.face(t, i);
                let key = face_key(face);
                let constrained = self.face_constrained(t, i);
                if self
                    .face_neighbor(t, i)
                    .is_some_and(|nb| self.marks[nb as usize] == epoch)
                    && !(constrained && !split_keys.contains(&key))
                {
                    continue;
                }
                let fp = self.face_points(face);
                let o = orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)?;
                if o > 0 {
                    fan.push(face);
                } else if o < 0 {
                    fan.push([face[0], face[2], face[1]]);
                } else if split_keys.insert(key) && constrained {
                    // a split facet hands its constraint to the sub-faces
                    split_constrained.push(face);
                }
            }
        }
        for &t in cavity {
            self.marks[t as usize] = 0;
            self.delete_tet(t);
        }
        let vertex = self.add_vertex(p, kind);
        let mut new_tets = Vec::with_capacity(fan.len());
        for f in fan {
            new_tets.push(self.create_tet([f[0], f[1], f[2], vertex])?);
        }
        for f in split_constrained {
            self.release_face(face_key(f));
            for (x, y) in [(0usize, 1usize), (1, 2), (2, 0)] {
                self.constrain_face(face_key([f[x], f[y], vertex]));
            }
        }
        Ok(Inserted { vertex, new_tets })
    }

    /// Insert `p` on an existing `feature` — an edge (two vertices) or a face
    /// (three) — through a Bowyer–Watson cavity (TetGen's `splitseg` /
    /// `splitsub` insertion): the cavity starts from the tetrahedra around the
    /// feature and grows through unconstrained faces to every tetrahedron
    /// whose circumball contains `p`; it is pruned to the star-shaped part,
    /// then re-triangulated from `p`. A cavity boundary face through the
    /// feature is split by `p` (its constraint moves to the parts); every
    /// other boundary face is fanned. `p` must lie strictly inside the
    /// feature — up to rounding: that the feature is split is prescribed, not
    /// derived from the coordinates. A point of a slanted face is hardly ever
    /// exactly in its plane, and an insertion that asks the predicates leaves
    /// the face whole, with a flat tetrahedron behind it.
    ///
    /// This is the planning half: it leaves the complex untouched, so the
    /// caller can inspect the outcome and drop the plan for free. A plan that
    /// would swallow a constrained face not through the feature is refused.
    pub(crate) fn plan_split(&mut self, feature: &[u32], p: [f64; 3]) -> TetResult<SplitPlan> {
        if self.has_position(p) {
            return Err(TetError::Duplicate);
        }
        let around: Vec<TetId> = match *feature {
            [a, b] => self.edge_ring(a, b).ok_or(TetError::Invalid)?.tets,
            [a, b, c] => {
                let (t0, t1) = self.face_tets(face_key([a, b, c]));
                t0.into_iter().chain(t1).collect()
            }
            _ => return Err(TetError::Invalid),
        };
        let start = *around.first().ok_or(TetError::Invalid)?;
        let through = |face: &[u32; 3]| feature.iter().all(|v| face.contains(v));
        // 1. strict Bowyer–Watson cavity from there, through unconstrained
        //    faces only
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.marks.fill(0);
            self.epoch = 1;
        }
        let epoch = self.epoch;
        let mut cavity: Vec<TetId> = Vec::new();
        let mut queue = VecDeque::new();
        for &t in &around {
            if self.marks[t as usize] != epoch {
                self.marks[t as usize] = epoch;
                queue.push_back(t);
            }
        }
        while let Some(t) = queue.pop_front() {
            cavity.push(t);
            for i in 0..4 {
                if self.face_constrained(t, i) {
                    continue;
                }
                let Some(nb) = self.face_neighbor(t, i) else {
                    continue;
                };
                if self.marks[nb as usize] == epoch {
                    continue;
                }
                if self.in_circumball(nb, p)? {
                    self.marks[nb as usize] = epoch;
                    queue.push_back(nb);
                }
            }
        }
        // 2. prune to the star-shaped part; a face through the feature is
        //    split by `p` and is always accepted
        loop {
            let mut bad: Vec<TetId> = Vec::new();
            for &t in &cavity {
                for i in 0..4 {
                    let face = self.face(t, i);
                    let nb = self.face_neighbor(t, i);
                    if nb.is_some_and(|nb| self.marks[nb as usize] == epoch) {
                        continue; // interior to the cavity
                    }
                    if through(&face) {
                        continue;
                    }
                    if !self.face_accepted(t, i, p)? {
                        bad.push(t);
                        break;
                    }
                }
            }
            if bad.is_empty() {
                break;
            }
            if bad.contains(&start) {
                return Err(TetError::Invalid);
            }
            let pruned: HashSet<TetId> = bad.into_iter().collect();
            cavity.retain(|t| {
                if pruned.contains(t) {
                    self.marks[*t as usize] = 0;
                    false
                } else {
                    true
                }
            });
        }
        // 3. the fan faces and the constrained faces `p` splits
        let mut fan: Vec<[u32; 3]> = Vec::with_capacity(cavity.len() * 2 + 4);
        let mut split_constrained: Vec<[u32; 3]> = Vec::new();
        for &t in &cavity {
            for i in 0..4 {
                let face = self.face(t, i);
                let key = face_key(face);
                if through(&face) {
                    if self.face_constrained(t, i)
                        && !split_constrained.iter().any(|g| face_key(*g) == key)
                    {
                        split_constrained.push(face);
                    }
                    continue; // split by `p`, not fanned
                }
                if self
                    .face_neighbor(t, i)
                    .is_some_and(|nb| self.marks[nb as usize] == epoch)
                {
                    if self.face_constrained(t, i) {
                        return Err(TetError::Invalid);
                    }
                    continue; // interior to the cavity
                }
                let fp = self.face_points(face);
                match orient3d(fp[0], fp[1], fp[2], p).ok_or(TetError::Arithmetic)? {
                    1 => fan.push(face),
                    -1 => fan.push([face[0], face[2], face[1]]),
                    _ => return Err(TetError::Invalid),
                }
            }
        }
        Ok(SplitPlan {
            feature: feature.to_vec(),
            p,
            cavity,
            fan,
            split_constrained,
        })
    }

    /// Carry out a [`TetComplex::plan_split`] plan (nothing may have changed
    /// in between).
    pub(crate) fn commit_split(
        &mut self,
        plan: &SplitPlan,
        kind: VertexKind,
    ) -> TetResult<Inserted> {
        for &t in &plan.cavity {
            self.delete_tet(t);
        }
        let vertex = self.add_vertex(plan.p, kind);
        let mut new_tets = Vec::with_capacity(plan.fan.len());
        for f in &plan.fan {
            new_tets.push(self.create_tet([f[0], f[1], f[2], vertex])?);
        }
        for f in &plan.split_constrained {
            self.release_face(face_key(*f));
            // each part has the new vertex in place of one of the feature's;
            // inside a cavity that extends to both sides a part may be missing
            for &old in &plan.feature {
                let part = face_key(f.map(|v| if v == old { vertex } else { v }));
                if self.has_face(part) {
                    self.constrain_face(part);
                }
            }
        }
        Ok(Inserted { vertex, new_tets })
    }

    // ── flips ──

    /// 2-to-3 flip: the face `i` of `t`, shared with another tetrahedron, is
    /// replaced by the edge between the two apexes. Valid iff the face is
    /// unconstrained, the new edge does not already exist and the two
    /// tetrahedra form a convex bipyramid: each apex strictly on the inner
    /// side of the other's three side faces (so the three new tetrahedra fill
    /// exactly the same solid).
    pub(crate) fn flip23(&mut self, t: TetId, i: usize) -> TetResult<Vec<TetId>> {
        let face = self.face(t, i);
        if self.face_constrained(t, i) {
            return Err(TetError::Invalid);
        }
        let Some(t2) = self.face_neighbor(t, i) else {
            return Err(TetError::Invalid);
        };
        let d = self.tets[t as usize].v[i];
        let e = self.tets[t2 as usize]
            .v
            .into_iter()
            .find(|x| !face.contains(x))
            .ok_or(TetError::Invalid)?;
        if d == e || self.has_edge(d, e) {
            return Err(TetError::Invalid);
        }
        let (pd, pe) = (self.pos(d), self.pos(e));
        // The shared face has its own local index in each tetrahedron: the
        // side faces of `t2` are the ones not opposite `e`.
        for (tet, apex, other) in [(t, d, pe), (t2, e, pd)] {
            for j in 0..4 {
                if self.tets[tet as usize].v[j] == apex {
                    continue; // the shared face
                }
                let s = self.face_points(self.face(tet, j));
                if orient3d(s[0], s[1], s[2], other).ok_or(TetError::Arithmetic)? != -1 {
                    return Err(TetError::Invalid);
                }
            }
        }
        let mut oriented = [[0u32; 4]; 3];
        for (k, quad) in oriented.iter_mut().enumerate() {
            *quad = self.oriented_tet([d, e, face[k], face[(k + 1) % 3]])?;
        }
        self.delete_tet(t);
        self.delete_tet(t2);
        oriented
            .iter()
            .try_fold(Vec::with_capacity(3), |mut out, quad| {
                out.push(self.create_tet(*quad)?);
                Ok(out)
            })
    }

    /// 3-to-2 flip: the closed ring of exactly three tetrahedra around edge
    /// `(a, b)` is replaced by the opposite face. Valid iff the new face
    /// does not already exist and the edge pierces the interior of that
    /// face (its endpoints strictly on opposite sides of its plane), so the
    /// two new tetrahedra fill exactly the same solid. The caller owns the
    /// constraint policy for the edge.
    pub(crate) fn flip32(&mut self, a: u32, b: u32) -> TetResult<Vec<TetId>> {
        let ring = self.edge_ring(a, b).ok_or(TetError::Invalid)?;
        if !ring.closed || ring.tets.len() != 3 {
            return Err(TetError::Invalid);
        }
        let [x, y, z] = [ring.link[0], ring.link[1], ring.link[2]];
        if self.has_face(face_key([x, y, z])) {
            return Err(TetError::Invalid);
        }
        // Ring faces are removed by this flip. A pair of constrained ring
        // faces is a surface patch that undergoes the 2-2 flip implied here
        // (its two other faces take the constraint); any other count is
        // refused.
        let mut constrained: Vec<usize> = Vec::new();
        for (k, &l) in ring.link.iter().enumerate() {
            if self.is_constrained(face_key([a, b, l])) {
                constrained.push(k);
            }
        }
        let handed_over = match constrained.as_slice() {
            [] => None,
            [i, j] => Some((ring.link[*i], ring.link[*j])),
            _ => return Err(TetError::Invalid),
        };
        let (px, py, pz) = (self.pos(x), self.pos(y), self.pos(z));
        let oa = orient3d(px, py, pz, self.pos(a)).ok_or(TetError::Arithmetic)?;
        let ob = orient3d(px, py, pz, self.pos(b)).ok_or(TetError::Arithmetic)?;
        if oa == 0 || ob != -oa {
            return Err(TetError::Invalid);
        }
        let mut oriented = [[0u32; 4]; 2];
        for (k, apex) in [a, b].into_iter().enumerate() {
            oriented[k] = self.oriented_tet([x, y, z, apex])?;
        }
        for t in ring.tets {
            self.delete_tet(t);
        }
        let mut out = Vec::with_capacity(2);
        for quad in oriented {
            out.push(self.create_tet(quad)?);
        }
        // only a flip that happened moves the surface patch
        if let Some((l0, l1)) = handed_over {
            self.release_face(face_key([a, b, l0]));
            self.release_face(face_key([a, b, l1]));
            self.constrain_face(face_key([a, l0, l1]));
            self.constrain_face(face_key([b, l0, l1]));
        }
        Ok(out)
    }

    /// 4-to-4 flip (TetGen's flat case of `flipnm`): the ring of four
    /// tetrahedra around `(a, b)` is replaced by four tetrahedra around the
    /// new edge `[d, e]`, where `d` and `e` are the link vertices next to
    /// the flat ring face `[a, b, c]` (`i` its index in the ring's link).
    /// TetGen performs it as a 2-to-3 flip on the flat face followed by a
    /// 3-to-2 flip that removes the flat tetrahedron; the net effect is the
    /// same, without the intermediate degenerate tetrahedron.
    ///
    /// Valid iff `a, b, d, e` are exactly coplanar, the two other ring
    /// faces are locally convex, `a` and `b` are strictly on opposite sides
    /// of the plane `[d, f, e]` (`f` the remaining link vertex), none of
    /// the four ring faces is constrained and `[d, e]` does not exist.
    pub(crate) fn flip44(&mut self, a: u32, b: u32, i: usize) -> TetResult<Vec<TetId>> {
        let ring = self.edge_ring(a, b).ok_or(TetError::Invalid)?;
        if !ring.closed || ring.tets.len() != 4 {
            return Err(TetError::Invalid);
        }
        let n = 4;
        let i = i % n;
        let (c, d, f, e) = (
            ring.link[i],
            ring.link[(i + 1) % n],
            ring.link[(i + 2) % n],
            ring.link[(i + 3) % n],
        );
        let (pa, pb, pc, pd, pe, pf) = (
            self.pos(a),
            self.pos(b),
            self.pos(c),
            self.pos(d),
            self.pos(e),
            self.pos(f),
        );
        if orient3d(pa, pb, pd, pe).ok_or(TetError::Arithmetic)? != 0 {
            return Err(TetError::Invalid); // not the flat case
        }
        if orient3d(pb, pc, pd, pe) != Some(1) || orient3d(pc, pa, pd, pe) != Some(1) {
            return Err(TetError::Invalid);
        }
        for k in 0..n {
            if self.is_constrained(face_key([a, b, ring.link[k]])) {
                return Err(TetError::Invalid);
            }
        }
        if self.has_edge(d, e) {
            return Err(TetError::Invalid);
        }
        let oa = orient3d(pd, pf, pe, pa).ok_or(TetError::Arithmetic)?;
        let ob = orient3d(pd, pf, pe, pb).ok_or(TetError::Arithmetic)?;
        if oa == 0 || ob != -oa {
            return Err(TetError::Invalid);
        }
        let quads = [
            self.oriented_tet([e, d, b, c])?,
            self.oriented_tet([e, d, c, a])?,
            self.oriented_tet([d, f, e, a])?,
            self.oriented_tet([d, f, e, b])?,
        ];
        for t in ring.tets {
            self.delete_tet(t);
        }
        quads.iter().try_fold(Vec::with_capacity(4), |mut out, q| {
            out.push(self.create_tet(*q)?);
            Ok(out)
        })
    }

    /// The four vertices in a positively oriented order (`Invalid` when
    /// coplanar).
    fn oriented_tet(&self, v: [u32; 4]) -> TetResult<[u32; 4]> {
        let mut v = v;
        let p = [
            self.verts[v[0] as usize].p,
            self.verts[v[1] as usize].p,
            self.verts[v[2] as usize].p,
            self.verts[v[3] as usize].p,
        ];
        match orient3d(p[0], p[1], p[2], p[3]) {
            Some(1) => Ok(v),
            Some(-1) => {
                v.swap(2, 3);
                Ok(v)
            }
            Some(_) => Err(TetError::Invalid),
            None => Err(TetError::Arithmetic),
        }
    }

    // ── relocation ──

    /// Move vertex `v` to `p` when every tetrahedron of its star stays
    /// positively oriented (the star's boundary — hence the domain — does
    /// not change); the caller owns the boundary policy.
    pub(crate) fn move_vertex(&mut self, v: u32, p: [f64; 3]) -> TetResult<()> {
        if self.has_position(p) {
            return Err(TetError::Duplicate);
        }
        let star: Vec<TetId> = self.star(v).collect();
        if star.is_empty() {
            return Err(TetError::Invalid);
        }
        for &t in &star {
            let mut pts = self.points(t);
            for (k, x) in self.tets[t as usize].v.into_iter().enumerate() {
                if x == v {
                    pts[k] = p;
                }
            }
            if orient3d(pts[0], pts[1], pts[2], pts[3]).ok_or(TetError::Arithmetic)? != 1 {
                return Err(TetError::Invalid);
            }
        }
        let old = self.verts[v as usize].p;
        self.positions
            .remove(&[old[0].to_bits(), old[1].to_bits(), old[2].to_bits()]);
        self.verts[v as usize].p = p;
        self.positions
            .insert([p[0].to_bits(), p[1].to_bits(), p[2].to_bits()], v);
        for t in star {
            let q = tet_quality(self.points(t));
            self.tets[t as usize].q = q;
        }
        Ok(())
    }

    // ── consistency ──

    /// Rebuild the index from scratch and compare; check orientations, face
    /// manifoldness, the vertex stars and the Euler characteristic against
    /// the boundary surface(s). Returns the first inconsistency found.
    #[cfg(test)]
    pub(crate) fn verify(&self) -> Result<(), String> {
        let mut rebuilt: FastMap<[u32; 3], (Option<TetId>, Option<TetId>)> = FastMap::default();
        let mut referenced = vec![false; self.verts.len()];
        let mut t_count = 0usize;
        for t in self.alive_tets() {
            t_count += 1;
            let v = self.tets[t as usize].v;
            let p = self.points(t);
            for &x in &v {
                referenced[x as usize] = true;
            }
            if orient3d(p[0], p[1], p[2], p[3]) != Some(1) {
                return Err(format!("tet {t} is not positively oriented"));
            }
            for i in 0..4 {
                let key = face_key(self.face(t, i));
                if let Some(nb) = self.face_neighbor(t, i)
                    && self.face_constrained(nb, self.index_of(nb, t))
                        != self.face_constrained(t, i)
                {
                    return Err(format!("tets {t} and {nb} disagree on face {key:?}"));
                }
                let e = rebuilt.entry(key).or_insert((None, None));
                if e.0.is_none() {
                    e.0 = Some(t);
                } else if e.1.is_none() {
                    e.1 = Some(t);
                } else {
                    return Err(format!("face {key:?} has three tetrahedra"));
                }
            }
        }
        let open = rebuilt.values().filter(|(_, b)| b.is_none()).count();
        if open != self.open.len() {
            return Err(format!(
                "{} open faces indexed, rebuilt {open}",
                self.open.len()
            ));
        }
        for (key, (a, b)) in &rebuilt {
            let (ra, rb) = self.face_tets(*key);
            if (ra, rb) != (*a, *b) && (ra, rb) != (*b, *a) {
                return Err(format!(
                    "face {key:?} indexed as ({ra:?}, {rb:?}), rebuilt ({a:?}, {b:?})"
                ));
            }
        }
        for (v, star) in self.stars.iter().enumerate() {
            for &t in star {
                if self.tets[t as usize].alive && !self.tets[t as usize].v.contains(&(v as u32)) {
                    return Err(format!("vertex {v} star lists tet {t} without it"));
                }
            }
        }
        for t in self.alive_tets() {
            for x in self.tets[t as usize].v {
                if !self.stars[x as usize].contains(&t) {
                    return Err(format!("vertex {x} star misses tet {t}"));
                }
            }
        }
        // Euler characteristic against the boundary surface(s)
        let mut edges: HashSet<[u32; 2]> = HashSet::new();
        for key in rebuilt.keys() {
            for k in 0..3 {
                let (a, b) = (key[k], key[(k + 1) % 3]);
                edges.insert([a.min(b), a.max(b)]);
            }
        }
        let v_count = referenced.iter().filter(|r| **r).count();
        let mut b_v: HashSet<u32> = HashSet::new();
        let mut b_e: HashSet<[u32; 2]> = HashSet::new();
        let mut b_f = 0usize;
        for (key, (x, y)) in &rebuilt {
            if x.is_some() != y.is_some() {
                b_f += 1;
                for k in 0..3 {
                    b_v.insert(key[k]);
                    let (p, q) = (key[k], key[(k + 1) % 3]);
                    b_e.insert([p.min(q), p.max(q)]);
                }
            }
        }
        let chi = v_count as i64 - edges.len() as i64 + rebuilt.len() as i64 - t_count as i64;
        let chi_boundary = b_v.len() as i64 - b_e.len() as i64 + b_f as i64;
        if chi * 2 != chi_boundary {
            return Err(format!(
                "Euler characteristic {chi} does not match the boundary's {chi_boundary}/2"
            ));
        }
        Ok(())
    }

    /// Every referenced vertex strictly outside every circumball (weak
    /// Delaunay) — an O(T * V) check for tests and small meshes.
    #[cfg(test)]
    pub(crate) fn verify_delaunay(&self) -> Result<(), String> {
        let mut referenced = vec![false; self.verts.len()];
        for t in self.alive_tets() {
            for x in self.tets[t as usize].v {
                referenced[x as usize] = true;
            }
        }
        for t in self.alive_tets() {
            let p = self.points(t);
            let v = self.tets[t as usize].v;
            for (vi, vertex) in self.verts.iter().enumerate() {
                if !referenced[vi] || v.contains(&(vi as u32)) {
                    continue;
                }
                if insphere(p[0], p[1], p[2], p[3], vertex.p) == Some(1) {
                    return Err(format!(
                        "vertex {vi} lies strictly inside the circumball of tet {t}"
                    ));
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;

impl TetComplex {
    /// Collapse the vertex `a` onto the existing vertex `b` (the caller has
    /// deleted every tetrahedron containing both). The rest of `a`'s star
    /// is re-pointed at `b`; every tetrahedron must stay positively
    /// oriented, so an invalid collapse leaves the complex untouched.
    pub(crate) fn collapse_onto(&mut self, a: u32, b: u32) -> TetResult<()> {
        let p = self.pos(b);
        let star: Vec<TetId> = self.star(a).collect();
        if star.is_empty() {
            return Err(TetError::Invalid);
        }
        for &t in &star {
            if self.vertices_of(t).contains(&b) {
                return Err(TetError::Invalid);
            }
            let mut pts = self.points(t);
            for (k, x) in self.vertices_of(t).into_iter().enumerate() {
                if x == a {
                    pts[k] = p;
                }
            }
            if orient3d(pts[0], pts[1], pts[2], pts[3]) != Some(1) {
                return Err(TetError::Invalid);
            }
        }
        // the constrained faces do not contain the interior vertex `a`, so
        // re-linking finds them again
        for &t in &star {
            self.unlink(t);
        }
        for &t in &star {
            let v = &mut self.tets[t as usize].v;
            for x in v.iter_mut() {
                if *x == a {
                    *x = b;
                }
            }
            let q = tet_quality(self.points(t));
            self.tets[t as usize].q = q;
        }
        for &t in &star {
            self.link(t);
        }
        let moved: Vec<TetId> = self.stars[a as usize]
            .iter()
            .copied()
            .filter(|&t| self.tets[t as usize].alive)
            .collect();
        for t in moved {
            if !self.stars[b as usize].contains(&t) {
                self.stars[b as usize].push(t);
            }
        }
        self.stars[a as usize].clear();
        Ok(())
    }
}
