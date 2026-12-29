//! Parallel refinement of a tetrahedralization to an element size.
//!
//! The refinement of HXT (Marot, Pellerin and Remacle, 2019) and Gmsh 5: in
//! every round each tetrahedron that is too large proposes its circumcentre,
//! and the points that keep their distance from the vertices are inserted at
//! once. Those codes give each thread a part of space, so the mesh depends on
//! the number of threads. Here the candidates of a round compete instead:
//!
//! 1. all cavities are computed on the mesh as the round found it;
//! 2. every candidate writes its rank on the tetrahedra of its cavity, where
//!    the lowest rank stays;
//! 3. the candidates that own their whole cavity, and see no better rank
//!    across its faces, are inserted together. Their cavities share no
//!    face, so the result is the one of inserting them in any order.
//!
//! The mesh is therefore the same for every number of threads. Many points that
//! are known beforehand are cheaper to insert in blocks, see
//! [`SizedMesh::insert_blocks`].

use std::cell::Cell;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering::Relaxed};

use rayon::iter::Either;
use rayon::prelude::*;

use super::curve::Curve;
use crate::intersect;
use crate::mesh_optimize::signed_volume_tet;
use crate::predicates::{insphere, orient3d};
use crate::tet_complex::{FastMap, FastSet, TetComplex, VertexKind, circumcenter};
use crate::vec3::{cross, dist, dot, norm, sub};

const NONE: u32 = u32::MAX;
/// How fast the element size may grow with the distance from the boundary.
const GROWTH: f64 = 0.5;
/// Largest ratio of circumradius to shortest edge that is left alone.
const MAX_RATIO: f64 = 1.1;
/// Steps of a walk before the candidate is given up.
const MAX_WALK: usize = 512;
/// Tetrahedra looked at to start a walk from.
const SAMPLE: usize = 1000;
/// Side of the cells that keep one candidate, in radii of its ball.
const CELL: f64 = 2.0;
/// Candidates per unit of parallel work.
const CHUNK: usize = 128;
/// Points per block of [`SizedMesh::insert_blocks`].
const BLOCK: usize = 8192;
/// Rounds of blocks before the rest is inserted on one thread.
const MAX_ROUNDS: u32 = 5;
/// The block of a vertex that belongs to all.
const EVERY: u32 = u32::MAX;
/// Corners of the tetrahedron that [`SizedMesh::delaunay`] starts with.
const OUTER: usize = 4;
/// Slots reserved for each point; it adds six to seven tetrahedra.
const SLOTS: usize = 8;

/// A tetrahedron. The fields are atomic only to let threads write to
/// different tetrahedra of one array; no ordering is needed.
struct Tet {
    /// Positively oriented; `v[0] == NONE` marks an unused slot.
    v: [AtomicU32; 4],
    /// `4 * t + i`: across the face opposite vertex `k` lies tetrahedron `t`,
    /// whose vertex `i` is opposite the same face. [`NONE`] on the boundary.
    adjacent: [AtomicU32; 4],
}

impl Tet {
    fn new(v: [u32; 4], adjacent: [u32; 4]) -> Self {
        Self {
            v: v.map(AtomicU32::new),
            adjacent: adjacent.map(AtomicU32::new),
        }
    }

    fn set(&self, v: [u32; 4], adjacent: [u32; 4]) {
        for k in 0..4 {
            self.v[k].store(v[k], Relaxed);
            self.adjacent[k].store(adjacent[k], Relaxed);
        }
    }

    #[inline]
    fn vertices(&self) -> [u32; 4] {
        let [a, b, c, d] = &self.v;
        [
            a.load(Relaxed),
            b.load(Relaxed),
            c.load(Relaxed),
            d.load(Relaxed),
        ]
    }

    #[inline]
    fn adjacent(&self, k: usize) -> u32 {
        self.adjacent[k].load(Relaxed)
    }
}

/// The face opposite vertex `i`, outward oriented (as in `TetComplex::face`).
#[inline]
fn face([a, b, c, d]: [u32; 4], i: usize) -> [u32; 3] {
    match i {
        0 => [b, c, d],
        1 => [c, a, d],
        2 => [d, a, b],
        _ => [a, c, b],
    }
}

/// A point proposed for a tetrahedron that is too large.
#[derive(Clone, Copy)]
struct Candidate {
    tet: u32,
    p: [f64; 3],
    /// Distance to the vertices of `tet`.
    radius: f64,
    /// The distance to keep from every vertex; `None` for the element size.
    clearance: Option<f64>,
}

/// Why a point is not inserted.
enum Refusal {
    /// It is too close to something.
    Dropped,
    /// It would change tetrahedra of another block.
    Conflict,
}

/// An insertion that is valid on the mesh of this round.
struct Plan {
    candidate: Candidate,
    rank: u32,
    size: f64,
    /// Ends of its entries in [`Batch::cavity`] and [`Batch::faces`].
    cavity_end: usize,
    faces_end: usize,
}

/// The plans of one chunk of candidates.
#[derive(Default)]
struct Batch {
    plans: Vec<Plan>,
    cavity: Vec<u32>,
    /// The faces around the cavities, seen from outside, each with what
    /// lies across it.
    faces: Vec<([u32; 3], u32)>,
    /// The cavity being computed.
    marks: Marks,
}

/// A set of tetrahedra with room for the usual cavity in a small table.
struct Marks {
    /// Open addressing; [`NONE`] is a free entry.
    table: [u32; Self::SIZE],
    len: usize,
    /// All members, once there are too many for the table.
    large: FastSet<u32>,
}

impl Marks {
    const SIZE: usize = 256;

    fn clear(&mut self) {
        self.table.fill(NONE);
        self.len = 0;
        self.large.clear();
    }

    /// The entry that holds `t`, or where it belongs.
    #[inline]
    fn entry(&self, t: u32) -> usize {
        let mut i = (t.wrapping_mul(0x9e37_79b1) >> 24) as usize;
        while self.table[i] != t && self.table[i] != NONE {
            i = (i + 1) % Self::SIZE;
        }
        i
    }

    fn insert(&mut self, t: u32) {
        self.len += 1;
        if self.len <= Self::SIZE / 2 {
            self.table[self.entry(t)] = t;
            return;
        }
        if self.large.is_empty() {
            let members = self.table.iter().copied();
            self.large.extend(members.filter(|&t| t != NONE));
        }
        self.large.insert(t);
    }

    #[inline]
    fn contains(&self, t: u32) -> bool {
        if self.len <= Self::SIZE / 2 {
            self.table[self.entry(t)] == t
        } else {
            self.large.contains(&t)
        }
    }
}

impl Default for Marks {
    fn default() -> Self {
        Self {
            table: [NONE; Self::SIZE],
            len: 0,
            large: FastSet::default(),
        }
    }
}

impl Batch {
    /// Add a tetrahedron to the current cavity.
    fn push(&mut self, t: u32) {
        self.cavity.push(t);
        self.marks.insert(t);
    }

    /// Remove `hidden` from the current cavity, which begins at `start`.
    fn remove(&mut self, start: usize, hidden: &[u32]) {
        let mut kept = start;
        for i in start..self.cavity.len() {
            if !hidden.contains(&self.cavity[i]) {
                self.cavity[kept] = self.cavity[i];
                kept += 1;
            }
        }
        self.cavity.truncate(kept);
        self.marks.clear();
        for &t in &self.cavity[start..] {
            self.marks.insert(t);
        }
    }

    /// Each plan with its cavity and faces.
    fn iter(&self) -> impl Iterator<Item = Sited<'_>> {
        let mut start = (0, 0);
        self.plans.iter().map(move |plan| {
            let (c, f) = start;
            start = (plan.cavity_end, plan.faces_end);
            Sited {
                plan,
                cavity: &self.cavity[c..plan.cavity_end],
                faces: &self.faces[f..plan.faces_end],
            }
        })
    }
}

/// A plan with its cavity and the faces around it.
#[derive(Clone, Copy)]
struct Sited<'a> {
    plan: &'a Plan,
    cavity: &'a [u32],
    faces: &'a [([u32; 3], u32)],
}

impl Sited<'_> {
    /// The tetrahedra across the faces.
    fn across(&self) -> impl Iterator<Item = u32> + '_ {
        let inner = self.faces.iter().filter(|f| f.1 != NONE);
        inner.map(|f| f.1 / 4)
    }
}

/// Select candidates that are not on top of each other, with their ranks;
/// also returns the tetrahedra of the others. Of the candidates in a cell of
/// about the size of their balls, the best is kept.
fn spread(candidates: &[Candidate]) -> (Vec<(u32, Candidate)>, Vec<u32>) {
    // Cells that share an entry only lose a candidate for this round.
    let entries = (4 * candidates.len()).next_power_of_two();
    let table: Vec<AtomicU32> = (0..entries).map(|_| AtomicU32::new(NONE)).collect();
    let entry = |c: &Candidate| {
        let side = (CELL * c.radius).log2().ceil().exp2();
        let [x, y, z] = c.p.map(|x| (x / side).floor() as i64 as u64);
        let hash = [x, y, z, side.to_bits()].iter().fold(0u64, |h, &k| {
            (h.rotate_left(5) ^ k).wrapping_mul(0x517c_c1b7_2722_0a95)
        });
        &table[(hash >> 32) as usize & (entries - 1)]
    };
    candidates
        .par_iter()
        .with_min_len(CHUNK)
        .enumerate()
        .for_each(|(i, c)| {
            entry(c).fetch_min(rank(i), Relaxed);
        });
    candidates
        .par_iter()
        .with_min_len(CHUNK)
        .enumerate()
        .partition_map(|(i, &c)| match rank(i) {
            r if entry(&c).load(Relaxed) == r => Either::Left((r, c)),
            _ => Either::Right(c.tet),
        })
}

/// The mesh under refinement.
pub(crate) struct SizedMesh {
    pub points: Vec<[f64; 3]>,
    /// The element size at each vertex, as bits.
    sizes: Vec<AtomicU64>,
    tets: Vec<Tet>,
    /// The best rank that wants each tetrahedron in this round.
    claims: Vec<AtomicU32>,
}

/// A distinct pseudo-random rank for every index.
#[inline]
fn rank(i: usize) -> u32 {
    // an odd factor permutes the 32-bit integers; 0 and NONE belong to no
    // index in reach
    (i as u32 + 1).wrapping_mul(0x9e37_79b1)
}

impl SizedMesh {
    /// Take over the live tetrahedra of `cx`, whose open faces are the domain
    /// boundary. A boundary vertex gets the mean length of its boundary
    /// edges as its size.
    pub(crate) fn new(cx: &TetComplex) -> Self {
        let live: Vec<u32> = cx.alive_tets().collect();
        let mut index = vec![NONE; cx.next_tet() as usize];
        for (i, &t) in live.iter().enumerate() {
            index[t as usize] = i as u32;
        }
        let tets: Vec<Tet> = live
            .par_iter()
            .map(|&t| {
                let adjacent = [0, 1, 2, 3].map(|i| match cx.face_neighbor(t, i) {
                    Some(nb) => {
                        let back = (0..4).find(|&j| cx.face_neighbor(nb, j) == Some(t));
                        4 * index[nb as usize] + back.expect("adjacency is mutual") as u32
                    }
                    None => NONE,
                });
                Tet::new(cx.vertices_of(t), adjacent)
            })
            .collect();
        let points: Vec<[f64; 3]> = cx.verts.iter().map(|v| v.p).collect();
        let mut sum = vec![(0.0, 0u32); points.len()];
        for t in &tets {
            for i in (0..4).filter(|&i| t.adjacent(i) == NONE) {
                let f = face(t.vertices(), i);
                for k in 0..3 {
                    let (a, b) = (f[k] as usize, f[(k + 1) % 3] as usize);
                    let d = dist(points[a], points[b]);
                    for v in [a, b] {
                        sum[v].0 += d;
                        sum[v].1 += 1;
                    }
                }
            }
        }
        let sizes = sum
            .into_iter()
            .map(|(d, n)| {
                let size = if n > 0 {
                    d / f64::from(n)
                } else {
                    f64::INFINITY
                };
                AtomicU64::new(size.to_bits())
            })
            .collect();
        let claims = (0..tets.len()).map(|_| AtomicU32::new(NONE)).collect();
        Self {
            points,
            sizes,
            tets,
            claims,
        }
    }

    /// The Delaunay tetrahedralization of `points`, whose first four are the
    /// corners of a tetrahedron around the others. They are inserted pass by
    /// pass, see [`super::passes`].
    pub(crate) fn delaunay(points: Vec<[f64; 3]>) -> Self {
        let sizes = points.iter().map(|_| AtomicU64::new(0)).collect();
        let mut out = Self {
            points,
            sizes,
            tets: vec![Tet::new([0, 1, 2, 3], [NONE; 4])],
            claims: vec![AtomicU32::new(NONE)],
        };
        for pass in super::passes(out.points.len() - OUTER) {
            // (the size 0 asks for no distance between the points)
            out.insert_vertices(OUTER + pass.start..OUTER + pass.end, 0.0, OUTER);
        }
        out
    }

    /// The mesh as a complex; `kinds` has the kind of each vertex.
    pub(crate) fn to_complex(&self, kinds: impl Fn(usize) -> VertexKind) -> TetComplex {
        let live: Vec<u32> = (0..self.tets.len() as u32)
            .filter(|&t| self.is_live(t))
            .collect();
        let mut index = vec![NONE; self.tets.len()];
        for (i, &t) in live.iter().enumerate() {
            index[t as usize] = i as u32;
        }
        let tets = live.iter().map(|&t| {
            let tet = &self.tets[t as usize];
            let adjacent = [0, 1, 2, 3].map(|i| match tet.adjacent(i) {
                NONE => None,
                across => Some(index[(across / 4) as usize]),
            });
            (tet.vertices(), adjacent)
        });
        let vertices = self.points.iter().enumerate().map(|(i, &p)| (p, kinds(i)));
        TetComplex::from_parts(vertices, tets)
    }

    /// The tetrahedra, as indices into [`Self::points`].
    pub(crate) fn tets(&self) -> impl ParallelIterator<Item = [u32; 4]> + '_ {
        (self.tets.par_iter().map(Tet::vertices)).filter(|v| v[0] != NONE)
    }

    /// The volume of the domain.
    pub(crate) fn volume(&self) -> f64 {
        let volume = |tet: &Tet| match tet.vertices() {
            [NONE, ..] => 0.0,
            v => {
                let [a, b, c, d] = self.corners(v);
                signed_volume_tet(a, b, c, d).abs()
            }
        };
        // fixed parts, for a sum that does not depend on the threads
        let parts = self.tets.par_chunks(1 << 14);
        let sums: Vec<f64> = parts.map(|part| part.iter().map(volume).sum()).collect();
        sums.into_iter().sum()
    }

    /// Whether the slot is in use.
    fn is_live(&self, t: u32) -> bool {
        self.tets[t as usize].v[0].load(Relaxed) != NONE
    }

    #[inline]
    fn size(&self, x: u32) -> f64 {
        f64::from_bits(self.sizes[x as usize].load(Relaxed))
    }

    #[inline]
    fn corners(&self, [a, b, c, d]: [u32; 4]) -> [[f64; 3]; 4] {
        // (`map` is not always inlined)
        let at = |x: u32| self.points[x as usize];
        [at(a), at(b), at(c), at(d)]
    }

    /// Fill the interior with the points of a lattice for the size `h`, where
    /// the boundary leaves room for them.
    pub(crate) fn seed(&mut self, h: f64) {
        let triangles: Vec<[[f64; 3]; 3]> = self
            .tets
            .iter()
            .flat_map(|t| {
                let open = (0..4).filter(|&i| t.adjacent(i) == NONE);
                open.map(|i| face(t.vertices(), i).map(|x| self.points[x as usize]))
            })
            .collect();
        let corners = triangles.iter().flatten();
        let lo = corners.fold([f64::INFINITY; 3], |lo, p| {
            [0, 1, 2].map(|k| lo[k].min(p[k]))
        });
        let steps = super::lattice::interior_points(&triangles, lo, h);
        let count: usize = steps.iter().map(Vec::len).sum();
        self.tets.reserve(2 * SLOTS * count);
        self.claims.reserve(2 * SLOTS * count);
        for step in steps {
            self.insert_blocks(step, h);
        }
    }

    /// Insert points; one too close to a vertex or the boundary is dropped.
    fn insert_blocks(&mut self, mut points: Vec<[f64; 3]>, h: f64) {
        // close points are used together: keep them together in memory
        let curve = Curve::new(&self.points, [0.0; 3]);
        points.par_sort_by_cached_key(|p| curve.position(*p));
        let first = self.points.len();
        self.points.extend(&points);
        let unknown = || AtomicU64::new(f64::INFINITY.to_bits());
        self.sizes.resize_with(self.points.len(), unknown);
        self.insert_vertices(first..self.points.len(), h, 0);
    }

    /// Insert `vertices` in blocks of neighbours, each on one thread.
    ///
    /// This is the scheme of HXT and Gmsh 5: a block is a piece of a
    /// space-filling curve, and may change only tetrahedra whose vertices all
    /// lie on its piece. No tetrahedron belongs to two blocks, and neither does
    /// one across a face of a cavity. Points that need more wait for the
    /// next round, on a shifted curve. In those codes there are as many blocks
    /// as threads, which take new slots from a common store; here the points
    /// determine the blocks, and each has its own slots, so that the mesh does
    /// not depend on the threads.
    ///
    /// The first `outer` vertices, the corners of a tetrahedron around the
    /// others, belong to every block: they are far away, but the hull is full of
    /// tetrahedra that have them. A face between two tetrahedra has another
    /// vertex, so these still do not belong to different blocks.
    fn insert_vertices(&mut self, vertices: std::ops::Range<usize>, h: f64, outer: usize) {
        let first = vertices.start;
        let mut open: Vec<u32> = (0..vertices.len() as u32).collect();
        for round in 0.. {
            if open.is_empty() {
                break;
            }
            // (fewer points get larger blocks, with less in their way)
            let blocks = if round < MAX_ROUNDS {
                (open.len() / BLOCK).max(1)
            } else {
                1
            };
            let shift = [0.0, 0.37, 0.71].map(|s| {
                // the vertices of [`Self::delaunay`] come in the order of this curve
                let s = if outer > 0 { 0.0 } else { s };
                (s + 0.29 * f64::from(round)).fract()
            });
            let curve = Curve::new(&self.points[outer..], shift);
            let place = |p: &[f64; 3]| curve.position(*p);
            let points = &self.points[..vertices.end];
            let mut order: Vec<(u64, u32)> = (open.par_iter())
                .map(|&i| (place(&points[first + i as usize]), i))
                .collect();
            order.par_sort_unstable();
            let cut = |b: usize| b * order.len() / blocks;
            let begins: Vec<u64> = (1..blocks).map(|b| order[cut(b)].0).collect();
            let block_of: Vec<u32> = if blocks == 1 {
                Vec::new()
            } else {
                (points.par_iter().enumerate())
                    .map(|(v, p)| {
                        if v < outer {
                            return EVERY;
                        }
                        let place = place(p);
                        begins.partition_point(|&b| b <= place) as u32
                    })
                    .collect()
            };
            let hosts = self.first_tets(&block_of, blocks);
            // the open points of each block, and its slots
            let mut end = self.tets.len();
            let work: Vec<(Vec<u32>, std::ops::Range<u32>)> = (0..blocks)
                .map(|b| {
                    let part = &order[cut(b)..cut(b + 1)];
                    let part: Vec<u32> = part.iter().map(|o| o.1).collect();
                    let begin = end;
                    end += SLOTS * part.len() + BLOCK / 4;
                    (part, begin as u32..end as u32)
                })
                .collect();
            self.grow(end);
            let this = &*self;
            let left: Vec<Vec<u32>> = work
                .into_par_iter()
                .zip(hosts)
                .enumerate()
                .map(|(b, ((part, slots), host))| {
                    let block = (blocks > 1).then_some((block_of.as_slice(), b as u32));
                    this.insert_block(&part, first as u32, slots, host, h, block)
                })
                .collect();
            let left = left.concat();
            if blocks == 1 && left.len() == open.len() {
                break;
            }
            open = left;
        }
    }

    /// Make room for tetrahedra up to `end`.
    fn grow(&mut self, end: usize) {
        let new = (0..end.saturating_sub(self.tets.len())).into_par_iter();
        let claims = new.clone().map(|_| AtomicU32::new(NONE));
        self.claims.par_extend(claims);
        let tets = new.map(|_| Tet::new([NONE; 4], [NONE; 4]));
        self.tets.par_extend(tets);
    }

    /// The first tetrahedron inside each block, or [`NONE`].
    fn first_tets(&self, block_of: &[u32], blocks: usize) -> Vec<u32> {
        if blocks == 1 {
            let mut all = 0..self.tets.len() as u32;
            return vec![all.find(|&t| self.is_live(t)).unwrap_or(NONE)];
        }
        let first: Vec<AtomicU32> = (0..blocks).map(|_| AtomicU32::new(NONE)).collect();
        self.tets.par_iter().enumerate().for_each(|(t, tet)| {
            let v = tet.vertices();
            if v[0] != NONE {
                // ([`EVERY`] is the largest)
                let of = v.map(|x| block_of[x as usize]);
                let b = of.into_iter().fold(EVERY, u32::min);
                if of.iter().all(|&x| x == b || x == EVERY)
                    && first[b as usize].load(Relaxed) > t as u32
                {
                    first[b as usize].fetch_min(t as u32, Relaxed);
                }
            }
        });
        first.into_iter().map(AtomicU32::into_inner).collect()
    }

    /// Insert the vertices `first + i` for the `i` in `part`, changing
    /// only tetrahedra with all vertices in `block` (the block of every vertex,
    /// and this one), or any when there is no other block. Returns the `i`
    /// that are left for another round.
    fn insert_block(
        &self,
        part: &[u32],
        first: u32,
        mut slots: std::ops::Range<u32>,
        mut host: u32,
        h: f64,
        block: Option<(&[u32], u32)>,
    ) -> Vec<u32> {
        let inside =
            |v: u32| block.is_none_or(|(of, b)| of[v as usize] == b || of[v as usize] == EVERY);
        if host == NONE {
            return part.to_vec();
        }
        let mut left = Vec::new();
        let mut free: Vec<u32> = Vec::new();
        let mut batch = Batch::default();
        let mut edges = EdgeTable::default();
        for (k, &i) in part.iter().enumerate() {
            let candidate = Candidate {
                tet: NONE,
                p: self.points[(first + i) as usize],
                radius: 0.0,
                clearance: None,
            };
            match self.locate(host, candidate.p, inside) {
                Ok(t) => host = t,
                // The boundary may be in the way of the walk. (With other blocks
                // at work it is not safe to look elsewhere.)
                Err(_) if block.is_none() => match self.host(candidate, NONE) {
                    Some(t) => host = t,
                    None => {
                        left.push(i);
                        continue;
                    }
                },
                Err(_) => {
                    left.push(i);
                    continue;
                }
            }
            batch.cavity.clear();
            batch.faces.clear();
            match self.cavity(host, &candidate, h, &mut batch, inside) {
                Ok(size) => {
                    let missing = batch.faces.len().saturating_sub(batch.cavity.len());
                    while free.len() < missing {
                        match slots.next() {
                            Some(t) => free.push(t),
                            None => {
                                left.extend(&part[k..]);
                                return left;
                            }
                        }
                    }
                    let kept = free.len() - missing;
                    self.sizes[(first + i) as usize].store(size.to_bits(), Relaxed);
                    fill(
                        &self.tets,
                        &batch.cavity,
                        &batch.faces,
                        |k| free[kept + k],
                        first + i,
                        &mut edges,
                    );
                    free.truncate(kept);
                    host = batch.cavity[0];
                    free.extend(batch.cavity.iter().skip(batch.faces.len()));
                }
                Err(Refusal::Dropped) => {}
                Err(Refusal::Conflict) => left.push(i),
            }
        }
        left
    }

    /// Insert points until no tetrahedron has room for another vertex at the
    /// size `h`, or the smaller one that the boundary asks for.
    pub(crate) fn refine(&mut self, h: f64) {
        let mut active: Vec<u32> = (0..self.tets.len() as u32).collect();
        active.retain(|&t| self.is_live(t));
        while !active.is_empty() {
            let candidates: Vec<Candidate> = active
                .par_iter()
                .with_min_len(CHUNK)
                .filter_map(|&t| self.propose(t, h))
                .collect();
            let (first, mut waiting) = spread(&candidates);
            let batches = self.plan(&first, h);
            let mut lost = Vec::new();
            active = self.insert(&batches, &mut lost);
            active.append(&mut waiting);
            active.extend(lost.iter().map(|c| c.tet));
            active.par_sort_unstable();
            active.dedup();
            active.retain(|&t| self.is_live(t));
        }
    }

    /// The circumcentre of a tetrahedron that is too large, or too large for
    /// its shortest edge.
    fn propose(&self, tet: u32, h: f64) -> Option<Candidate> {
        let v = self.tets[tet as usize].vertices();
        let [a, b, c, d] = self.corners(v);
        let p = circumcenter(a, b, c, d)?;
        let radius = dist(p, a);
        let size = |x: u32| self.size(x) + GROWTH * radius;
        let near = v.iter().fold(h, |s, &x| s.min(size(x)));
        let shortest = || {
            let edges = [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)];
            edges.iter().fold(radius, |l, &(p, q)| l.min(dist(p, q)))
        };
        let clearance = if radius >= near {
            None
        } else {
            Some(MAX_RATIO * shortest()).filter(|&c| radius > c)?.into()
        };
        Some(Candidate {
            tet,
            p,
            radius,
            clearance,
        })
    }

    /// Walk from `t` to the tetrahedron containing `p`, through tetrahedra with
    /// all vertices `inside`.
    fn locate(
        &self,
        mut t: u32,
        p: [f64; 3],
        inside: impl Fn(u32) -> bool,
    ) -> Result<u32, Refusal> {
        let mut from = NONE;
        'walk: for _ in 0..MAX_WALK {
            let tet = &self.tets[t as usize];
            let v = tet.vertices();
            if v[0] == NONE {
                return Err(Refusal::Dropped);
            }
            let mut blocked = None;
            for i in 0..4 {
                let across = tet.adjacent(i);
                if across != NONE && across / 4 == from {
                    continue;
                }
                let [a, b, c] = face(v, i);
                let [a, b, c, _] = self.corners([a, b, c, a]);
                if orient3d(a, b, c, p).ok_or(Refusal::Dropped)? <= 0 {
                    continue;
                }
                if across == NONE {
                    blocked = Some(Refusal::Dropped);
                } else if !inside(self.opposite(across)) {
                    blocked = Some(Refusal::Conflict);
                } else {
                    from = t;
                    t = across / 4;
                    continue 'walk;
                }
            }
            return blocked.map_or(Ok(t), Err);
        }
        Err(Refusal::Dropped)
    }

    /// The vertex opposite the face that is `across` a face.
    #[inline]
    fn opposite(&self, across: u32) -> u32 {
        self.tets[(across / 4) as usize].v[(across % 4) as usize].load(Relaxed)
    }

    /// Plan the insertion of each candidate; those that come too close to a
    /// vertex or the boundary are dropped.
    fn plan(&self, candidates: &[(u32, Candidate)], h: f64) -> Vec<Batch> {
        let plan_chunk = |chunk: &[(u32, Candidate)]| {
            let mut batch = Batch::default();
            // successive candidates without a tetrahedron are close together
            let mut last = NONE;
            for &(rank, mut candidate) in chunk {
                let Some(host) = self.host(candidate, last) else {
                    continue;
                };
                last = host;
                if candidate.tet == NONE {
                    candidate.tet = host;
                }
                let (cavity_start, faces_start) = (batch.cavity.len(), batch.faces.len());
                match self.cavity(host, &candidate, h, &mut batch, |_| true) {
                    Ok(size) => batch.plans.push(Plan {
                        candidate,
                        rank,
                        size,
                        cavity_end: batch.cavity.len(),
                        faces_end: batch.faces.len(),
                    }),
                    Err(_) => {
                        batch.cavity.truncate(cavity_start);
                        batch.faces.truncate(faces_start);
                    }
                }
            }
            batch
        };
        candidates.par_chunks(CHUNK).map(plan_chunk).collect()
    }

    /// The tetrahedron that contains the candidate, from the one it is for or
    /// was in before, else from `hint`, else from the closest of a sample.
    fn host(&self, Candidate { tet, p, .. }: Candidate, hint: u32) -> Option<u32> {
        if tet != NONE {
            return self.locate(tet, p, |_| true).ok();
        }
        if hint != NONE
            && let Ok(host) = self.locate(hint, p, |_| true)
        {
            return Some(host);
        }
        let stride = (self.tets.len() / SAMPLE).max(1);
        let distance = |t: u32| {
            let v = self.tets[t as usize].v[0].load(Relaxed);
            let q = self.points.get(v as usize);
            q.map_or(f64::INFINITY, |&q| dist(p, q))
        };
        let mut sample: Vec<(f64, u32)> = (0..self.tets.len() as u32)
            .step_by(stride)
            .map(|t| (distance(t), t))
            .collect();
        sample.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        sample
            .iter()
            .take(4)
            .find_map(|&(_, t)| self.locate(t, p, |_| true).ok())
    }

    /// Append the Bowyer–Watson cavity of a candidate, which `host` contains,
    /// and its faces to `batch`. Returns the element size there. The
    /// vertices of the cavity must be `inside`; those of `host` are.
    fn cavity(
        &self,
        host: u32,
        candidate: &Candidate,
        h: f64,
        batch: &mut Batch,
        inside: impl Fn(u32) -> bool,
    ) -> Result<f64, Refusal> {
        let p = candidate.p;
        let start = batch.cavity.len();
        batch.marks.clear();
        batch.push(host);
        let size = Cell::new(h);
        // whether the vertex `x` leaves room; notes its element size
        let has_room = |x: u32| {
            let (d, s) = (dist(p, self.points[x as usize]), self.size(x));
            let near = size.get().min(s + GROWTH * d);
            size.set(near);
            d >= candidate.clearance.unwrap_or(0.5 * (near + s.min(near)))
        };
        if !self.tets[host as usize]
            .vertices()
            .into_iter()
            .all(&has_room)
        {
            return Err(Refusal::Dropped);
        }
        let faces_start = batch.faces.len();
        let mut next = start;
        while next < batch.cavity.len() {
            let tet = &self.tets[batch.cavity[next] as usize];
            next += 1;
            for i in 0..4 {
                let across = tet.adjacent(i);
                if across == NONE {
                    batch.faces.push((face(tet.vertices(), i), across));
                    continue;
                }
                if batch.marks.contains(across / 4) {
                    continue;
                }
                let v = self.tets[(across / 4) as usize].vertices();
                let [a, b, c, d] = self.corners(v);
                if insphere(a, b, c, d, p).ok_or(Refusal::Dropped)? > 0 {
                    // the other vertices are those of the face
                    let x = v[(across % 4) as usize];
                    if !inside(x) {
                        return Err(Refusal::Conflict);
                    }
                    if !has_room(x) {
                        return Err(Refusal::Dropped);
                    }
                    batch.push(across / 4);
                } else {
                    batch.faces.push((face(tet.vertices(), i), across));
                }
            }
        }
        let sees = |f: [u32; 3]| {
            let [a, b, c, _] = self.corners([f[0], f[1], f[2], f[0]]);
            orient3d(a, b, c, p)
                .map(|side| side < 0)
                .ok_or(Refusal::Dropped)
        };
        let blocks = |&(f, across): &([u32; 3], u32), size: f64| {
            across == NONE && encroaches(p, f.map(|x| self.points[x as usize]), size)
        };
        let mut all_seen = true;
        for face in &batch.faces[faces_start..] {
            if !sees(face.0)? {
                all_seen = false;
                break;
            }
            if blocks(face, size.get()) {
                return Err(Refusal::Dropped);
            }
        }
        if all_seen {
            return Ok(size.get());
        }
        // Tetrahedra that are not Delaunay, which the recovery of the boundary
        // leaves, can hide a part of the cavity. They join it, or they would stay
        // and make long ones around `p`.
        let mut next = start;
        while next < batch.cavity.len() {
            let tet = &self.tets[batch.cavity[next] as usize];
            next += 1;
            let v = tet.vertices();
            for i in 0..4 {
                let across = tet.adjacent(i);
                if across == NONE || batch.marks.contains(across / 4) || sees(face(v, i))? {
                    continue;
                }
                let x = self.opposite(across);
                if !inside(x) {
                    return Err(Refusal::Conflict);
                }
                if !has_room(x) {
                    return Err(Refusal::Dropped);
                }
                batch.push(across / 4);
            }
        }
        // Drop the tetrahedra behind a face that `p` does not see.
        loop {
            batch.faces.truncate(faces_start);
            let mut hidden = Vec::new();
            for k in start..batch.cavity.len() {
                let t = batch.cavity[k];
                let tet = &self.tets[t as usize];
                let v = tet.vertices();
                for i in 0..4 {
                    let across = tet.adjacent(i);
                    if across != NONE && batch.marks.contains(across / 4) {
                        continue;
                    }
                    let face = (face(v, i), across);
                    if !sees(face.0)? {
                        hidden.push(t);
                        break;
                    }
                    if blocks(&face, size.get()) {
                        return Err(Refusal::Dropped);
                    }
                    batch.faces.push(face);
                }
            }
            if hidden.is_empty() {
                return Ok(size.get());
            }
            if hidden.contains(&host) {
                return Err(Refusal::Dropped);
            }
            batch.remove(start, &hidden);
        }
    }

    /// Insert as many plans as possible: those whose cavities touch no other,
    /// or only others of a higher rank. The candidates of the rest join
    /// `lost`; returns the new tetrahedra.
    fn insert(&mut self, batches: &[Batch], lost: &mut Vec<Candidate>) -> Vec<u32> {
        // the claim on the tetrahedra of a winner; no index in reach has it
        const TAKEN: u32 = 0;
        let mut open: Vec<Sited> = batches.par_iter().flat_map_iter(Batch::iter).collect();
        let mut winners: Vec<Sited> = Vec::new();
        let claim = |t: u32| self.claims[t as usize].load(Relaxed);
        while !open.is_empty() {
            open.par_iter().with_min_len(CHUNK).for_each(|s| {
                for &t in s.cavity {
                    self.claims[t as usize].fetch_min(s.plan.rank, Relaxed);
                }
            });
            let (won, others): (Vec<Sited>, Vec<Sited>) =
                open.par_iter().with_min_len(CHUNK).partition(|s| {
                    s.cavity.iter().all(|&t| claim(t) == s.plan.rank)
                        && s.across().all(|t| claim(t) > s.plan.rank)
                });
            others.par_iter().with_min_len(CHUNK).for_each(|s| {
                for &t in s.cavity {
                    self.claims[t as usize].store(NONE, Relaxed);
                }
            });
            won.par_iter().with_min_len(CHUNK).for_each(|s| {
                for &t in s.cavity {
                    self.claims[t as usize].store(TAKEN, Relaxed);
                }
            });
            // the plans next to a winner are void, the others compete again
            let (void, rest): (Vec<Sited>, Vec<Sited>) =
                others.par_iter().with_min_len(CHUNK).partition(|s| {
                    let mut near = s.cavity.iter().copied().chain(s.across());
                    near.any(|t| claim(t) == TAKEN)
                });
            lost.extend(void.iter().map(|s| s.plan.candidate));
            winners.extend(won);
            open = rest;
        }
        winners.par_iter().with_min_len(CHUNK).for_each(|s| {
            for &t in s.cavity {
                self.claims[t as usize].store(NONE, Relaxed);
            }
        });

        // where the tetrahedra go that do not fit in the slots of the cavity
        let mut end = self.tets.len();
        let extra: Vec<usize> = winners
            .iter()
            .map(|Sited { cavity, faces, .. }| {
                let first = end;
                end += faces.len().saturating_sub(cavity.len());
                first
            })
            .collect();
        self.grow(end);
        let first_vertex = self.points.len() as u32;
        for s in &winners {
            self.points.push(s.plan.candidate.p);
            self.sizes.push(AtomicU64::new(s.plan.size.to_bits()));
        }
        let tets = &self.tets;
        winners
            .par_iter()
            .zip(&extra)
            .enumerate()
            .with_min_len(CHUNK)
            .flat_map_iter(|(i, (&Sited { cavity, faces, .. }, &extra))| {
                fill(
                    tets,
                    cavity,
                    faces,
                    |k| (extra + k) as u32,
                    first_vertex + i as u32,
                    &mut EdgeTable::default(),
                );
                (cavity.iter().copied())
                    .chain(extra as u32..)
                    .take(faces.len())
            })
            .collect()
    }
}

/// Join the faces around a cavity to the new vertex `p`, in the slots of the
/// cavity and then in those of `extra`.
fn fill(
    tets: &[Tet],
    cavity: &[u32],
    faces: &[([u32; 3], u32)],
    extra: impl Fn(usize) -> u32,
    p: u32,
    edges: &mut EdgeTable,
) {
    let slot = |k: usize| match cavity.get(k) {
        Some(&t) => t,
        None => extra(k - cavity.len()),
    };
    edges.set(faces);
    for (k, &([a, b, c], across)) in faces.iter().enumerate() {
        // the edge opposite each corner, found reversed in the next face
        let to = |corner: usize| {
            let (next, corner) = edges.reversed(faces, k, corner);
            // corners b and c trade places in the new tetrahedron
            4 * slot(next) + [0, 2, 1][corner]
        };
        let t = slot(k);
        tets[t as usize].set([a, c, b, p], [to(0), to(2), to(1), across]);
        if across != NONE {
            tets[(across / 4) as usize].adjacent[(across % 4) as usize].store(4 * t + 3, Relaxed);
        }
    }
    for &t in cavity.iter().skip(faces.len()) {
        tets[t as usize].set([NONE; 4], [NONE; 4]);
    }
}

/// A closed surface of this many triangles has at most 32 vertices, and
/// `4 * face + corner` fits a byte.
const MAX_FACES: usize = 60;

/// The directed edges of the closed surface around a cavity.
///
/// It is kept from one cavity to the next, as clearing it takes longer than
/// filling it; entries of earlier surfaces are never looked up.
struct EdgeTable {
    /// The vertices of each face, numbered within this surface.
    faces: [[u8; 3]; MAX_FACES],
    /// `4 * face + corner` of the edge from one of these vertices to another.
    at: [[u8; 32]; 32],
    /// Face and corner of every edge, used instead for a surface of more than
    /// [`MAX_FACES`].
    large: FastMap<[u32; 2], (usize, usize)>,
}

impl Default for EdgeTable {
    fn default() -> Self {
        Self {
            faces: [[0; 3]; MAX_FACES],
            at: [[0; 32]; 32],
            large: FastMap::default(),
        }
    }
}

impl EdgeTable {
    fn set(&mut self, surface: &[([u32; 3], u32)]) {
        // the edge opposite each corner
        const EDGES: [(usize, usize); 3] = [(1, 2), (2, 0), (0, 1)];
        if surface.len() > MAX_FACES {
            self.large.clear();
            let faces = surface.iter().enumerate();
            self.large.extend(faces.flat_map(|(k, (f, _))| {
                let edges = EDGES.iter().enumerate();
                edges.map(move |(corner, &(i, j))| ([f[i], f[j]], (k, corner)))
            }));
            return;
        }
        let mut keys = [NONE; 64];
        let mut numbers = [0u8; 64];
        let mut count = 0;
        let mut number = |v: u32| {
            let mut i = (v.wrapping_mul(0x9e37_79b1) >> 26) as usize;
            while keys[i] != v {
                if keys[i] == NONE {
                    keys[i] = v;
                    numbers[i] = count;
                    count += 1;
                    break;
                }
                i = (i + 1) % 64;
            }
            numbers[i]
        };
        for (k, (f, _)) in surface.iter().enumerate() {
            let f = [number(f[0]), number(f[1]), number(f[2])];
            self.faces[k] = f;
            for (corner, (i, j)) in EDGES.into_iter().enumerate() {
                self.at[f[i] as usize % 32][f[j] as usize % 32] = (4 * k + corner) as u8;
            }
        }
    }

    /// The face on the other side of the edge opposite `corner` of face `k` of
    /// `surface`, and the corner opposite the edge there.
    #[inline(always)]
    fn reversed(&self, surface: &[([u32; 3], u32)], k: usize, corner: usize) -> (usize, usize) {
        let (from, to) = [(1, 2), (2, 0), (0, 1)][corner];
        if surface.len() > MAX_FACES {
            let f = surface[k].0;
            return self.large[&[f[to], f[from]]];
        }
        let f = self.faces[k];
        let edge = self.at[f[to] as usize % 32][f[from] as usize % 32];
        (usize::from(edge / 4), usize::from(edge % 4))
    }
}

/// Whether `p` lies above a boundary triangle, inside its smallest ball and
/// less than half the element size away: a vertex there makes a flat
/// tetrahedron.
fn encroaches(p: [f64; 3], tri: [[f64; 3]; 3], size: f64) -> bool {
    super::refine::tri_circumcenter(tri[0], tri[1], tri[2]).is_some_and(|c| {
        let normal = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]));
        let height = dot(sub(p, tri[0]), normal).abs();
        dist(c, p) < dist(c, tri[0])
            && height < 0.5 * size * norm(normal)
            && intersect::spot_in_plane(p, tri).is_some()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tet_complex::VertexKind;

    /// Points inserted together leave neighbours that point at each other, and
    /// a Delaunay mesh of the same tetrahedron.
    #[test]
    fn seeding_and_refining_keep_the_mesh_consistent() {
        let mut cx = TetComplex::new();
        let corners = [[0.0; 3], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        let v = corners.map(|p| cx.add_vertex(p, VertexKind::Boundary));
        cx.create_tet(v)
            .or_else(|_| cx.create_tet([v[0], v[2], v[1], v[3]]))
            .expect("one tetrahedron");
        let mut m = SizedMesh::new(&cx);
        m.sizes = m
            .points
            .iter()
            .map(|_| AtomicU64::new(0.2f64.to_bits()))
            .collect();
        m.seed(0.2);
        m.refine(0.2);
        assert!(m.points.len() > 50, "{} points", m.points.len());
        assert!((m.volume() - 4.0 / 3.0).abs() < 1e-12);
        check(&m);
    }

    /// Every tetrahedron is positive and locally Delaunay, and its neighbours
    /// point back at it.
    fn check(m: &SizedMesh) {
        for t in (0..m.tets.len() as u32).filter(|&t| m.is_live(t)) {
            let v = m.tets[t as usize].vertices();
            let [a, b, c, d] = m.corners(v);
            assert_eq!(orient3d(a, b, c, d), Some(1));
            for i in 0..4 {
                let across = m.tets[t as usize].adjacent(i);
                if across == NONE {
                    continue;
                }
                let (nb, j) = (across / 4, (across % 4) as usize);
                assert_eq!(m.tets[nb as usize].adjacent(j), 4 * t + i as u32);
                let w = m.tets[nb as usize].vertices();
                let sorted = |mut f: [u32; 3]| {
                    f.sort_unstable();
                    f
                };
                assert_eq!(sorted(face(v, i)), sorted(face(w, j)));
                let apex = m.points[w[j] as usize];
                assert_ne!(insphere(a, b, c, d, apex), Some(1), "not Delaunay");
            }
        }
    }

    /// Points in the unit cube that look random, after the corners of a
    /// tetrahedron around it.
    fn points(n: usize) -> Vec<[f64; 3]> {
        let mut state = 1u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as f64 / (1u64 << 31) as f64
        };
        let corners = [
            [9.0, 9.0, 9.0],
            [-9.0, 9.0, -9.0],
            [9.0, -9.0, -9.0],
            [-9.0, -9.0, 9.0],
        ];
        let inner = (0..n).map(|_| [next(), next(), next()]);
        corners.into_iter().chain(inner).collect()
    }

    #[test]
    fn points_get_a_delaunay_mesh() {
        let m = SizedMesh::delaunay(points(500));
        check(&m);
        let cx = m.to_complex(|_| VertexKind::Boundary);
        assert_eq!(cx.alive_count(), m.tets().count());
        assert!((0..504).all(|v| cx.star(v).next().is_some()));
    }

    /// The blocks share the corners of the outer tetrahedron.
    #[test]
    fn many_points_get_the_same_delaunay_mesh_on_any_number_of_threads() {
        const N: usize = 6 * BLOCK;
        let mesh = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            (pool.build().unwrap()).install(|| SizedMesh::delaunay(points(N)))
        };
        let one = mesh(1);
        check(&one);
        let mut used = vec![false; N + OUTER];
        for v in one.tets().collect::<Vec<_>>().into_iter().flatten() {
            used[v as usize] = true;
        }
        assert!(used.into_iter().all(|u| u));
        let tets = |m: SizedMesh| m.tets().collect::<Vec<_>>();
        assert!(tets(one) == tets(mesh(4)), "the threads change the mesh");
    }

    /// Enough points for several blocks.
    #[test]
    fn blocks_insert_every_point_on_any_number_of_threads() {
        const N: usize = 5 * BLOCK;
        let mesh = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            pool.build().unwrap().install(|| {
                let all = points(N);
                let mut m = SizedMesh::delaunay(all[..500].to_vec());
                m.insert_blocks(all[500..].to_vec(), 0.0);
                m
            })
        };
        let one = mesh(1);
        check(&one);
        let mut used = vec![false; one.points.len()];
        for v in one.tets().collect::<Vec<_>>().into_iter().flatten() {
            used[v as usize] = true;
        }
        assert!(used.into_iter().all(|u| u));
        let tets = |m: SizedMesh| m.tets().collect::<Vec<_>>();
        assert!(tets(one) == tets(mesh(4)), "the threads change the mesh");
    }
}
