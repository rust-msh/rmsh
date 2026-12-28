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
//! The mesh is therefore the same for every number of threads.

use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

use rayon::iter::Either;
use rayon::prelude::*;

use crate::intersect;
use crate::mesh_optimize::signed_volume_tet;
use crate::predicates::{insphere, orient3d};
use crate::tet_complex::{FastMap, FastSet, TetComplex, circumcenter};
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
        [0, 1, 2, 3].map(|k: usize| self.v[k].load(Relaxed))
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
    /// The cavity being computed, once it is too long to search.
    large: FastSet<u32>,
}

/// Longest list that is searched directly.
const SHORT: usize = 48;

impl Batch {
    /// Add a tetrahedron to the cavity that begins at `start`.
    fn push(&mut self, start: usize, t: u32) {
        self.cavity.push(t);
        match self.cavity.len() - start {
            0..=SHORT => {}
            n if n == SHORT + 1 => {
                self.large.clear();
                self.large.extend(&self.cavity[start..]);
            }
            _ => {
                self.large.insert(t);
            }
        }
    }

    /// Whether the cavity that begins at `start` contains `t`.
    #[inline]
    fn contains(&self, start: usize, t: u32) -> bool {
        let cavity = &self.cavity[start..];
        if cavity.len() <= SHORT {
            cavity.contains(&t)
        } else {
            self.large.contains(&t)
        }
    }

    /// Keep the tetrahedra of the cavity that begins at `start` that are not
    /// in `hidden`.
    fn remove(&mut self, start: usize, hidden: &[u32]) {
        let mut kept = start;
        for i in start..self.cavity.len() {
            if !hidden.contains(&self.cavity[i]) {
                self.cavity[kept] = self.cavity[i];
                kept += 1;
            }
        }
        self.cavity.truncate(kept);
        self.large.clear();
        self.large.extend(&self.cavity[start..]);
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
    sizes: Vec<f64>,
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
                if n > 0 {
                    d / f64::from(n)
                } else {
                    f64::INFINITY
                }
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

    /// The tetrahedra, as indices into [`Self::points`].
    pub(crate) fn tets(&self) -> impl Iterator<Item = [u32; 4]> + '_ {
        self.tets.iter().map(Tet::vertices).filter(|v| v[0] != NONE)
    }

    /// The volume of the domain.
    pub(crate) fn volume(&self) -> f64 {
        self.tets()
            .map(|v| {
                let [a, b, c, d] = self.corners(v);
                signed_volume_tet(a, b, c, d).abs()
            })
            .sum()
    }

    /// Whether the slot is in use.
    fn is_live(&self, t: u32) -> bool {
        self.tets[t as usize].v[0].load(Relaxed) != NONE
    }

    #[inline]
    fn corners(&self, v: [u32; 4]) -> [[f64; 3]; 4] {
        v.map(|x| self.points[x as usize])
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
        for group in super::lattice::interior_points(&triangles, lo, h) {
            let mut pending: Vec<Candidate> = group
                .into_iter()
                .map(|p| Candidate {
                    tet: NONE,
                    p,
                    radius: 0.0,
                    clearance: None,
                })
                .collect();
            while !pending.is_empty() {
                let ranked: Vec<(u32, Candidate)> = pending
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| (rank(i), c))
                    .collect();
                let batches = self.plan(&ranked, h);
                pending.clear();
                self.insert(&batches, &mut pending);
            }
        }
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
        let size = |x: u32| self.sizes[x as usize] + GROWTH * radius;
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

    /// Walk from `t` to the tetrahedron containing `p`; `None` when the
    /// boundary is in the way.
    fn locate(&self, mut t: u32, p: [f64; 3]) -> Option<u32> {
        let mut from = NONE;
        'walk: for _ in 0..MAX_WALK {
            let tet = &self.tets[t as usize];
            let v = tet.vertices();
            if v[0] == NONE {
                return None;
            }
            for i in 0..4 {
                let across = tet.adjacent(i);
                if across != NONE && across / 4 == from {
                    continue;
                }
                let [a, b, c] = face(v, i).map(|x| self.points[x as usize]);
                if orient3d(a, b, c, p)? > 0 {
                    if across == NONE {
                        return None;
                    }
                    from = t;
                    t = across / 4;
                    continue 'walk;
                }
            }
            return Some(t);
        }
        None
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
                match self.cavity(host, &candidate, h, &mut batch) {
                    Some(size) => batch.plans.push(Plan {
                        candidate,
                        rank,
                        size,
                        cavity_end: batch.cavity.len(),
                        faces_end: batch.faces.len(),
                    }),
                    None => {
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
            return self.locate(tet, p);
        }
        if hint != NONE
            && let Some(host) = self.locate(hint, p)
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
        sample.iter().take(4).find_map(|&(_, t)| self.locate(t, p))
    }

    /// Append the Bowyer–Watson cavity of a candidate, which `host` contains,
    /// and its faces to `batch`. Returns the element size there.
    fn cavity(&self, host: u32, candidate: &Candidate, h: f64, batch: &mut Batch) -> Option<f64> {
        let p = candidate.p;
        let start = batch.cavity.len();
        batch.push(start, host);
        let mut size = h;
        let mut next = start;
        while next < batch.cavity.len() {
            let tet = &self.tets[batch.cavity[next] as usize];
            next += 1;
            for &x in &tet.vertices() {
                let (d, s) = (dist(p, self.points[x as usize]), self.sizes[x as usize]);
                size = size.min(s + GROWTH * d);
                if d < candidate.clearance.unwrap_or(0.5 * (size + s.min(size))) {
                    return None;
                }
            }
            for i in 0..4 {
                let across = tet.adjacent(i);
                if across == NONE || batch.contains(start, across / 4) {
                    continue;
                }
                let [a, b, c, d] = self.corners(self.tets[(across / 4) as usize].vertices());
                if insphere(a, b, c, d, p)? > 0 {
                    batch.push(start, across / 4);
                }
            }
        }
        // Drop the tetrahedra behind a face that `p` does not see.
        let faces_start = batch.faces.len();
        loop {
            let mut hidden = Vec::new();
            for k in start..batch.cavity.len() {
                let t = batch.cavity[k];
                let tet = &self.tets[t as usize];
                let v = tet.vertices();
                for i in 0..4 {
                    let across = tet.adjacent(i);
                    if across != NONE && batch.contains(start, across / 4) {
                        continue;
                    }
                    let f = face(v, i);
                    let corners = f.map(|x| self.points[x as usize]);
                    if orient3d(corners[0], corners[1], corners[2], p)? >= 0 {
                        hidden.push(t);
                        break;
                    }
                    if across == NONE && encroaches(p, corners, size) {
                        return None;
                    }
                    batch.faces.push((f, across));
                }
            }
            if hidden.is_empty() {
                return Some(size);
            }
            if hidden.contains(&host) {
                return None;
            }
            batch.faces.truncate(faces_start);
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
        self.tets
            .resize_with(end, || Tet::new([NONE; 4], [NONE; 4]));
        self.claims.resize_with(end, || AtomicU32::new(NONE));
        let first_vertex = self.points.len() as u32;
        for s in &winners {
            self.points.push(s.plan.candidate.p);
            self.sizes.push(s.plan.size);
        }
        let tets = &self.tets;
        winners
            .par_iter()
            .zip(&extra)
            .enumerate()
            .with_min_len(CHUNK)
            .flat_map_iter(|(i, (&Sited { cavity, faces, .. }, &extra))| {
                fill(tets, cavity, faces, extra, first_vertex + i as u32);
                (cavity.iter().copied())
                    .chain(extra as u32..)
                    .take(faces.len())
            })
            .collect()
    }
}

/// Join the faces around a cavity to the new vertex `p`, in the slots of the
/// cavity and then from `extra` on.
fn fill(tets: &[Tet], cavity: &[u32], faces: &[([u32; 3], u32)], extra: usize, p: u32) {
    let slot = |k: usize| match cavity.get(k) {
        Some(&t) => t,
        None => (extra + k - cavity.len()) as u32,
    };
    // the directed edges of face k are the entries 3k, 3k + 1 and 3k + 2
    let edges: Vec<u64> = faces
        .iter()
        .flat_map(|&([a, b, c], _)| [(b, c), (c, a), (a, b)])
        .map(|(a, b)| u64::from(a) << 32 | u64::from(b))
        .collect();
    let index: FastMap<u64, usize> = if faces.len() > SHORT {
        edges.iter().enumerate().map(|(i, &e)| (e, i)).collect()
    } else {
        FastMap::default()
    };
    let find = |edge: u64| match index.is_empty() {
        true => edges.iter().position(|&e| e == edge),
        false => index.get(&edge).copied(),
    };
    for (k, &([a, b, c], across)) in faces.iter().enumerate() {
        // the edge opposite each corner, found reversed in the next face
        let [to_a, to_b, to_c] = [0, 1, 2].map(|e| {
            let at = find(edges[3 * k + e].rotate_left(32));
            let at = at.expect("the faces around a cavity are closed");
            // corners b and c trade places in the new tetrahedron
            4 * slot(at / 3) + [0, 2, 1][at % 3]
        });
        let t = slot(k);
        tets[t as usize].set([a, c, b, p], [to_a, to_c, to_b, across]);
        if across != NONE {
            tets[(across / 4) as usize].adjacent[(across % 4) as usize].store(4 * t + 3, Relaxed);
        }
    }
    for &t in cavity.iter().skip(faces.len()) {
        tets[t as usize].set([NONE; 4], [NONE; 4]);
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
        m.sizes.fill(0.2);
        m.seed(0.2);
        m.refine(0.2);
        assert!(m.points.len() > 50, "{} points", m.points.len());
        assert!((m.volume() - 4.0 / 3.0).abs() < 1e-12);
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
}
