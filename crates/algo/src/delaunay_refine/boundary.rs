//! The boundary model: the closed triangle surface the pipeline constrains.
//!
//! The same polygon sources as the legacy surface path (`volume` →
//! `collect_boundary_polygons`): the faces of volume elements used once when
//! the input carries a volume mesh, otherwise every 2-D element with at least
//! three nodes, fanned from its first node. The pipeline needs more than the
//! centroid star: an edge-manifold, consistently oriented surface, outward.

use std::collections::{BTreeMap, VecDeque};

use rayon::prelude::*;
use rmsh_model::Mesh;

use crate::predicates::orient3d;
use crate::tet_complex::FastMap;
use crate::vec3::{cross, dist, dot, sub};

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Boundary {
    /// Distinct vertex positions.
    pub points: Vec<[f64; 3]>,
    /// The input node id of every point (kept in the output mesh).
    pub node_ids: Vec<u64>,
    /// Triangles as indices into `points`, oriented out of the domain.
    pub tris: Vec<[u32; 3]>,
    /// The feature edges: the edges whose two triangles form a dihedral
    /// angle below the flat limit (TetGen's `mergefacets`). Coplanar pairs
    /// of triangles are one planar region: their shared edge is a diagonal
    /// of the input triangulation, not a constraint of the boundary.
    pub edges: Vec<[u32; 2]>,
    /// The triangles grouped into maximal coplanar patches (indices into
    /// `tris`). A patch of one triangle is a curved facet: it must be
    /// recovered exactly. A patch of several triangles is a planar region
    /// the mesher may re-triangulate.
    pub patches: Vec<Vec<usize>>,
}

impl Boundary {
    pub(crate) fn from_mesh(mesh: &Mesh) -> Result<Self, String> {
        let faces = volume_faces(mesh);
        let polys: Vec<&[u64]> = match &faces {
            Some(faces) => faces.iter().map(Vec::as_slice).collect(),
            None => (mesh.elements.iter())
                .filter(|e| e.dimension() == 2 && e.node_ids.len() >= 3)
                .map(|e| e.node_ids.as_slice())
                .collect(),
        };
        if polys.is_empty() {
            return Err("no boundary polygons".to_string());
        }
        // Fan every polygon; index the vertices by node id.
        let mut index: FastMap<u64, u32> = FastMap::default();
        let mut points = Vec::new();
        let mut node_ids = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut lookup = |nid: u64, index: &mut FastMap<u64, u32>| -> Result<u32, String> {
            if let Some(&i) = index.get(&nid) {
                return Ok(i);
            }
            let node = mesh
                .nodes
                .get(&nid)
                .ok_or_else(|| format!("node {nid} of the boundary is missing"))?;
            let p = [node.position.x, node.position.y, node.position.z];
            if !p.iter().all(|c| c.is_finite()) {
                return Err(format!("node {nid} is not finite"));
            }
            let i = points.len() as u32;
            points.push(p);
            node_ids.push(nid);
            index.insert(nid, i);
            Ok(i)
        };
        for poly in polys {
            if poly.len() < 3 {
                continue;
            }
            let v0 = lookup(poly[0], &mut index)?;
            for k in 1..poly.len() - 1 {
                let a = v0;
                let b = lookup(poly[k], &mut index)?;
                let c = lookup(poly[k + 1], &mut index)?;
                if a != b && b != c && c != a {
                    tris.push([a, b, c]);
                }
            }
        }
        if tris.is_empty() {
            return Err("the boundary has no triangles".to_string());
        }
        // Distinct positions: the kernel keys its vertices by exact position.
        let mut seen: FastMap<[u64; 3], u32> = FastMap::default();
        for (i, p) in points.iter().enumerate() {
            let key = [p[0].to_bits(), p[1].to_bits(), p[2].to_bits()];
            if seen.insert(key, i as u32).is_some() {
                return Err(format!("two boundary nodes share the position {p:?}"));
            }
        }
        let users = edge_users(&tris, points.len());
        orient_consistently(&mut tris, points.len(), &users)?;
        let mut b = Boundary {
            points,
            node_ids,
            tris,
            edges: Vec::new(),
            patches: Vec::new(),
        };
        b.orient_outward();
        let (edges, patches) = feature_edges(&b, &users);
        b.edges = edges;
        b.patches = patches;
        Ok(b)
    }

    /// Move every point by a tiny pseudo-random vector.
    ///
    /// The nodes of a sphere or a planar face are co-spherical or coplanar to
    /// rounding. That is the slow and fragile case of every predicate, and no
    /// Delaunay tetrahedralization is better than another there. The patches stay
    /// those of the exact points. The caller puts the nodes back in the end.
    pub(crate) fn perturb(&mut self) {
        /// Of the diagonal of the bounding box.
        const AMOUNT: f64 = 1.0e-10;
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &self.points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let far = lo.iter().chain(&hi).fold(0.0f64, |m, x| m.max(x.abs()));
        let users = edge_users(&self.tris, self.points.len());
        let shortest = (users.iter())
            .map(|([a, b], _)| dist(self.points[*a as usize], self.points[*b as usize]))
            .fold(f64::INFINITY, f64::min);
        // well above the rounding of the coordinates, well below an edge
        let amount = (AMOUNT * dist(lo, hi))
            .max(1.0e-14 * far)
            .min(1.0e-4 * shortest);
        for (p, &id) in self.points.iter_mut().zip(&self.node_ids) {
            for (k, x) in p.iter_mut().enumerate() {
                *x += amount * noise(id.wrapping_mul(3).wrapping_add(k as u64));
            }
        }
    }

    /// Orient every triangle out of the domain, which lies between a component
    /// and those nested in it.
    fn orient_outward(&mut self) {
        let n = self.points.len();
        let incident = Corners::new(&self.tris, n);
        let mut done = vec![false; n];
        let mut components: Vec<Vec<usize>> = Vec::new();
        for s in 0..n {
            if done[s] || incident.of(s).is_empty() {
                continue;
            }
            let mut volume6 = 0.0;
            let mut queue = VecDeque::new();
            queue.push_back(s as u32);
            done[s] = true;
            let mut tris: Vec<usize> = Vec::new();
            while let Some(v) = queue.pop_front() {
                for &(k, _) in incident.of(v as usize) {
                    tris.push(k);
                    let p = self.corners(k);
                    volume6 += dot(p[0], cross(sub(p[1], p[0]), sub(p[2], p[0])));
                    for &w in &self.tris[k] {
                        if !done[w as usize] {
                            done[w as usize] = true;
                            queue.push_back(w);
                        }
                    }
                }
            }
            tris.sort_unstable();
            tris.dedup();
            if volume6 < 0.0 {
                for &k in &tris {
                    self.tris[k].swap(1, 2);
                }
            }
            components.push(tris);
        }
        let is_nested = |inner: usize| {
            let p = self.corners(components[inner][0])[0];
            let around = (0..components.len()).filter(|&c| c != inner).filter(|&c| {
                let angle: f64 = components[c]
                    .iter()
                    .map(|&k| solid_angle(p, self.corners(k)))
                    .sum();
                angle.abs() > std::f64::consts::TAU
            });
            around.count() % 2 == 1
        };
        let nested: Vec<usize> = (0..components.len()).filter(|&c| is_nested(c)).collect();
        for k in nested.iter().flat_map(|&c| &components[c]) {
            self.tris[*k].swap(1, 2);
        }
    }

    /// The corners of a triangle.
    fn corners(&self, tri: usize) -> [[f64; 3]; 3] {
        self.tris[tri].map(|v| self.points[v as usize])
    }
}

/// The solid angle of a triangle seen from `p`, positive from behind (Van
/// Oosterom and Strackee).
fn solid_angle(p: [f64; 3], tri: [[f64; 3]; 3]) -> f64 {
    let [a, b, c] = tri.map(|q| sub(q, p));
    let [la, lb, lc] = [a, b, c].map(|v| dot(v, v).sqrt());
    let below = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    2.0 * dot(a, cross(b, c)).atan2(below)
}

/// A pseudo-random number between -1 and 1 (SplitMix64).
fn noise(i: u64) -> f64 {
    let mut z = i.wrapping_add(1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

/// The corners of the triangles, grouped by vertex.
struct Corners {
    /// Where the corners at each vertex begin; and the end.
    first: Vec<usize>,
    /// The triangle and the place of the corner in it; ascending at a vertex.
    corners: Vec<(usize, usize)>,
}

impl Corners {
    fn new(tris: &[[u32; 3]], nverts: usize) -> Self {
        let mut first = vec![0; nverts + 1];
        for &v in tris.iter().flatten() {
            first[v as usize + 1] += 1;
        }
        for v in 0..nverts {
            first[v + 1] += first[v];
        }
        let mut next = first.clone();
        let mut corners = vec![(0, 0); 3 * tris.len()];
        for (k, t) in tris.iter().enumerate() {
            for (i, &v) in t.iter().enumerate() {
                corners[next[v as usize]] = (k, i);
                next[v as usize] += 1;
            }
        }
        Self { first, corners }
    }

    fn of(&self, v: usize) -> &[(usize, usize)] {
        &self.corners[self.first[v]..self.first[v + 1]]
    }
}

/// The faces used by one volume element only; `None` without such elements (the
/// legacy `collect_boundary_polygons` rules).
fn volume_faces(mesh: &Mesh) -> Option<Vec<Vec<u64>>> {
    let mut counts: BTreeMap<Vec<u64>, (usize, Vec<u64>)> = BTreeMap::new();
    let mut has_volume = false;
    for elem in &mesh.elements {
        if elem.dimension() != 3 {
            continue;
        }
        has_volume = true;
        for face in elem.etype.faces() {
            let nodes: Vec<u64> = face
                .iter()
                .filter_map(|&li| elem.node_ids.get(li).copied())
                .collect();
            if nodes.len() != face.len() {
                continue;
            }
            let mut key = nodes.clone();
            key.sort_unstable();
            counts.entry(key).or_insert((0, nodes)).0 += 1;
        }
    }
    let once = |(count, nodes)| (count == 1).then_some(nodes);
    has_volume.then(|| counts.into_values().filter_map(once).collect())
}

/// The three edges of every triangle, as sorted keys with the triangle, in
/// ascending order.
fn edge_users(tris: &[[u32; 3]], nverts: usize) -> Vec<([u32; 2], usize)> {
    let corners = Corners::new(tris, nverts);
    let mut users = Vec::with_capacity(3 * tris.len());
    for v in 0..nverts {
        let from = users.len();
        for &(k, i) in corners.of(v) {
            let ends = [tris[k][(i + 1) % 3], tris[k][(i + 2) % 3]];
            users.extend((ends.into_iter().filter(|&w| w > v as u32)).map(|w| ([v as u32, w], k)));
        }
        users[from..].sort_unstable();
    }
    users
}

/// The feature edges of the oriented boundary: every edge whose two
/// triangles are not exactly coplanar (TetGen's `mergefacets`, at its exact
/// limit). An edge with other than two triangles is a feature edge. Also
/// returns the maximal coplanar patches (union-find over the merged edges).
fn feature_edges(b: &Boundary, users: &[([u32; 2], usize)]) -> (Vec<[u32; 2]>, Vec<Vec<usize>>) {
    let mut out = Vec::new();
    let mut parent: Vec<usize> = (0..b.tris.len()).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    // the two triangles of an edge, when they are exactly coplanar: the apex of
    // each lies in the other's plane
    let coplanar = |same: &[([u32; 2], usize)]| {
        let &[(key, k0), (_, k1)] = same else {
            return None;
        };
        let has_apex_of = |k: usize, other: usize| {
            let apex = b.tris[other].into_iter().find(|v| !key.contains(v));
            let [x, y, z] = b.tris[k].map(|v| b.points[v as usize]);
            apex.is_some_and(|v| orient3d(x, y, z, b.points[v as usize]) == Some(0))
        };
        (has_apex_of(k0, k1) && has_apex_of(k1, k0)).then_some((k0, k1))
    };
    let edges: Vec<_> = (users.par_chunk_by(|a, b| a.0 == b.0))
        .map(|same| (same[0].0, coplanar(same)))
        .collect();
    for (key, pair) in edges {
        let Some((k0, k1)) = pair else {
            out.push(key);
            continue;
        };
        let (r0, r1) = (find(&mut parent, k0), find(&mut parent, k1));
        if r0 != r1 {
            parent[r0] = r1;
        }
    }
    let mut patches: FastMap<usize, Vec<usize>> = FastMap::default();
    for k in 0..b.tris.len() {
        let r = find(&mut parent, k);
        patches.entry(r).or_default().push(k);
    }
    let mut patches: Vec<Vec<usize>> = patches.into_values().collect();
    patches.sort_by_key(|p| p[0]);
    (out, patches)
}

/// Make the closed surface consistently oriented: every undirected edge in
/// exactly two triangles walking it in opposite directions, and a single
/// fan of triangles around every vertex.
fn orient_consistently(
    tris: &mut [[u32; 3]],
    nverts: usize,
    users: &[([u32; 2], usize)],
) -> Result<(), String> {
    // across each side, the triangle and whether it walks the side the same way
    let mut across = vec![[(0, false); 3]; tris.len()];
    for same in users.chunk_by(|a, b| a.0 == b.0) {
        let [a, b] = same[0].0;
        let &[(_, k0), (_, k1)] = same else {
            return Err(match same.len() {
                1 => format!("the boundary is not closed (edge {a}-{b} has one triangle)"),
                n => format!("the boundary is not manifold (edge {a}-{b} has {n} triangles)"),
            });
        };
        let side = |k: usize| {
            let t: [u32; 3] = tris[k];
            let forward = (0..3).find(|&i| [t[i], t[(i + 1) % 3]] == [a, b]);
            let backward = (0..3).find(|&i| [t[i], t[(i + 1) % 3]] == [b, a]);
            (
                forward.or(backward).expect("the edge is one of `t`"),
                forward.is_some(),
            )
        };
        let ((i0, way0), (i1, way1)) = (side(k0), side(k1));
        across[k0][i0] = (k1, way0 == way1);
        across[k1][i1] = (k0, way0 == way1);
    }
    let mut flipped: Vec<Option<bool>> = vec![None; tris.len()];
    for seed in 0..tris.len() {
        if flipped[seed].is_some() {
            continue;
        }
        flipped[seed] = Some(false);
        let mut queue = vec![seed];
        while let Some(k) = queue.pop() {
            for (i, &(j, same_way)) in across[k].iter().enumerate() {
                let wanted = flipped[k].map(|f| f != same_way);
                if flipped[j].is_none() {
                    flipped[j] = wanted;
                    queue.push(j);
                } else if flipped[j] != wanted {
                    return Err(format!(
                        "the boundary is inconsistently oriented at edge {}-{}",
                        tris[k][i],
                        tris[k][(i + 1) % 3]
                    ));
                }
            }
        }
    }
    for (k, f) in flipped.iter().enumerate() {
        if *f == Some(true) {
            tris[k].swap(1, 2);
        }
    }
    // One fan around every vertex (no "bow-tie" vertices).
    let corners = Corners::new(tris, nverts);
    // the steps around the vertex, in ascending order
    let mut fan: Vec<(u32, u32)> = Vec::new();
    for v in 0..nverts {
        let step = |&(k, i): &(usize, usize)| (tris[k][(i + 1) % 3], tris[k][(i + 2) % 3]);
        fan.clear();
        fan.extend(corners.of(v).iter().map(step));
        fan.sort_unstable();
        let Some(&(start, _)) = fan.first() else {
            return Err(format!("boundary vertex {v} has no triangle"));
        };
        if fan.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(format!("boundary vertex {v} has a non-manifold link"));
        }
        let mut cur = start;
        for _ in 0..fan.len() {
            cur = match fan.binary_search_by_key(&cur, |step| step.0) {
                Ok(at) => fan[at].1,
                Err(_) => return Err(format!("boundary vertex {v} has two fans")),
            };
        }
        if cur != start {
            return Err(format!("boundary vertex {v} has a broken fan"));
        }
    }
    Ok(())
}
