//! The boundary model: the closed triangle surface the pipeline constrains.
//!
//! The same polygon sources as the legacy surface path (`volume` →
//! `collect_boundary_polygons`): the faces of volume elements used once when
//! the input carries a volume mesh, otherwise every 2-D element with at least
//! three nodes, fanned from its first node. The pipeline needs more than the
//! centroid star: an edge-manifold, consistently oriented surface, outward.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use rmsh_model::Mesh;

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Boundary {
    /// Distinct vertex positions.
    pub points: Vec<[f64; 3]>,
    /// The input node id of every point (kept in the output mesh).
    pub node_ids: Vec<u64>,
    /// Triangles as indices into `points`, outward oriented.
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
        let polys = boundary_polygons(mesh);
        if polys.is_empty() {
            return Err("no boundary polygons".to_string());
        }
        // Fan every polygon; index the vertices by node id.
        let mut index: HashMap<u64, u32> = HashMap::new();
        let mut points = Vec::new();
        let mut node_ids = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut lookup = |nid: u64, index: &mut HashMap<u64, u32>| -> Result<u32, String> {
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
        for poly in &polys {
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
        let mut seen: HashMap<[u64; 3], u32> = HashMap::new();
        for (i, p) in points.iter().enumerate() {
            let key = [p[0].to_bits(), p[1].to_bits(), p[2].to_bits()];
            if seen.insert(key, i as u32).is_some() {
                return Err(format!("two boundary nodes share the position {p:?}"));
            }
        }
        orient_consistently(&mut tris, points.len())?;
        let mut b = Boundary {
            points,
            node_ids,
            tris,
            edges: Vec::new(),
            patches: Vec::new(),
        };
        b.orient_outward();
        let (edges, patches) = feature_edges(&b);
        b.edges = edges;
        b.patches = patches;
        Ok(b)
    }

    /// Flip every triangle of a component whose signed volume is negative,
    /// so each surface encloses its interior on the positive side.
    fn orient_outward(&mut self) {
        let n = self.points.len();
        let mut incident: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (k, t) in self.tris.iter().enumerate() {
            for &v in t {
                incident[v as usize].push(k);
            }
        }
        let mut done = vec![false; n];
        for s in 0..n {
            if done[s] || incident[s].is_empty() {
                continue;
            }
            let mut volume6 = 0.0;
            let mut queue = VecDeque::new();
            queue.push_back(s as u32);
            done[s] = true;
            let mut tris: Vec<usize> = Vec::new();
            while let Some(v) = queue.pop_front() {
                for &k in &incident[v as usize] {
                    tris.push(k);
                    let t = self.tris[k];
                    let p = [
                        self.points[t[0] as usize],
                        self.points[t[1] as usize],
                        self.points[t[2] as usize],
                    ];
                    volume6 += dot(p[0], cross(sub(p[1], p[0]), sub(p[2], p[0])));
                    for &w in &t {
                        if !done[w as usize] {
                            done[w as usize] = true;
                            queue.push_back(w);
                        }
                    }
                }
            }
            if volume6 < 0.0 {
                for k in tris {
                    self.tris[k].swap(1, 2);
                }
            }
        }
    }
}

/// The boundary polygons of the mesh (the legacy `collect_boundary_polygons`
/// rules): with volume elements, the element faces used by one element;
/// otherwise the 2-D elements.
fn boundary_polygons(mesh: &Mesh) -> Vec<Vec<u64>> {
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
    if has_volume {
        return counts
            .into_values()
            .filter_map(|(c, nodes)| (c == 1).then_some(nodes))
            .collect();
    }
    mesh.elements
        .iter()
        .filter(|e| e.dimension() == 2 && e.node_ids.len() >= 3)
        .map(|e| e.node_ids.clone())
        .collect()
}

/// The feature edges of the oriented boundary: every edge whose two
/// triangles are not exactly coplanar (TetGen's `mergefacets`, at its exact
/// limit). An edge with other than two triangles is a feature edge. Also
/// returns the maximal coplanar patches (union-find over the merged edges).
fn feature_edges(b: &Boundary) -> (Vec<[u32; 2]>, Vec<Vec<usize>>) {
    let mut users: HashMap<[u32; 2], Vec<usize>> = HashMap::new();
    for (k, t) in b.tris.iter().enumerate() {
        for i in 0..3 {
            let (p, q) = (t[i], t[(i + 1) % 3]);
            users.entry([p.min(q), p.max(q)]).or_default().push(k);
        }
    }
    let mut keys: Vec<[u32; 2]> = users.keys().copied().collect();
    keys.sort_unstable();
    let mut out = Vec::new();
    let mut parent: Vec<usize> = (0..b.tris.len()).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for key in keys {
        let ts = &users[&key];
        if ts.len() != 2 {
            out.push(key);
            continue;
        }
        let (t0, t1) = (b.tris[ts[0]], b.tris[ts[1]]);
        // the apex of each triangle w.r.t. the shared edge
        let apex =
            |t: [u32; 3]| -> u32 { *t.iter().find(|v| **v != key[0] && **v != key[1]).unwrap() };
        let (y, x) = (b.points[apex(t1) as usize], b.points[apex(t0) as usize]);
        let x0 = b.points[t0[0] as usize];
        let x1 = b.points[t0[1] as usize];
        let x2 = b.points[t0[2] as usize];
        let y0 = b.points[t1[0] as usize];
        let y1 = b.points[t1[1] as usize];
        let y2 = b.points[t1[2] as usize];
        // exactly coplanar: each apex lies in the other triangle's plane
        let a = crate::predicates::orient3d(x0, x1, x2, y);
        let c = crate::predicates::orient3d(y0, y1, y2, x);
        if a == Some(0) && c == Some(0) {
            let (r0, r1) = (find(&mut parent, ts[0]), find(&mut parent, ts[1]));
            if r0 != r1 {
                parent[r0] = r1;
            }
        } else {
            out.push(key);
        }
    }
    let mut patches: HashMap<usize, Vec<usize>> = HashMap::new();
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
fn orient_consistently(tris: &mut [[u32; 3]], nverts: usize) -> Result<(), String> {
    let mut edge_tris: HashMap<[u32; 2], Vec<usize>> = HashMap::new();
    for (k, t) in tris.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            edge_tris.entry([a.min(b), a.max(b)]).or_default().push(k);
        }
    }
    if let Some(([a, b], users)) = edge_tris.iter().find(|(_, u)| u.len() != 2) {
        return Err(match users.len() {
            0..=1 => format!("the boundary is not closed (edge {a}-{b} has one triangle)"),
            _ => format!(
                "the boundary is not manifold (edge {a}-{b} has {} triangles)",
                users.len()
            ),
        });
    }
    // Breadth-first: neighbours traverse the shared edge the other way.
    let mut flipped = vec![false; tris.len()];
    let mut visited = vec![false; tris.len()];
    for seed in 0..tris.len() {
        if visited[seed] {
            continue;
        }
        visited[seed] = true;
        let mut queue = VecDeque::new();
        queue.push_back(seed);
        while let Some(k) = queue.pop_front() {
            let t = if flipped[k] {
                let mut t = tris[k];
                t.swap(1, 2);
                t
            } else {
                tris[k]
            };
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                let users = &edge_tris[&[a.min(b), a.max(b)]];
                let j = users[0] ^ users[1] ^ k;
                // the neighbour must walk b -> a
                let u = if flipped[j] {
                    let mut u = tris[j];
                    u.swap(1, 2);
                    u
                } else {
                    tris[j]
                };
                let opposite = (0..3).any(|i| u[i] == b && u[(i + 1) % 3] == a);
                if visited[j] {
                    if !opposite {
                        return Err(format!(
                            "the boundary is inconsistently oriented at edge {a}-{b}"
                        ));
                    }
                    continue;
                }
                visited[j] = true;
                if !opposite {
                    flipped[j] = true;
                }
                queue.push_back(j);
            }
        }
    }
    for (k, f) in flipped.iter().enumerate() {
        if *f {
            tris[k].swap(1, 2);
        }
    }
    // One fan around every vertex (no "bow-tie" vertices).
    let mut successor: Vec<Vec<(u32, u32)>> = vec![Vec::new(); nverts];
    for t in tris.iter() {
        successor[t[0] as usize].push((t[1], t[2]));
        successor[t[1] as usize].push((t[2], t[0]));
        successor[t[2] as usize].push((t[0], t[1]));
    }
    for (v, fan) in successor.iter().enumerate() {
        if fan.is_empty() {
            return Err(format!("boundary vertex {v} has no triangle"));
        }
        let mut next: HashMap<u32, u32> = HashMap::new();
        for &(a, b) in fan {
            if next.insert(a, b).is_some() {
                return Err(format!("boundary vertex {v} has a non-manifold link"));
            }
        }
        let (start, _) = fan[0];
        let mut cur = start;
        for _ in 0..fan.len() {
            cur = match next.get(&cur) {
                Some(&w) => w,
                None => return Err(format!("boundary vertex {v} has two fans")),
            };
        }
        if cur != start {
            return Err(format!("boundary vertex {v} has a broken fan"));
        }
    }
    // every vertex is used (indices are dense)
    let used: HashSet<u32> = tris.iter().flat_map(|t| t.iter().copied()).collect();
    if used.len() != nverts {
        return Err("a boundary vertex is not used by any triangle".to_string());
    }
    Ok(())
}

#[inline]
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
