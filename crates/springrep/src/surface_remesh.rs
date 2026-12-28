//! Per-face parametric surface remeshing.
//!
//! A kernel display tessellation is watertight but not necessarily a quality
//! surface mesh. This module remeshes each CAD face in its `(u, v)` parameter
//! domain:
//!
//! 1. sample every topological **edge once** (shared by its faces), so the
//!    faces meet on identical boundary nodes;
//! 2. build each face's boundary loops in `(u, v)` from those shared samples,
//!    collapsing degenerate edges (poles) to a single vertex;
//! 3. mesh the face's `Domain2D` with [`FrontalDelaunay2D`] in a plane
//!    where lengths are (nearly) those on the surface (`PlaneMap`), under a
//!    curvature-adaptive size field, leaving the shared boundary as it is;
//! 4. map the 2-D nodes back through `Surface::eval`, reusing the shared
//!    boundary nodes, and stitch the faces into one closed shell.
//!
//! A face that cannot be remeshed falls back to `mesh_polygon` on its outer
//! loop; if the result is not a closed shell, the whole surface falls back to
//! the kernel display tessellation. [`RemeshReport`] records what happened.

use std::collections::{HashMap, HashSet};

use glam::DVec3;
use rmsh_algo::{
    Domain2D, FrontalDelaunay2D, MeshParams, Mesher2D, Polygon2D, SizeField, mesh_polygon,
};
use rmsh_model::{Element, ElementType, Mesh, Node};
use springrep::geom::Surface;
use springrep::math::{Vec2, Vec3};
use springrep::topo::{EdgeId, FaceId, VertexId};

use crate::geometry_source::principal_curvatures_of;
use crate::plane_map::{PlaneMap, signed_area};
use crate::surface_improve::{self, Patch};
use crate::{Result, Solid, SpringrepError};

/// How a sphere (a face with degenerate pole edges) is remeshed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SphereStrategy {
    /// Try [`SphereStrategy::CubeSphere`], then [`SphereStrategy::BandCaps`].
    Auto,
    /// Six pole-free cube patches (cube-sphere).
    CubeSphere,
    /// A lat-long band plus two pole-cap fans.
    BandCaps,
    /// Two hemispheres split at the equator, each with a pole cap.
    EquatorSplit,
}

/// Controls [`surface_remesh`].
#[derive(Clone, Debug)]
pub struct RemeshOptions {
    /// The uniform target edge length.
    pub element_size: f64,
    /// Curvature sizing: `h = curvature_factor / k_max`, the angle in radians
    /// an element spans on a circle.
    pub curvature_factor: f64,
    /// Lower clamp on the target size.
    pub min_size: f64,
    /// Upper clamp on the target size.
    pub max_size: f64,
    /// The sphere strategy (only used for a sphere face).
    pub sphere_strategy: SphereStrategy,
}

impl RemeshOptions {
    /// Uniform sizing with about 12 elements around a full circle where that is
    /// finer, bounded to `[h/10, 2h]`.
    pub fn with_size(element_size: f64) -> Self {
        RemeshOptions {
            element_size,
            curvature_factor: 0.5,
            min_size: element_size / 10.0,
            max_size: element_size * 2.0,
            sphere_strategy: SphereStrategy::Auto,
        }
    }

    /// Override the sphere strategy.
    pub fn with_sphere_strategy(mut self, strategy: SphereStrategy) -> Self {
        self.sphere_strategy = strategy;
        self
    }

    pub(crate) fn validate(&self) -> Result<()> {
        if !(self.element_size > 0.0
            && self.min_size > 0.0
            && self.max_size >= self.min_size
            && self.curvature_factor > 0.0)
        {
            return Err(SpringrepError::Remesh(
                "element_size, min_size and curvature_factor must be positive, max_size >= min_size"
                    .into(),
            ));
        }
        Ok(())
    }
}

impl Default for RemeshOptions {
    fn default() -> Self {
        RemeshOptions::with_size(0.25)
    }
}

/// What [`surface_remesh`] did.
#[derive(Clone, Debug, Default)]
pub struct RemeshReport {
    /// The number of faces in the shape.
    pub face_count: usize,
    /// Face indices remeshed with the parameter-space mesher.
    pub remeshed: Vec<usize>,
    /// Face indices that used a fallback (per-face or whole-surface).
    pub fallback: Vec<usize>,
    /// Whether the whole surface fell back to the display tessellation.
    pub whole_surface_fallback: bool,
    /// The number of triangles in the returned surface.
    pub triangles: usize,
}

/// The parameter-space curvature-adaptive size field of one face.
#[derive(Clone, Debug)]
struct FaceSizeField {
    surface: Surface,
    uniform: f64,
    factor: f64,
    h_min: f64,
    h_max: f64,
    map: PlaneMap,
}

impl SizeField for FaceSizeField {
    fn size_at(&self, p: DVec3) -> f64 {
        let p = [p.x, p.y];
        let uv = self.map.to_uv(&self.surface, p);
        self.length_at(uv) * self.map.stretch(&self.surface, p)
    }
}

impl FaceSizeField {
    /// The target edge length on the surface at `uv`.
    fn length_at(&self, uv: Vec2) -> f64 {
        let k = principal_curvatures_of(&self.surface, uv)
            .map(|[a, b]| a.abs().max(b.abs()))
            .unwrap_or(0.0);
        let h_curv = if k > 1.0e-12 {
            self.factor / k
        } else {
            self.h_max
        };
        self.uniform.min(h_curv).clamp(self.h_min, self.h_max)
    }
}

/// One topological edge's shared samples.
#[derive(Clone)]
pub(crate) struct EdgeSamples {
    ts: Vec<f64>,
    nodes: Vec<u64>,
}

/// A node registry: global node ids and the nodes themselves.
#[derive(Default)]
pub(crate) struct NodeRegistry {
    nodes: Vec<Node>,
    next: u64,
}

impl NodeRegistry {
    pub(crate) fn new() -> Self {
        NodeRegistry {
            nodes: Vec::new(),
            next: 1,
        }
    }

    pub(crate) fn add(&mut self, p: [f64; 3]) -> u64 {
        let id = self.next;
        self.next += 1;
        self.nodes.push(Node::new(id, p[0], p[1], p[2]));
        id
    }

    /// The mesh of `triangles`, with the nodes they use.
    pub(crate) fn mesh_of(&self, triangles: Vec<[u64; 3]>) -> Mesh {
        let mut mesh = Mesh::new();
        // improving a face can leave nodes without a triangle
        let used: HashSet<u64> = triangles.iter().flatten().copied().collect();
        for node in self.nodes.iter().filter(|n| used.contains(&n.id)) {
            mesh.add_node(node.clone());
        }
        for (i, t) in triangles.into_iter().enumerate() {
            mesh.add_element(Element::new(
                i as u64 + 1,
                ElementType::Triangle3,
                vec![t[0], t[1], t[2]],
            ));
        }
        mesh
    }

    pub(crate) fn next_id(&self) -> u64 {
        self.next
    }

    fn set_position(&mut self, id: u64, [x, y, z]: [f64; 3]) {
        self.nodes[(id - 1) as usize] = Node::new(id, x, y, z);
    }

    pub(crate) fn position(&self, id: u64) -> [f64; 3] {
        let node = &self.nodes[(id - 1) as usize];
        [node.position.x, node.position.y, node.position.z]
    }
}

/// A face's boundary in `(u, v)`, plus the shared node of each boundary point.
struct FaceBoundary {
    /// The boundary loops in the plane of `map`.
    domain: Domain2D,
    /// The shared node of each boundary point, by the bits of the point.
    node_of_uv: HashMap<(u64, u64), u64>,
    map: PlaneMap,
}

/// Remesh every face of `shape` in its parameter domain and stitch the result
/// into one closed surface.
pub fn surface_remesh(shape: &Solid, options: &RemeshOptions) -> Result<(Mesh, RemeshReport)> {
    options.validate()?;
    if shape.face_ids().next().is_none() {
        return Err(SpringrepError::EmptyShape);
    }

    // A single sphere face with degenerate pole edges is remeshed by one of
    // the dedicated sphere strategies.
    let faces: Vec<FaceId> = shape.face_ids().collect();
    if faces.len() == 1 {
        let face = shape.face(faces[0]);
        if let Surface::Sphere(sphere) = &face.surface {
            let has_pole = face.loops.iter().any(|&lp| {
                shape
                    .lp(lp)
                    .coedges
                    .iter()
                    .any(|&c| shape.edge(shape.coedge(c).edge).curve.is_none())
            });
            if has_pole {
                let center = [
                    sphere.frame.origin.x,
                    sphere.frame.origin.y,
                    sphere.frame.origin.z,
                ];
                return crate::sphere_patches::remesh_sphere(
                    &face.surface,
                    center,
                    sphere.radius,
                    options,
                );
            }
        }
    }

    let mut registry = NodeRegistry::new();
    let edges = sample_edges(&[shape], &[], options, &mut registry).remove(0);

    let mut triangles: Vec<[u64; 3]> = Vec::new();
    let mut report = RemeshReport {
        face_count: shape.face_ids().count(),
        ..Default::default()
    };
    let mut failed = false;

    for face in shape.face_ids() {
        match mesh_face(shape, face, &edges, options, &mut registry) {
            Some(meshed) => {
                triangles.extend(meshed.triangles);
                if meshed.fallback {
                    report.fallback.push(face.index());
                } else {
                    report.remeshed.push(face.index());
                }
            }
            None => {
                failed = true;
                report.fallback.push(face.index());
            }
        }
    }

    if failed || !matches_boundary(&triangles, &open_boundary(shape, &edges)) {
        let mesh = crate::mesh::surface_mesh(shape, crate::mesh::default_deflection(shape))?;
        report.whole_surface_fallback = true;
        report.triangles = mesh.elements.len();
        return Ok((mesh, report));
    }

    report.triangles = triangles.len();
    Ok((registry.mesh_of(triangles), report))
}

pub(crate) struct FaceMesh {
    pub(crate) triangles: Vec<[u64; 3]>,
    /// Whether the size field was ignored to get a mesh at all.
    fallback: bool,
}

/// Mesh one face between the shared samples of its edges.
pub(crate) fn mesh_face(
    shape: &Solid,
    face: FaceId,
    edges: &EdgeMap,
    options: &RemeshOptions,
    registry: &mut NodeRegistry,
) -> Option<FaceMesh> {
    let boundary = face_boundary(shape, face, edges)?;
    let surface = shape.face(face).surface.clone();
    let reversed = shape.face(face).reversed;
    let field = FaceSizeField {
        surface: surface.clone(),
        uniform: options.element_size,
        factor: options.curvature_factor,
        h_min: options.min_size,
        h_max: options.max_size,
        map: boundary.map,
    };
    let params = MeshParams {
        element_size: options.element_size,
        // the field clamps on the surface; leave room for its stretch
        min_size: options.min_size * 0.2,
        max_size: options.max_size * 4.0,
        optimize_passes: 3,
    };
    if let Ok(mesh2d) = FrontalDelaunay2D::new()
        .with_size_field(&field)
        .with_fixed_boundary()
        .mesh_2d(&boundary.domain, &params)
    {
        let mapped = map_face(&mesh2d, &surface, reversed, &boundary, registry);
        return Some(FaceMesh {
            triangles: improve_face(mapped, &field, reversed, registry),
            fallback: false,
        });
    }
    // A constrained triangulation of the outer loop with a uniform size.
    let [outer] = boundary.domain.boundaries.as_slice() else {
        return None;
    };
    let mesh2d = mesh_polygon(&Polygon2D::new(outer.clone()), options.element_size).ok()?;
    Some(FaceMesh {
        triangles: map_face(&mesh2d, &surface, reversed, &boundary, registry),
        fallback: true,
    })
}

/// Remesh the surface, then fill the closed shell with tetrahedra.
pub fn volume_mesh_remeshed(
    shape: &Solid,
    params: &MeshParams,
    options: &RemeshOptions,
) -> Result<Mesh> {
    let (surface, _report) = surface_remesh(shape, options)?;
    Ok(rmsh_algo::volume_mesh_from_surface(&surface, params)?)
}

/// The samples of a shape's edges, by edge index.
pub(crate) type EdgeMap = HashMap<u32, EdgeSamples>;

/// An edge of one of several shapes.
pub(crate) type PartEdge = (usize, EdgeId);

/// Sample every edge once, sharing vertex nodes and interior samples between
/// the adjacent faces. The two edges of a pair in `twins` are the same curve
/// over the same range in two shapes, and share their samples.
pub(crate) fn sample_edges(
    shapes: &[&Solid],
    twins: &[(PartEdge, PartEdge)],
    options: &RemeshOptions,
    registry: &mut NodeRegistry,
) -> Vec<EdgeMap> {
    let mut edge_sets = Sets::default();
    let mut vertex_sets = Sets::default();
    for &((i, e), (j, f)) in twins {
        edge_sets.join((i, e.index()), (j, f.index()));
        let (a, b) = (shapes[i].edge(e), shapes[j].edge(f));
        vertex_sets.join((i, a.start.index()), (j, b.start.index()));
        vertex_sets.join((i, a.end.index()), (j, b.end.index()));
    }

    // Every vertex is one global node, so the edges meeting there share it.
    let mut vertex_nodes: HashMap<(usize, usize), u64> = HashMap::new();
    for (i, shape) in shapes.iter().enumerate() {
        for v in shape.vertex_ids() {
            let p = shape.vertex(v).point;
            vertex_nodes
                .entry(vertex_sets.root((i, v.index())))
                .or_insert_with(|| registry.add([p.x, p.y, p.z]));
        }
    }

    // The finest size any face asks for along the edge.
    let mut sizes: HashMap<(usize, usize), f64> = HashMap::new();
    for (i, shape) in shapes.iter().enumerate() {
        for e in shape.edge_ids() {
            let h = edge_size(shape, e, options);
            let size = sizes.entry(edge_sets.root((i, e.index()))).or_insert(h);
            *size = size.min(h);
        }
    }

    let mut samples: HashMap<(usize, usize), EdgeSamples> = HashMap::new();
    let mut out = Vec::with_capacity(shapes.len());
    for (i, shape) in shapes.iter().enumerate() {
        let mut map = EdgeMap::new();
        for e in shape.edge_ids() {
            let root = edge_sets.root((i, e.index()));
            let shared = samples.entry(root).or_insert_with(|| {
                let edge = shape.edge(e);
                let node = |v: VertexId| vertex_nodes[&vertex_sets.root((i, v.index()))];
                let ends = [node(edge.start), node(edge.end)];
                sample_edge(shape, e, sizes[&root], ends, registry)
            });
            map.insert(e.index() as u32, shared.clone());
        }
        out.push(map);
    }
    out
}

/// Disjoint sets of the edges or vertices of several shapes; the root is the
/// smallest member.
#[derive(Default)]
struct Sets(HashMap<(usize, usize), (usize, usize)>);

impl Sets {
    fn root(&self, mut x: (usize, usize)) -> (usize, usize) {
        while let Some(&parent) = self.0.get(&x) {
            x = parent;
        }
        x
    }

    fn join(&mut self, a: (usize, usize), b: (usize, usize)) {
        let (a, b) = (self.root(a), self.root(b));
        if a != b {
            self.0.insert(a.max(b), a.min(b));
        }
    }
}

/// The size the faces of `shape` ask for along the edge `e`.
fn edge_size(shape: &Solid, e: EdgeId, options: &RemeshOptions) -> f64 {
    let edge = shape.edge(e);
    let mut h = options.element_size;
    let Some(curve) = &edge.curve else {
        return h;
    };
    let mid_point = curve.eval((edge.range.0 + edge.range.1) * 0.5);
    for &c in shape.edge_uses(e) {
        let surface = &shape.face(shape.coedge_face(c)).surface;
        let field = FaceSizeField {
            surface: surface.clone(),
            uniform: options.element_size,
            factor: options.curvature_factor,
            h_min: options.min_size,
            h_max: options.max_size,
            map: PlaneMap::Scale([1.0; 2]),
        };
        h = h.min(field.length_at(surface.project(mid_point)));
    }
    h
}

/// Sample one edge at the spacing `h` between the nodes of its ends.
fn sample_edge(
    shape: &Solid,
    e: EdgeId,
    h: f64,
    [start, end]: [u64; 2],
    registry: &mut NodeRegistry,
) -> EdgeSamples {
    let edge = shape.edge(e);
    let (t0, t1) = edge.range;
    let Some(curve) = &edge.curve else {
        return EdgeSamples {
            ts: vec![(t0 + t1) * 0.5],
            nodes: vec![start],
        };
    };
    let length = springrep::measure::edge_length(shape, e);
    let n = ((length / h) * (1.0 + 1.0e-9)).ceil().max(1.0) as usize;
    let n = n.min(100_000);
    let ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect();
    let mut nodes = vec![start];
    for &t in &ts[1..n] {
        let p = curve.eval(t);
        nodes.push(registry.add([p.x, p.y, p.z]));
    }
    nodes.push(end);
    EdgeSamples { ts, nodes }
}

/// Build a face's `(u, v)` boundary loops from the shared edge samples.
fn face_boundary(shape: &Solid, face: FaceId, edges: &EdgeMap) -> Option<FaceBoundary> {
    let f = shape.face(face);
    let mut loops: Vec<(Vec<Vec2>, Vec<u64>)> = Vec::new();
    let mut node_of_uv: HashMap<(u64, u64), u64> = HashMap::new();

    for (li, &lp_id) in f.loops.iter().enumerate() {
        let lp = shape.lp(lp_id);
        let mut uv: Vec<Vec2> = Vec::new();
        let mut nodes: Vec<u64> = Vec::new();
        for &c in &lp.coedges {
            let co = shape.coedge(c);
            let edge = shape.edge(co.edge);
            let samples = edges.get(&(co.edge.index() as u32))?;
            if edge.curve.is_none() {
                let mid = (edge.range.0 + edge.range.1) * 0.5;
                let uvs = shape.coedge_uvs(c, &[mid]);
                let p = *uvs.first()?;
                uv.push(p);
                nodes.push(samples.nodes[0]);
            } else {
                let mut ts = samples.ts.clone();
                let mut ids = samples.nodes.clone();
                if co.reversed {
                    ts.reverse();
                    ids.reverse();
                }
                let uvs = shape.coedge_uvs(c, &ts);
                let count = uvs.len().saturating_sub(1);
                for i in 0..count {
                    uv.push(uvs[i]);
                    nodes.push(ids[i]);
                }
            }
        }
        let (uv, nodes) = dedup_loop(uv, nodes);
        if uv.len() < 3 {
            return None;
        }
        let mut uv = uv;
        let mut nodes = nodes;
        let want_ccw = li == 0;
        if (signed_area(&uv) > 0.0) != want_ccw {
            uv.reverse();
            nodes.reverse();
        }
        loops.push((uv, nodes));
    }

    let map = PlaneMap::of(&f.surface, &loops);
    let mut boundaries: Vec<Vec<[f64; 2]>> = Vec::new();
    for (uv, nodes) in loops {
        let ring: Vec<[f64; 2]> = uv
            .into_iter()
            .map(|p| map.to_plane(&f.surface, p))
            .collect();
        for (p, id) in ring.iter().zip(nodes) {
            node_of_uv.insert((p[0].to_bits(), p[1].to_bits()), id);
        }
        boundaries.push(ring);
    }

    Some(FaceBoundary {
        domain: Domain2D { boundaries },
        node_of_uv,
        map,
    })
}

/// Drop consecutive duplicate boundary points (by node id or exact UV) and a
/// duplicated closing point.
fn dedup_loop(uv: Vec<Vec2>, nodes: Vec<u64>) -> (Vec<Vec2>, Vec<u64>) {
    let mut out_uv: Vec<Vec2> = Vec::with_capacity(uv.len());
    let mut out_nodes: Vec<u64> = Vec::with_capacity(nodes.len());
    for (p, n) in uv.into_iter().zip(nodes) {
        if let (Some(&last_uv), Some(&last_n)) = (out_uv.last(), out_nodes.last()) {
            let same_uv =
                last_uv.x.to_bits() == p.x.to_bits() && last_uv.y.to_bits() == p.y.to_bits();
            if same_uv || last_n == n {
                continue;
            }
        }
        out_uv.push(p);
        out_nodes.push(n);
    }
    if out_uv.len() > 1 {
        let first = out_uv[0];
        let last = *out_uv.last().expect("non-empty");
        let same_uv =
            last.x.to_bits() == first.x.to_bits() && last.y.to_bits() == first.y.to_bits();
        if same_uv || *out_nodes.last().expect("non-empty") == out_nodes[0] {
            out_uv.pop();
            out_nodes.pop();
        }
    }
    (out_uv, out_nodes)
}

/// Faces whose smallest angle (degrees) is below this are remeshed again on the
/// surface itself.
const POOR_ANGLE_DEG: f64 = 30.0;

/// Remesh a curved face on its surface when the plane it was meshed in left
/// poor triangles; the face boundary stays.
fn improve_face(
    triangles: Vec<[u64; 3]>,
    field: &FaceSizeField,
    reversed: bool,
    registry: &mut NodeRegistry,
) -> Vec<[u64; 3]> {
    if matches!(field.surface, Surface::Plane(_)) {
        return triangles;
    }
    let mut ids: Vec<u64> = triangles.iter().flatten().copied().collect();
    ids.sort_unstable();
    ids.dedup();
    let local: HashMap<u64, u32> = ids.iter().copied().zip(0..).collect();
    let point = |id: &u64| {
        let [x, y, z] = registry.position(*id);
        Vec3::new(x, y, z)
    };
    let patch = Patch {
        points: ids.iter().map(point).collect(),
        triangles: triangles.iter().map(|t| t.map(|id| local[&id])).collect(),
    };
    if surface_improve::min_angle(&patch) >= POOR_ANGLE_DEG {
        return triangles;
    }
    // the tip of a cone is a point of the shape, not of the mesh
    let pinned: Vec<u32> = (0u32..)
        .zip(&patch.points)
        .filter(|(_, p)| matches!(&field.surface, Surface::Cone(c) if on_axis(c, **p)))
        .map(|(v, _)| v)
        .collect();
    let size = |p: Vec3| field.length_at(field.surface.project(p));
    let outward = if reversed { -1.0 } else { 1.0 };
    let Some(better) = surface_improve::improve(
        &patch,
        &field.surface,
        outward,
        &pinned,
        &size,
        POOR_ANGLE_DEG,
    ) else {
        return triangles;
    };
    for (i, p) in better.points.iter().enumerate() {
        match ids.get(i) {
            Some(&id) => registry.set_position(id, [p.x, p.y, p.z]),
            None => ids.push(registry.add([p.x, p.y, p.z])),
        }
    }
    let global = better.triangles.iter();
    global.map(|t| t.map(|v| ids[v as usize])).collect()
}

fn on_axis(cone: &springrep::geom::Cone, p: Vec3) -> bool {
    let d = p - cone.frame.origin;
    (d - cone.frame.z * d.dot(cone.frame.z)).norm() < 1.0e-9 * (1.0 + d.norm())
}

/// Map a 2-D face mesh to 3-D, reusing the shared boundary nodes and
/// orienting every triangle against the face's outward normal.
fn map_face(
    mesh2d: &Mesh,
    surface: &Surface,
    reversed: bool,
    boundary: &FaceBoundary,
    registry: &mut NodeRegistry,
) -> Vec<[u64; 3]> {
    let mut node_ids: Vec<u64> = mesh2d.nodes.keys().copied().collect();
    node_ids.sort_unstable();
    let mut map: HashMap<u64, u64> = HashMap::with_capacity(node_ids.len());
    for id in node_ids {
        let node = &mesh2d.nodes[&id];
        let p = [node.position.x, node.position.y];
        let key = (p[0].to_bits(), p[1].to_bits());
        let gid = if let Some(&g) = boundary.node_of_uv.get(&key) {
            g
        } else {
            let uv = boundary.map.to_uv(surface, p);
            let p = surface.eval(uv.x, uv.y);
            registry.add([p.x, p.y, p.z])
        };
        map.insert(id, gid);
    }

    let mut triangles = Vec::new();
    for element in &mesh2d.elements {
        if element.node_ids.len() != 3 {
            continue;
        }
        let (Some(&a), Some(&b), Some(&c)) = (
            map.get(&element.node_ids[0]),
            map.get(&element.node_ids[1]),
            map.get(&element.node_ids[2]),
        ) else {
            continue;
        };
        let [p0, p1, p2] = [a, b, c].map(|id| DVec3::from(registry.position(id)));
        let normal = (p1 - p0).cross(p2 - p0);
        let corners = element.node_ids.iter().map(|id| mesh2d.nodes[id].position);
        let sum = corners.fold([0.0; 2], |s, p| [s[0] + p.x, s[1] + p.y]);
        let uv = boundary.map.to_uv(surface, [sum[0] / 3.0, sum[1] / 3.0]);
        let natural = surface.normal(uv.x, uv.y);
        let along = normal.dot(DVec3::new(natural.x, natural.y, natural.z));
        if (if reversed { -along } else { along }) < 0.0 {
            triangles.push([a, c, b]);
        } else {
            triangles.push([a, b, c]);
        }
    }
    triangles
}

/// The mesh edges along the free boundary of an open shape, the B-rep edges
/// that a single face uses. Empty for a solid.
fn open_boundary(shape: &Solid, edges: &EdgeMap) -> HashSet<(u64, u64)> {
    let mut out = HashSet::new();
    for e in shape.edge_ids() {
        if shape.edge_uses(e).len() == 1 && shape.edge(e).curve.is_some() {
            if let Some(samples) = edges.get(&(e.index() as u32)) {
                out.extend(samples.nodes.windows(2).map(|w| edge_key(w[0], w[1])));
            }
        }
    }
    out
}

fn edge_key(a: u64, b: u64) -> (u64, u64) {
    (a.min(b), a.max(b))
}

/// Every edge of `open` belongs to one triangle, every other edge to two.
pub(crate) fn matches_boundary(triangles: &[[u64; 3]], open: &HashSet<(u64, u64)>) -> bool {
    let mut edges: HashMap<(u64, u64), u32> = HashMap::new();
    for t in triangles {
        for k in 0..3 {
            *edges.entry(edge_key(t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
    }
    !edges.is_empty()
        && open.iter().all(|key| edges.contains_key(key))
        && edges
            .iter()
            .all(|(key, &count)| count == if open.contains(key) { 1 } else { 2 })
}

#[cfg(test)]
mod tests {
    use super::*;
    use springrep::math::Frame;

    #[test]
    fn signed_area_is_positive_for_ccw() {
        let ccw = vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(0.0, 1.0),
        ];
        let cw: Vec<Vec2> = ccw.iter().rev().copied().collect();
        assert!(signed_area(&ccw) > 0.0);
        assert!(signed_area(&cw) < 0.0);
    }

    #[test]
    fn plane_size_field_is_uniform() {
        let plane = Surface::Plane(springrep::geom::Plane {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        });
        let field = FaceSizeField {
            surface: plane,
            uniform: 0.4,
            factor: 0.4,
            h_min: 0.04,
            h_max: 0.8,
            map: PlaneMap::Scale([1.0; 2]),
        };
        assert!((field.size_at(DVec3::new(0.1, 0.2, 0.0)) - 0.4).abs() < 1.0e-12);
    }

    #[test]
    fn sphere_size_field_refines_by_curvature() {
        let sphere = Surface::Sphere(springrep::geom::Sphere {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            radius: 1.0,
        });
        let field = FaceSizeField {
            surface: sphere,
            uniform: 0.4,
            factor: 0.4,
            h_min: 0.04,
            h_max: 0.8,
            map: PlaneMap::Scale([1.0; 2]),
        };
        // k = 1 on a unit sphere, so h = min(0.4, 0.4/1) = 0.4.
        assert!((field.size_at(DVec3::new(0.0, 0.0, 0.0)) - 0.4).abs() < 1.0e-12);
    }

    /// Curved faces keep the shared edge samples, so the shell closes and has
    /// the requested size instead of falling back to the tessellation.
    #[test]
    fn curved_solids_are_remeshed_not_tessellated() {
        use crate::{boolean, primitives};
        let o = [0.0; 3];
        let block = primitives::box_solid(o, [1.0; 3]).unwrap();
        let ball = primitives::sphere([1.0; 3], 0.5).unwrap();
        let rod = primitives::cylinder([0.5, 0.5, -0.5], [0.0, 0.0, 2.0], 0.25).unwrap();
        let up = [0.0, 0.0, 1.0];
        let h = 0.3;
        for (name, solid) in [
            ("cylinder", primitives::cylinder(o, up, 0.5).unwrap()),
            ("cone", primitives::cone(o, up, 0.5, 0.0).unwrap()),
            ("frustum", primitives::cone(o, up, 0.5, 0.25).unwrap()),
            ("torus", primitives::torus(o, up, 1.0, 0.3).unwrap()),
            ("drilled block", boolean::difference(&block, &rod).unwrap()),
            ("block with rod", boolean::union(&block, &rod).unwrap()),
            (
                "block less ball",
                boolean::difference(&block, &ball).unwrap(),
            ),
            ("block and ball", boolean::union(&block, &ball).unwrap()),
        ] {
            let (mesh, report) = surface_remesh(&solid, &RemeshOptions::with_size(h)).unwrap();
            assert!(!report.whole_surface_fallback, "{name} fell back");
            assert!(report.fallback.is_empty(), "{name}: {:?}", report.fallback);
            if name == "block and ball" {
                let points = mesh
                    .elements
                    .iter()
                    .map(|e| [0, 1, 2].map(|k| mesh.nodes[&e.node_ids[k]].position));
                for [a, b, c] in points {
                    for (p, q, r) in [(a, b, c), (b, c, a), (c, a, b)] {
                        assert!((q - p).angle(&(r - p)).to_degrees() > 20.0);
                    }
                }
            }
            for e in &mesh.elements {
                for k in 0..3 {
                    let [p, q] = [k, (k + 1) % 3].map(|k| mesh.nodes[&e.node_ids[k]].position);
                    assert!(
                        (p - q).norm() < 2.0 * h,
                        "{name}: edge of {}",
                        (p - q).norm()
                    );
                }
            }
        }
    }

    #[test]
    fn plane_maps_invert_and_measure_lengths() {
        let frame = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let cone = Surface::Cone(springrep::geom::Cone {
            frame,
            radius: 0.5,
            half_angle: -0.4,
        });
        let sphere = Surface::Sphere(springrep::geom::Sphere { frame, radius: 2.0 });
        let ring = [[0.2, 0.1], [0.9, 0.1], [0.9, 0.7], [0.2, 0.7]].map(|[u, v]| Vec2::new(u, v));
        for surface in [cone, sphere] {
            let map = PlaneMap::of(&surface, &[(ring.to_vec(), vec![1, 2, 3, 4])]);
            assert!(!matches!(map, PlaneMap::Scale(_)));
            let uv = Vec2::new(0.5, 0.3);
            let p = map.to_plane(&surface, uv);
            let at = surface.eval(uv.x, uv.y);
            let back = map.to_uv(&surface, p);
            assert!(surface.eval(back.x, back.y).dist(at) < 1.0e-12);
            let step = 1.0e-5;
            for d in [Vec2::new(step, 0.0), Vec2::new(0.0, step)] {
                let next = Vec2::new(uv.x + d.x, uv.y + d.y);
                let q = map.to_plane(&surface, next);
                let ratio =
                    (q[0] - p[0]).hypot(q[1] - p[1]) / surface.eval(next.x, next.y).dist(at);
                assert!((ratio - map.stretch(&surface, p)).abs() < 1.0e-4);
            }
        }
    }
}
