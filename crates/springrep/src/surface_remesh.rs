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
//! 3. mesh the face's `Domain2D` with [`FrontalDelaunay2D`] under a
//!    parameter-space curvature-adaptive size field;
//! 4. map the 2-D nodes back through `Surface::eval`, reusing the shared
//!    boundary nodes, and stitch the faces into one closed shell.
//!
//! A face that cannot be remeshed falls back to `mesh_polygon` on its outer
//! loop; if the result is not a closed shell, the whole surface falls back to
//! the kernel display tessellation. [`RemeshReport`] records what happened.

use std::collections::HashMap;

use glam::DVec3;
use rmsh_algo::{
    Domain2D, FrontalDelaunay2D, MeshParams, Mesher2D, Polygon2D, SizeField, mesh_polygon,
};
use rmsh_model::{Element, ElementType, Mesh, Node};
use springrep::geom::Surface;
use springrep::math::Vec2;
use springrep::topo::FaceId;

use crate::geometry_source::principal_curvatures_of;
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
    /// Curvature sizing: `h = curvature_factor / k_max`.
    pub curvature_factor: f64,
    /// Lower clamp on the target size.
    pub min_size: f64,
    /// Upper clamp on the target size.
    pub max_size: f64,
    /// The sphere strategy (only used for a sphere face).
    pub sphere_strategy: SphereStrategy,
}

impl RemeshOptions {
    /// Uniform sizing with curvature refinement bounded to `[h/10, 2h]`.
    pub fn with_size(element_size: f64) -> Self {
        RemeshOptions {
            element_size,
            curvature_factor: element_size,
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

    fn validate(&self) -> Result<()> {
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
}

impl SizeField for FaceSizeField {
    fn size_at(&self, p: DVec3) -> f64 {
        // The 2-D mesher passes (u, v, 0); the surface is evaluated there.
        let k = principal_curvatures_of(&self.surface, Vec2::new(p.x, p.y))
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
struct EdgeSamples {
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

    pub(crate) fn into_mesh(self, triangles: Vec<[u64; 3]>) -> Mesh {
        let mut mesh = Mesh::new();
        for node in self.nodes {
            mesh.add_node(node);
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

    pub(crate) fn position(&self, id: u64) -> [f64; 3] {
        let node = &self.nodes[(id - 1) as usize];
        [node.position.x, node.position.y, node.position.z]
    }
}

/// A face's boundary in `(u, v)`, plus the shared node of each boundary point.
struct FaceBoundary {
    domain: Domain2D,
    node_of_uv: HashMap<(u64, u64), u64>,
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
    let edges = sample_edges(shape, options, &mut registry);

    let mut triangles: Vec<[u64; 3]> = Vec::new();
    let mut report = RemeshReport {
        face_count: shape.face_ids().count(),
        ..Default::default()
    };
    let mut failed = false;

    for face in shape.face_ids() {
        let Some(boundary) = face_boundary(shape, face, &edges) else {
            failed = true;
            report.fallback.push(face.index());
            continue;
        };
        let surface = shape.face(face).surface.clone();
        let field = FaceSizeField {
            surface: surface.clone(),
            uniform: options.element_size,
            factor: options.curvature_factor,
            h_min: options.min_size,
            h_max: options.max_size,
        };
        let params = MeshParams {
            element_size: options.element_size,
            min_size: options.min_size,
            max_size: options.max_size,
            optimize_passes: 3,
        };
        match FrontalDelaunay2D::new()
            .with_size_field(&field)
            .mesh_2d(&boundary.domain, &params)
        {
            Ok(mesh2d) => {
                triangles.extend(map_face(
                    &mesh2d,
                    &surface,
                    shape.face(face).reversed,
                    &boundary.node_of_uv,
                    &mut registry,
                ));
                report.remeshed.push(face.index());
            }
            Err(_) => {
                // Per-face fallback: a constrained triangulation of the outer
                // loop with a uniform size (no holes).
                let outer = boundary.domain.boundaries.first().cloned();
                let mut recovered = false;
                if boundary.domain.boundaries.len() == 1 {
                    if let Some(outer) = outer {
                        let polygon = Polygon2D::new(outer);
                        if let Ok(mesh2d) = mesh_polygon(&polygon, options.element_size) {
                            triangles.extend(map_face(
                                &mesh2d,
                                &surface,
                                shape.face(face).reversed,
                                &boundary.node_of_uv,
                                &mut registry,
                            ));
                            recovered = true;
                        }
                    }
                }
                report.fallback.push(face.index());
                if !recovered {
                    failed = true;
                }
            }
        }
    }

    if failed || !is_closed(&triangles) {
        let mesh = crate::mesh::surface_mesh(shape, crate::mesh::default_deflection(shape))?;
        report.whole_surface_fallback = true;
        report.triangles = mesh.elements.len();
        return Ok((mesh, report));
    }

    report.triangles = triangles.len();
    Ok((registry.into_mesh(triangles), report))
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

/// Sample every edge once, sharing vertex nodes and interior samples between
/// the adjacent faces.
fn sample_edges(
    shape: &Solid,
    options: &RemeshOptions,
    registry: &mut NodeRegistry,
) -> HashMap<u32, EdgeSamples> {
    // Every vertex is one global node, so the edges meeting there share it.
    let mut vertex_nodes: HashMap<u32, u64> = HashMap::new();
    for v in shape.vertex_ids() {
        let p = shape.vertex(v).point;
        vertex_nodes.insert(v.index() as u32, registry.add([p.x, p.y, p.z]));
    }

    let mut out = HashMap::new();
    for e in shape.edge_ids() {
        let edge = shape.edge(e);
        if edge.curve.is_none() {
            let id = *vertex_nodes
                .get(&(edge.start.index() as u32))
                .expect("vertex node");
            out.insert(
                e.index() as u32,
                EdgeSamples {
                    ts: vec![(edge.range.0 + edge.range.1) * 0.5],
                    nodes: vec![id],
                },
            );
            continue;
        }
        let curve = edge.curve.as_ref().expect("checked non-degenerate");
        let length = springrep::measure::edge_length(shape, e);
        let mid = (edge.range.0 + edge.range.1) * 0.5;
        let mid_point = curve.eval(mid);
        let mut h = options.element_size;
        for &c in shape.edge_uses(e) {
            let face = shape.coedge_face(c);
            let surface = &shape.face(face).surface;
            let uv = surface.project(mid_point);
            let field = FaceSizeField {
                surface: surface.clone(),
                uniform: options.element_size,
                factor: options.curvature_factor,
                h_min: options.min_size,
                h_max: options.max_size,
            };
            h = h.min(field.size_at(DVec3::new(uv.x, uv.y, 0.0)));
        }
        let n = ((length / h) * (1.0 + 1.0e-9)).ceil().max(1.0) as usize;
        let n = n.min(100_000);
        let start_node = *vertex_nodes
            .get(&(edge.start.index() as u32))
            .expect("start vertex node");
        let end_node = *vertex_nodes
            .get(&(edge.end.index() as u32))
            .expect("end vertex node");
        let mut ts = Vec::with_capacity(n + 1);
        let mut nodes = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let t = edge.range.0 + (edge.range.1 - edge.range.0) * i as f64 / n as f64;
            ts.push(t);
            let node = if i == 0 {
                start_node
            } else if i == n {
                end_node
            } else {
                let p = curve.eval(t);
                registry.add([p.x, p.y, p.z])
            };
            nodes.push(node);
        }
        out.insert(e.index() as u32, EdgeSamples { ts, nodes });
    }
    out
}

/// Build a face's `(u, v)` boundary loops from the shared edge samples.
fn face_boundary(
    shape: &Solid,
    face: FaceId,
    edges: &HashMap<u32, EdgeSamples>,
) -> Option<FaceBoundary> {
    let f = shape.face(face);
    let mut boundaries: Vec<Vec<[f64; 2]>> = Vec::new();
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
        for (p, id) in uv.iter().zip(nodes.iter()) {
            node_of_uv.insert((p.x.to_bits(), p.y.to_bits()), *id);
        }
        boundaries.push(uv.into_iter().map(|p| [p.x, p.y]).collect());
    }

    Some(FaceBoundary {
        domain: Domain2D { boundaries },
        node_of_uv,
    })
}

/// Drop consecutive duplicate boundary points (by node id or exact UV) and a
/// duplicated closing point.
fn dedup_loop(uv: Vec<Vec2>, nodes: Vec<u64>) -> (Vec<Vec2>, Vec<u64>) {
    let mut out_uv: Vec<Vec2> = Vec::with_capacity(uv.len());
    let mut out_nodes: Vec<u64> = Vec::with_capacity(nodes.len());
    for (p, n) in uv.into_iter().zip(nodes.into_iter()) {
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

/// The signed area of a `(u, v)` polygon (positive for CCW).
fn signed_area(poly: &[Vec2]) -> f64 {
    let mut area = 0.0;
    for i in 0..poly.len() {
        let p = poly[i];
        let q = poly[(i + 1) % poly.len()];
        area += p.x * q.y - q.x * p.y;
    }
    area * 0.5
}

/// Map a 2-D face mesh to 3-D, reusing the shared boundary nodes and
/// orienting every triangle against the face's outward normal.
fn map_face(
    mesh2d: &Mesh,
    surface: &Surface,
    reversed: bool,
    boundary: &HashMap<(u64, u64), u64>,
    registry: &mut NodeRegistry,
) -> Vec<[u64; 3]> {
    let mut node_ids: Vec<u64> = mesh2d.nodes.keys().copied().collect();
    node_ids.sort_unstable();
    let mut map: HashMap<u64, u64> = HashMap::with_capacity(node_ids.len());
    let mut uv_of: HashMap<u64, [f64; 2]> = HashMap::with_capacity(node_ids.len());
    for id in node_ids {
        let node = &mesh2d.nodes[&id];
        let uv = [node.position.x, node.position.y];
        uv_of.insert(id, uv);
        let key = (uv[0].to_bits(), uv[1].to_bits());
        let gid = if let Some(&g) = boundary.get(&key) {
            g
        } else {
            let p = surface.eval(uv[0], uv[1]);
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
        let p0 = registry.position(a);
        let p1 = registry.position(b);
        let p2 = registry.position(c);
        let normal = cross(sub(p1, p0), sub(p2, p0));
        let uv = [
            (uv_of[&element.node_ids[0]][0]
                + uv_of[&element.node_ids[1]][0]
                + uv_of[&element.node_ids[2]][0])
                / 3.0,
            (uv_of[&element.node_ids[0]][1]
                + uv_of[&element.node_ids[1]][1]
                + uv_of[&element.node_ids[2]][1])
                / 3.0,
        ];
        let natural = surface.normal(uv[0], uv[1]);
        let outward = if reversed {
            [-natural.x, -natural.y, -natural.z]
        } else {
            [natural.x, natural.y, natural.z]
        };
        let dot = normal[0] * outward[0] + normal[1] * outward[1] + normal[2] * outward[2];
        if dot < 0.0 {
            triangles.push([a, c, b]);
        } else {
            triangles.push([a, b, c]);
        }
    }
    triangles
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Every undirected edge is shared by exactly two triangles.
fn is_closed(triangles: &[[u64; 3]]) -> bool {
    if triangles.is_empty() {
        return false;
    }
    let mut edges: HashMap<(u64, u64), u32> = HashMap::new();
    for t in triangles {
        for k in 0..3 {
            let a = t[k];
            let b = t[(k + 1) % 3];
            let key = if a < b { (a, b) } else { (b, a) };
            *edges.entry(key).or_insert(0) += 1;
        }
    }
    edges.values().all(|&count| count == 2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use springrep::math::{Frame, Vec3};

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
        };
        // k = 1 on a unit sphere, so h = min(0.4, 0.4/1) = 0.4.
        assert!((field.size_at(DVec3::new(0.0, 0.0, 0.0)) - 0.4).abs() < 1.0e-12);
    }
}
