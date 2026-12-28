//! Sphere remeshing strategies.
//!
//! A sphere is a single periodic face with two degenerate pole edges. A
//! `(u, v)` polygon cannot represent a collapsed pole without long degenerate
//! edges, so the generic per-face pipeline falls back. This module provides
//! three mature alternatives:
//!
//! - [`SphereStrategy::CubeSphere`]: six pole-free cube patches (cube-sphere);
//! - [`SphereStrategy::BandCaps`]: a lat-long band plus two pole caps;
//! - [`SphereStrategy::EquatorSplit`]: two hemispheres split at the equator,
//!   each a band with one pole cap, welded at the equator ring.
//!
//! The band and cap meshes use the sphere's own `(u, v)` parameterization and
//! the shared `FrontalDelaunay2D` face mesher (which already runs the Gmsh
//! relocate + swap optimization passes).

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use rmsh_algo::{Domain2D, FrontalDelaunay2D, MeshParams, Mesher2D};
use rmsh_model::{Element, ElementType, Mesh, Node};
use springrep::geom::Surface;

use crate::surface_remesh::{NodeRegistry, RemeshOptions, RemeshReport, SphereStrategy};
use crate::{Result, SpringrepError};

/// Where the lat-long band ends and the pole caps begin. Every parallel of the
/// band carries as many vertices as the equator, so they crowd toward the
/// poles; up to here their spacing shrinks by no more than a factor 0.71.
const CAP_LATITUDE: f64 = FRAC_PI_4;

/// Remesh a sphere face with the selected strategy.
pub(crate) fn remesh_sphere(
    surface: &Surface,
    center: [f64; 3],
    radius: f64,
    options: &RemeshOptions,
) -> Result<(Mesh, RemeshReport)> {
    let strategy = match options.sphere_strategy {
        SphereStrategy::Auto => SphereStrategy::CubeSphere,
        other => other,
    };
    let mesh = match strategy {
        SphereStrategy::CubeSphere => remesh_cube_sphere(center, radius, options)?,
        SphereStrategy::BandCaps => remesh_band_caps(surface, center, radius, options)?,
        SphereStrategy::EquatorSplit => remesh_equator_split(surface, center, radius, options)?,
        SphereStrategy::Auto => unreachable!("Auto resolved above"),
    };
    let report = RemeshReport {
        face_count: 1,
        remeshed: vec![0],
        fallback: Vec::new(),
        whole_surface_fallback: false,
        triangles: mesh.elements.len(),
    };
    Ok((mesh, report))
}

/// The six cube-face frames: `(w, u, v)` with `u x v = w` (outward).
fn cube_patch_axes(patch: usize) -> ([f64; 3], [f64; 3], [f64; 3]) {
    match patch {
        0 => ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        1 => ([-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
        2 => ([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        3 => ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        4 => ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        _ => ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]),
    }
}

/// A CCW square boundary in `(s, t)`, `n` segments per side.
fn square_boundary(n: usize) -> Vec<[f64; 2]> {
    let mut p = Vec::with_capacity(4 * n);
    for i in 0..n {
        p.push([-1.0 + 2.0 * i as f64 / n as f64, -1.0]);
    }
    for i in 0..n {
        p.push([1.0, -1.0 + 2.0 * i as f64 / n as f64]);
    }
    for i in 0..n {
        p.push([1.0 - 2.0 * i as f64 / n as f64, 1.0]);
    }
    for i in 0..n {
        p.push([-1.0, 1.0 - 2.0 * i as f64 / n as f64]);
    }
    p
}

fn cube_to_sphere(
    center: [f64; 3],
    radius: f64,
    w: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    s: f64,
    t: f64,
) -> [f64; 3] {
    let c = [
        w[0] + s * u[0] + t * v[0],
        w[1] + s * u[1] + t * v[1],
        w[2] + s * u[2] + t * v[2],
    ];
    let n = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    [
        center[0] + radius * c[0] / n,
        center[1] + radius * c[1] / n,
        center[2] + radius * c[2] / n,
    ]
}

fn remesh_cube_sphere(center: [f64; 3], radius: f64, options: &RemeshOptions) -> Result<Mesh> {
    let h = options.element_size;
    // Sample the cube edges at half the target size so the 2-D mesher never
    // subdivides a shared boundary edge (which would break the weld).
    let n = ((4.0 / (h / radius)).ceil() as usize).max(8);
    let params = MeshParams {
        element_size: h / radius,
        min_size: options.min_size / radius,
        max_size: options.max_size / radius,
        optimize_passes: 3,
    };
    let boundary = square_boundary(n);
    let domain = Domain2D::from_outer(boundary);

    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    for patch in 0..6 {
        let (w, u, v) = cube_patch_axes(patch);
        let mesh2d = FrontalDelaunay2D::new()
            .mesh_2d(&domain, &params)
            .map_err(|e| SpringrepError::Remesh(format!("cube-sphere patch {patch}: {e}")))?;
        let mut map: HashMap<u64, u32> = HashMap::new();
        for (id, node) in nodes_by_id(&mesh2d) {
            let p = cube_to_sphere(center, radius, w, u, v, node.position.x, node.position.y);
            map.insert(id, positions.len() as u32);
            positions.push(p);
        }
        for element in &mesh2d.elements {
            if element.node_ids.len() != 3 {
                continue;
            }
            triangles.push([
                map[&element.node_ids[0]],
                map[&element.node_ids[1]],
                map[&element.node_ids[2]],
            ]);
        }
    }
    Ok(weld_mesh(&positions, &triangles))
}

/// The nodes in id order: `Mesh::nodes` is a hash map, and the numbering of the
/// output must not depend on its seed.
fn nodes_by_id(mesh: &Mesh) -> Vec<(u64, &Node)> {
    let mut nodes: Vec<(u64, &Node)> = mesh.nodes.iter().map(|(id, n)| (*id, n)).collect();
    nodes.sort_unstable_by_key(|(id, _)| *id);
    nodes
}

/// Weld vertices by quantized coordinates, so shared edge samples that differ
/// in the last floating-point bit become one node.
fn weld_mesh(positions: &[[f64; 3]], triangles: &[[u32; 3]]) -> Mesh {
    let quant = |x: f64| (x * 1.0e9).round() as i64;
    let mut weld: HashMap<(i64, i64, i64), u64> = HashMap::new();
    let mut nodes: Vec<Node> = Vec::new();
    let mut remap: Vec<u64> = Vec::with_capacity(positions.len());
    for p in positions {
        let key = (quant(p[0]), quant(p[1]), quant(p[2]));
        let id = *weld.entry(key).or_insert_with(|| {
            let id = nodes.len() as u64 + 1;
            nodes.push(Node::new(id, p[0], p[1], p[2]));
            id
        });
        remap.push(id);
    }
    let mut mesh = Mesh::new();
    for node in nodes {
        mesh.add_node(node);
    }
    for (i, t) in triangles.iter().enumerate() {
        mesh.add_element(Element::new(
            i as u64 + 1,
            ElementType::Triangle3,
            vec![
                remap[t[0] as usize],
                remap[t[1] as usize],
                remap[t[2] as usize],
            ],
        ));
    }
    mesh
}

fn push_boundary(
    uv: [f64; 2],
    node: u64,
    boundary: &mut Vec<[f64; 2]>,
    node_of_uv: &mut HashMap<(u64, u64), u64>,
) {
    boundary.push(uv);
    node_of_uv.insert((uv[0].to_bits(), uv[1].to_bits()), node);
}

/// Mesh a lat-long band `v in [v_lo, v_hi]` with optional pole caps.
fn band_mesh(
    surface: &Surface,
    center: [f64; 3],
    radius: f64,
    v_lo: f64,
    v_hi: f64,
    cap_lo: bool,
    cap_hi: bool,
    options: &RemeshOptions,
) -> Result<Mesh> {
    let h = options.element_size;
    let n_u = ((TAU * radius / h).ceil() as usize).max(8);
    let n_v = (((v_hi - v_lo) * radius / h).ceil() as usize).max(2);
    let mut registry = NodeRegistry::new();

    // The seam (u = 0 and u = 2*pi) is one physical edge: sample it once.
    let mut seam_nodes: Vec<u64> = Vec::with_capacity(n_v + 1);
    for i in 0..=n_v {
        let v = v_lo + (v_hi - v_lo) * i as f64 / n_v as f64;
        let p = surface.eval(0.0, v);
        seam_nodes.push(registry.add([p.x, p.y, p.z]));
    }

    let mut boundary: Vec<[f64; 2]> = Vec::new();
    let mut node_of_uv: HashMap<(u64, u64), u64> = HashMap::new();
    let mut bottom_ring: Vec<(f64, u64)> = Vec::new();
    let mut top_ring: Vec<(f64, u64)> = Vec::new();

    // Bottom ring (u 0 -> 2*pi at v_lo).
    for i in 0..=n_u {
        let u = TAU * i as f64 / n_u as f64;
        let node = if i == 0 || i == n_u {
            seam_nodes[0]
        } else {
            let p = surface.eval(u, v_lo);
            registry.add([p.x, p.y, p.z])
        };
        if i < n_u {
            bottom_ring.push((u, node));
        }
        push_boundary([u, v_lo], node, &mut boundary, &mut node_of_uv);
    }
    // Right seam (v_lo -> v_hi at u = 2*pi), excluding the bottom endpoint.
    for i in 1..=n_v {
        let v = v_lo + (v_hi - v_lo) * i as f64 / n_v as f64;
        push_boundary([TAU, v], seam_nodes[i], &mut boundary, &mut node_of_uv);
    }
    // Top ring (u 2*pi -> 0 at v_hi), excluding the right endpoint.
    for i in 1..=n_u {
        let u = TAU * (n_u - i) as f64 / n_u as f64;
        let node = if i == n_u {
            seam_nodes[n_v]
        } else {
            let p = surface.eval(u, v_hi);
            registry.add([p.x, p.y, p.z])
        };
        top_ring.push((u, node));
        push_boundary([u, v_hi], node, &mut boundary, &mut node_of_uv);
    }
    // Left seam (v_hi -> v_lo at u = 0), excluding both endpoints.
    for i in 1..n_v {
        let v = v_hi - (v_hi - v_lo) * i as f64 / n_v as f64;
        push_boundary(
            [0.0, v],
            seam_nodes[n_v - i],
            &mut boundary,
            &mut node_of_uv,
        );
    }

    // Drop consecutive duplicate nodes (the ring/seam corners).
    let mut uv: Vec<[f64; 2]> = Vec::with_capacity(boundary.len());
    let mut nodes: Vec<u64> = Vec::with_capacity(boundary.len());
    for p in &boundary {
        let node = node_of_uv[&(p[0].to_bits(), p[1].to_bits())];
        if nodes.last() == Some(&node) {
            continue;
        }
        uv.push(*p);
        nodes.push(node);
    }
    if nodes.len() > 1 && nodes[0] == *nodes.last().expect("non-empty") {
        uv.pop();
        nodes.pop();
    }
    if uv.len() < 3 {
        return Err(SpringrepError::Remesh("degenerate band boundary".into()));
    }

    let domain = Domain2D::from_outer(uv);
    let params = MeshParams {
        element_size: h / radius,
        min_size: options.min_size / radius,
        max_size: options.max_size / radius,
        optimize_passes: 3,
    };
    let mesh2d = FrontalDelaunay2D::new()
        .mesh_2d(&domain, &params)
        .map_err(|e| SpringrepError::Remesh(format!("band: {e}")))?;

    let mut map: HashMap<u64, u64> = HashMap::new();
    for (id, node) in nodes_by_id(&mesh2d) {
        let key = (node.position.x.to_bits(), node.position.y.to_bits());
        let gid = if let Some(&g) = node_of_uv.get(&key) {
            g
        } else {
            let p = surface.eval(node.position.x, node.position.y);
            registry.add([p.x, p.y, p.z])
        };
        map.insert(id, gid);
    }
    let mut triangles: Vec<[u64; 3]> = Vec::new();
    for element in &mesh2d.elements {
        if element.node_ids.len() != 3 {
            continue;
        }
        triangles.push([
            map[&element.node_ids[0]],
            map[&element.node_ids[1]],
            map[&element.node_ids[2]],
        ]);
    }

    for (wanted, ring, v) in [(cap_hi, &top_ring, v_hi), (cap_lo, &bottom_ring, v_lo)] {
        if wanted {
            cap_mesh(
                &mut registry,
                &mut triangles,
                ring,
                v,
                surface,
                center,
                &params,
            )?;
        }
    }

    Ok(registry.into_mesh(triangles))
}

/// Mesh the cap between a ring of constant latitude and its pole. The plane
/// is the stereographic projection from the opposite pole, which keeps
/// angles and changes lengths by less than a fifth over a 45 degree cap.
/// `ring` holds the longitude and the node of every ring vertex.
fn cap_mesh(
    registry: &mut NodeRegistry,
    triangles: &mut Vec<[u64; 3]>,
    ring: &[(f64, u64)],
    ring_v: f64,
    surface: &Surface,
    center: [f64; 3],
    params: &MeshParams,
) -> Result<()> {
    let mut ring = ring.to_vec();
    ring.sort_by(|a, b| a.0.total_cmp(&b.0));
    let side = ring_v.signum();
    let rho = 2.0 * (0.5 * (FRAC_PI_2 - ring_v.abs())).tan();
    let mut outer: Vec<[f64; 2]> = Vec::with_capacity(ring.len());
    let mut node_of: HashMap<(u64, u64), u64> = HashMap::new();
    for &(u, node) in &ring {
        push_boundary(
            [rho * u.cos(), rho * u.sin()],
            node,
            &mut outer,
            &mut node_of,
        );
    }
    let mesh2d = FrontalDelaunay2D::new()
        .mesh_2d(&Domain2D::from_outer(outer), params)
        .map_err(|e| SpringrepError::Remesh(format!("pole cap: {e}")))?;
    let mut map: HashMap<u64, u64> = HashMap::new();
    for (id, node) in nodes_by_id(&mesh2d) {
        let (x, y) = (node.position.x, node.position.y);
        let gid = match node_of.get(&(x.to_bits(), y.to_bits())) {
            Some(&g) => g,
            None => {
                let v = side * (FRAC_PI_2 - 2.0 * (0.5 * x.hypot(y)).atan());
                let p = surface.eval(y.atan2(x), v);
                registry.add([p.x, p.y, p.z])
            }
        };
        map.insert(id, gid);
    }
    for element in mesh2d.elements.iter().filter(|e| e.node_ids.len() == 3) {
        let [a, b, c] = [0, 1, 2].map(|k| map[&element.node_ids[k]]);
        let pa = registry.position(a);
        let n = cross(sub(registry.position(b), pa), sub(registry.position(c), pa));
        let out = sub(pa, center);
        if n[0] * out[0] + n[1] * out[1] + n[2] * out[2] < 0.0 {
            triangles.push([a, c, b]);
        } else {
            triangles.push([a, b, c]);
        }
    }
    Ok(())
}

fn remesh_band_caps(
    surface: &Surface,
    center: [f64; 3],
    radius: f64,
    options: &RemeshOptions,
) -> Result<Mesh> {
    band_mesh(
        surface,
        center,
        radius,
        -CAP_LATITUDE,
        CAP_LATITUDE,
        true,
        true,
        options,
    )
}

fn remesh_equator_split(
    surface: &Surface,
    center: [f64; 3],
    radius: f64,
    options: &RemeshOptions,
) -> Result<Mesh> {
    let (v0, v1) = (-CAP_LATITUDE, CAP_LATITUDE);
    let north = band_mesh(surface, center, radius, 0.0, v1, false, true, options)?;
    let south = band_mesh(surface, center, radius, v0, 0.0, true, false, options)?;
    // Merge the two hemispheres, welding the shared equator ring by
    // coordinate.
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    for mesh in [&north, &south] {
        let mut map: HashMap<u64, u32> = HashMap::new();
        for (id, node) in nodes_by_id(mesh) {
            map.insert(id, positions.len() as u32);
            positions.push([node.position.x, node.position.y, node.position.z]);
        }
        for element in &mesh.elements {
            triangles.push([
                map[&element.node_ids[0]],
                map[&element.node_ids[1]],
                map[&element.node_ids[2]],
            ]);
        }
    }
    Ok(weld_mesh(&positions, &triangles))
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
