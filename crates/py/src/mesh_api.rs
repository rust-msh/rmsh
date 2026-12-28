//! `model.mesh.*` bindings: mesh generation over the synchronized CAD
//! surface (the kernel integration's tessellation) and the gmsh-shaped data
//! access surface.
//! Element type numbers are the gmsh MSH type ids natively - the P5
//! semantic variants map through `ElementType::to_gmsh_type_id`.

use pyo3::exceptions::{PyNotImplementedError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;

use rmsh_algo::{MeshParams, volume_mesh_from_surface};
use rmsh_model::{Element, Mesh, Node};
use rmsh_springrep::{RemeshOptions, mesh_parts, surface_remesh};

use crate::state::{Model, OccShape, OptionValue, option_number};

/// The target and the smallest element size. Without `mesh.setSize` or
/// `Mesh.MeshSizeMax` the target is a tenth of the model diagonal.
fn mesh_sizes(
    model: &Model,
    options: &std::collections::BTreeMap<String, OptionValue>,
    diagonal: f64,
) -> (f64, f64) {
    let max = option_number(options, "Mesh.MeshSizeMax").filter(|&s| s > 0.0 && s < 1e22);
    let factor = option_number(options, "Mesh.MeshSizeFactor")
        .filter(|&f| f > 0.0)
        .unwrap_or(1.0);
    let size = match (model.mesh_size, max) {
        (Some(size), Some(max)) => size.min(max),
        (size, max) => size.or(max).unwrap_or(diagonal * 0.1),
    };
    let size = (size * factor).min(diagonal);
    let min = option_number(options, "Mesh.MeshSizeMin")
        .filter(|&s| s > 0.0)
        .map_or(size * 0.1, |s| s * factor);
    (size, min.min(size))
}

fn diagonal(points: impl Iterator<Item = [f64; 3]>) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points {
        for d in 0..3 {
            lo[d] = lo[d].min(p[d]);
            hi[d] = hi[d].max(p[d]);
        }
    }
    (0..3).map(|d| (hi[d] - lo[d]).powi(2)).sum::<f64>().sqrt()
}

fn meshing_error(e: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(e.to_string())
}

/// Append `part` with fresh node and element ids, recording `entity(k)` as the
/// source of its element `k`.
fn append(
    mesh: &mut Mesh,
    element_entity: &mut std::collections::BTreeMap<u64, i32>,
    part: &Mesh,
    entity: impl Fn(usize) -> i32,
) {
    let node_offset = mesh.nodes.keys().copied().max().unwrap_or(0);
    for n in part.nodes.values() {
        let p = n.position;
        mesh.add_node(Node::new(n.id + node_offset, p.x, p.y, p.z));
    }
    let mut next = mesh.elements.iter().map(|e| e.id).max().unwrap_or(0) + 1;
    for (k, element) in part.elements.iter().enumerate() {
        let node_ids = element.node_ids.iter().map(|n| n + node_offset).collect();
        mesh.add_element(Element::new(next, element.etype, node_ids));
        element_entity.insert(next, entity(k));
        next += 1;
    }
}

/// Fill the closed `surface`; the result holds its triangles, then the
/// tetrahedra.
fn fill(surface: &Mesh, params: &MeshParams) -> PyResult<Mesh> {
    let volume = volume_mesh_from_surface(surface, params).map_err(meshing_error)?;
    let mut mesh = Mesh::new();
    mesh.physical_names = surface.physical_names.clone();
    for node in volume.nodes.values() {
        mesh.add_node(node.clone());
    }
    for element in &surface.elements {
        mesh.add_element(element.clone());
    }
    let mut next = surface.elements.iter().map(|e| e.id).max().unwrap_or(0) + 1;
    for element in volume.elements.iter().filter(|e| e.dimension() == 3) {
        let mut element = element.clone();
        element.id = next;
        next += 1;
        mesh.add_element(element);
    }
    Ok(mesh)
}

fn generate(
    dim: i32,
    options: &std::collections::BTreeMap<String, OptionValue>,
    model: &mut Model,
) -> PyResult<()> {
    let has_body = model
        .shapes
        .values()
        .any(|s| matches!(s, OccShape::Body { .. }));
    if !has_body {
        if model.mesh.elements.is_empty() {
            return Err(PyRuntimeError::new_err("the model has nothing to mesh"));
        }
        if dim == 2 {
            return Ok(());
        }
        // A mesh without CAD, for example read from a file: fill its surface.
        let mut surface = Mesh::new();
        surface.physical_names = model.mesh.physical_names.clone();
        for element in model.mesh.elements.iter().filter(|e| e.dimension() == 2) {
            for id in &element.node_ids {
                surface.add_node(model.mesh.nodes[id].clone());
            }
            surface.add_element(element.clone());
        }
        let extent = diagonal(
            surface
                .nodes
                .values()
                .map(|n| [n.position.x, n.position.y, n.position.z]),
        );
        let (size, min) = mesh_sizes(model, options, extent);
        let mut params = MeshParams::with_size(size);
        params.min_size = min;
        model.mesh = fill(&surface, &params)?;
        return Ok(());
    }

    let (lo, hi) = model.bbox();
    let (size, min) = mesh_sizes(model, options, diagonal([lo, hi].into_iter()));
    let mut params = MeshParams::with_size(size);
    params.min_size = min;
    let mut remesh = RemeshOptions::with_size(size);
    remesh.min_size = min;

    let mut mesh = Mesh::new();
    mesh.physical_names = model.mesh.physical_names.clone();
    let mut element_entity = std::collections::BTreeMap::new();
    let mut done = std::collections::BTreeSet::new();
    for (&tag, shape) in &model.shapes {
        if done.contains(&tag) {
            continue;
        }
        let group = model.conforming.iter().find(|g| g.contains(&tag));
        let group: Vec<(i32, &rmsh_springrep::Solid)> = group
            .into_iter()
            .flatten()
            .filter_map(|t| match model.shapes.get(t) {
                Some(OccShape::Body { dim: 3, body }) => Some((*t, body)),
                _ => None,
            })
            .collect();
        if group.len() > 1 {
            let solids: Vec<_> = group.iter().map(|&(_, body)| body).collect();
            let fill = (dim == 3).then_some(&params);
            let parts = mesh_parts(&solids, &remesh, fill).map_err(meshing_error)?;
            append(&mut mesh, &mut element_entity, &parts.mesh, |k| {
                group[parts.part_of[k]].0
            });
            done.extend(group.iter().map(|&(t, _)| t));
            continue;
        }
        let OccShape::Body {
            dim: body_dim,
            body,
        } = shape
        else {
            continue;
        };
        let (surface, _) = surface_remesh(body, &remesh).map_err(meshing_error)?;
        let part = if dim == 3 && *body_dim == 3 {
            fill(&surface, &params)?
        } else {
            surface
        };
        append(&mut mesh, &mut element_entity, &part, |_| tag);
    }
    model.mesh = mesh;
    model.element_entity = element_entity;
    Ok(())
}

#[pyfunction]
#[pyo3(signature = (dim_tags, size))]
pub fn model_mesh_set_size(dim_tags: Vec<(i32, i32)>, size: f64) -> PyResult<()> {
    if size <= 0.0 {
        return Err(PyValueError::new_err("mesh size must be positive"));
    }
    let _ = &dim_tags; // v1: the size applies model-wide (documented)
    crate::state::with_current_model(|model| {
        model.mesh_size = Some(size);
        Ok(())
    })
}

#[pyfunction]
#[pyo3(signature = (dim))]
pub fn model_mesh_generate(dim: i32) -> PyResult<()> {
    crate::state::with_current_model_options(|options, model| match dim {
        2 | 3 => generate(dim, options, model),
        other => Err(PyValueError::new_err(format!(
            "mesh.generate supports dim 2 or 3, got {other}"
        ))),
    })
}

#[pyfunction]
#[pyo3(signature = (dim=-1, tag=-1, include_boundary=false, return_parametric_coord=false))]
pub fn model_mesh_get_nodes(
    dim: i32,
    tag: i32,
    include_boundary: bool,
    return_parametric_coord: bool,
) -> PyResult<(Vec<u64>, Vec<f64>, Vec<f64>)> {
    let _ = (tag, include_boundary, return_parametric_coord);
    let _ = dim; // v1: nodes are reported model-wide
    crate::state::with_current_model_ref(|model| {
        let mut tags: Vec<u64> = model.mesh.nodes.keys().copied().collect();
        tags.sort_unstable();
        let mut coords = Vec::with_capacity(tags.len() * 3);
        for t in &tags {
            let node = &model.mesh.nodes[t];
            coords.push(node.position.x);
            coords.push(node.position.y);
            coords.push(node.position.z);
        }
        let parametric = vec![0.0; coords.len()];
        Ok((tags, coords, parametric))
    })
}

#[pyfunction]
#[pyo3(signature = (dim=-1, tag=-1))]
pub fn model_mesh_get_elements(
    dim: i32,
    tag: i32,
) -> PyResult<(Vec<i32>, Vec<Vec<u64>>, Vec<Vec<u64>>)> {
    let _ = tag;
    crate::state::with_current_model_ref(|model| {
        // group by gmsh type id, preserving ascending element id order
        let mut by_type: std::collections::BTreeMap<i32, Vec<&rmsh_model::Element>> =
            std::collections::BTreeMap::new();
        for element in model.mesh.elements.iter() {
            if dim >= 0 && (element.dimension() as i32) != dim {
                continue;
            }
            let type_id = element
                .etype
                .to_gmsh_type_id()
                .unwrap_or_else(|| match element.etype {
                    rmsh_model::ElementType::Unknown(id) => id,
                    other => panic!("element {other:?} lacks a gmsh type id"),
                });
            by_type.entry(type_id).or_default().push(element);
        }
        let mut types = Vec::new();
        let mut tags = Vec::new();
        let mut node_tags = Vec::new();
        for (type_id, elements) in by_type {
            types.push(type_id);
            tags.push(elements.iter().map(|e| e.id).collect());
            node_tags.push(
                elements
                    .iter()
                    .flat_map(|e| e.node_ids.iter().copied())
                    .collect(),
            );
        }
        Ok((types, tags, node_tags))
    })
}

#[pyfunction]
#[pyo3(signature = (order))]
pub fn model_mesh_set_order(order: i32) -> PyResult<()> {
    match order {
        1 => Ok(()),
        n => Err(PyNotImplementedError::new_err(format!(
            "mesh.setOrder({n}) needs the geometry-projection lift of midside nodes - \
             the P5 curved-element machinery is in place, the converter is a follow-up"
        ))),
    }
}

#[pyfunction]
#[pyo3(signature = (method="", force=false, niter=1, dim_tags=Vec::new(), dim_tags_n=0))]
pub fn model_mesh_optimize(
    method: &str,
    force: bool,
    niter: i32,
    dim_tags: Vec<(i32, i32)>,
    dim_tags_n: i32,
) -> PyResult<()> {
    let _ = (method, force, niter, dim_tags, dim_tags_n);
    let _ = niter;
    Err(PyNotImplementedError::new_err(
        "mesh.optimize is not wired in v1 (the rmsh quality optimizer is exposed through \
         the CLI quality verb; the binding lands with the quality-stat surface)",
    ))
}

#[pyfunction]
#[pyo3(signature = (dim=2, tag=-1, angle=45.0))]
pub fn model_mesh_recombine(dim: i32, tag: i32, angle: f64) -> PyResult<()> {
    let _ = (dim, tag, angle);
    Err(PyNotImplementedError::new_err(
        "mesh.recombine over the synchronized surface is a follow-up (the P3b quad \
         recombination kernel exists; the binding is not wired)",
    ))
}

#[pyfunction]
pub fn model_mesh_refine() -> PyResult<()> {
    Err(PyNotImplementedError::new_err(
        "mesh.refine (uniform h-refinement) is not wired in v1",
    ))
}

#[pyfunction]
#[pyo3(signature = (dim_tags=Vec::new(), dim_tags_n=0))]
pub fn model_mesh_clear(dim_tags: Vec<(i32, i32)>, dim_tags_n: i32) -> PyResult<()> {
    let _ = (dim_tags, dim_tags_n);
    crate::state::with_current_model(|model| {
        model.mesh = rmsh_model::Mesh::new();
        model.element_entity.clear();
        Ok(())
    })
}
