//! `model.occ.*` bindings: OCC-style CAD construction over the neutral
//! `rcad_core::Body` boundary — primitives from the `Body` constructors,
//! booleans from `Body::boolean`, transforms via `Body::apply_transform`,
//! STEP import via `rcad-io-step` and surface synchronization through the
//! neutral `rmsh_model::surface_mesh` conversion.

use std::collections::BTreeMap;

use glam::{DAffine3, DMat3, DQuat, DVec3};
use pyo3::exceptions::{PyIOError, PyNotImplementedError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use rcad_core::{Body, BoolOp, ProfileSegment};

use crate::state::{with_current_model, OccShape};

fn insert_body(model: &mut crate::state::Model, dim: i32, body: Body) -> i32 {
    let tag = model.alloc_tag();
    model.shapes.insert(tag, OccShape::Body { dim, body });
    tag
}

fn build_err(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(format!("rcad primitive build failed: {e}"))
}

fn ref_dir_for(axis: DVec3) -> DVec3 {
    let a = axis.normalize_or_zero();
    let candidate = if a.x.abs() < 0.9 { DVec3::X } else { DVec3::Y };
    candidate.cross(a).normalize_or_zero()
}

/// A planar face bounded by a closed polygon through `points`.
fn polygon_face(points: &[DVec3]) -> rcad_core::Result<Body> {
    let n = points.len();
    if n < 3 {
        return Err(rcad_core::GeometryError::Invalid(
            "a polygon face needs at least three points".into(),
        ));
    }
    let segments: Vec<ProfileSegment> = (0..n)
        .map(|i| ProfileSegment::Line {
            p0: points[i],
            p1: points[(i + 1) % n],
        })
        .collect();
    Body::patch_profile(&segments)
}

#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, dz, tag=-1))]
pub fn model_occ_add_box(
    x: f64, y: f64, z: f64, dx: f64, dy: f64, dz: f64, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let body = Body::box_solid(dx, dy, dz).map_err(build_err)?;
        body.apply_transform(DAffine3::from_translation(DVec3::new(x, y, z)));
        Ok(match tag {
            -1 => insert_body(model, 3, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 3, body });
                t
            }
        })
    })
}

#[pyfunction]
#[pyo3(signature = (x, y, z, r, tag=-1))]
pub fn model_occ_add_sphere(x: f64, y: f64, z: f64, r: f64, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        let body = Body::sphere(DVec3::new(x, y, z), r).map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 3, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 3, body });
                t
            }
        })
    })
}

/// gmsh: (x, y, z) is the base center, (dx, dy, dz) the axis vector whose
/// LENGTH is the cylinder height.
#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, dz, r, tag=-1))]
pub fn model_occ_add_cylinder(
    x: f64, y: f64, z: f64, dx: f64, dy: f64, dz: f64, r: f64, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        let height = axis.length();
        if height <= 0.0 {
            return Err(PyValueError::new_err("cylinder axis vector is zero"));
        }
        let body = Body::cylinder(
            DVec3::new(x, y, z),
            axis,
            ref_dir_for(axis),
            r,
            height,
        )
        .map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 3, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 3, body });
                t
            }
        })
    })
}

#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, dz, r1, r2, tag=-1))]
pub fn model_occ_add_cone(
    x: f64, y: f64, z: f64, dx: f64, dy: f64, dz: f64, r1: f64, r2: f64, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        let height = axis.length();
        if height <= 0.0 {
            return Err(PyValueError::new_err("cone axis vector is zero"));
        }
        let body = Body::cone(
            DVec3::new(x, y, z),
            axis,
            ref_dir_for(axis),
            r1,
            r2,
            height,
        )
        .map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 3, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 3, body });
                t
            }
        })
    })
}

/// Legacy rmsh signature `(x, y, z, dx, dy, dz, r1, r2, tag=-1)`: the axis
/// vector form.
#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, dz, r1, r2, tag=-1))]
pub fn model_occ_add_torus(
    x: f64, y: f64, z: f64, dx: f64, dy: f64, dz: f64, r1: f64, r2: f64, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        if axis.length() <= 0.0 {
            return Err(PyValueError::new_err("torus axis vector is zero"));
        }
        let body = Body::torus(
            DVec3::new(x, y, z),
            axis,
            ref_dir_for(axis),
            r1,
            r2,
        )
        .map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 3, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 3, body });
                t
            }
        })
    })
}

#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, tag=-1))]
pub fn model_occ_add_rectangle(
    x: f64, y: f64, z: f64, dx: f64, dy: f64, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let body = Body::planar_rect(
            DVec3::new(x, y, z),
            DVec3::X,
            DVec3::Y,
            0.0,
            dx,
            0.0,
            dy,
        )
        .map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 2, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 2, body });
                t
            }
        })
    })
}

/// v1 fidelity note: the disk is a 64-gon planar face (rcad has no analytic
/// ellipse face primitive yet) - the same documented-deviation pattern as
/// the P3 corpus field discretization.
#[pyfunction]
#[pyo3(signature = (xc, yc, zc, rx, ry, tag=-1))]
pub fn model_occ_add_disk(xc: f64, yc: f64, zc: f64, rx: f64, ry: f64, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        const N: usize = 64;
        let outer: Vec<DVec3> = (0..N)
            .map(|i| {
                let t = 2.0 * std::f64::consts::PI * (i as f64) / (N as f64);
                DVec3::new(xc + rx * t.cos(), yc + ry * t.sin(), zc)
            })
            .collect();
        let body = polygon_face(&outer).map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 2, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 2, body });
                t
            }
        })
    })
}

// ── construction geometry (tagged, reported by getEntities, ignored by
//    meshing in v1) ────────────────────────────────────────────────────

#[pyfunction]
#[pyo3(signature = (x, y, z, mesh_size=0.0, tag=-1))]
pub fn model_occ_add_point(x: f64, y: f64, z: f64, mesh_size: f64, tag: i32) -> PyResult<i32> {
    let _ = mesh_size; // v1: point mesh sizes do not feed the field
    with_current_model(|model| {
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model.shapes.insert(t, OccShape::Point(DVec3::new(x, y, z)));
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (start_tag, end_tag, tag=-1))]
pub fn model_occ_add_line(start_tag: i32, end_tag: i32, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        let (a, b) = match (model.shapes.get(&start_tag), model.shapes.get(&end_tag)) {
            (Some(OccShape::Point(a)), Some(OccShape::Point(b))) => (*a, *b),
            _ => {
                return Err(PyValueError::new_err(
                    "addLine endpoints must be point entities",
                ))
            }
        };
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model.shapes.insert(t, OccShape::Line(a, b));
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (start_tag, center_tag, end_tag, tag=-1))]
pub fn model_occ_add_circle_arc(
    start_tag: i32, center_tag: i32, end_tag: i32, tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let pts = match (
            model.shapes.get(&start_tag),
            model.shapes.get(&center_tag),
            model.shapes.get(&end_tag),
        ) {
            (
                Some(OccShape::Point(a)),
                Some(OccShape::Point(c)),
                Some(OccShape::Point(b)),
            ) => (*a, *c, *b),
            _ => return Err(PyValueError::new_err("addCircleArc requires point entities")),
        };
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model.shapes.insert(t, OccShape::Arc(pts.0, pts.1, pts.2));
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (point_tags, tag=-1))]
pub fn model_occ_add_spline(point_tags: Vec<i32>, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        let mut pts = Vec::new();
        for t in &point_tags {
            match model.shapes.get(t) {
                Some(OccShape::Point(p)) => pts.push(*p),
                _ => return Err(PyValueError::new_err("addSpline requires point entities")),
            }
        }
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model.shapes.insert(t, OccShape::Spline(pts));
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (curve_tags, tag=-1))]
pub fn model_occ_add_curve_loop(curve_tags: Vec<i32>, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model
            .shapes
            .insert(t, OccShape::Loop { dim: 1, members: curve_tags });
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (wire_tags, tag=-1))]
pub fn model_occ_add_plane_surface(wire_tags: Vec<i32>, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        // v1: a plane surface from exactly one curve loop of addLine
        // segments builds a planar polygon face; anything richer is not
        // wired yet.
        let surface_err = || {
            PyNotImplementedError::new_err(
                "occ.addPlaneSurface v1 supports a single curve loop of addLine segments",
            )
        };
        if wire_tags.len() != 1 {
            return Err(surface_err());
        }
        let loop_members = match model.shapes.get(&wire_tags[0]) {
            Some(OccShape::Loop { members, .. }) => members.clone(),
            _ => return Err(surface_err()),
        };
        if loop_members.len() < 3 {
            return Err(surface_err());
        }
        let mut pts = Vec::new();
        for c in &loop_members {
            match model.shapes.get(c) {
                Some(OccShape::Line(a, _)) => pts.push(*a),
                _ => return Err(surface_err()),
            }
        }
        let body = polygon_face(&pts).map_err(build_err)?;
        Ok(match tag {
            -1 => insert_body(model, 2, body),
            t => {
                model.shapes.insert(t, OccShape::Body { dim: 2, body });
                t
            }
        })
    })
}

#[pyfunction]
#[pyo3(signature = (surface_tags, tag=-1))]
pub fn model_occ_add_surface_loop(surface_tags: Vec<i32>, tag: i32) -> PyResult<i32> {
    with_current_model(|model| {
        let t = match tag {
            -1 => model.alloc_tag(),
            t => t,
        };
        model
            .shapes
            .insert(t, OccShape::Loop { dim: 2, members: surface_tags });
        Ok(t)
    })
}

#[pyfunction]
#[pyo3(signature = (shell_tags, tag=-1))]
pub fn model_occ_add_volume(shell_tags: Vec<i32>, tag: i32) -> PyResult<i32> {
    let _ = (shell_tags, tag);
    Err(PyNotImplementedError::new_err(
        "occ.addVolume from surface loops requires shell sewing - not wired in v1; \
         use the primitive constructors or cut/fuse/intersect",
    ))
}

// ── booleans ─────────────────────────────────────────────────────────
//
// v1 folds lists sequentially (object list fused, then tools applied one
// by one) instead of a general n-ary BOP - a documented fidelity note.

#[derive(Clone, Copy)]
enum BooleanFlavor {
    Cut,
    Fuse,
    Intersect,
}

fn fold_boolean(
    objects: Vec<(i32, i32)>,
    tools: Vec<(i32, i32)>,
    flavor: BooleanFlavor,
) -> PyResult<(Vec<(i32, i32)>, Vec<Vec<(i32, i32)>>)> {
    with_current_model(move |model| {
        if objects.is_empty() {
            return Err(PyValueError::new_err("boolean object list is empty"));
        }
        let mut objects_iter = objects.iter();
        let (_, first_tag) = objects_iter.next().unwrap();
        let mut current = match model.shapes.get(first_tag) {
            Some(OccShape::Body { body, .. }) => body.clone(),
            _ => {
                return Err(PyValueError::new_err(format!(
                    "boolean object entity {first_tag} is not a CAD shape"
                )))
            }
        };
        for (_, t) in objects_iter {
            let next = match model.shapes.get(t) {
                Some(OccShape::Body { body, .. }) => body.clone(),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "boolean object entity {t} is not a CAD shape"
                    )))
                }
            };
            let op = match flavor {
                // Within the object list, cut/intersect group with fuse.
                BooleanFlavor::Cut | BooleanFlavor::Fuse => BoolOp::Union,
                BooleanFlavor::Intersect => BoolOp::Intersection,
            };
            current = current
                .boolean(&next, op)
                .map_err(|e| PyRuntimeError::new_err(format!("boolean failed: {e}")))?;
        }
        for (_, t) in &tools {
            let tool = match model.shapes.get(t) {
                Some(OccShape::Body { body, .. }) => body.clone(),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "boolean tool entity {t} is not a CAD shape"
                    )))
                }
            };
            let op = match flavor {
                BooleanFlavor::Cut => BoolOp::Cut,
                BooleanFlavor::Fuse => BoolOp::Union,
                BooleanFlavor::Intersect => BoolOp::Intersection,
            };
            current = current
                .boolean(&tool, op)
                .map_err(|e| PyRuntimeError::new_err(format!("boolean failed: {e}")))?;
        }
        let tag = insert_body(model, 3, current);
        let out = vec![(3, tag)];
        // v1: the per-input-output map is a single pass-through entry.
        let map = objects.iter().map(|&dt| vec![dt]).collect();
        Ok((out, map))
    })
}

#[pyfunction]
#[pyo3(signature = (object_dim_tags, tool_dim_tags, tag=-1, remove_object=true, remove_tool=true))]
pub fn model_occ_cut(
    object_dim_tags: Vec<(i32, i32)>,
    tool_dim_tags: Vec<(i32, i32)>,
    tag: i32,
    remove_object: bool,
    remove_tool: bool,
) -> PyResult<(Vec<(i32, i32)>, Vec<Vec<(i32, i32)>>)> {
    let _ = tag;
    let result = fold_boolean(
        object_dim_tags.clone(),
        tool_dim_tags.clone(),
        BooleanFlavor::Cut,
    );
    with_current_model(move |model| {
        let r = result?;
        if remove_object {
            for (_, t) in &object_dim_tags {
                model.shapes.remove(t);
            }
        }
        if remove_tool {
            for (_, t) in &tool_dim_tags {
                model.shapes.remove(t);
            }
        }
        Ok(r)
    })
}

#[pyfunction]
#[pyo3(signature = (object_dim_tags, tool_dim_tags, tag=-1, remove_object=true, remove_tool=true))]
pub fn model_occ_fuse(
    object_dim_tags: Vec<(i32, i32)>,
    tool_dim_tags: Vec<(i32, i32)>,
    tag: i32,
    remove_object: bool,
    remove_tool: bool,
) -> PyResult<(Vec<(i32, i32)>, Vec<Vec<(i32, i32)>>)> {
    let _ = tag;
    let result = fold_boolean(
        object_dim_tags.clone(),
        tool_dim_tags.clone(),
        BooleanFlavor::Fuse,
    );
    with_current_model(move |model| {
        let r = result?;
        if remove_object {
            for (_, t) in &object_dim_tags {
                model.shapes.remove(t);
            }
        }
        if remove_tool {
            for (_, t) in &tool_dim_tags {
                model.shapes.remove(t);
            }
        }
        Ok(r)
    })
}

#[pyfunction]
#[pyo3(signature = (object_dim_tags, tool_dim_tags, tag=-1, remove_object=true, remove_tool=true))]
pub fn model_occ_intersect(
    object_dim_tags: Vec<(i32, i32)>,
    tool_dim_tags: Vec<(i32, i32)>,
    tag: i32,
    remove_object: bool,
    remove_tool: bool,
) -> PyResult<(Vec<(i32, i32)>, Vec<Vec<(i32, i32)>>)> {
    let _ = tag;
    let result = fold_boolean(
        object_dim_tags.clone(),
        tool_dim_tags.clone(),
        BooleanFlavor::Intersect,
    );
    with_current_model(move |model| {
        let r = result?;
        if remove_object {
            for (_, t) in &object_dim_tags {
                model.shapes.remove(t);
            }
        }
        if remove_tool {
            for (_, t) in &tool_dim_tags {
                model.shapes.remove(t);
            }
        }
        Ok(r)
    })
}

#[pyfunction]
#[pyo3(signature = (object_dim_tags, tool_dim_tags, tag=-1, remove_object=true, remove_tool=true))]
pub fn model_occ_fragment(
    object_dim_tags: Vec<(i32, i32)>,
    tool_dim_tags: Vec<(i32, i32)>,
    tag: i32,
    remove_object: bool,
    remove_tool: bool,
) -> PyResult<(Vec<(i32, i32)>, Vec<Vec<(i32, i32)>>)> {
    let _ = (object_dim_tags, tool_dim_tags, tag, remove_object, remove_tool);
    Err(PyNotImplementedError::new_err(
        "occ.fragment needs the general n-ary boolean with output splitting - not wired in v1",
    ))
}

// ── transforms / copies ──────────────────────────────────────────────

#[pyfunction]
pub fn model_occ_translate(dim_tags: Vec<(i32, i32)>, dx: f64, dy: f64, dz: f64) -> PyResult<()> {
    with_current_model(|model| {
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => {
                    body.apply_transform(DAffine3::from_translation(DVec3::new(dx, dy, dz)));
                }
                Some(_) => {}
                None => return Err(PyValueError::new_err(format!("entity {t} not found"))),
            }
        }
        Ok(())
    })
}

#[pyfunction]
#[pyo3(signature = (dim_tags, x, y, z, ax, ay, az, angle))]
pub fn model_occ_rotate(
    dim_tags: Vec<(i32, i32)>, x: f64, y: f64, z: f64, ax: f64, ay: f64, az: f64, angle: f64,
) -> PyResult<()> {
    with_current_model(|model| {
        let axis = DVec3::new(ax, ay, az);
        if axis.length() == 0.0 {
            return Err(PyValueError::new_err("rotation axis is zero"));
        }
        let pivot = DVec3::new(x, y, z);
        let rot = DAffine3::from_rotation_translation(
            DQuat::from_axis_angle(axis.normalize(), angle),
            pivot,
        ) * DAffine3::from_translation(-pivot);
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => body.apply_transform(rot),
                Some(_) => {}
                None => return Err(PyValueError::new_err(format!("entity {t} not found"))),
            }
        }
        Ok(())
    })
}

#[pyfunction]
#[pyo3(signature = (dim_tags, x, y, z, a, b, c))]
pub fn model_occ_dilate(
    dim_tags: Vec<(i32, i32)>, x: f64, y: f64, z: f64, a: f64, b: f64, c: f64,
) -> PyResult<()> {
    with_current_model(|model| {
        let pivot = DVec3::new(x, y, z);
        let scale = DMat3::from_cols(
            DVec3::new(a, 0.0, 0.0),
            DVec3::new(0.0, b, 0.0),
            DVec3::new(0.0, 0.0, c),
        );
        let m = DAffine3::from_translation(pivot)
            * DAffine3::from_mat3(scale)
            * DAffine3::from_translation(-pivot);
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => body.apply_transform(m),
                Some(_) => {}
                None => return Err(PyValueError::new_err(format!("entity {t} not found"))),
            }
        }
        Ok(())
    })
}

#[pyfunction]
#[pyo3(signature = (dim_tags, a, b, c, d))]
pub fn model_occ_mirror(dim_tags: Vec<(i32, i32)>, a: f64, b: f64, c: f64, d: f64) -> PyResult<()> {
    with_current_model(|model| {
        let n = DVec3::new(a, b, c);
        let len = n.length();
        if len == 0.0 {
            return Err(PyValueError::new_err("mirror plane normal is zero"));
        }
        let n = n / len;
        let d = d / len;
        // Reflection across the plane n.x + d = 0: x' = x - 2 (n.x + d) n.
        let nn = DMat3::from_cols(n * n.x, n * n.y, n * n.z);
        let m = DAffine3::from_mat3_translation(DMat3::IDENTITY - 2.0 * nn, -2.0 * d * n);
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => body.apply_transform(m),
                Some(_) => {}
                None => return Err(PyValueError::new_err(format!("entity {t} not found"))),
            }
        }
        Ok(())
    })
}

#[pyfunction]
pub fn model_occ_copy(dim_tags: Vec<(i32, i32)>) -> PyResult<Vec<(i32, i32)>> {
    with_current_model(|model| {
        let mut out = Vec::new();
        for (d, t) in &dim_tags {
            let cloned = match model.shapes.get(t) {
                Some(OccShape::Body { dim, body }) => OccShape::Body {
                    dim: *dim,
                    body: body.deep_clone(),
                },
                Some(OccShape::Point(p)) => OccShape::Point(*p),
                Some(OccShape::Line(a, b)) => OccShape::Line(*a, *b),
                Some(OccShape::Arc(a, c, b)) => OccShape::Arc(*a, *c, *b),
                Some(OccShape::Spline(pts)) => OccShape::Spline(pts.clone()),
                Some(OccShape::Loop { dim, members }) => OccShape::Loop {
                    dim: *dim,
                    members: members.clone(),
                },
                None => return Err(PyValueError::new_err(format!("entity {t} not found"))),
            };
            let tag = model.alloc_tag();
            model.shapes.insert(tag, cloned);
            out.push((*d, tag));
        }
        Ok(out)
    })
}

#[pyfunction]
#[pyo3(signature = (dim_tags, recursive=false))]
pub fn model_occ_remove(dim_tags: Vec<(i32, i32)>, recursive: bool) -> PyResult<()> {
    let _ = recursive;
    with_current_model(|model| {
        for (_, t) in &dim_tags {
            model.shapes.remove(t);
        }
        Ok(())
    })
}

#[pyfunction]
#[pyo3(signature = (file_name, highest_dim_only=true, format=""))]
pub fn model_occ_import_shapes(
    file_name: String,
    highest_dim_only: bool,
    format: &str,
) -> PyResult<Vec<(i32, i32)>> {
    let _ = (highest_dim_only, format);
    let text = std::fs::read_to_string(&file_name)
        .map_err(|e| PyIOError::new_err(e.to_string()))?;
    let body = rcad_io_step::load_cad_text(Some(&file_name), &text)
        .map_err(|e| PyValueError::new_err(format!("shape import failed: {e}")))?;
    with_current_model(|model| {
        let tag = insert_body(model, 3, body);
        Ok(vec![(3, tag)])
    })
}

// ── properties ───────────────────────────────────────────────────────

#[pyfunction]
pub fn model_occ_get_mass(tag: i32) -> PyResult<f64> {
    with_current_model(|model| match model.shapes.get(&tag) {
        Some(OccShape::Body { body, .. }) => Ok(body.volume()),
        Some(_) => Ok(0.0),
        None => Err(PyValueError::new_err(format!("entity {tag} not found"))),
    })
}

#[pyfunction]
pub fn model_occ_get_properties(tag: i32) -> PyResult<(f64, f64, f64, f64, f64)> {
    with_current_model(|model| match model.shapes.get(&tag) {
        Some(OccShape::Body { body, .. }) => {
            let vol = body.volume();
            let area = body.area();
            let c = body.centroid();
            Ok((vol, area, c.x, c.y, c.z))
        }
        Some(_) => Ok((0.0, 0.0, 0.0, 0.0, 0.0)),
        None => Err(PyValueError::new_err(format!("entity {tag} not found"))),
    })
}

// ── v1 honest omissions ──────────────────────────────────────────────

#[pyfunction]
#[pyo3(signature = (tag, curve_tags, radii))]
pub fn model_occ_fillet(tag: i32, curve_tags: Vec<i32>, radii: Vec<f64>) -> PyResult<i32> {
    let _ = (tag, curve_tags, radii);
    Err(PyNotImplementedError::new_err(
        "occ.fillet needs the fillet kernel (TKFillet port) - not available yet",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, curve_tags, distances))]
pub fn model_occ_chamfer(tag: i32, curve_tags: Vec<i32>, distances: Vec<f64>) -> PyResult<i32> {
    let _ = (tag, curve_tags, distances);
    Err(PyNotImplementedError::new_err(
        "occ.chamfer needs the fillet kernel (TKFillet port) - not available yet",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, face_idx, dx, dy, dz, distance))]
pub fn model_occ_extrude(
    tag: i32, face_idx: i32, dx: f64, dy: f64, dz: f64, distance: f64,
) -> PyResult<i32> {
    let _ = (tag, face_idx, dx, dy, dz, distance);
    Err(PyNotImplementedError::new_err(
        "occ.extrude from a solid's face requires face extraction + prism - not wired in v1; \
         build prisms from 2-D profiles instead",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, face_idx, ax, ay, az, dx, dy, dz, angle))]
pub fn model_occ_revolve(tag: i32, face_idx: i32, ax: f64, ay: f64, az: f64, dx: f64, dy: f64, dz: f64, angle: f64) -> PyResult<i32> {
    let _ = (tag, face_idx, ax, ay, az, dx, dy, dz, angle);
    Err(PyNotImplementedError::new_err(
        "occ.revolve from a solid's face is not wired in v1",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, tolerance=1e-8))]
pub fn model_occ_heal_shapes(tag: i32, tolerance: f64) -> PyResult<()> {
    let _ = (tag, tolerance);
    Err(PyNotImplementedError::new_err(
        "occ.healShapes is not wired in v1 (shape healing runs inside STEP import)",
    ))
}

// ── synchronize ──────────────────────────────────────────────────────

/// Synchronize: convert every CAD body through the neutral surface mesh
/// door into the model's mesh (welded Triangle3 per entity), and record the
/// element -> entity map so physical groups apply at write time.
#[pyfunction]
pub fn model_occ_synchronize() -> PyResult<()> {
    with_current_model(|model| {
        let mut mesh = rmsh_model::Mesh::new();
        let mut element_entity: BTreeMap<u64, i32> = BTreeMap::new();
        for (&tag, shape) in &model.shapes {
            if let OccShape::Body { body, .. } = shape {
                let part = rmsh_model::surface_mesh(body);
                let offset = mesh.nodes.keys().copied().max().unwrap_or(0);
                let mut map: BTreeMap<u64, u64> = BTreeMap::new();
                for node in part.nodes.values() {
                    let new_id = node.id + offset;
                    map.insert(node.id, new_id);
                    mesh.add_node(rmsh_model::Node::new(
                        new_id,
                        node.position.x,
                        node.position.y,
                        node.position.z,
                    ));
                }
                let element_offset = mesh.elements.iter().map(|e| e.id).max().unwrap_or(0);
                for element in &part.elements {
                    let new_id = element.id + element_offset;
                    let node_ids: Vec<u64> = element.node_ids.iter().map(|n| map[n]).collect();
                    let el = rmsh_model::Element::new(new_id, element.etype, node_ids);
                    mesh.add_element(el);
                    element_entity.insert(new_id, tag);
                }
            }
        }
        model.mesh = mesh;
        model.element_entity = element_entity;
        Ok(())
    })
}
