//! `model.occ.*` bindings: OCC-style CAD construction over the default
//! kernel integration ([`rmsh_springrep`]) — primitives, booleans,
//! transforms, mass properties and STEP import, with the surface mesh mounted
//! through the kernel-neutral tessellation door.

use std::collections::BTreeMap;
use std::path::Path;

use glam::DVec3;
use pyo3::exceptions::{PyNotImplementedError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use rmsh_springrep::{Solid, boolean, measure, primitives, step, transform};

use crate::state::{OccShape, with_current_model};

fn insert_body(model: &mut crate::state::Model, dim: i32, body: Solid) -> i32 {
    let tag = model.alloc_tag();
    model.shapes.insert(tag, OccShape::Body { dim, body });
    tag
}

fn build_err(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(format!("primitive build failed: {e}"))
}

fn to_arr(p: DVec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// A planar face bounded by a closed polygon through `points`.
fn polygon_face(points: &[DVec3]) -> rmsh_springrep::Result<Solid> {
    let points: Vec<[f64; 3]> = points.iter().map(|p| to_arr(*p)).collect();
    primitives::planar_polygon(&points)
}

#[pyfunction]
#[pyo3(signature = (x, y, z, dx, dy, dz, tag=-1))]
pub fn model_occ_add_box(
    x: f64,
    y: f64,
    z: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let body = primitives::box_solid([x, y, z], [dx, dy, dz]).map_err(build_err)?;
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
        let body = primitives::sphere([x, y, z], r).map_err(build_err)?;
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
    x: f64,
    y: f64,
    z: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    r: f64,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        if axis.length() <= 0.0 {
            return Err(PyValueError::new_err("cylinder axis vector is zero"));
        }
        let body = primitives::cylinder([x, y, z], [dx, dy, dz], r).map_err(build_err)?;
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
    x: f64,
    y: f64,
    z: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    r1: f64,
    r2: f64,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        if axis.length() <= 0.0 {
            return Err(PyValueError::new_err("cone axis vector is zero"));
        }
        let body = primitives::cone([x, y, z], [dx, dy, dz], r1, r2).map_err(build_err)?;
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
    x: f64,
    y: f64,
    z: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    r1: f64,
    r2: f64,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let axis = DVec3::new(dx, dy, dz);
        if axis.length() <= 0.0 {
            return Err(PyValueError::new_err("torus axis vector is zero"));
        }
        let body = primitives::torus([x, y, z], [dx, dy, dz], r1, r2).map_err(build_err)?;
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
    x: f64,
    y: f64,
    z: f64,
    dx: f64,
    dy: f64,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let body = primitives::planar_rect(
            [x, y, z],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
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

/// v1 fidelity note: the disk is a 64-gon planar face (the kernel has no
/// analytic ellipse face primitive exposed here) — the same documented
/// deviation pattern as the P3 corpus field discretization.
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
                ));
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
    start_tag: i32,
    center_tag: i32,
    end_tag: i32,
    tag: i32,
) -> PyResult<i32> {
    with_current_model(|model| {
        let pts = match (
            model.shapes.get(&start_tag),
            model.shapes.get(&center_tag),
            model.shapes.get(&end_tag),
        ) {
            (Some(OccShape::Point(a)), Some(OccShape::Point(c)), Some(OccShape::Point(b))) => {
                (*a, *c, *b)
            }
            _ => {
                return Err(PyValueError::new_err(
                    "addCircleArc requires point entities",
                ));
            }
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
        model.shapes.insert(
            t,
            OccShape::Loop {
                dim: 1,
                members: curve_tags,
            },
        );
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
        model.shapes.insert(
            t,
            OccShape::Loop {
                dim: 2,
                members: surface_tags,
            },
        );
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
                )));
            }
        };
        for (_, t) in objects_iter {
            let next = match model.shapes.get(t) {
                Some(OccShape::Body { body, .. }) => body.clone(),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "boolean object entity {t} is not a CAD shape"
                    )));
                }
            };
            current = match flavor {
                // Within the object list, cut/intersect group with fuse.
                BooleanFlavor::Cut | BooleanFlavor::Fuse => boolean::union(&current, &next),
                BooleanFlavor::Intersect => boolean::intersection(&current, &next),
            }
            .map_err(|e| PyRuntimeError::new_err(format!("boolean failed: {e}")))?;
        }
        for (_, t) in &tools {
            let tool = match model.shapes.get(t) {
                Some(OccShape::Body { body, .. }) => body.clone(),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "boolean tool entity {t} is not a CAD shape"
                    )));
                }
            };
            current = match flavor {
                BooleanFlavor::Cut => boolean::difference(&current, &tool),
                BooleanFlavor::Fuse => boolean::union(&current, &tool),
                BooleanFlavor::Intersect => boolean::intersection(&current, &tool),
            }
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
    let _ = tag;
    let inputs: Vec<(i32, bool)> = object_dim_tags
        .iter()
        .map(|&(_, t)| (t, remove_object))
        .chain(tool_dim_tags.iter().map(|&(_, t)| (t, remove_tool)))
        .collect();
    with_current_model(|model| {
        let mut solids = Vec::new();
        for (t, _) in &inputs {
            match model.shapes.get(t) {
                Some(OccShape::Body { dim: 3, body }) => solids.push(body),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "occ.fragment works on solids; entity {t} is not one"
                    )));
                }
            }
        }
        let fragments = rmsh_springrep::fragment(&solids)
            .map_err(|e| PyRuntimeError::new_err(format!("fragment failed: {e}")))?;

        // An input that comes out as one piece of its own keeps its tag.
        let uncut = |i: usize| {
            let mut with_i = fragments.sources.iter().filter(|s| s.contains(&i));
            with_i.next().is_some_and(|s| s.len() == 1) && with_i.next().is_none()
        };
        let kept: Vec<bool> = (0..inputs.len()).map(|i| inputs[i].1 && uncut(i)).collect();
        for (t, remove) in &inputs {
            if *remove {
                model.shapes.remove(t);
            }
        }
        let mut out = Vec::new();
        let mut map = vec![Vec::new(); inputs.len()];
        for (body, sources) in fragments.pieces.into_iter().zip(&fragments.sources) {
            let tag = if kept[sources[0]] {
                let tag = inputs[sources[0]].0;
                model.shapes.insert(tag, OccShape::Body { dim: 3, body });
                tag
            } else {
                insert_body(model, 3, body)
            };
            out.push((3, tag));
            for &i in sources {
                map[i].push((3, tag));
            }
        }

        // The pieces stay conforming with what their inputs conformed to.
        let mut group: Vec<i32> = out.iter().map(|&(_, t)| t).collect();
        let shapes = &model.shapes;
        model.conforming.retain(|old| {
            let joined = old.iter().any(|t| inputs.iter().any(|(i, _)| i == t));
            if joined {
                group.extend(old.iter().filter(|t| shapes.contains_key(t)));
            }
            !joined
        });
        group.sort_unstable();
        group.dedup();
        model.conforming.push(group);
        Ok((out, map))
    })
}

// ── transforms / copies ──────────────────────────────────────────────

#[pyfunction]
pub fn model_occ_translate(dim_tags: Vec<(i32, i32)>, dx: f64, dy: f64, dz: f64) -> PyResult<()> {
    with_current_model(|model| {
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => {
                    *body = transform::translate(body, [dx, dy, dz]).map_err(build_err)?;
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
    dim_tags: Vec<(i32, i32)>,
    x: f64,
    y: f64,
    z: f64,
    ax: f64,
    ay: f64,
    az: f64,
    angle: f64,
) -> PyResult<()> {
    with_current_model(|model| {
        let axis = DVec3::new(ax, ay, az);
        if axis.length() == 0.0 {
            return Err(PyValueError::new_err("rotation axis is zero"));
        }
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => {
                    *body = transform::rotate(body, [x, y, z], [ax, ay, az], angle)
                        .map_err(build_err)?;
                }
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
    dim_tags: Vec<(i32, i32)>,
    x: f64,
    y: f64,
    z: f64,
    a: f64,
    b: f64,
    c: f64,
) -> PyResult<()> {
    with_current_model(|model| {
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => {
                    *body = transform::scale(body, [x, y, z], a, b, c).map_err(build_err)?;
                }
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
        if n.length() == 0.0 {
            return Err(PyValueError::new_err("mirror plane normal is zero"));
        }
        for (_, t) in &dim_tags {
            match model.shapes.get_mut(t) {
                Some(OccShape::Body { body, .. }) => {
                    *body = transform::mirror(body, [a, b, c], d).map_err(build_err)?;
                }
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
                    body: body.clone(),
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
    let body = step::read_step_file(Path::new(&file_name))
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
        Some(OccShape::Body { body, .. }) => Ok(measure::volume(body)),
        Some(_) => Ok(0.0),
        None => Err(PyValueError::new_err(format!("entity {tag} not found"))),
    })
}

#[pyfunction]
pub fn model_occ_get_properties(tag: i32) -> PyResult<(f64, f64, f64, f64, f64)> {
    with_current_model(|model| match model.shapes.get(&tag) {
        Some(OccShape::Body { body, .. }) => {
            let vol = measure::volume(body);
            let area = measure::area(body);
            let c = measure::centroid(body);
            Ok((vol, area, c[0], c[1], c[2]))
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
        "occ.fillet needs the fillet kernel - not available yet",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, curve_tags, distances))]
pub fn model_occ_chamfer(tag: i32, curve_tags: Vec<i32>, distances: Vec<f64>) -> PyResult<i32> {
    let _ = (tag, curve_tags, distances);
    Err(PyNotImplementedError::new_err(
        "occ.chamfer needs the fillet kernel - not available yet",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, face_idx, dx, dy, dz, distance))]
pub fn model_occ_extrude(
    tag: i32,
    face_idx: i32,
    dx: f64,
    dy: f64,
    dz: f64,
    distance: f64,
) -> PyResult<i32> {
    let _ = (tag, face_idx, dx, dy, dz, distance);
    Err(PyNotImplementedError::new_err(
        "occ.extrude from a solid's face requires face extraction + prism - not wired in v1; \
         build prisms from 2-D profiles instead",
    ))
}

#[pyfunction]
#[pyo3(signature = (tag, face_idx, ax, ay, az, dx, dy, dz, angle))]
pub fn model_occ_revolve(
    tag: i32,
    face_idx: i32,
    ax: f64,
    ay: f64,
    az: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    angle: f64,
) -> PyResult<i32> {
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

/// The tessellation deflection for synchronization: a fraction of the
/// shape's bounding-box diagonal.
fn sync_deflection(body: &Solid) -> f64 {
    let diagonal = measure::bounding_box(body)
        .map(|(lo, hi)| {
            let d = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        })
        .unwrap_or(1.0);
    (diagonal * 0.01).max(1.0e-4)
}

/// Synchronize: convert every CAD body through the kernel-neutral surface mesh
/// door into the model's mesh (welded Triangle3 per entity), and record the
/// element -> entity map so physical groups apply at write time.
#[pyfunction]
pub fn model_occ_synchronize() -> PyResult<()> {
    with_current_model(|model| {
        let mut mesh = rmsh_model::Mesh::new();
        let mut element_entity: BTreeMap<u64, i32> = BTreeMap::new();
        for (&tag, shape) in &model.shapes {
            if let OccShape::Body { body, .. } = shape {
                let part = rmsh_springrep::surface_mesh(body, sync_deflection(body))
                    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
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
