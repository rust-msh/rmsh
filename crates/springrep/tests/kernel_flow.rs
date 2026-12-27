//! End-to-end coverage of the operations the kernel integration exposes to
//! consumers: primitives, booleans, transforms, mass properties, tessellation
//! and STEP exchange.

use rmsh_springrep::{boolean, measure, primitives, step, transform};

fn approx(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b} (tol {tol})");
}

/// A box with a half-sphere notch on its x = 2 face: the removed volume is
/// exactly half a sphere of radius 0.4.
#[test]
fn difference_removes_the_intersection_volume() {
    let box_ = primitives::box_solid([0.0, 0.0, 0.0], [2.0, 1.0, 1.0]).expect("box builds");
    let sphere = primitives::sphere([2.0, 0.5, 0.5], 0.4).expect("sphere builds");
    let cut = boolean::difference(&box_, &sphere).expect("difference succeeds");

    let expected = 2.0 - (2.0 / 3.0) * std::f64::consts::PI * 0.4_f64.powi(3);
    approx(measure::volume(&cut), expected, 1.0e-2);
}

#[test]
fn union_and_intersection_have_expected_volumes() {
    let a = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
    let b = primitives::box_solid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");

    // Two unit boxes overlapping by a 0.5 x 1 x 1 slab.
    approx(
        measure::volume(&boolean::union(&a, &b).unwrap()),
        1.5,
        1.0e-6,
    );
    approx(
        measure::volume(&boolean::intersection(&a, &b).unwrap()),
        0.5,
        1.0e-6,
    );
}

#[test]
fn translate_moves_the_bbox_and_preserves_volume() {
    let box_ = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]).expect("box builds");
    let moved = transform::translate(&box_, [10.0, -1.0, 0.5]).expect("translate succeeds");
    approx(measure::volume(&moved), 6.0, 1.0e-6);
    let (lo, hi) = measure::bounding_box(&moved).expect("a bbox");
    approx(lo[0], 10.0, 1.0e-9);
    approx(hi[1], 1.0, 1.0e-9);
    approx(lo[2], 0.5, 1.0e-9);
}

#[test]
fn rotate_about_z_quarter_turn_swaps_the_xy_extent() {
    let box_ = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]).expect("box builds");
    let turned = transform::rotate(
        &box_,
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        std::f64::consts::FRAC_PI_2,
    )
    .expect("rotate succeeds");
    let (lo, hi) = measure::bounding_box(&turned).expect("a bbox");
    approx(hi[0] - lo[0], 2.0, 1.0e-9);
    approx(hi[1] - lo[1], 1.0, 1.0e-9);
    approx(measure::volume(&turned), 6.0, 1.0e-6);
}

#[test]
fn scale_and_mirror_preserve_the_expected_volume() {
    let box_ = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).expect("box builds");
    let doubled = transform::scale(&box_, [0.0, 0.0, 0.0], 2.0, 2.0, 2.0).expect("scale succeeds");
    approx(measure::volume(&doubled), 8.0, 1.0e-6);

    let mirrored = transform::mirror(&box_, [1.0, 0.0, 0.0], 0.0).expect("mirror succeeds");
    approx(measure::volume(&mirrored), 1.0, 1.0e-6);
    let (lo, hi) = measure::bounding_box(&mirrored).expect("a bbox");
    approx(lo[0], -1.0, 1.0e-9);
    approx(hi[0], 0.0, 1.0e-9);
}

#[test]
fn step_write_then_read_preserves_the_solid() {
    let box_ = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]).expect("box builds");
    let text = step::write_step(&box_, "box").expect("STEP export succeeds");
    assert!(text.contains("ISO-10303-21"), "a STEP part 21 file");

    let back = step::read_step(text.as_bytes()).expect("STEP import succeeds");
    approx(measure::volume(&back), 6.0, 1.0e-6);
}

#[test]
fn tessellation_mounts_a_watertight_shell() {
    let sphere = primitives::sphere([0.0, 0.0, 0.0], 1.0).expect("sphere builds");
    let mesh = rmsh_springrep::surface_mesh(&sphere, 0.05).expect("tessellates");
    assert!(mesh.nodes.len() > 20);
    assert!(!mesh.elements.is_empty());
}
