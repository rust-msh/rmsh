//! Kernel tests: a rebuilt index, orientations, stars and Euler characteristic
//! on generic and exactly degenerate inputs; the cavity acceptance rule;
//! constrained faces; flips and relocation.

use super::*;

/// Deterministic small LCG so the tests never depend on a seed source.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 11
    }
    /// Uniform in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        self.next() as f64 / (1u64 << 53) as f64
    }
}

const NO_NODE: u64 = u64::MAX;

/// A tetrahedron enclosing the cube `[-1, 1]^3` (and a wide margin).
fn super_tet(cx: &mut TetComplex) -> [u32; 4] {
    [
        cx.add_vertex([-1.0, -1.0, -1.0], VertexKind::Super, NO_NODE),
        cx.add_vertex([6.0, -1.0, -1.0], VertexKind::Super, NO_NODE),
        cx.add_vertex([-1.0, 6.0, -1.0], VertexKind::Super, NO_NODE),
        cx.add_vertex([-1.0, -1.0, 6.0], VertexKind::Super, NO_NODE),
    ]
}

fn seeded() -> (TetComplex, u32) {
    let mut cx = TetComplex::new();
    let s = super_tet(&mut cx);
    let t = cx.create_tet(s).expect("super tetrahedron");
    (cx, t)
}

fn random_points(n: usize, seed: u64) -> Vec<[f64; 3]> {
    let mut rng = Lcg(seed);
    (0..n)
        .map(|_| {
            [
                2.0 * rng.unit() - 1.0,
                2.0 * rng.unit() - 1.0,
                2.0 * rng.unit() - 1.0,
            ]
        })
        .collect()
}

fn insert_all(cx: &mut TetComplex, pts: &[[f64; 3]], hint: u32) -> u32 {
    let mut hint = hint;
    for (k, &p) in pts.iter().enumerate() {
        let out = cx
            .insert(p, VertexKind::Interior, NO_NODE, Some(hint))
            .unwrap_or_else(|e| panic!("insertion {k} of {p:?} failed: {e:?}"));
        hint = *out.new_tets.last().unwrap();
    }
    hint
}

fn total_volume(cx: &TetComplex) -> f64 {
    cx.alive_tets()
        .map(|t| {
            let p = cx.points(t);
            dot(sub(p[0], p[3]), cross(sub(p[1], p[3]), sub(p[2], p[3]))).abs() / 6.0
        })
        .sum()
}

/// Unique keys of every face of the live complex.
fn face_keys(cx: &TetComplex) -> Vec<[u32; 3]> {
    let mut keys: Vec<[u32; 3]> = cx
        .alive_tets()
        .flat_map(|t| (0..4).map(move |i| face_key(cx.face(t, i))))
        .collect();
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn is_super_tet(cx: &TetComplex, t: TetId) -> bool {
    cx.vertices_of(t)
        .iter()
        .any(|&v| cx.vertex(v).kind == VertexKind::Super)
}

fn remove_super(cx: &mut TetComplex) {
    let super_tets: Vec<TetId> = cx.alive_tets().filter(|&t| is_super_tet(cx, t)).collect();
    cx.delete_tets(&super_tets);
}

fn check_hull(cx: &TetComplex) {
    for t in cx.alive_tets() {
        assert!(!is_super_tet(cx, t), "a super tetrahedron survived");
    }
    for key in face_keys(cx) {
        let (a, b) = cx.face_tets(key);
        assert!(a.is_some(), "orphan face index entry {key:?}");
        if b.is_none() {
            assert!(
                key.iter().all(|&v| cx.vertex(v).kind != VertexKind::Super),
                "hull face {key:?} touches a super vertex"
            );
        }
    }
}

/// The cube `[-0.5, 0.5]^3` (eight exactly co-spherical corners) inside the
/// super tetrahedron, plus one interior triangle of its bottom face.
fn cube_complex() -> (TetComplex, [u32; 3]) {
    let mut pts = Vec::new();
    for k in 0..8 {
        pts.push([
            if k & 1 != 0 { 0.5 } else { -0.5 },
            if k & 2 != 0 { 0.5 } else { -0.5 },
            if k & 4 != 0 { 0.5 } else { -0.5 },
        ]);
    }
    let (mut cx, s) = seeded();
    insert_all(&mut cx, &pts, s);
    cx.verify().expect("valid cube");
    cx.verify_delaunay().expect("the cube is weakly Delaunay");
    let bottom = face_keys(&cx)
        .into_iter()
        .find(|f| {
            let (a, b) = cx.face_tets(*f);
            a.is_some() && b.is_some() && cx.face_points(*f).iter().all(|p| p[2] == -0.5)
        })
        .expect("the bottom face is triangulated");
    (cx, bottom)
}

fn centroid(fp: &[[f64; 3]; 3]) -> [f64; 3] {
    [
        (fp[0][0] + fp[1][0] + fp[2][0]) / 3.0,
        (fp[0][1] + fp[1][1] + fp[2][1]) / 3.0,
        (fp[0][2] + fp[1][2] + fp[2][2]) / 3.0,
    ]
}

#[test]
fn random_points_form_a_valid_delaunay_triangulation() {
    let pts = random_points(400, 0x0de1a0_2026);
    let (mut cx, s) = seeded();
    let hint = insert_all(&mut cx, &pts, s);
    cx.verify().expect("valid complex");
    cx.verify_delaunay().expect("weakly Delaunay");
    assert!(cx.alive_count() > 2400);

    // the walk really locates: the hinted tetrahedron contains its point
    let last = pts.last().unwrap();
    assert!(matches!(
        cx.locate(*last, Some(hint)).unwrap(),
        Location::Inside(t) if cx.points(t).contains(last)
    ));

    remove_super(&mut cx);
    cx.verify().expect("valid after removal");
    cx.verify_delaunay().expect("weakly Delaunay after removal");
    check_hull(&cx);
    assert!(cx.alive_count() > 2000);
    for (vi, _) in pts.iter().enumerate() {
        let vi = (vi + 4) as u32;
        assert!(cx.star(vi).count() > 0, "point {vi} is not meshed");
    }
    let volume = total_volume(&cx);
    assert!(
        (5.0..8.0).contains(&volume),
        "hull volume of 400 points in the unit cube: {volume}"
    );
}

#[test]
fn lattice_degeneracies_stay_valid_and_delaunay() {
    // A 4^3 integer lattice: co-spherical and coplanar sets everywhere.
    let mut pts = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                pts.push([
                    i as f64 * 0.5 - 0.75,
                    j as f64 * 0.5 - 0.75,
                    k as f64 * 0.5 - 0.75,
                ]);
            }
        }
    }
    let (mut cx, s) = seeded();
    insert_all(&mut cx, &pts, s);
    cx.verify().expect("valid complex");
    cx.verify_delaunay().expect("weakly Delaunay");
    remove_super(&mut cx);
    cx.verify().expect("valid after removal");
    check_hull(&cx);
    // no flat tetrahedron survived the exact degeneracies
    for t in cx.alive_tets() {
        assert!(cx.quality(t).min_dihedral_deg > 1.0e-6);
    }
    let volume = total_volume(&cx);
    assert!(
        (volume - 3.375).abs() < 1.0e-9,
        "lattice hull volume {volume}"
    );
}

#[test]
fn duplicate_outside_and_degenerate_inserts_are_refused() {
    let (mut cx, s) = seeded();
    let p = [0.1, -0.2, 0.3];
    cx.insert(p, VertexKind::Interior, NO_NODE, Some(s))
        .expect("first insert");
    assert_eq!(
        cx.insert(p, VertexKind::Interior, NO_NODE, Some(s))
            .unwrap_err(),
        TetError::Duplicate
    );
    assert_eq!(
        cx.insert([7.0, 0.0, 0.0], VertexKind::Interior, NO_NODE, Some(s))
            .unwrap_err(),
        TetError::Outside
    );
    // a vertex position that already exists is refused too
    assert_eq!(
        cx.insert([-1.0, -1.0, -1.0], VertexKind::Interior, NO_NODE, Some(s))
            .unwrap_err(),
        TetError::Duplicate
    );
    cx.verify().expect("still valid");
}

#[test]
fn a_point_inside_a_face_inserts_through_the_generic_cavity() {
    let (mut cx, f) = cube_complex();
    let fp = cx.face_points(f);
    let p = centroid(&fp); // exactly in the plane z = -0.5, strictly inside f
    let out = cx
        .insert(p, VertexKind::Boundary, 42, None)
        .expect("the face centre inserts");
    assert_eq!(cx.vertex(out.vertex).kind, VertexKind::Boundary);
    assert_eq!(cx.vertex(out.vertex).node_id, 42);
    cx.verify().expect("valid after the insertion");
    assert!(!cx.has_face(f), "the old face survived");
    let star: Vec<TetId> = cx.star(out.vertex).collect();
    assert!(star.len() >= 4);
    for &c in &f {
        assert!(star.iter().any(|&t| cx.vertices_of(t).contains(&c)));
    }
}

#[test]
fn a_point_on_an_edge_splits_it() {
    let (mut cx, _f) = cube_complex();
    // the centre of the bottom square lies on a diagonal of the square,
    // which is an edge of the triangulation
    let p = [0.0, 0.0, -0.5];
    let diagonal: Option<[u32; 2]> = face_keys(&cx)
        .into_iter()
        .flat_map(|f| [[f[0], f[1]], [f[1], f[2]], [f[2], f[0]]])
        .find(|e| {
            let (a, b) = (cx.pos(e[0]), cx.pos(e[1]));
            a[2] == -0.5 && b[2] == -0.5 && a[0] == -b[0] && a[1] == -b[1]
        });
    let [a, b] = diagonal.expect("one diagonal of the bottom square is an edge");
    let out = cx
        .insert(p, VertexKind::Boundary, NO_NODE, None)
        .expect("the edge midpoint inserts");
    cx.verify().expect("valid after the split");
    assert!(!cx.has_edge(a, b), "the split edge survived");
    assert!(cx.has_edge(a, out.vertex) && cx.has_edge(b, out.vertex));
}

#[test]
fn explicit_cavity_over_a_constrained_facet_builds_the_tent() {
    let (mut cx, f) = cube_complex();
    cx.constrain_face(f);
    let p = centroid(&cx.face_points(f));
    let (t1, t2) = cx.face_tets(f);
    let cavity = [t1.unwrap(), t2.unwrap()];
    let out = cx
        .insert_in_cavity(p, VertexKind::Boundary, 7, &cavity)
        .expect("the tent inserts");
    assert_eq!(out.new_tets.len(), 6);
    assert_eq!(out.split_faces.len(), 1);
    assert_eq!(face_key(out.split_faces[0]), f);
    cx.verify().expect("valid tent");
    assert!(!cx.has_face(f), "the old facet survived");
    for (x, y) in [(0usize, 1usize), (1, 2), (2, 0)] {
        let key = face_key([f[x], f[y], out.vertex]);
        let (a, b) = cx.face_tets(key);
        assert!(
            a.is_some() && b.is_some(),
            "sub-face {key:?} is not interior"
        );
        assert!(
            cx.is_constrained(key),
            "sub-face {key:?} lost the constraint"
        );
    }
    // an explicit cavity cannot straddle a constrained facet it does not split
    let other = face_keys(&cx)
        .into_iter()
        .find(|k| cx.is_constrained(*k))
        .unwrap();
    let (a, b) = cx.face_tets(other);
    let q = [0.25, 0.25, -0.25];
    assert_eq!(
        cx.insert_in_cavity(q, VertexKind::Interior, NO_NODE, &[a.unwrap(), b.unwrap()])
            .unwrap_err(),
        TetError::Invalid
    );
    cx.verify().expect("still valid after the refusal");
}

#[test]
fn constrained_faces_survive_insertion_and_flips() {
    let (mut cx, f) = cube_complex();
    cx.constrain_face(f);
    // a point just outside the cube, under the facet: its unconstrained cavity
    // would flood the cube through the other faces
    let c = centroid(&cx.face_points(f));
    let p = [c[0], c[1], -0.5 - 0.05];
    let out = cx
        .insert(p, VertexKind::Interior, NO_NODE, None)
        .expect("inserts");
    cx.verify().expect("valid after the insertion");
    let (a, b) = cx.face_tets(f);
    assert!(
        a.is_some() && b.is_some(),
        "the constrained face lost a side"
    );
    assert!(cx.is_constrained(f));
    for t in out.new_tets {
        assert!(
            cx.points(t).iter().all(|q| q[2] <= -0.5),
            "a new tetrahedron crosses the constrained facet"
        );
    }
    let (a, b) = cx.face_tets(f);
    let mut flipped = false;
    for t in [a.unwrap(), b.unwrap()] {
        for i in 0..4 {
            if face_key(cx.face(t, i)) == f {
                assert_eq!(cx.flip23(t, i).unwrap_err(), TetError::Invalid);
                flipped = true;
            }
        }
    }
    assert!(flipped);
    cx.verify().expect("still valid");
}

#[test]
fn flips_preserve_validity_and_volume() {
    let pts = random_points(150, 7);
    let (mut cx, s) = seeded();
    insert_all(&mut cx, &pts, s);
    remove_super(&mut cx);
    cx.verify().expect("valid");
    let volume = total_volume(&cx);
    let mut rng = Lcg(99);
    let (mut done23, mut done32) = (0usize, 0usize);
    for _ in 0..600 {
        let tets: Vec<TetId> = cx.alive_tets().collect();
        let t = tets[rng.next() as usize % tets.len()];
        if rng.next() & 1 == 0 {
            let i = (rng.next() % 4) as usize;
            if cx.flip23(t, i).is_ok() {
                done23 += 1;
            }
        } else {
            let v = cx.vertices_of(t);
            let (a, b) = (v[0], v[1 + (rng.next() % 3) as usize]);
            if cx.flip32(a, b).is_ok() {
                done32 += 1;
            }
        }
        if let Err(e) = cx.verify() {
            panic!("invalid after a flip: {e}");
        }
        assert!((total_volume(&cx) - volume).abs() < 1.0e-9 * volume);
    }
    assert!(done23 > 0, "no 2-3 flip ever applied");
    assert!(done32 > 0, "no 3-2 flip ever applied");
}

#[test]
fn relocation_refuses_to_invert_the_star() {
    let pts = random_points(60, 3);
    let (mut cx, s) = seeded();
    insert_all(&mut cx, &pts, s);
    remove_super(&mut cx);
    cx.verify().expect("valid");
    let volume = total_volume(&cx);
    // an interior vertex: its star has a full (closed) link
    let v = (4..cx.verts.len() as u32)
        .find(|&v| {
            let star: Vec<TetId> = cx.star(v).collect();
            star.iter().all(|&t| {
                (0..4).all(|i| !cx.face(t, i).contains(&v) || cx.face_neighbor(t, i).is_some())
            })
        })
        .expect("an interior vertex");
    let mut rng = Lcg(5);
    let mut moved = 0usize;
    for _ in 0..200 {
        let old = cx.pos(v);
        let step = [
            (rng.unit() - 0.5) * 0.1,
            (rng.unit() - 0.5) * 0.1,
            (rng.unit() - 0.5) * 0.1,
        ];
        let p = [old[0] + step[0], old[1] + step[1], old[2] + step[2]];
        if cx.move_vertex(v, p).is_ok() {
            moved += 1;
            cx.verify().expect("valid after the move");
        }
    }
    assert!(moved > 0, "no relocation ever accepted");
    assert!(
        moved < 200,
        "every relocation accepted: the guard never fired"
    );
    assert!((total_volume(&cx) - volume).abs() < 1.0e-9 * volume);
    // a move onto a neighbour is refused
    let t = cx.star(v).next().unwrap();
    let nb = cx.vertices_of(t).into_iter().find(|&x| x != v).unwrap();
    assert!(cx.move_vertex(v, cx.pos(nb)).is_err());
    cx.verify().expect("valid after the refusal");
}

/// A 2-3 flip succeeds exactly when the three new tetrahedra are positive,
/// whatever the position of the shared face within its two tetrahedra.
#[test]
fn flip23_accepts_every_convex_pair() {
    let (mut cx, t) = seeded();
    insert_all(&mut cx, &random_points(60, 0xf11b), t);
    let (mut convex, mut refused) = (0, 0);
    for t in cx.alive_tets().collect::<Vec<_>>() {
        for i in 0..4 {
            let Some(nb) = cx.face_neighbor(t, i) else {
                continue;
            };
            let face = cx.face(t, i);
            let apex = |t: TetId| cx.vertices_of(t).into_iter().find(|v| !face.contains(v));
            let (d, e) = (cx.pos(apex(t).unwrap()), cx.pos(apex(nb).unwrap()));
            let f = cx.face_points(face);
            let o = [0, 1, 2].map(|k| orient3d(f[k], f[(k + 1) % 3], d, e).unwrap());
            let possible = o[0] != 0 && o[0] == o[1] && o[1] == o[2];
            let before = total_volume(&cx);
            let mut trial = cx.clone();
            assert_eq!(trial.flip23(t, i).is_ok(), possible, "{o:?}");
            if possible {
                convex += 1;
                trial.verify().expect("consistent after the flip");
                assert!((total_volume(&trial) - before).abs() < 1e-9 * before);
            } else {
                refused += 1;
            }
        }
    }
    assert!(convex > 50 && refused > 50, "{convex} / {refused}");
}
