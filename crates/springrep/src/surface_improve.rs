//! Isotropic remeshing of one curved face on its surface.
//!
//! The plane a face is meshed in (`surface_remesh`) distorts most surfaces:
//! near the poles of a trimmed sphere the triangles come out stretched. This
//! is the incremental remeshing of Botsch and Kobbelt ("A Remeshing Approach
//! to Multiresolution Modeling", 2004), with the loop of pmp-library's
//! `remeshing.cpp` (MIT): split long edges, collapse short ones, flip edges,
//! smooth along the surface. Unlike there, a flip or a move has to improve
//! the smallest angle around it.
//!
//! The nodes on the rim of the face are shared with its neighbours and stay.
//! A seam is an ordinary line of interior edges here.

use std::collections::{HashMap, HashSet};

use springrep::geom::Surface;
use springrep::math::Vec3;

/// Most rounds of split, collapse, flip and smooth (pmp-library's default is 10;
/// the input here is much closer to the goal than a general mesh).
const MAX_ROUNDS: usize = 6;
/// Smoothing steps per round.
const SMOOTHING_STEPS: usize = 3;
/// A new triangle may turn from the surface normal by at most this (cosine).
const MIN_NORMAL_DOT: f64 = 0.5;

/// A face mesh being improved. `points` beyond the input ones are new.
pub(crate) struct Patch {
    pub(crate) points: Vec<Vec3>,
    pub(crate) triangles: Vec<[u32; 3]>,
}

/// The smallest triangle angle, in degrees.
pub(crate) fn min_angle(patch: &Patch) -> f64 {
    let angles = patch.triangles.iter().map(|t| {
        let [a, b, c] = t.map(|v| patch.points[v as usize]);
        triangle_angle(a, b, c)
    });
    angles.fold(180.0, f64::min)
}

/// Remesh `patch` towards the edge length `size` gives at a point. The nodes
/// in `pinned` stay, as do those on the rim. `outward` is 1 or -1: the side
/// of the surface normal the triangles face. Stops once every angle is at least
/// `goal` degrees; `None` when the smallest angle does not grow.
pub(crate) fn improve(
    patch: &Patch,
    surface: &Surface,
    outward: f64,
    pinned: &[u32],
    size: &dyn Fn(Vec3) -> f64,
    goal: f64,
) -> Option<Patch> {
    let mut work = Work::new(patch, surface, outward, pinned, size);
    for _ in 0..MAX_ROUNDS {
        work.split_long_edges();
        work.collapse_short_edges();
        work.flip_edges();
        for _ in 0..SMOOTHING_STEPS {
            work.smooth();
        }
        work.flip_edges();
        if work.smallest_angle() >= goal {
            break;
        }
    }
    let out = Patch {
        points: work.points,
        triangles: work.triangles.into_iter().flatten().collect(),
    };
    (min_angle(&out) > min_angle(patch)).then_some(out)
}

struct Work<'a> {
    surface: &'a Surface,
    outward: f64,
    size_at: &'a dyn Fn(Vec3) -> f64,
    points: Vec<Vec3>,
    sizes: Vec<f64>,
    fixed: Vec<bool>,
    /// `None` is a removed triangle.
    triangles: Vec<Option<[u32; 3]>>,
    /// The triangles around each point.
    stars: Vec<Vec<u32>>,
}

impl<'a> Work<'a> {
    fn new(
        patch: &Patch,
        surface: &'a Surface,
        outward: f64,
        pinned: &[u32],
        size_at: &'a dyn Fn(Vec3) -> f64,
    ) -> Self {
        let n = patch.points.len();
        let mut work = Work {
            surface,
            outward,
            size_at,
            points: patch.points.clone(),
            sizes: patch.points.iter().map(|&p| size_at(p)).collect(),
            fixed: vec![false; n],
            triangles: Vec::new(),
            stars: vec![Vec::new(); n],
        };
        let mut uses: HashMap<[u32; 2], u32> = HashMap::new();
        for &t in &patch.triangles {
            work.add(t);
            for k in 0..3 {
                *uses.entry(key(t[k], t[(k + 1) % 3])).or_default() += 1;
            }
        }
        for (e, _) in uses.iter().filter(|(_, count)| **count != 2) {
            work.fixed[e[0] as usize] = true;
            work.fixed[e[1] as usize] = true;
        }
        for &v in pinned {
            work.fixed[v as usize] = true;
        }
        work
    }

    fn smallest_angle(&self) -> f64 {
        let angles = self.triangles.iter().flatten().map(|t| {
            let [a, b, c] = t.map(|v| self.at(v));
            triangle_angle(a, b, c)
        });
        angles.fold(180.0, f64::min)
    }

    fn at(&self, v: u32) -> Vec3 {
        self.points[v as usize]
    }

    fn add(&mut self, t: [u32; 3]) {
        let id = self.triangles.len() as u32;
        self.triangles.push(Some(t));
        for v in t {
            self.stars[v as usize].push(id);
        }
    }

    fn remove(&mut self, id: u32) {
        if let Some(t) = self.triangles[id as usize].take() {
            for v in t {
                self.stars[v as usize].retain(|&x| x != id);
            }
        }
    }

    fn star(&self, v: u32) -> impl Iterator<Item = (u32, [u32; 3])> + '_ {
        let ids = self.stars[v as usize].iter();
        ids.filter_map(|&id| self.triangles[id as usize].map(|t| (id, t)))
    }

    fn neighbours(&self, v: u32) -> HashSet<u32> {
        let mut out: HashSet<u32> = self.star(v).flat_map(|(_, t)| t).collect();
        out.remove(&v);
        out
    }

    /// Every edge once, in a fixed order.
    fn edges(&self) -> Vec<[u32; 2]> {
        let mut out: Vec<[u32; 2]> = Vec::new();
        for t in self.triangles.iter().flatten() {
            out.extend((0..3).map(|k| key(t[k], t[(k + 1) % 3])));
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The two triangles at `[a, b]` with their apexes; `None` on the rim.
    fn wings(&self, [a, b]: [u32; 2]) -> Option<[(u32, [u32; 3], u32); 2]> {
        let mut it = self.star(a).filter(|(_, t)| t.contains(&b));
        let (one, two) = (it.next()?, it.next()?);
        if it.next().is_some() {
            return None;
        }
        let apex = |t: [u32; 3]| t.into_iter().find(|&v| v != a && v != b);
        Some([(one.0, one.1, apex(one.1)?), (two.0, two.1, apex(two.1)?)])
    }

    fn project(&self, p: Vec3) -> Vec3 {
        let uv = self.surface.project(p);
        self.surface.eval(uv.x, uv.y)
    }

    /// Edge length relative to the wanted one.
    fn relative_length(&self, a: u32, b: u32) -> f64 {
        let wanted = 0.5 * (self.sizes[a as usize] + self.sizes[b as usize]);
        self.at(a).dist(self.at(b)) / wanted
    }

    /// The smallest angle of a triangle, or a negative value when it does not
    /// face outward.
    fn quality(&self, p: [Vec3; 3]) -> f64 {
        let Some(n) = (p[1] - p[0]).cross(p[2] - p[0]).unit() else {
            return -1.0;
        };
        let uv = self.surface.project((p[0] + p[1] + p[2]) / 3.0);
        if n.dot(self.surface.normal(uv.x, uv.y)) * self.outward < MIN_NORMAL_DOT {
            return -1.0;
        }
        triangle_angle(p[0], p[1], p[2])
    }

    fn quality_of(&self, t: [u32; 3]) -> f64 {
        self.quality(t.map(|v| self.at(v)))
    }

    fn star_quality(&self, v: u32, at: Vec3) -> f64 {
        let qualities = self
            .star(v)
            .map(|(_, t)| self.quality(t.map(|w| if w == v { at } else { self.at(w) })));
        qualities.fold(180.0, f64::min)
    }

    fn split_long_edges(&mut self) {
        for e in self.edges() {
            let [a, b] = e;
            if self.relative_length(a, b) <= 4.0 / 3.0 {
                continue;
            }
            let Some(wings) = self.wings(e) else {
                continue;
            };
            let p = self.project((self.at(a) + self.at(b)) * 0.5);
            let m = self.points.len() as u32;
            self.points.push(p);
            self.sizes.push((self.size_at)(p));
            self.fixed.push(false);
            self.stars.push(Vec::new());
            for (id, t, _) in wings {
                self.remove(id);
                self.add(t.map(|v| if v == b { m } else { v }));
                self.add(t.map(|v| if v == a { m } else { v }));
            }
        }
    }

    fn collapse_short_edges(&mut self) {
        for [a, b] in self.edges() {
            if self.relative_length(a, b) < 4.0 / 5.0 && !self.collapse(a, b) {
                self.collapse(b, a);
            }
        }
    }

    /// Merge `a` into `b` when that keeps a valid mesh, makes no long edge
    /// and no worse triangle.
    fn collapse(&mut self, a: u32, b: u32) -> bool {
        if self.fixed[a as usize] || self.wings(key(a, b)).is_none() {
            return false;
        }
        let (around_a, around_b) = (self.neighbours(a), self.neighbours(b));
        if around_a.intersection(&around_b).count() != 2 {
            return false;
        }
        for &v in around_a
            .iter()
            .filter(|&&v| v != b && !around_b.contains(&v))
        {
            // an edge between two rim nodes may exist in the next face too
            if self.fixed[v as usize] && self.fixed[b as usize]
                || self.relative_length(v, b) > 4.0 / 3.0
            {
                return false;
            }
        }
        let moved = self.star(a).filter(|(_, t)| !t.contains(&b));
        let new: Vec<[u32; 3]> = moved
            .map(|(_, t)| t.map(|v| if v == a { b } else { v }))
            .collect();
        let after = new.iter().map(|&t| self.quality_of(t));
        if after.fold(180.0, f64::min) < self.star_quality(a, self.at(a)).max(1.0) {
            return false;
        }
        for id in self.stars[a as usize].clone() {
            self.remove(id);
        }
        for t in new {
            self.add(t);
        }
        true
    }

    /// Flip edges until no flip raises the smallest angle of its two
    /// triangles.
    fn flip_edges(&mut self) {
        for _ in 0..10 {
            let mut flips = 0;
            for e in self.edges() {
                flips += usize::from(self.flip(e));
            }
            if flips == 0 {
                break;
            }
        }
    }

    fn flip(&mut self, e: [u32; 2]) -> bool {
        let Some([(id0, t0, c), (id1, t1, d)]) = self.wings(e) else {
            return false;
        };
        let both_fixed = self.fixed[c as usize] && self.fixed[d as usize];
        if c == d || both_fixed || self.star(c).any(|(_, t)| t.contains(&d)) {
            return false;
        }
        // keep the winding: replace one end of the edge in each triangle
        let new0 = t0.map(|v| if v == e[0] { d } else { v });
        let new1 = t1.map(|v| if v == e[1] { c } else { v });
        let before = self.quality_of(t0).min(self.quality_of(t1));
        let after = self.quality_of(new0).min(self.quality_of(new1));
        if after <= before.max(0.0) + 1.0e-9 {
            return false;
        }
        self.remove(id0);
        self.remove(id1);
        self.add(new0);
        self.add(new1);
        true
    }

    /// Move every free point towards the area-weighted centre of its
    /// triangles, on the surface, as far as its smallest angle grows.
    fn smooth(&mut self) {
        for v in 0..self.points.len() as u32 {
            if self.fixed[v as usize] || self.stars[v as usize].is_empty() {
                continue;
            }
            let (mut sum, mut weight) = (Vec3::ZERO, 0.0);
            for (_, t) in self.star(v) {
                let [a, b, c] = t.map(|w| self.at(w));
                let area = (b - a).cross(c - a).norm();
                sum += (a + b + c) * (area / 3.0);
                weight += area;
            }
            if weight <= 0.0 {
                continue;
            }
            let from = self.at(v);
            let step = sum / weight - from;
            let before = self.star_quality(v, from);
            for factor in [1.0, 0.5, 0.25] {
                let to = self.project(from + step * factor);
                if self.star_quality(v, to) > before {
                    self.points[v as usize] = to;
                    self.sizes[v as usize] = (self.size_at)(to);
                    break;
                }
            }
        }
    }
}

fn key(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

/// The smallest angle of a triangle in degrees.
fn triangle_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let angle = |p: Vec3, q: Vec3, r: Vec3| {
        let (u, v) = (q - p, r - p);
        u.cross(v).norm().atan2(u.dot(v)).to_degrees()
    };
    angle(a, b, c).min(angle(b, c, a)).min(angle(c, a, b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use springrep::geom::Cylinder;
    use springrep::math::Frame;

    /// A quarter of a cylinder meshed with needles: the result is made of
    /// good triangles of the wanted size, on the surface, facing outward,
    /// with the rim as it was.
    #[test]
    fn needles_become_good_triangles_and_the_rim_stays() {
        let surface = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            radius: 1.0,
        });
        // the rows between the rims are ten times too close to the bottom
        let rows = [0.0, 0.02, 0.04, 0.06, 0.2, 0.4, 0.6, 0.8, 1.0];
        let columns = 8u32;
        let mut patch = Patch {
            points: Vec::new(),
            triangles: Vec::new(),
        };
        for v in rows {
            for i in 0..=columns {
                patch.points.push(surface.eval(0.2 * f64::from(i), v));
            }
        }
        for r in 0..rows.len() as u32 - 1 {
            for i in 0..columns {
                let a = r * (columns + 1) + i;
                let c = a + columns + 1;
                patch.triangles.extend([[a, a + 1, c + 1], [a, c + 1, c]]);
            }
        }
        let better = improve(&patch, &surface, 1.0, &[], &|_| 0.2, 60.0).expect("improves");
        assert!(min_angle(&better) > min_angle(&patch));
        let mut uses: HashMap<[u32; 2], u32> = HashMap::new();
        for t in &better.triangles {
            let [a, b, c] = t.map(|v| better.points[v as usize]);
            let mid = surface.project((a + b + c) / 3.0);
            assert!((b - a).cross(c - a).dot(surface.normal(mid.x, mid.y)) > 0.0);
            for k in 0..3 {
                *uses.entry(key(t[k], t[(k + 1) % 3])).or_default() += 1;
            }
        }
        for p in &better.points {
            assert!(((p.x * p.x + p.y * p.y).sqrt() - 1.0).abs() < 1.0e-12);
        }
        let rim = |t: &[[u32; 3]]| {
            let mut n: HashMap<[u32; 2], u32> = HashMap::new();
            for t in t {
                for k in 0..3 {
                    *n.entry(key(t[k], t[(k + 1) % 3])).or_default() += 1;
                }
            }
            let mut rim: Vec<_> = n
                .into_iter()
                .filter(|(_, c)| *c == 1)
                .map(|(e, _)| e)
                .collect();
            rim.sort_unstable();
            rim
        };
        assert!(uses.values().all(|&c| c <= 2));
        assert_eq!(rim(&better.triangles), rim(&patch.triangles));
        // of the 27 points in the close rows, 6 are rim; few others are left
        let used: HashSet<u32> = better.triangles.iter().flatten().copied().collect();
        let close = used
            .iter()
            .map(|&v| better.points[v as usize])
            .filter(|p| p.z > 0.0 && p.z < 0.07);
        assert!(close.count() <= 10);
    }
}
