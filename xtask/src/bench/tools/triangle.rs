//! The Triangle adapter (2-D quality Delaunay).
//!
//! Triangle reads a PSLG (`.poly`), so the adapter writes the case's boundary
//! rings (outer first, then holes) and runs `triangle -pq30 -a<max area>`.
//! The output `.1.node` / `.1.ele` is parsed back into a 2-D `Mesh`.
//!
//! Verified against the upstream 2005 sources, built 32-bit: Triangle casts
//! pointers through `unsigned long`, which truncates on 64-bit Windows.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use rmsh_model::{Element, ElementType, Mesh, Node};

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, run_command,
};
use crate::bench::case::Case;

/// The Triangle adapter.
pub struct Triangle;

impl ToolAdapter for Triangle {
    fn id(&self) -> &'static str {
        "triangle"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[2]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover(
            "TRIANGLE_EXE",
            &["triangle", "triangle.exe"],
            &["triangle"],
        )?;
        Some(ToolBinary {
            id: "triangle",
            path,
            version: "Shewchuk Triangle".to_string(),
        })
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        _surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        let domain = case
            .domain()
            .ok_or_else(|| AdapterError::new("case has no 2-D domain"))?;
        let stem = workdir.join(format!("triangle_{}", case.id.as_str()));
        let poly = write_poly(&stem, &domain.boundaries)?;

        // Maximum triangle area of an equilateral triangle with edge `size`.
        let max_area = 3.0_f64.sqrt() / 4.0 * case.size * case.size;
        let mut cmd = Command::new(&bin.path);
        cmd.arg("-pq30")
            .arg(format!("-a{max_area:.17}"))
            .arg(&poly);
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "triangle failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let node_path = stem.with_extension("1.node");
        let ele_path = stem.with_extension("1.ele");
        if !ele_path.is_file() {
            return Err(AdapterError::new(format!(
                "triangle produced no triangles for {}: {}",
                case.id.as_str(),
                String::from_utf8_lossy(&output.stdout).trim()
            )));
        }
        let mesh = load_triangle(&node_path, &ele_path)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![
                format!("triangle {}", bin.version),
                "quality mesh: -q30, max area from the target edge".into(),
            ],
        })
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, _workdir: &Path) -> Option<f64> {
        let mut best = f64::INFINITY;
        for _ in 0..3 {
            let cmd = Command::new(&bin.path);
            let start = Instant::now();
            run_command(cmd, timeout).ok()?;
            best = best.min(start.elapsed().as_secs_f64() * 1000.0);
        }
        best.is_finite().then_some(best)
    }
}

/// Write the case's boundary rings as a Triangle PSLG (`.poly`).
///
/// The first ring is the outer boundary; every following ring is a hole and
/// gets one interior point, which is how Triangle identifies holes.
pub fn write_poly(stem: &Path, boundaries: &[Vec<[f64; 2]>]) -> Result<PathBuf, AdapterError> {
    if boundaries.is_empty() {
        return Err(AdapterError::new("empty boundary list"));
    }
    let path = stem.with_extension("poly");
    let total: usize = boundaries.iter().map(Vec::len).sum();
    let mut text = format!("{total} 2 0 0\n");

    let mut index = 1usize;
    let mut rings = Vec::with_capacity(boundaries.len());
    for ring in boundaries {
        let start = index;
        for p in ring {
            text.push_str(&format!("{index} {:.17} {:.17}\n", p[0], p[1]));
            index += 1;
        }
        rings.push((start, ring.len()));
    }

    let segments: usize = rings.iter().map(|(_, n)| *n).sum();
    text.push_str(&format!("{segments} 0\n"));
    let mut segment = 1usize;
    for (start, n) in &rings {
        for i in 0..*n {
            let a = start + i;
            let b = start + (i + 1) % n;
            text.push_str(&format!("{segment} {a} {b}\n"));
            segment += 1;
        }
    }

    let holes = &boundaries[1..];
    text.push_str(&format!("{}\n", holes.len()));
    for (i, hole) in holes.iter().enumerate() {
        let p = interior_point(hole);
        text.push_str(&format!("{} {:.17} {:.17}\n", i + 1, p[0], p[1]));
    }

    std::fs::write(&path, text)
        .map_err(|e| AdapterError::new(format!("write {}: {e}", path.display())))?;
    Ok(path)
}

/// A point inside a simple ring: the centroid, falling back to the average
/// of the first three vertices when the centroid is outside a concave ring.
fn interior_point(ring: &[[f64; 2]]) -> [f64; 2] {
    let n = ring.len() as f64;
    let centroid = [
        ring.iter().map(|p| p[0]).sum::<f64>() / n,
        ring.iter().map(|p| p[1]).sum::<f64>() / n,
    ];
    if point_in_ring(centroid, ring) {
        return centroid;
    }
    if ring.len() >= 3 {
        let m = 3.0;
        let p = [
            (ring[0][0] + ring[1][0] + ring[2][0]) / m,
            (ring[0][1] + ring[1][1] + ring[2][1]) / m,
        ];
        if point_in_ring(p, ring) {
            return p;
        }
    }
    centroid
}

fn point_in_ring(p: [f64; 2], ring: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = ring.len();
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Parse Triangle's `.1.node` / `.1.ele` output.
pub fn load_triangle(node_path: &Path, ele_path: &Path) -> Result<Mesh, AdapterError> {
    let node_text = std::fs::read_to_string(node_path)
        .map_err(|e| AdapterError::new(format!("read {}: {e}", node_path.display())))?;
    let mut lines = data_lines(&node_text);
    let header = lines
        .next()
        .ok_or_else(|| AdapterError::new("empty Triangle node file"))?;
    let count: usize = header
        .split_whitespace()
        .next()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| AdapterError::new("bad Triangle node header"))?;

    let mut mesh = Mesh::new();
    for (k, line) in lines.enumerate() {
        if k >= count {
            break;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 3 {
            continue;
        }
        let id = parse_u64(parts[0], "node id")?;
        let x = parse_f64(parts[1], "node x")?;
        let y = parse_f64(parts[2], "node y")?;
        mesh.add_node(Node::new(id, x, y, 0.0));
    }

    let ele_text = std::fs::read_to_string(ele_path)
        .map_err(|e| AdapterError::new(format!("read {}: {e}", ele_path.display())))?;
    let mut lines = data_lines(&ele_text);
    let header = lines
        .next()
        .ok_or_else(|| AdapterError::new("empty Triangle element file"))?;
    let count: usize = header
        .split_whitespace()
        .next()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| AdapterError::new("bad Triangle element header"))?;
    for (k, line) in lines.enumerate() {
        if k >= count {
            break;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 4 {
            continue;
        }
        let id = parse_u64(parts[0], "triangle id")?;
        let a = parse_u64(parts[1], "triangle a")?;
        let b = parse_u64(parts[2], "triangle b")?;
        let c = parse_u64(parts[3], "triangle c")?;
        mesh.add_element(Element::new(
            id,
            ElementType::Triangle3,
            vec![a, b, c],
        ));
    }
    Ok(mesh)
}

fn data_lines(text: &str) -> impl Iterator<Item = &str> {
    text.lines().filter_map(|line| {
        let trimmed = line.trim();
        (!trimmed.is_empty() && !trimmed.starts_with('#')).then_some(trimmed)
    })
}

fn parse_f64(s: &str, what: &str) -> Result<f64, AdapterError> {
    s.parse()
        .map_err(|_| AdapterError::new(format!("bad Triangle {what}: {s:?}")))
}

fn parse_u64(s: &str, what: &str) -> Result<u64, AdapterError> {
    s.parse()
        .map_err(|_| AdapterError::new(format!("bad Triangle {what}: {s:?}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly_writer_emits_rings_segments_and_one_hole_point() {
        let boundaries = vec![
            vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]],
            vec![[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]],
        ];
        let dir = std::env::temp_dir().join("rmsh-xtask-triangle");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("case.poly");
        write_poly(&path, &boundaries).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "8 2 0 0");
        // 8 vertices, then the segment header, 8 segments, then one hole.
        assert_eq!(lines[9], "8 0");
        assert_eq!(lines[18], "1");
        assert_eq!(lines[19], "1 1.50000000000000000 1.50000000000000000");
    }

    #[test]
    fn triangle_parser_reads_nodes_and_triangles() {
        let dir = std::env::temp_dir().join("rmsh-xtask-triangle");
        std::fs::create_dir_all(&dir).unwrap();
        let node = dir.join("mesh.1.node");
        let ele = dir.join("mesh.1.ele");
        std::fs::write(
            &node,
            "4  2  0  1\n   1    0  0    1\n   2    1  0    1\n   3    1  1    1\n   4    0  1    1\n",
        )
        .unwrap();
        std::fs::write(&ele, "2  3  0\n   1   1 2 3\n   2   1 3 4\n").unwrap();
        let mesh = load_triangle(&node, &ele).unwrap();
        assert_eq!(mesh.nodes.len(), 4);
        assert_eq!(mesh.elements.len(), 2);
        assert_eq!(mesh.elements[0].etype, ElementType::Triangle3);
        assert_eq!(mesh.elements[0].node_ids, vec![1, 2, 3]);
    }
}
