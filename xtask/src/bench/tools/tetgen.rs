//! The TetGen adapter.
//!
//! Writes the case's closed surface as a TetGen PLC (`.poly`), runs
//! `tetgen -pq1.414 -o1 -a<max volume> <stem>.poly`, and parses the
//! `.1.node` / `.1.ele` output.
//!
//! Verified against TetGen 1.6.3 (the reference build in
//! `target/scratch/tgbuild/tetgen_ref`); point `TETGEN_EXE` at it (or any
//! `tetgen` on `PATH`) to include the column.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use rmsh_model::{Element, ElementType, Mesh, Node};

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, run_command, version_of,
};
use crate::bench::case::Case;

/// The TetGen adapter.
pub struct Tetgen;

impl ToolAdapter for Tetgen {
    fn id(&self) -> &'static str {
        "tetgen"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover("TETGEN_EXE", &["tetgen", "tetgen.exe"], &["tetgen"])?;
        let version = version_of(&path, "-h");
        Some(ToolBinary {
            id: "tetgen",
            path,
            version,
        })
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        let surface = surface.ok_or_else(|| AdapterError::new("case has no 3-D surface"))?;
        let stem = workdir.join(format!("tetgen_{}", case.id.as_str()));
        let poly = write_poly(&stem, surface)?;

        // A target maximum tetra volume matching a regular tetrahedron of
        // edge `case.size` (h^3 / (6 sqrt 2) ~ 0.1179 h^3).
        let max_volume = case.size.powi(3) * 0.12;
        let mut cmd = Command::new(&bin.path);
        cmd.arg("-pq1.414")
            .arg("-o1")
            .arg(format!("-a{max_volume:.17}"))
            .arg(&poly);
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "tetgen failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let node_path = stem.with_extension("1.node");
        let ele_path = stem.with_extension("1.ele");
        if !ele_path.is_file() {
            return Err(AdapterError::new(format!(
                "tetgen produced no tetrahedra for {}: {}",
                case.id.as_str(),
                String::from_utf8_lossy(&output.stdout).trim()
            )));
        }
        let mesh = load_tetgen(&node_path, &ele_path)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![
                format!("tetgen {}", bin.version),
                "input: closed surface as PLC (same mesh rmsh fills)".into(),
            ],
        })
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, _workdir: &Path) -> Option<f64> {
        let mut best = f64::INFINITY;
        for _ in 0..3 {
            let mut cmd = Command::new(&bin.path);
            cmd.arg("-h");
            let start = Instant::now();
            run_command(cmd, timeout).ok()?;
            best = best.min(start.elapsed().as_secs_f64() * 1000.0);
        }
        best.is_finite().then_some(best)
    }
}

/// Write `surface` as a TetGen PLC (`.poly`) and return the path.
///
/// The `.poly` format is required: TetGen only reads `.node` + `.face` when
/// the input file itself is a `.node` (or when the `.poly` claims zero
/// points), so a standalone `.face` pair is silently ignored.
pub fn write_poly(stem: &Path, surface: &Mesh) -> Result<PathBuf, AdapterError> {
    let mut nodes: Vec<(&u64, &Node)> = surface.nodes.iter().collect();
    nodes.sort_by_key(|(id, _)| **id);
    let index: BTreeMap<u64, usize> = nodes
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (**id, i + 1))
        .collect();

    let mut faces: Vec<[u64; 3]> = Vec::new();
    for element in &surface.elements {
        let ids = &element.node_ids;
        match ids.len() {
            3 => faces.push([ids[0], ids[1], ids[2]]),
            4 => {
                faces.push([ids[0], ids[1], ids[2]]);
                faces.push([ids[0], ids[2], ids[3]]);
            }
            n if n >= 3 => {
                for i in 1..n - 1 {
                    faces.push([ids[0], ids[i], ids[i + 1]]);
                }
            }
            _ => {}
        }
    }

    let path = stem.with_extension("poly");
    let mut text = format!("{} 3 0 0\n", nodes.len());
    for (i, (_, node)) in nodes.iter().enumerate() {
        text.push_str(&format!(
            "{} {:.17} {:.17} {:.17}\n",
            i + 1,
            node.position.x,
            node.position.y,
            node.position.z
        ));
    }
    // Facets: every facet is one polygon, no holes, boundary marker 0.
    text.push_str(&format!("{} 1\n", faces.len()));
    for face in &faces {
        let a = index[&face[0]];
        let b = index[&face[1]];
        let c = index[&face[2]];
        text.push_str(&format!("1 0 0\n3 {a} {b} {c}\n"));
    }
    // Holes, then regions (both empty).
    text.push_str("0\n");
    std::fs::write(&path, text)
        .map_err(|e| AdapterError::new(format!("write {}: {e}", path.display())))?;
    Ok(path)
}

/// Parse TetGen's `.node` / `.ele` output into an `rmsh_model::Mesh`.
pub fn load_tetgen(node_path: &Path, ele_path: &Path) -> Result<Mesh, AdapterError> {
    let node_text = std::fs::read_to_string(node_path)
        .map_err(|e| AdapterError::new(format!("read {}: {e}", node_path.display())))?;
    let mut lines = data_lines(&node_text);
    let header = lines
        .next()
        .ok_or_else(|| AdapterError::new("empty TetGen node file"))?;
    let count: usize = header
        .split_whitespace()
        .next()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| AdapterError::new("bad TetGen node header"))?;

    let mut mesh = Mesh::new();
    for (k, line) in lines.enumerate() {
        if k >= count {
            break;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 4 {
            continue;
        }
        let x = parse_f64(parts[1], "node x")?;
        let y = parse_f64(parts[2], "node y")?;
        let z = parse_f64(parts[3], "node z")?;
        mesh.add_node(Node::new(k as u64 + 1, x, y, z));
    }

    let ele_text = std::fs::read_to_string(ele_path)
        .map_err(|e| AdapterError::new(format!("read {}: {e}", ele_path.display())))?;
    let mut lines = data_lines(&ele_text);
    let header = lines
        .next()
        .ok_or_else(|| AdapterError::new("empty TetGen element file"))?;
    let count: usize = header
        .split_whitespace()
        .next()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| AdapterError::new("bad TetGen element header"))?;
    for (k, line) in lines.enumerate() {
        if k >= count {
            break;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 5 {
            continue;
        }
        let a = parse_u64(parts[1], "tet a")?;
        let b = parse_u64(parts[2], "tet b")?;
        let c = parse_u64(parts[3], "tet c")?;
        let d = parse_u64(parts[4], "tet d")?;
        mesh.add_element(Element::new(
            k as u64 + 1,
            ElementType::Tetrahedron4,
            vec![a, b, c, d],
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
        .map_err(|_| AdapterError::new(format!("bad TetGen {what}: {s:?}")))
}

fn parse_u64(s: &str, what: &str) -> Result<u64, AdapterError> {
    s.parse()
        .map_err(|_| AdapterError::new(format!("bad TetGen {what}: {s:?}")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn temp_stem(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("rmsh-xtask-tetgen-{name}"));
        std::fs::create_dir_all(&dir).unwrap();
        dir.join("surface")
    }

    #[test]
    fn poly_writer_emits_a_readable_plc() {
        let mut surface = Mesh::new();
        surface.add_node(Node::new(10, 0.0, 0.0, 0.0));
        surface.add_node(Node::new(20, 1.0, 0.0, 0.0));
        surface.add_node(Node::new(30, 0.0, 1.0, 0.0));
        surface.add_node(Node::new(40, 0.0, 0.0, 1.0));
        surface.add_element(Element::new(
            1,
            ElementType::Triangle3,
            vec![10, 20, 30],
        ));
        let stem = temp_stem("roundtrip");
        let path = write_poly(&stem, &surface).unwrap();
        assert_eq!(path.extension().and_then(|e| e.to_str()), Some("poly"));

        let text = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "4 3 0 0");
        assert_eq!(lines[1], "1 0.00000000000000000 0.00000000000000000 0.00000000000000000");
        // One facet: header, then the single polygon, then the empty hole list.
        assert_eq!(lines[5], "1 1");
        assert_eq!(lines[6], "1 0 0");
        assert_eq!(lines[7], "3 1 2 3");
        assert_eq!(lines[8], "0");
    }

    #[test]
    fn node_and_element_parser_read_a_linear_mesh() {
        let stem = temp_stem("parse");
        let node = stem.with_extension("node");
        let ele = stem.with_extension("ele");
        std::fs::write(&node, "4 3 0 0\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n").unwrap();
        std::fs::write(&ele, "1 4 0\n1 1 2 3 4\n").unwrap();
        let mesh = load_tetgen(&node, &ele).unwrap();
        assert_eq!(mesh.nodes.len(), 4);
        assert_eq!(mesh.elements.len(), 1);
        assert_eq!(mesh.elements[0].etype, ElementType::Tetrahedron4);
        assert_eq!(mesh.elements[0].node_ids, vec![1, 2, 3, 4]);
    }
}
