//! The Netgen adapter (experimental).
//!
//! Writes a Netgen geometry for the cube case, runs it in batch mode, and
//! parses the neutral `.vol` output. Netgen is not installed in the
//! development environment; this adapter is experimental and currently
//! covers only the cube case.

use std::path::Path;
use std::process::Command;
use std::time::Duration;

use rmsh_model::{Element, ElementType, Mesh, Node};

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, run_command, version_of,
};
use crate::bench::case::{Case, CaseId};

/// The Netgen adapter.
pub struct Netgen;

impl ToolAdapter for Netgen {
    fn id(&self) -> &'static str {
        "netgen"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover("NETGEN_EXE", &["netgen", "netgen.exe"], &["netgen"])?;
        let version = version_of(&path, "-v");
        Some(ToolBinary {
            id: "netgen",
            path,
            version,
        })
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        if case.id != CaseId::Cube {
            return Err(AdapterError::new(
                "the netgen adapter currently covers only the cube case",
            ));
        }
        let geo = workdir.join("netgen.geo");
        let vol = workdir.join("netgen.vol");
        std::fs::write(&geo, write_geo_cube())
            .map_err(|e| AdapterError::new(format!("write {}: {e}", geo.display())))?;

        let mut cmd = Command::new(&bin.path);
        cmd.arg("-batchmode")
            .arg(format!("-geofile={}", geo.display()))
            .arg(format!("-meshfile={}", vol.display()));
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "netgen failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let mesh = load_vol(&vol)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![
                format!("netgen {}", bin.version),
                "experimental adapter (cube only)".into(),
            ],
        })
    }
}

/// A minimal Netgen geometry for the unit cube.
pub fn write_geo_cube() -> String {
    "algebra;\nsolid box = orthobrick(0, 0, 0, 1, 1, 1);\n".to_string()
}

/// Parse a Netgen neutral `.vol` file's points and volume sections.
pub fn load_vol(path: &Path) -> Result<Mesh, AdapterError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| AdapterError::new(format!("read {}: {e}", path.display())))?;
    let lines: Vec<&str> = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .collect();

    let points = section(&lines, "points")?;
    let volume = section(&lines, "volume")?;

    let mut mesh = Mesh::new();
    for (k, line) in points.iter().enumerate() {
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 3 {
            continue;
        }
        let x = parse_f64(parts[0], "point x")?;
        let y = parse_f64(parts[1], "point y")?;
        let z = parse_f64(parts[2], "point z")?;
        mesh.add_node(Node::new(k as u64 + 1, x, y, z));
    }
    for (k, line) in volume.iter().enumerate() {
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

fn section<'a>(lines: &[&'a str], name: &str) -> Result<Vec<&'a str>, AdapterError> {
    let start = lines
        .iter()
        .position(|line| line.eq_ignore_ascii_case(name))
        .ok_or_else(|| AdapterError::new(format!("Netgen .vol has no {name} section")))?;
    let count: usize = lines
        .get(start + 1)
        .and_then(|line| line.split_whitespace().next())
        .and_then(|token| token.parse().ok())
        .ok_or_else(|| AdapterError::new(format!("bad Netgen {name} count")))?;
    Ok(lines[start + 2..].iter().take(count).copied().collect())
}

fn parse_f64(s: &str, what: &str) -> Result<f64, AdapterError> {
    s.parse()
        .map_err(|_| AdapterError::new(format!("bad Netgen {what}: {s:?}")))
}

fn parse_u64(s: &str, what: &str) -> Result<u64, AdapterError> {
    s.parse()
        .map_err(|_| AdapterError::new(format!("bad Netgen {what}: {s:?}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vol_parser_reads_points_and_tetrahedra() {
        let path = std::env::temp_dir().join("rmsh-xtask-netgen.vol");
        std::fs::write(
            &path,
            "mesh3d\npoints\n4\n0 0 0\n1 0 0\n0 1 0\n0 0 1\nvolume\n1\n1 1 2 3 4\n",
        )
        .unwrap();
        let mesh = load_vol(&path).unwrap();
        assert_eq!(mesh.nodes.len(), 4);
        assert_eq!(mesh.elements.len(), 1);
        assert_eq!(mesh.elements[0].node_ids, vec![1, 2, 3, 4]);
    }
}
