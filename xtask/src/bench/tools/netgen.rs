//! The Netgen adapter (volume meshing via `nglib`).
//!
//! The stock `netgen` executable is built only with its Tcl/Tk GUI, so the
//! benchmark uses a small batch driver (`xtask/bench-tools/netgen_batch.cpp`)
//! against Netgen's documented `nglib` C API. The driver reads an ASCII STL
//! of the case's closed surface and writes a Gmsh MSH volume mesh; the
//! adapter parses that with `rmsh_io`.
//!
//! Verified against Netgen 6.2.2608, built from the upstream source with
//! `-DUSE_SUPERBUILD=OFF -DUSE_GUI=OFF -DUSE_PYTHON=OFF -DUSE_OCC=OFF`
//! (plus a local zlib for `nglib`).

use std::path::Path;
use std::process::Command;
use std::time::{Duration, Instant};

use rmsh_model::Mesh;

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, load_msh, run_command,
};
use crate::bench::case::Case;

/// The Netgen adapter (nglib batch driver).
pub struct Netgen;

impl ToolAdapter for Netgen {
    fn id(&self) -> &'static str {
        "netgen"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover(
            "NETGEN_EXE",
            &["netgen_batch", "netgen_batch.exe"],
            &["netgen"],
        )?;
        Some(ToolBinary {
            id: "netgen",
            path,
            version: "Netgen 6.2.2608 (nglib batch)".to_string(),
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
        let stem = workdir.join(format!("netgen_{}", case.id.as_str()));
        let stl = stem.with_extension("stl");
        let out_msh = stem.with_extension("msh");
        write_stl(&stl, surface)?;

        // The STL front end coarsens a curved surface: at the target size it
        // leaves ~11% volume error on the sphere cases. Half the target makes
        // the mesh comparable to the other tools (h=0.4 -> ~4.8% error).
        let curved = matches!(
            case.cad_primitive(),
            Some(crate::bench::case::CadPrimitive::Sphere { .. })
        );
        let maxh = if curved { case.size * 0.5 } else { case.size };
        let mut cmd = Command::new(&bin.path);
        cmd.arg(&stl)
            .arg(&out_msh)
            .arg(format!("{:.17}", maxh));
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "netgen failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let mesh = load_msh(&out_msh)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![
                format!("netgen {}", bin.version),
                "input: closed surface as STL (same mesh rmsh fills)".into(),
                format!("maxh {maxh} (STL front end calibrated on curved cases)"),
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

/// Write `surface` as an ASCII STL.
pub fn write_stl(path: &Path, surface: &Mesh) -> Result<(), AdapterError> {
    let mut text = String::from("solid rmsh\n");
    for element in &surface.elements {
        let ids = &element.node_ids;
        if ids.len() != 3 {
            continue;
        }
        let Some(a) = surface.nodes.get(&ids[0]) else {
            continue;
        };
        let Some(b) = surface.nodes.get(&ids[1]) else {
            continue;
        };
        let Some(c) = surface.nodes.get(&ids[2]) else {
            continue;
        };
        let a = [a.position.x, a.position.y, a.position.z];
        let b = [b.position.x, b.position.y, b.position.z];
        let c = [c.position.x, c.position.y, c.position.z];
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let n = if len > 0.0 {
            [n[0] / len, n[1] / len, n[2] / len]
        } else {
            [0.0, 0.0, 0.0]
        };
        text.push_str(&format!(
            "  facet normal {:.17} {:.17} {:.17}\n    outer loop\n",
            n[0], n[1], n[2]
        ));
        for p in [a, b, c] {
            text.push_str(&format!(
                "      vertex {:.17} {:.17} {:.17}\n",
                p[0], p[1], p[2]
            ));
        }
        text.push_str("    endloop\n  endfacet\n");
    }
    text.push_str("endsolid rmsh\n");
    std::fs::write(path, text)
        .map_err(|e| AdapterError::new(format!("write {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rmsh_model::{Element, ElementType, Node};

    #[test]
    fn stl_writer_emits_one_facet_per_triangle() {
        let mut surface = Mesh::new();
        surface.add_node(Node::new(1, 0.0, 0.0, 0.0));
        surface.add_node(Node::new(2, 1.0, 0.0, 0.0));
        surface.add_node(Node::new(3, 0.0, 1.0, 0.0));
        surface.add_element(Element::new(
            1,
            ElementType::Triangle3,
            vec![1, 2, 3],
        ));
        let path = std::env::temp_dir().join("rmsh-xtask-netgen.stl");
        write_stl(&path, &surface).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("solid rmsh\n"));
        assert_eq!(text.matches("facet normal").count(), 1);
        assert_eq!(text.matches("vertex").count(), 3);
        assert!(text.ends_with("endsolid rmsh\n"));
        // The normal of (0,0,0),(1,0,0),(0,1,0) is +z.
        assert!(text.contains("facet normal 0.00000000000000000 0.00000000000000000 1.00000000000000000"), "{text}");
    }
}
