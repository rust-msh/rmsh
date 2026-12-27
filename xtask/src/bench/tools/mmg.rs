//! The MMG3D adapter (volume remeshing).
//!
//! MMG3D remeshes an existing volume, so the adapter first builds a coarse
//! rmsh Delaunay volume and asks `mmg3d -hsiz <size>` to remesh it. The input
//! pipeline is part of the measured time and is noted in the report.
//!
//! The coarse volume is written as MEDIT (`.mesh`), MMG's native format: the
//! Gmsh MSH writer emits zero tags for elements without a physical group and
//! MMG 5.8 requires at least two tags per element. The output is MSH, parsed
//! back with `rmsh_io`.
//!
//! Verified against MMG 5.8.0 (built from the upstream source).

use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;
use std::time::{Duration, Instant};

use rmsh_algo::{Delaunay3D, MeshParams, Mesher3D};
use rmsh_model::{Element, ElementType, Mesh, Node};

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, load_msh, run_command,
    version_of,
};
use crate::bench::case::Case;

/// The MMG3D adapter.
pub struct Mmg;

impl ToolAdapter for Mmg {
    fn id(&self) -> &'static str {
        "mmg"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover("MMG_EXE", &["mmg3d", "mmg3d.exe"], &["mmg"])?;
        let version = version_of(&path, "-h");
        Some(ToolBinary {
            id: "mmg",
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
        // The remesher input must be a valid volume: the raw Delaunay is
        // unusable on dense boundaries (p95 in the thousands), so use the
        // quality-gated product path for the coarse volume.
        let coarse = Delaunay3D::new()
            .with_quality_gate()
            .mesh_3d(surface, &MeshParams::with_size(case.size * 1.5))
            .map_err(|e| AdapterError::new(format!("rmsh coarse mesh failed: {e}")))?;

        let in_mesh = workdir.join("mmg_in.mesh");
        let out_msh = workdir.join("mmg_out.msh");
        write_medit(&in_mesh, &coarse)?;

        let mut cmd = Command::new(&bin.path);
        cmd.arg("-in")
            .arg(&in_mesh)
            .arg("-out")
            .arg(&out_msh)
            .arg("-hsiz")
            .arg(format!("{:.17}", case.size));
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "mmg3d failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let mesh = load_msh(&out_msh)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![
                format!("mmg {}", bin.version),
                "input: rmsh Delaunay3D coarse volume (MEDIT)".into(),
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

/// Write `mesh` as a MEDIT (`.mesh`) tetrahedral volume.
///
/// Only tetrahedra are written (the boundary is implied). Each tetrahedron is
/// oriented positively so MMG does not have to repair the input.
pub fn write_medit(path: &Path, mesh: &Mesh) -> Result<(), AdapterError> {
    let mut nodes: Vec<(&u64, &Node)> = mesh.nodes.iter().collect();
    nodes.sort_by_key(|(id, _)| **id);
    let index: BTreeMap<u64, usize> = nodes
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (**id, i + 1))
        .collect();
    let position: BTreeMap<u64, [f64; 3]> = nodes
        .iter()
        .map(|(id, node)| {
            (
                **id,
                [node.position.x, node.position.y, node.position.z],
            )
        })
        .collect();

    let tets: Vec<&Element> = mesh
        .elements
        .iter()
        .filter(|e| e.etype == ElementType::Tetrahedron4)
        .collect();

    let mut text = String::from("MeshVersionFormatted 2\nDimension 3\nVertices\n");
    text.push_str(&format!("{}\n", nodes.len()));
    for (_, node) in &nodes {
        text.push_str(&format!(
            "{:.17} {:.17} {:.17} 1\n",
            node.position.x, node.position.y, node.position.z
        ));
    }
    text.push_str("Tetrahedra\n");
    text.push_str(&format!("{}\n", tets.len()));
    for tet in tets {
        let ids = &tet.node_ids;
        let (a, b, c, d) = (ids[0], ids[1], ids[2], ids[3]);
        let (mut c, mut d) = (c, d);
        if signed_volume(&position, a, b, c, d) < 0.0 {
            std::mem::swap(&mut c, &mut d);
        }
        text.push_str(&format!(
            "{} {} {} {} 1\n",
            index[&a], index[&b], index[&c], index[&d]
        ));
    }
    text.push_str("End\n");
    std::fs::write(path, text)
        .map_err(|e| AdapterError::new(format!("write {}: {e}", path.display())))
}

fn signed_volume(
    position: &BTreeMap<u64, [f64; 3]>,
    a: u64,
    b: u64,
    c: u64,
    d: u64,
) -> f64 {
    let (Some(&a), Some(&b), Some(&c), Some(&d)) = (
        position.get(&a),
        position.get(&b),
        position.get(&c),
        position.get(&d),
    ) else {
        return 0.0;
    };
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let ad = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn temp_path(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("rmsh-xtask-mmg-{name}"));
        std::fs::create_dir_all(&dir).unwrap();
        dir.join("volume.mesh")
    }

    #[test]
    fn medit_writer_emits_positively_oriented_tets() {
        let mut mesh = Mesh::new();
        // A tet with a negative signed volume; the writer must swap two nodes.
        mesh.add_node(Node::new(1, 0.0, 0.0, 0.0));
        mesh.add_node(Node::new(2, 0.0, 1.0, 0.0));
        mesh.add_node(Node::new(3, 1.0, 0.0, 0.0));
        mesh.add_node(Node::new(4, 0.0, 0.0, 1.0));
        mesh.add_element(Element::new(
            1,
            ElementType::Tetrahedron4,
            vec![1, 2, 3, 4],
        ));
        let path = temp_path("orientation");
        write_medit(&path, &mesh).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("MeshVersionFormatted 2\nDimension 3\nVertices\n4\n"));
        assert!(text.contains("Tetrahedra\n1\n"));
        assert!(text.contains("1 2 4 3 1\n"), "{text}");
        assert!(text.ends_with("End\n"));
    }
}
