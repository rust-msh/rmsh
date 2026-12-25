//! The MMG3D adapter (volume remeshing).
//!
//! MMG3D remeshes an existing volume, so the adapter first builds a coarse
//! rmsh Delaunay volume and asks `mmg3d -h <size>` to remesh it. The input
//! pipeline is part of the measured time and is noted in the report.
//!
//! MMG is not installed in the development environment; this adapter is
//! implemented against the documented CLI and marked unverified.

use std::path::Path;
use std::process::Command;
use std::time::Duration;

use rmsh_algo::{Delaunay3D, MeshParams, Mesher3D};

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
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        let surface = case
            .surface()
            .ok_or_else(|| AdapterError::new("case has no 3-D surface"))?;
        let coarse = Delaunay3D::default()
            .mesh_3d(&surface, &MeshParams::with_size(case.size * 1.5))
            .map_err(|e| AdapterError::new(format!("rmsh coarse mesh failed: {e}")))?;

        let in_msh = workdir.join("mmg_in.msh");
        let out_msh = workdir.join("mmg_out.msh");
        super::write_msh(&in_msh, &coarse)?;

        let mut cmd = Command::new(&bin.path);
        cmd.arg("-in")
            .arg(&in_msh)
            .arg("-out")
            .arg(&out_msh)
            .arg("-h")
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
                "input: rmsh Delaunay3D coarse volume".into(),
                "unverified adapter".into(),
            ],
        })
    }
}
