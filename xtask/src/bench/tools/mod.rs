//! External mesher adapters.
//!
//! Every external tool is reached through [`ToolAdapter`]: discovery (env
//! override, `PATH`, known install roots), a `run` that writes the tool's
//! input, invokes it, and parses its output back into an `rmsh_model::Mesh`.
//! A tool that is not installed is reported as skipped, never as a failure.

pub mod gmsh;
pub mod mmg;
pub mod netgen;
pub mod tetgen;
pub mod triangle;

use std::fmt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

use rmsh_model::Mesh;

use crate::bench::case::Case;

/// A discovered tool executable.
#[derive(Clone, Debug)]
pub struct ToolBinary {
    pub id: &'static str,
    pub path: PathBuf,
    pub version: String,
}

/// A tool's output mesh plus human-readable notes.
#[derive(Debug)]
pub struct AdapterOutput {
    pub mesh: Mesh,
    pub notes: Vec<String>,
}

/// An adapter failure (spawn, timeout, unparsable output, ...).
#[derive(Debug)]
pub struct AdapterError(pub String);

impl fmt::Display for AdapterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for AdapterError {}

impl AdapterError {
    pub fn new(message: impl Into<String>) -> Self {
        AdapterError(message.into())
    }
}

/// One external mesher.
pub trait ToolAdapter: Send + Sync {
    /// The stable CLI id.
    fn id(&self) -> &'static str;
    /// The topological dimensions this tool can mesh.
    fn supported_dims(&self) -> &'static [u8];
    /// Discover the executable, or `None` when it is not installed.
    fn discover(&self) -> Option<ToolBinary>;
    /// Run the tool on `case` and return the parsed mesh.
    ///
    /// `surface` is the prebuilt closed boundary for 3-D cases (the same
    /// input rmsh fills). Adapters that take CAD ignore it.
    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError>;

    /// The tool's fixed process/startup cost, in milliseconds, measured on a
    /// trivial invocation. `None` when the adapter cannot probe it safely
    /// (for example a tool that opens a GUI). The harness subtracts this
    /// from the reported wall time to expose the meshing cost itself.
    fn startup(&self, bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
        let _ = (bin, timeout, workdir);
        None
    }
}

/// Every adapter the harness knows about.
pub fn all() -> Vec<Box<dyn ToolAdapter>> {
    vec![
        Box::new(gmsh::Gmsh),
        Box::new(gmsh::GmshFrontal),
        Box::new(gmsh::GmshHxt),
        Box::new(gmsh::GmshPdel3d),
        Box::new(tetgen::Tetgen),
        Box::new(mmg::Mmg),
        Box::new(netgen::Netgen),
        Box::new(triangle::Triangle),
    ]
}

/// Locate an executable: environment override, then `PATH`, then known
/// install roots scanned for a directory whose name starts with one of
/// `dir_prefixes`.
pub fn discover(env_var: &str, exe_names: &[&str], dir_prefixes: &[&str]) -> Option<PathBuf> {
    if let Some(value) = std::env::var_os(env_var) {
        let path = PathBuf::from(value);
        if path.is_file() {
            return Some(path);
        }
    }
    if let Some(path_var) = std::env::var_os("PATH") {
        for dir in std::env::split_paths(&path_var) {
            for name in exe_names {
                for candidate in exe_candidates(&dir.join(name)) {
                    if candidate.is_file() {
                        return Some(candidate);
                    }
                }
            }
        }
    }
    for root in ["C:/tools", "D:/tools", "/usr/local/bin", "/usr/bin", "/opt"] {
        let Ok(entries) = std::fs::read_dir(root) else {
            continue;
        };
        for entry in entries.flatten() {
            let name = entry.file_name().to_string_lossy().to_string();
            if !dir_prefixes.iter().any(|prefix| name.starts_with(prefix)) {
                continue;
            }
            let dir = entry.path();
            for exe in exe_names {
                for candidate in exe_candidates(&dir.join(exe)) {
                    if candidate.is_file() {
                        return Some(candidate);
                    }
                }
            }
        }
    }
    None
}

fn exe_candidates(path: &Path) -> Vec<PathBuf> {
    #[cfg(windows)]
    if path.extension().is_none() {
        return vec![path.to_path_buf(), path.with_extension("exe")];
    }
    vec![path.to_path_buf()]
}

/// Run a tool and capture its output, killing it after `timeout`.
pub fn run_command(mut cmd: Command, timeout: Duration) -> Result<Output, AdapterError> {
    let label = cmd.get_program().to_string_lossy().to_string();
    cmd.stdout(Stdio::piped()).stderr(Stdio::piped());
    let mut child = cmd
        .spawn()
        .map_err(|e| AdapterError::new(format!("failed to spawn {label}: {e}")))?;
    let deadline = Instant::now() + timeout;
    loop {
        match child.try_wait() {
            Ok(Some(_)) => break,
            Ok(None) => {
                if Instant::now() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(AdapterError::new(format!(
                        "{label} timed out after {:.0}s",
                        timeout.as_secs_f64()
                    )));
                }
                std::thread::sleep(Duration::from_millis(25));
            }
            Err(e) => return Err(AdapterError::new(format!("wait on {label} failed: {e}"))),
        }
    }
    child
        .wait_with_output()
        .map_err(|e| AdapterError::new(format!("failed to collect {label} output: {e}")))
}

/// Ask a tool for its version line, tolerating failure.
pub fn version_of(path: &Path, flag: &str) -> String {
    Command::new(path)
        .arg(flag)
        .output()
        .ok()
        .map(|output| {
            let bytes = if output.stdout.is_empty() {
                output.stderr
            } else {
                output.stdout
            };
            let text = String::from_utf8_lossy(&bytes);
            text.lines().next().unwrap_or("").trim().to_string()
        })
        .filter(|line| !line.is_empty())
        .unwrap_or_else(|| "unknown".to_string())
}

/// Write `mesh` as Gmsh MSH v2.
pub fn write_msh(path: &Path, mesh: &Mesh) -> Result<(), AdapterError> {
    let mut file = std::fs::File::create(path)
        .map_err(|e| AdapterError::new(format!("create {}: {e}", path.display())))?;
    rmsh_io::write_msh_v2(&mut file, mesh)
        .map_err(|e| AdapterError::new(format!("write {}: {e}", path.display())))
}

/// Read a Gmsh MSH file.
pub fn load_msh(path: &Path) -> Result<Mesh, AdapterError> {
    rmsh_io::load_msh_from_path(path)
        .map_err(|e| AdapterError::new(format!("parse {}: {e}", path.display())))
}
