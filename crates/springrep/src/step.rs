//! STEP AP214 exchange over springrep solids.

use std::path::Path;

use crate::{Result, Solid, SpringrepError};

/// Import a STEP document as a single solid.
pub fn read_step(text: &[u8]) -> Result<Solid> {
    springrep::step::read_part(text, "part")
        .map_err(|e| SpringrepError::StepImport(e.to_string()))
}

/// Export `shape` as a STEP document.
pub fn write_step(shape: &Solid, name: &str) -> Result<String> {
    springrep::step::write(shape, name).map_err(|e| SpringrepError::StepExport(e.to_string()))
}

/// Read a STEP file as a single solid.
pub fn read_step_file(path: &Path) -> Result<Solid> {
    let text = std::fs::read(path).map_err(|e| SpringrepError::StepImport(e.to_string()))?;
    read_step(&text)
}

/// Write `shape` to a STEP file.
pub fn write_step_file(path: &Path, shape: &Solid, name: &str) -> Result<()> {
    let text = write_step(shape, name)?;
    std::fs::write(path, text).map_err(|e| SpringrepError::StepExport(e.to_string()))
}
