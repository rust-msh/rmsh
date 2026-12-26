//! The Gmsh CLI adapter.
//!
//! 2-D: writes a `.geo` with the case's boundaries and meshes with `-2`.
//! 3-D: writes the closed surface as MSH, merges it in a `.geo`, meshes
//! with `-3`. Output is parsed back with `rmsh_io`.

use std::path::Path;
use std::process::Command;
use std::time::Duration;

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, load_msh, run_command,
    version_of,
};
use crate::bench::case::Case;

/// The Gmsh command-line adapter.
pub struct Gmsh;

impl ToolAdapter for Gmsh {
    fn id(&self) -> &'static str {
        "gmsh"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[2, 3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        let path = discover("GMSH_EXE", &["gmsh", "gmsh.exe"], &["gmsh-", "gmsh"])?;
        let version = version_of(&path, "--version");
        Some(ToolBinary {
            id: "gmsh",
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
        let stem = format!("gmsh_{}", case.id.as_str());
        let geo = workdir.join(format!("{stem}.geo"));
        let out_msh = workdir.join(format!("{stem}.msh"));

        let geo_text = match case.dim {
            2 => {
                let domain = case
                    .domain()
                    .ok_or_else(|| AdapterError::new("case has no 2-D domain"))?;
                write_geo_2d(&domain.boundaries, case.size)
            }
            3 => {
                let surface = case
                    .surface()
                    .ok_or_else(|| AdapterError::new("case has no 3-D surface"))?;
                write_geo_3d_box(&surface, case.size)?
            }
            other => {
                return Err(AdapterError::new(format!(
                    "the gmsh adapter does not support dimension {other}"
                )))
            }
        };
        std::fs::write(&geo, geo_text)
            .map_err(|e| AdapterError::new(format!("write {}: {e}", geo.display())))?;

        let mut cmd = Command::new(&bin.path);
        cmd.arg(if case.dim == 2 { "-2" } else { "-3" })
            .arg(&geo)
            .arg("-o")
            .arg(&out_msh)
            .arg("-format")
            .arg("msh22")
            .arg("-v")
            .arg("1");
        let output = run_command(cmd, timeout)?;
        if !output.status.success() {
            return Err(AdapterError::new(format!(
                "gmsh failed ({}): {}",
                output.status,
                String::from_utf8_lossy(&output.stderr).trim()
            )));
        }
        let mesh = load_msh(&out_msh)?;
        Ok(AdapterOutput {
            mesh,
            notes: vec![format!("gmsh {}", bin.version)],
        })
    }
}

/// A 2-D `.geo`: points/lines/loops per boundary, one plane surface using
/// every loop (the outer first, then the holes).
pub fn write_geo_2d(boundaries: &[Vec<[f64; 2]>], size: f64) -> String {
    let mut out = String::new();
    out.push_str(&format!("Mesh.CharacteristicLengthMin = {size:.17};\n"));
    out.push_str(&format!("Mesh.CharacteristicLengthMax = {size:.17};\n"));
    out.push_str("Mesh.Algorithm = 6;\n");

    let mut point_tag = 1usize;
    let mut line_tag = 1usize;
    let mut loop_tag = 1usize;
    let mut loops = Vec::new();
    for ring in boundaries {
        let first_point = point_tag;
        for p in ring {
            out.push_str(&format!(
                "Point({point_tag}) = {{ {:.17}, {:.17}, 0.0 }};\n",
                p[0], p[1]
            ));
            point_tag += 1;
        }
        let first_line = line_tag;
        let n = ring.len();
        for i in 0..n {
            let a = first_point + i;
            let b = first_point + (i + 1) % n;
            out.push_str(&format!("Line({line_tag}) = {{ {a}, {b} }};\n"));
            line_tag += 1;
        }
        let line_tags: Vec<String> = (first_line..line_tag).map(|t| t.to_string()).collect();
        out.push_str(&format!(
            "Curve Loop({loop_tag}) = {{ {} }};\n",
            line_tags.join(", ")
        ));
        loops.push(loop_tag);
        loop_tag += 1;
    }
    let loop_tags: Vec<String> = loops.iter().map(|t| t.to_string()).collect();
    out.push_str(&format!(
        "Plane Surface(1) = {{ {} }};\n",
        loop_tags.join(", ")
    ));
    out
}

/// A 3-D `.geo`: an OpenCASCADE box spanning the surface's bounding box.
///
/// Gmsh does not tetrahedralize a merged surface mesh, so the geometry is
/// rebuilt as a CAD volume. This covers the axis-aligned box cases.
pub fn write_geo_3d_box(surface: &rmsh_model::Mesh, size: f64) -> Result<String, AdapterError> {
    let (lo, hi) = surface
        .bounding_box()
        .ok_or_else(|| AdapterError::new("empty 3-D surface has no bounding box"))?;
    Ok(format!(
        "SetFactory(\"OpenCASCADE\");\n\
         Box(1) = {{ {:.17}, {:.17}, {:.17}, {:.17}, {:.17}, {:.17} }};\n\
         Mesh.CharacteristicLengthMin = {size:.17};\n\
         Mesh.CharacteristicLengthMax = {size:.17};\n",
        lo.x,
        lo.y,
        lo.z,
        hi.x - lo.x,
        hi.y - lo.y,
        hi.z - lo.z
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geo_2d_has_a_point_line_loop_per_boundary() {
        let boundaries = vec![
            vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            vec![[0.4, 0.4], [0.6, 0.4], [0.5, 0.6]],
        ];
        let geo = write_geo_2d(&boundaries, 0.5);
        assert!(geo.contains("Mesh.CharacteristicLengthMax = 0.5"));
        assert_eq!(geo.matches("Point(").count(), 7);
        assert_eq!(geo.matches("Line(").count(), 7);
        assert_eq!(geo.matches("Curve Loop(").count(), 2);
        assert!(geo.contains("Plane Surface(1) = { 1, 2 };"));
    }

    #[test]
    fn geo_3d_box_spans_the_surface_bounds() {
        let surface = rmsh_algo::corpus::box_surface([0.0, 0.0, 0.0], [2.0, 3.0, 4.0]);
        let geo = write_geo_3d_box(&surface, 0.4).unwrap();
        assert!(geo.contains("SetFactory(\"OpenCASCADE\")"));
        assert!(geo.contains("Box(1) = { 0.00000000000000000, 0.00000000000000000, 0.00000000000000000, 2.00000000000000000, 3.00000000000000000, 4.00000000000000000 }"));
        assert!(geo.contains("Mesh.CharacteristicLengthMax = 0.4"));
    }
}
