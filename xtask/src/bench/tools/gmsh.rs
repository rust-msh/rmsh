//! The Gmsh CLI adapter.
//!
//! 2-D: writes a `.geo` with the case's boundaries and meshes with `-2`.
//! 3-D: writes the case's analytic CAD primitive (box / sphere) in a `.geo`
//! and meshes with `-3`. Output is parsed back with `rmsh_io`.
//!
//! Four algorithm variants are registered so the 3-D comparison is
//! algorithm-matched with the rmsh meshers:
//!
//! - `gmsh`          — 2-D Frontal-Delaunay, 3-D Delaunay (`Algorithm3D = 1`)
//! - `gmsh-frontal`  — 3-D Frontal (`Algorithm3D = 4`)
//! - `gmsh-hxt`      — 3-D HXT (`Algorithm3D = 10`)
//! - `gmsh-pdel3d`   — the parallel Delaunay mesher that is the default of
//!   Gmsh 5 (`Algorithm3D = 11`), on every core like the rmsh meshers

use std::path::Path;
use std::process::Command;
use std::time::{Duration, Instant};

use rmsh_model::Mesh;

use super::{
    AdapterError, AdapterOutput, ToolAdapter, ToolBinary, discover, load_msh, run_command,
    version_of,
};
use crate::bench::case::{CadPrimitive, Case};

/// The default Gmsh variant: 2-D and 3-D Delaunay.
pub struct Gmsh;
/// The Gmsh 3-D Frontal variant.
pub struct GmshFrontal;
/// The Gmsh 3-D HXT variant.
pub struct GmshHxt;
/// The Gmsh 5 parallel Delaunay variant.
pub struct GmshPdel3d;

const ALGO_PDEL3D: u32 = 11;

impl ToolAdapter for Gmsh {
    fn id(&self) -> &'static str {
        "gmsh"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[2, 3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        discover_gmsh("gmsh")
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        _surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        run_gmsh(bin, case, timeout, workdir, 1, "Delaunay")
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
        gmsh_startup(bin, timeout, workdir)
    }
}

impl ToolAdapter for GmshFrontal {
    fn id(&self) -> &'static str {
        "gmsh-frontal"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        discover_gmsh("gmsh-frontal")
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        _surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        run_gmsh(bin, case, timeout, workdir, 4, "Frontal")
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
        gmsh_startup(bin, timeout, workdir)
    }
}

impl ToolAdapter for GmshHxt {
    fn id(&self) -> &'static str {
        "gmsh-hxt"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        discover_gmsh("gmsh-hxt")
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        _surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        run_gmsh(bin, case, timeout, workdir, 10, "HXT")
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
        gmsh_startup(bin, timeout, workdir)
    }
}

impl ToolAdapter for GmshPdel3d {
    fn id(&self) -> &'static str {
        "gmsh-pdel3d"
    }

    fn supported_dims(&self) -> &'static [u8] {
        &[3]
    }

    fn discover(&self) -> Option<ToolBinary> {
        discover_gmsh("gmsh-pdel3d")
    }

    fn run(
        &self,
        bin: &ToolBinary,
        case: &Case,
        _surface: Option<&Mesh>,
        timeout: Duration,
        workdir: &Path,
    ) -> Result<AdapterOutput, AdapterError> {
        run_gmsh(
            bin,
            case,
            timeout,
            workdir,
            ALGO_PDEL3D,
            "parallel Delaunay",
        )
    }

    fn startup(&self, bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
        gmsh_startup(bin, timeout, workdir)
    }
}

fn discover_gmsh(id: &'static str) -> Option<ToolBinary> {
    let path = discover("GMSH_EXE", &["gmsh", "gmsh.exe"], &["gmsh-", "gmsh"])?;
    let version = version_of(&path, "--version");
    Some(ToolBinary { id, path, version })
}

fn run_gmsh(
    bin: &ToolBinary,
    case: &Case,
    timeout: Duration,
    workdir: &Path,
    algo_3d: u32,
    algo_label: &'static str,
) -> Result<AdapterOutput, AdapterError> {
    let stem = format!("gmsh_{}_{algo_3d}", case.id.as_str());
    let geo = workdir.join(format!("{stem}.geo"));
    let out_msh = workdir.join(format!("{stem}.msh"));

    let (geo_text, cad_note) = match case.dim {
        2 => {
            let domain = case
                .domain()
                .ok_or_else(|| AdapterError::new("case has no 2-D domain"))?;
            (
                write_geo_2d(&domain.boundaries, case.size),
                "2-D boundary".to_string(),
            )
        }
        3 => {
            let cad = case
                .cad_primitive()
                .ok_or_else(|| AdapterError::new("case has no CAD primitive"))?;
            (
                write_geo_3d(&cad, case.size, algo_3d),
                cad.label().to_string(),
            )
        }
        other => {
            return Err(AdapterError::new(format!(
                "the gmsh adapter does not support dimension {other}"
            )));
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
        notes: vec![
            format!("gmsh {} ({algo_label})", bin.version),
            format!("input: {cad_note}"),
        ],
    })
}

/// Measure the fixed cost of starting gmsh: process spawn, OpenCASCADE
/// factory init and the mesher setup, on a one-element square.
pub fn gmsh_startup(bin: &ToolBinary, timeout: Duration, workdir: &Path) -> Option<f64> {
    let geo = workdir.join("gmsh_startup.geo");
    let out_msh = workdir.join("gmsh_startup.msh");
    let text = "SetFactory(\"OpenCASCADE\");\n\
                Rectangle(1) = { 0, 0, 0, 1, 1 };\n\
                Mesh.CharacteristicLengthMin = 10;\n\
                Mesh.CharacteristicLengthMax = 10;\n\
                Mesh.Algorithm = 6;\n";
    std::fs::write(&geo, text).ok()?;
    let mut best = f64::INFINITY;
    for _ in 0..3 {
        let mut cmd = Command::new(&bin.path);
        cmd.arg("-2")
            .arg(&geo)
            .arg("-o")
            .arg(&out_msh)
            .arg("-format")
            .arg("msh22")
            .arg("-v")
            .arg("1");
        let start = Instant::now();
        run_command(cmd, timeout).ok()?;
        best = best.min(start.elapsed().as_secs_f64() * 1000.0);
    }
    best.is_finite().then_some(best)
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

/// A 3-D `.geo` for the case's analytic CAD primitive, with a pinned target
/// element size and the requested 3-D algorithm.
pub fn write_geo_3d(cad: &CadPrimitive, size: f64, algo_3d: u32) -> String {
    let mut out = String::from("SetFactory(\"OpenCASCADE\");\n");
    match cad {
        CadPrimitive::Box { lo, hi } => out.push_str(&format!(
            "Box(1) = {{ {:.17}, {:.17}, {:.17}, {:.17}, {:.17}, {:.17} }};\n",
            lo[0],
            lo[1],
            lo[2],
            hi[0] - lo[0],
            hi[1] - lo[1],
            hi[2] - lo[2]
        )),
        CadPrimitive::Sphere { center, radius } => out.push_str(&format!(
            "Sphere(1) = {{ {:.17}, {:.17}, {:.17}, {:.17} }};\n",
            center[0], center[1], center[2], radius
        )),
        CadPrimitive::BoxWithHole {
            lo,
            hi,
            hole_center,
            hole_radius,
        } => {
            // The cylinder overshoots both faces so the cut is a through-hole.
            let z0 = lo[2] - 0.1;
            let dz = (hi[2] - lo[2]) + 0.2;
            out.push_str(&format!(
                "Box(1) = {{ {:.17}, {:.17}, {:.17}, {:.17}, {:.17}, {:.17} }};\n",
                lo[0],
                lo[1],
                lo[2],
                hi[0] - lo[0],
                hi[1] - lo[1],
                hi[2] - lo[2]
            ));
            out.push_str(&format!(
                "Cylinder(2) = {{ {:.17}, {:.17}, {:.17}, 0.0, 0.0, {:.17}, {:.17} }};\n",
                hole_center[0], hole_center[1], z0, dz, hole_radius
            ));
            out.push_str("BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };\n");
        }
    }
    out.push_str(&format!("Mesh.CharacteristicLengthMin = {size:.17};\n"));
    out.push_str(&format!("Mesh.CharacteristicLengthMax = {size:.17};\n"));
    out.push_str(&format!("Mesh.Algorithm3D = {algo_3d};\n"));
    if algo_3d == ALGO_PDEL3D {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        out.push_str(&format!("General.NumThreads = {threads};\n"));
    }
    out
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
    fn geo_3d_box_spans_the_primitive_bounds() {
        let cad = CadPrimitive::Box {
            lo: [0.0, 0.0, 0.0],
            hi: [2.0, 3.0, 4.0],
        };
        let geo = write_geo_3d(&cad, 0.4, 1);
        assert!(geo.contains("SetFactory(\"OpenCASCADE\")"));
        assert!(geo.contains("Box(1) = { 0.00000000000000000, 0.00000000000000000, 0.00000000000000000, 2.00000000000000000, 3.00000000000000000, 4.00000000000000000 }"));
        assert!(geo.contains("Mesh.CharacteristicLengthMax = 0.4"));
        assert!(geo.contains("Mesh.Algorithm3D = 1;"));
    }

    #[test]
    fn geo_3d_sphere_is_an_opencascade_sphere() {
        let cad = CadPrimitive::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let geo = write_geo_3d(&cad, 0.4, 10);
        assert!(geo.contains("Sphere(1) = { 0.00000000000000000, 0.00000000000000000, 0.00000000000000000, 1.00000000000000000 };"));
        assert!(geo.contains("Mesh.Algorithm3D = 10;"));
        assert!(!geo.contains("NumThreads"));
        assert!(write_geo_3d(&cad, 0.4, ALGO_PDEL3D).contains("General.NumThreads = "));
    }

    #[test]
    fn geo_3d_box_with_hole_uses_boolean_difference() {
        let cad = CadPrimitive::BoxWithHole {
            lo: [0.0, 0.0, 0.0],
            hi: [1.0, 1.0, 1.0],
            hole_center: [0.5, 0.5],
            hole_radius: 0.2,
        };
        let geo = write_geo_3d(&cad, 0.4, 1);
        assert!(geo.contains("Box(1)"));
        assert!(geo.contains("Cylinder(2)"));
        assert!(geo.contains("BooleanDifference(3)"));
        assert!(geo.contains("Volume{1}"));
        assert!(geo.contains("Volume{2}"));
        // The cylinder radius and the boolean difference are present.
        assert!(geo.contains("0.20000000000000001"));
    }
}
