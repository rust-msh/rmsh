//! The in-process rmsh implementations that the harness benchmarks.
//!
//! The 3-D meshers are measured both raw and after the volume quality
//! optimizer (`MeshQualityOptimizer`), so the report shows the production
//! pipeline (mesh → optimize) as well as the raw mesher.

use std::time::Instant;

use rmsh_algo::{
    Delaunay3D, Frontal3D, FrontalDelaunay2D, Hxt3D, MeshParams, MeshQualityOptimizer, Mesher2D,
    Mesher3D, OptimizeParams, Polygon2D, l_shape_polygon, mesh_polygon,
};
use rmsh_model::Mesh;

use crate::bench::case::{Case, CaseId};
use crate::bench::metrics::{RunMetrics, measure, min_median};

/// An rmsh meshing pipeline.
#[derive(Clone, Copy, Debug)]
pub enum RmshAlgo {
    FrontalDelaunay2D,
    MeshPolygon,
    Delaunay3DRaw,
    Frontal3DRaw,
    Hxt3DRaw,
    Delaunay3D,
    Frontal3D,
    Hxt3D,
    Delaunay3DOptimized,
    Frontal3DOptimized,
    Hxt3DOptimized,
}

impl RmshAlgo {
    /// The stable CLI id.
    pub fn id(self) -> &'static str {
        match self {
            RmshAlgo::FrontalDelaunay2D => "rmsh-frontal-delaunay-2d",
            RmshAlgo::MeshPolygon => "rmsh-mesh-polygon",
            RmshAlgo::Delaunay3DRaw => "rmsh-delaunay-3d-raw",
            RmshAlgo::Frontal3DRaw => "rmsh-frontal-3d-raw",
            RmshAlgo::Hxt3DRaw => "rmsh-hxt-3d-raw",
            RmshAlgo::Delaunay3D => "rmsh-delaunay-3d",
            RmshAlgo::Frontal3D => "rmsh-frontal-3d",
            RmshAlgo::Hxt3D => "rmsh-hxt-3d",
            RmshAlgo::Delaunay3DOptimized => "rmsh-delaunay-3d-optimized",
            RmshAlgo::Frontal3DOptimized => "rmsh-frontal-3d-optimized",
            RmshAlgo::Hxt3DOptimized => "rmsh-hxt-3d-optimized",
        }
    }

    /// The rmsh pipelines applicable to `case`.
    pub fn for_case(case: &Case) -> Vec<RmshAlgo> {
        match case.id {
            CaseId::PlateWithHole => vec![RmshAlgo::FrontalDelaunay2D],
            CaseId::LShape => vec![RmshAlgo::MeshPolygon],
            CaseId::Cube
            | CaseId::CubeH
            | CaseId::Bracket
            | CaseId::Sphere
            | CaseId::CubeRemeshed
            | CaseId::SphereCube
            | CaseId::SphereBand
            | CaseId::SphereEquator => vec![
                RmshAlgo::Delaunay3DRaw,
                RmshAlgo::Frontal3DRaw,
                RmshAlgo::Hxt3DRaw,
                RmshAlgo::Delaunay3D,
                RmshAlgo::Frontal3D,
                RmshAlgo::Hxt3D,
                RmshAlgo::Delaunay3DOptimized,
                RmshAlgo::Frontal3DOptimized,
                RmshAlgo::Hxt3DOptimized,
            ],
        }
    }

    fn mesh(self, case: &Case, surface: Option<&Mesh>) -> Result<Mesh, String> {
        let params = MeshParams::with_size(case.size);
        match self {
            RmshAlgo::FrontalDelaunay2D => {
                let domain = case.domain().ok_or("case has no 2-D domain")?;
                FrontalDelaunay2D::new()
                    .mesh_2d(&domain, &params)
                    .map_err(|e| e.to_string())
            }
            RmshAlgo::MeshPolygon => {
                let polygon = Polygon2D::new(l_shape_polygon());
                mesh_polygon(&polygon, case.size).map_err(|e| e.to_string())
            }
            RmshAlgo::Delaunay3DRaw => mesh_3d(surface, &params, |s, p| {
                Delaunay3D::new().mesh_3d(s, p)
            }),
            RmshAlgo::Frontal3DRaw => {
                mesh_3d(surface, &params, |s, p| Frontal3D::new().mesh_3d(s, p))
            }
            RmshAlgo::Hxt3DRaw => mesh_3d(surface, &params, |s, p| Hxt3D::new().mesh_3d(s, p)),
            RmshAlgo::Delaunay3D => mesh_3d(surface, &params, |s, p| {
                Delaunay3D::new().with_quality_gate().mesh_3d(s, p)
            }),
            RmshAlgo::Frontal3D => mesh_3d(surface, &params, |s, p| {
                Frontal3D::new().with_quality_gate().mesh_3d(s, p)
            }),
            RmshAlgo::Hxt3D => mesh_3d(surface, &params, |s, p| {
                Hxt3D::new().with_quality_gate().mesh_3d(s, p)
            }),
            RmshAlgo::Delaunay3DOptimized => {
                let base = mesh_3d(surface, &params, |s, p| {
                    Delaunay3D::new().with_quality_gate().mesh_3d(s, p)
                })?;
                optimize(base, case, &params)
            }
            RmshAlgo::Frontal3DOptimized => {
                let base = mesh_3d(surface, &params, |s, p| {
                    Frontal3D::new().with_quality_gate().mesh_3d(s, p)
                })?;
                optimize(base, case, &params)
            }
            RmshAlgo::Hxt3DOptimized => {
                let base = mesh_3d(surface, &params, |s, p| {
                    Hxt3D::new().with_quality_gate().mesh_3d(s, p)
                })?;
                optimize(base, case, &params)
            }
        }
    }
}

fn mesh_3d(
    surface: Option<&Mesh>,
    params: &MeshParams,
    run: impl FnOnce(&Mesh, &MeshParams) -> Result<Mesh, rmsh_algo::MeshAlgoError>,
) -> Result<Mesh, String> {
    let surface = surface.ok_or("case has no 3-D surface")?;
    run(surface, params).map_err(|e| e.to_string())
}

fn optimize(mut mesh: Mesh, _case: &Case, params: &MeshParams) -> Result<Mesh, String> {
    let base = mesh.clone();
    MeshQualityOptimizer::new()
        .optimize_with_params(&mut mesh, &OptimizeParams::default(), params)
        .map_err(|e| format!("optimize failed: {e}"))?;
    let score = |m: &Mesh| {
        let r = rmsh_algo::inspect_volume_mesh(m);
        r.min_dihedral_deg - 2.0 * r.p95_radius_edge - 100.0 * r.sliver_fraction
    };
    if score(&mesh) < score(&base) {
        Ok(base)
    } else {
        Ok(mesh)
    }
}

/// Run `algo` on `case` `reps` times and measure the last mesh.
///
/// `surface` is the prebuilt closed boundary for 3-D cases; building it is
/// input preparation and is timed separately by the harness.
pub fn run_rmsh(
    algo: RmshAlgo,
    case: &Case,
    surface: Option<&Mesh>,
    reps: usize,
) -> Result<RunMetrics, String> {
    let n = reps.max(1);
    let mut times = Vec::with_capacity(n);
    let mut last: Option<Mesh> = None;
    for _ in 0..n {
        let start = Instant::now();
        let mesh = algo.mesh(case, surface)?;
        times.push(start.elapsed().as_secs_f64() * 1000.0);
        last = Some(mesh);
    }
    let (min, median) = min_median(&times);
    let mesh = last.ok_or("no mesh produced")?;
    Ok(measure(&mesh, case.dim, case.expected_value(), min, median))
}
