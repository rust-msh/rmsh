//! The in-process rmsh implementations that the harness benchmarks.

use std::time::Instant;

use rmsh_algo::{
    Delaunay3D, Frontal3D, FrontalDelaunay2D, Hxt3D, MeshParams, Mesher2D, Mesher3D, Polygon2D,
    l_shape_polygon, mesh_polygon,
};
use rmsh_model::Mesh;

use crate::bench::case::{Case, CaseId};
use crate::bench::metrics::{RunMetrics, measure, min_median};

/// An rmsh meshing algorithm.
#[derive(Clone, Copy, Debug)]
pub enum RmshAlgo {
    FrontalDelaunay2D,
    MeshPolygon,
    Delaunay3D,
    Frontal3D,
    Hxt3D,
}

impl RmshAlgo {
    /// The stable CLI id.
    pub fn id(self) -> &'static str {
        match self {
            RmshAlgo::FrontalDelaunay2D => "rmsh-frontal-delaunay-2d",
            RmshAlgo::MeshPolygon => "rmsh-mesh-polygon",
            RmshAlgo::Delaunay3D => "rmsh-delaunay-3d",
            RmshAlgo::Frontal3D => "rmsh-frontal-3d",
            RmshAlgo::Hxt3D => "rmsh-hxt-3d",
        }
    }

    /// The rmsh algorithms applicable to `case`.
    pub fn for_case(case: &Case) -> Vec<RmshAlgo> {
        match case.id {
            CaseId::PlateWithHole => vec![RmshAlgo::FrontalDelaunay2D],
            CaseId::LShape => vec![RmshAlgo::MeshPolygon],
            CaseId::Cube => vec![RmshAlgo::Delaunay3D, RmshAlgo::Frontal3D, RmshAlgo::Hxt3D],
        }
    }

    fn mesh(self, case: &Case) -> Result<Mesh, String> {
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
            RmshAlgo::Delaunay3D => {
                let surface = case.surface().ok_or("case has no 3-D surface")?;
                Delaunay3D::default()
                    .mesh_3d(&surface, &params)
                    .map_err(|e| e.to_string())
            }
            RmshAlgo::Frontal3D => {
                let surface = case.surface().ok_or("case has no 3-D surface")?;
                Frontal3D::default()
                    .mesh_3d(&surface, &params)
                    .map_err(|e| e.to_string())
            }
            RmshAlgo::Hxt3D => {
                let surface = case.surface().ok_or("case has no 3-D surface")?;
                Hxt3D::default()
                    .mesh_3d(&surface, &params)
                    .map_err(|e| e.to_string())
            }
        }
    }
}

/// Run `algo` on `case` `reps` times and measure the last mesh.
pub fn run_rmsh(algo: RmshAlgo, case: &Case, reps: usize) -> Result<RunMetrics, String> {
    let n = reps.max(1);
    let mut times = Vec::with_capacity(n);
    let mut last: Option<Mesh> = None;
    for _ in 0..n {
        let start = Instant::now();
        let mesh = algo.mesh(case)?;
        times.push(start.elapsed().as_secs_f64() * 1000.0);
        last = Some(mesh);
    }
    let (min, median) = min_median(&times);
    let mesh = last.ok_or("no mesh produced")?;
    Ok(measure(&mesh, case.dim, case.expected_value(), min, median))
}
