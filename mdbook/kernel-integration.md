# Kernel integration

The rmsh core crates know nothing about CAD kernels. Integrating a kernel requires two seams:

1. **Geometry queries**: `rmsh_algo::GeometrySource` (closest point, normal, principal curvatures)
2. **Tessellation and filling**: tessellate/discretize the kernel geometry into a closed triangle surface `Mesh`, then call `rmsh_algo::volume_mesh_from_surface`

The dependency direction is **integration → rmsh**; the rmsh core never implements a trait against a concrete kernel.

## Seam one: `GeometrySource`

The trait is defined in `rmsh-algo` (signatures shown):

```rust
use glam::DVec3;
use rmsh_algo::GeometryHit;

pub trait GeometrySource {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit>;
    fn principal_curvatures(&self, query: DVec3) -> Option<[f64; 2]>;
}
```

The simplest plane implementation (the same fake used by the crate tests):

```rust
use glam::DVec3;
use rmsh_algo::{GeometryHit, GeometrySource};

struct PlaneZ0;

impl GeometrySource for PlaneZ0 {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit> {
        Some(GeometryHit {
            point: DVec3::new(query.x, query.y, 0.0),
            normal: DVec3::Z,
            uv: [query.x, query.y],
        })
    }

    fn principal_curvatures(&self, _query: DVec3) -> Option<[f64; 2]> {
        Some([0.0, 0.0])
    }
}
```

Contract points (see the `geometry_source.rs` module docs):

- `closest_hit` / `principal_curvatures` must be **side-effect free**; size fields call them repeatedly.
- Coordinates are **world coordinates**; adapters that own located geometry do the lifting.
- Curvatures are ordered by **magnitude**: `|k1| <= |k2|`, signs preserved; adaptive sizing keys on the largest bend `k2`.
- `None` means "cannot answer"; it is a legal honest absence, not zero.
- Normals are the **parametrization normal** (`dU × dV`), not the use-oriented occurrence normal. Callers needing face-oriented normals compose the orientation where they know it.

`SpringrepGeometrySource` in `rmsh-springrep` is the reference implementation.

## Seam two: tessellate + volume mesh

The integration discretizes the geometry into an `rmsh_model::Mesh` (with `Triangle3` elements) and calls the kernel-independent bridge:

```rust
use rmsh_algo::{inspect_volume_mesh, volume_mesh_from_surface, MeshParams};
use rmsh_model::Mesh;

fn fill(surface: &Mesh) -> Result<(), Box<dyn std::error::Error>> {
    let params = MeshParams::with_size(0.2);
    let mesh = volume_mesh_from_surface(surface, &params)?;
    let report = inspect_volume_mesh(&mesh)?;

    println!(
        "tets={}, volume_error={:.2}%, min_dih={:.2}°",
        report.tet_count,
        100.0 * report.volume_error(1.0),
        report.min_dihedral_deg,
    );
    Ok(())
}
```

Guarantees of the bridge:

- The input must be a **closed manifold triangle shell**; otherwise it returns a `VolumeMeshError` with the reason (`EmptySurface`, `NotClosed`, `Meshing`), not a partial volume mesh.
- `VolumeMeshReport` provides solver-free validation: node count, tet count, enclosed volume, minimum dihedral, p95 radius-edge ratio, sliver fraction, and the relative error against a known volume.
- For a denser boundary use `volume_mesh_from_surface_refined`, or preprocess with `refine_faces` / `smooth_surface`. Face refinement splits around the centroid without moving existing nodes; surface smoothing preserves connectivity and projects back onto the geometry, so watertightness is not broken.

## springrep reference implementation

```rust
use rmsh_algo::MeshParams;
use rmsh_springrep::{primitives, volume_mesh};

fn fill_box() -> Result<(), Box<dyn std::error::Error>> {
    let solid = primitives::box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])?;
    let mesh = volume_mesh(&solid, &MeshParams::with_size(0.2))?;
    rmsh_io::save_msh_v4_to_path(std::path::Path::new("box.msh"), &mesh)?;
    Ok(())
}
```

`rmsh-springrep` also provides:

- `surface_mesh(shape, deflection)`: surface mesh only
- `surface_mesh_with_options(shape, options)`: explicit kernel tessellation options
- `step::read` / `step::write`: STEP I/O
- `surface_remesh`: per-face parametric remeshing (shared edges sampled once)
- `fragment` / `mesh_parts`: split overlapping solids, and mesh touching ones with shared nodes on their contacts
- `boolean` / `transform` / `measure`: booleans, transforms, mass properties

## Writing your own integration

1. Create a crate that depends on `rmsh-model`, `rmsh-algo`, and your kernel.
2. Tessellate or sample the kernel geometry into a `Mesh`: positions as `f64`, triangles as `ElementType::Triangle3`.
3. Implement `GeometrySource` if you need size fields or projected smoothing.
4. Call `volume_mesh_from_surface` or `volume_mesh_from_surface_refined` to get the volume mesh.
5. Keep kernel-dependent tests in the integration crate so the core crates never reference your kernel.

The Python bindings `rmsh-py` follow this pattern against `rmsh-springrep`; they are also a consumer outside the integration itself.
