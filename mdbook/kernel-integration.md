# 内核集成

rmsh 核心 crate 不知道 CAD 内核的存在。接入一个内核只需要实现两个接缝：

1. **几何查询**：`rmsh_algo::GeometrySource`（最近点、法向、主曲率）
2. **细分与填充**：把内核几何细分/离散成闭合三角曲面 `Mesh`，再调用 `rmsh_algo::volume_mesh_from_surface`

依赖方向是 **内核集成 → rmsh**，rmsh 核心永远不会实现某个具体内核的 trait。

## 接缝一：`GeometrySource`

trait 定义在 `rmsh-algo`（示意其签名）：

```rust
use glam::DVec3;
use rmsh_algo::GeometryHit;

pub trait GeometrySource {
    fn closest_hit(&self, query: DVec3) -> Option<GeometryHit>;
    fn principal_curvatures(&self, query: DVec3) -> Option<[f64; 2]>;
}
```

一个最简单的平面实现（和 crate 内测试用的假实现一致）：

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

契约要点（见 `geometry_source.rs` 模块文档）：

- `closest_hit` / `principal_curvatures` 必须**无副作用**，尺寸场会反复调用。
- 坐标是**世界坐标**；持有定位几何的适配器负责变换。
- 曲率按**绝对值**排序：`|k1| <= |k2|`，符号保留；自适应尺寸看的是最大的弯曲 `k2`。
- `None` 表示“无法回答”，是合法的诚实缺失，不是零。
- 法向是**参数曲面的自然法向**（`dU × dV`），不是拓扑 occurrence 的朝向法向；需要按面朝向使用时由调用方组合。

`rmsh-springrep` 里的 `SpringrepGeometrySource` 是参考实现。

## 接缝二：细分 + 体网格

内核集成把几何离散成 `rmsh_model::Mesh`（`Triangle3` 单元），然后调用内核无关的桥接：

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

桥接的保证：

- 输入必须是**闭合流形三角壳**；否则返回带原因的 `VolumeMeshError`（`EmptySurface`、`NotClosed`、`Meshing`），而不是部分体网格。
- `VolumeMeshReport` 给出无求解器的验证：节点数、四面体数、包围体积、最小二面角、p95 半径边比、sliver 比例，以及相对已知体积的误差。
- 需要更密的边界时用 `volume_mesh_from_surface_refined`，或先调用 `refine_faces` / `smooth_surface` 做预处理。曲面细化只绕面心分裂，不动已有节点；曲面平滑保持连接关系并投影回几何，所以水密性不会被破坏。

## springrep 参考实现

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

`rmsh-springrep` 还提供：

- `surface_mesh(shape, deflection)`：只取曲面网格
- `surface_mesh_with_options(shape, options)`：显式内核细分参数
- `step::read` / `step::write`：STEP I/O
- `surface_remesh`：逐面参数域重网格（共享边只采样一次）
- `boolean` / `transform` / `measure`：布尔、变换、质量属性

## 写自己的集成

1. 新建 crate，依赖 `rmsh-model`、`rmsh-algo`，以及你的内核。
2. 把内核几何细分（或采样）成 `Mesh`：位置用 `f64`，三角面用 `ElementType::Triangle3`。
3. 如果需要尺寸场/投影平滑，实现 `GeometrySource`。
4. 调用 `volume_mesh_from_surface` 或 `volume_mesh_from_surface_refined` 得到体网格。
5. 在集成 crate 里做内核相关测试，保持核心 crate 不引用你的内核。

Python 绑定 `rmsh-py` 就是按这个模式接 `rmsh-springrep` 的；它自己也是内核集成之外的使用者。
