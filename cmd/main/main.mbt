///|
/// End-to-end 2D Ordinary & Universal Kriging + 3D Subsurface Kriging demo.
fn main {
  // 1. 2D Ordinary Kriging on elevation benchmark
  let elev = @pykrige.synthetic_elevation_2d()
  let ok2 = @pykrige.OrdinaryKriging2D::new(
    elev,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let xs = @pykrige.linspace(5.0, 95.0, 10).unwrap()
  let ys = @pykrige.linspace(5.0, 95.0, 10).unwrap()
  let grid2 = ok2.execute_grid(xs, ys).unwrap()
  let cert_ok2 = @pykrige.audit_ok2d(ok2).unwrap()

  // 2. 2D Universal Kriging (RegionalLinear) on hydraulic head gradient
  let trend = @pykrige.synthetic_linear_trend_2d()
  let uk2 = @pykrige.UniversalKriging2D::new(
    trend,
    drift=RegionalLinear,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let cert_uk2 = @pykrige.audit_uk2d(uk2).unwrap()

  // 3. 3D Ordinary Kriging on layered borehole concentration network
  let sub3 = @pykrige.synthetic_subsurface_3d()
  let ok3 = @pykrige.OrdinaryKriging3D::new(sub3, variogram_kind=Spherical, anisotropy={
    scaling_y: 1.0,
    scaling_z: 1.8,
    angle_x_deg: 0.0,
    angle_y_deg: 0.0,
    angle_z_deg: 0.0,
  }).unwrap()
  let vol3 = ok3
    .execute_grid([20.0, 50.0, 80.0], [20.0, 50.0, 80.0], [10.0, 30.0])
    .unwrap()
  let cert_ok3 = @pykrige.audit_ok3d(ok3).unwrap()

  let summary : Json = {
    "ok": ToJson::to_json(true),
    "schema": ToJson::to_json("moonbit.pykrige.v1"),
    "ok2d_grid_cells": ToJson::to_json(grid2.z.length()),
    "ok2d_audit": ToJson::to_json(cert_ok2),
    "uk2d_audit": ToJson::to_json(cert_uk2),
    "ok3d_volume_cells": ToJson::to_json(vol3.z.length()),
    "ok3d_audit": ToJson::to_json(cert_ok3),
  }
  println(summary.stringify())
}
