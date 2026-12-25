///|
/// Standalone external consumer module exercising the public `moonport/pykrige` API
/// across JS, Wasm-GC, and Native backends via `moon work`.
fn main {
  // 1. Parse unit-tagged 2D elevation CSV & verify KM/M unit invariance
  let elev = @pykrige.synthetic_elevation_2d()
  let csv_km = @pykrige.format_points_2d_csv(elev, coord_unit=Kilometers)
  let parsed = @pykrige.parse_points_2d_csv(csv_km).unwrap()

  // 2. Fit Spherical variogram + 2D Ordinary Kriging + Audit
  let ok2 = @pykrige.OrdinaryKriging2D::new(
    parsed,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let fit2 = ok2.fit_result().unwrap()
  let cert_ok2 = @pykrige.audit_ok2d(ok2).unwrap()
  let cv_ok2 = @pykrige.loocv_ok2d(ok2).unwrap()

  // 3. 2D Universal Kriging (RegionalLinear) + Audit
  let trend = @pykrige.synthetic_linear_trend_2d()
  let uk2 = @pykrige.UniversalKriging2D::new(
    trend,
    drift=RegionalLinear,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let cert_uk2 = @pykrige.audit_uk2d(uk2).unwrap()

  // 4. 3D Ordinary Kriging (anisotropic) + Audit
  let sub3 = @pykrige.synthetic_subsurface_3d()
  let ok3 = @pykrige.OrdinaryKriging3D::new(
    sub3,
    variogram_kind=Spherical,
    anisotropy={
      scaling_y: 1.0,
      scaling_z: 1.8,
      angle_x_deg: 0.0,
      angle_y_deg: 0.0,
      angle_z_deg: 0.0,
    },
  ).unwrap()
  let cert_ok3 = @pykrige.audit_ok3d(ok3).unwrap()

  // 5. Grid interpolation + offline SVG & HTML report export
  let xs = @pykrige.linspace(5.0, 95.0, 12).unwrap()
  let ys = @pykrige.linspace(5.0, 95.0, 12).unwrap()
  let grid = ok2.execute_grid(xs, ys).unwrap()
  let svg = @pykrige.render_kriging_2d_svg(grid, parsed, cert=Some(cert_ok2)).unwrap()
  let html = @pykrige.render_html_report(
    fit2, grid, parsed, cert_ok2, cv_ok2,
  ).unwrap()

  let payload : Json = {
    "ok": ToJson::to_json(true),
    "ok2d_certified": ToJson::to_json(cert_ok2.certified),
    "uk2d_certified": ToJson::to_json(cert_uk2.certified),
    "ok3d_certified": ToJson::to_json(cert_ok3.certified),
    "ok2d_sha256": ToJson::to_json(cert_ok2.input_sha256_hex),
    "ok2d_loocv_rmse": ToJson::to_json(cert_ok2.loocv_rmse),
    "uk2d_loocv_rmse": ToJson::to_json(cert_uk2.loocv_rmse),
    "ok3d_loocv_rmse": ToJson::to_json(cert_ok3.loocv_rmse),
    "grid_cells": ToJson::to_json(grid.z.length()),
    "svg_bytes": ToJson::to_json(svg.length()),
    "html_bytes": ToJson::to_json(html.length()),
  }
  println(payload.stringify())
}
