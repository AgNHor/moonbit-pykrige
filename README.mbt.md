# MoonBit PyKrige Executable Public API Guide (`README.mbt.md`)

All code blocks below are executable MoonBit documentation tests (`mbt check`) compiled and verified automatically by `moon test` on JavaScript (`js`), WebAssembly GC (`wasm-gc`), and Native (`native`).

## 1. Experimental Semivariogram & Multi-Start Levenberg-Marquardt Fitting

```mbt check
///|
test "readme experimental variogram and automatic fitting" {
  let pts = @pykrige.synthetic_elevation_2d()
  let exp_m = @pykrige.experimental_variogram_2d(
    pts,
    nlags=6,
    estimator=Matheron,
    max_distance=Some(55.0),
  ).unwrap()
  let exp_ch = @pykrige.experimental_variogram_2d(
    pts,
    nlags=6,
    estimator=CressieHawkins,
    max_distance=Some(55.0),
  ).unwrap()
  assert_true(exp_m.lags.length() >= 4)
  assert_true(exp_ch.lags.length() >= 4)

  let fit = @pykrige.fit_variogram(exp_m, Spherical, weight=true).unwrap()
  assert_eq(fit.model.kind, @pykrige.Spherical)
  assert_true(fit.r_squared > 0.75)
}
```

## 2. 2D Ordinary Kriging (Global, Anisotropic & Moving-Neighborhood k-NN)

```mbt check
///|
test "readme 2D ordinary kriging grid and exactness" {
  let pts = @pykrige.pykrige_doc_example_2d()
  let model = @pykrige.VariogramModel::spherical(
    psill=0.6,
    range=4.5,
    nugget=0.0,
  ).unwrap()
  let ok = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    anisotropy={ scaling: 1.5, angle_deg: 30.0, },
    exact_values=true,
  ).unwrap()

  // Exact interpolation at observed sample coordinates
  let (z0, ss0) = ok.predict_point(pts[0].x, pts[0].y).unwrap()
  assert_true(@pykrige.abs_f64(z0 - pts[0].value) < 1.0e-11)
  assert_true(@pykrige.abs_f64(ss0) < 1.0e-11)

  let xs = @pykrige.linspace(0.0, 5.0, 6).unwrap()
  let ys = @pykrige.linspace(0.0, 5.0, 6).unwrap()
  let grid = ok.execute_grid(xs, ys).unwrap()
  assert_eq(grid.z.length(), 36)
  assert_eq(grid.ss.length(), 36)
}
```

## 3. 2D Universal Kriging with Regional Linear Drift

```mbt check
///|
test "readme 2D universal kriging regional linear drift" {
  let pts = @pykrige.synthetic_linear_trend_2d()
  let uk = @pykrige.UniversalKriging2D::new(
    pts,
    drift=RegionalLinear,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let cert = @pykrige.audit_uk2d(uk).unwrap()
  assert_true(cert.certified)
  assert_true(cert.max_weight_sum_err < 1.0e-10)
  assert_true(cert.max_drift_repro_err < 1.0e-10)
  assert_true(cert.loocv_r_squared > 0.9)
}
```

## 4. 3D Subsurface Kriging, LOOCV & Independent Audit Certificate

```mbt check
///|
test "readme 3D ordinary kriging volume and audit" {
  let pts3 = @pykrige.synthetic_subsurface_3d()
  let ok3 = @pykrige.OrdinaryKriging3D::new(pts3, variogram_kind=Spherical, anisotropy={
    scaling_y: 1.0,
    scaling_z: 1.8,
    angle_x_deg: 0.0,
    angle_y_deg: 0.0,
    angle_z_deg: 0.0,
  }).unwrap()
  let vol = ok3
    .execute_grid([20.0, 50.0, 80.0], [20.0, 50.0, 80.0], [10.0, 30.0])
    .unwrap()
  assert_eq(vol.z.length(), 18)

  let cert = @pykrige.audit_ok3d(ok3).unwrap()
  assert_true(cert.certified)
  assert_eq(cert.dimension, 3)
}
```

## 5. Fail-Closed CSV Unit Normalization & Offline SVG/HTML Export

```mbt check
///|
test "readme csv unit invariance and offline svg/html report" {
  let pts = @pykrige.synthetic_elevation_2d()
  let csv_km = @pykrige.format_points_2d_csv(pts, coord_unit=Kilometers)
  let parsed = @pykrige.parse_points_2d_csv(csv_km).unwrap()
  let ok = @pykrige.OrdinaryKriging2D::new(parsed, variogram_kind=Spherical).unwrap()
  let fit = ok.fit_result().unwrap()
  let xs = @pykrige.linspace(5.0, 95.0, 10).unwrap()
  let ys = @pykrige.linspace(5.0, 95.0, 10).unwrap()
  let grid = ok.execute_grid(xs, ys).unwrap()
  let cert = @pykrige.audit_ok2d(ok).unwrap()
  let cv = @pykrige.loocv_ok2d(ok).unwrap()

  let svg = @pykrige.render_kriging_2d_svg(grid, parsed, cert=Some(cert)).unwrap()
  let html = @pykrige.render_html_report(fit, grid, parsed, cert, cv).unwrap()
  assert_true(svg.has_prefix("<svg "))
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("CERTIFIED"))
}
```

## 6. External Drift (KED) Audit & Strict UTF-16 LE BOM Bytes Parsing

```mbt check
///|
test "readme external drift KED audit and UTF-16 LE BOM parsing" {
  // 2D Kriging with External Drift (KED) + native LOOCV & Audit Certificate
  let pts = @pykrige.synthetic_elevation_2d()
  let cov : Array[Double] = Array::makei(pts.length(), fn(i) {
    0.4 * pts[i].x - 0.2 * pts[i].y
  })
  let ked = @pykrige.UniversalKriging2D::new_with_external_drift(
    pts,
    [cov],
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let (z_pred, ss_pred) = ked
    .predict_point_external(50.0, 50.0, [0.4 * 50.0 - 0.2 * 50.0])
    .unwrap()
  assert_true(@pykrige.is_finite(z_pred) && ss_pred >= 0.0)
  let cert = @pykrige.audit_uk2d(ked).unwrap()
  assert_true(cert.certified)
  assert_eq(cert.kriging_method, "universal_2d_external")

  // Strict pure-MoonBit UTF-16 LE BOM byte stream parsing
  let raw_csv = "# UNIT: M\r\n\"x\",\"y\",\"value\"\r\n0,0,10\r\n10,0,20\r\n0,10,30\r\n"
  let buf : FixedArray[Byte] = FixedArray::make(
    2 + raw_csv.length() * 2,
    b'\x00',
  )
  buf[0] = b'\xFF'
  buf[1] = b'\xFE'
  for i in 0..<raw_csv.length() {
    let cu = raw_csv[i].to_int()
    buf[2 + i * 2] = (cu & 0xFF).to_byte()
    buf[2 + i * 2 + 1] = ((cu >> 8) & 0xFF).to_byte()
  }
  let parsed = @pykrige.parse_points_2d_bytes(Bytes::from_array(buf)).unwrap()
  assert_eq(parsed.length(), 3)
}
```
