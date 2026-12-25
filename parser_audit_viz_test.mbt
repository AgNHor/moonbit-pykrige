///|
test "fail-closed CSV parser enforces physical unit invariance across M, KM, CM, and FT" {
  let pts = @pykrige.synthetic_elevation_2d()
  let csv_m = @pykrige.format_points_2d_csv(pts, coord_unit=Meters)
  let csv_km = @pykrige.format_points_2d_csv(pts, coord_unit=Kilometers)
  let csv_cm = @pykrige.format_points_2d_csv(pts, coord_unit=Centimeters)
  let csv_ft = @pykrige.format_points_2d_csv(pts, coord_unit=Feet)

  // Include UTF-8 BOM + CRLF on FT variant to test real-world vendor file quirks
  let bom_crlf_ft = "\u{FEFF}" + csv_ft.replace_all(old="\n", new="\r\n")

  let p_m = @pykrige.parse_points_2d_csv(csv_m).unwrap()
  let p_km = @pykrige.parse_points_2d_csv(csv_km).unwrap()
  let p_cm = @pykrige.parse_points_2d_csv(csv_cm).unwrap()
  let p_ft = @pykrige.parse_points_2d_csv(bom_crlf_ft).unwrap()

  let model = @pykrige.VariogramModel::spherical(
    psill=180.0,
    range=50.0,
    nugget=0.5,
  ).unwrap()
  let ok_m = @pykrige.OrdinaryKriging2D::new(p_m, variogram_model=Some(model)).unwrap()
  let ok_km = @pykrige.OrdinaryKriging2D::new(p_km, variogram_model=Some(model)).unwrap()
  let ok_cm = @pykrige.OrdinaryKriging2D::new(p_cm, variogram_model=Some(model)).unwrap()
  let ok_ft = @pykrige.OrdinaryKriging2D::new(p_ft, variogram_model=Some(model)).unwrap()

  let (zm, sm) = ok_m.predict_point(42.0, 58.0).unwrap()
  let (zkm, skm) = ok_km.predict_point(42.0, 58.0).unwrap()
  let (zcm, scm) = ok_cm.predict_point(42.0, 58.0).unwrap()
  let (zft, sft) = ok_ft.predict_point(42.0, 58.0).unwrap()

  assert_true(@pykrige.abs_f64(zm - zkm) < 1.0e-12)
  assert_true(@pykrige.abs_f64(sm - skm) < 1.0e-12)
  assert_true(@pykrige.abs_f64(zm - zcm) < 1.0e-12)
  assert_true(@pykrige.abs_f64(sm - scm) < 1.0e-12)
  assert_true(@pykrige.abs_f64(zm - zft) < 1.0e-11)
  assert_true(@pykrige.abs_f64(sm - sft) < 1.0e-11)
}

///|
test "fail-closed CSV parser rejects unknown units, unknown directives, NaN/Inf, Fortran D, and duplicates" {
  // Unknown unit directive -> ParseError on line 1
  assert_true(
    @pykrige.parse_points_2d_csv("# UNIT: PARSEC\nx,y,value\n0,0,1\n1,1,2\n")
    is Err(ParseError(1, _)),
  )
  // Unknown semantic directive -> ParseError on line 2
  assert_true(
    @pykrige.parse_points_2d_csv("# UNIT: M\n# MODE: APPROX\n0,0,1\n1,1,2\n")
    is Err(ParseError(2, _)),
  )
  // NaN literal -> ParseError on line 3
  assert_true(
    @pykrige.parse_points_2d_csv("x,y,value\n0,0,1\n1,NaN,2\n")
    is Err(ParseError(3, _)),
  )
  // Inf literal -> ParseError on line 2
  assert_true(
    @pykrige.parse_points_2d_csv("x,y,value\n0,0,Inf\n1,1,2\n")
    is Err(ParseError(2, _)),
  )
  // Column count mismatch -> ParseError on line 3
  assert_true(
    @pykrige.parse_points_2d_csv("x,y,value\n0,0,1\n1,2\n")
    is Err(ParseError(3, _)),
  )
  // Fortran D-exponent parses cleanly
  let fortran_pts = @pykrige.parse_points_2d_csv(
    "x,y,value\n1.0D+01,2.0d+01,3.5D+00\n2.0D+01,3.0D+01,4.5D+00\n",
  ).unwrap()
  assert_true(@pykrige.abs_f64(fortran_pts[0].x - 10.0) < 1.0e-12)
  assert_true(@pykrige.abs_f64(fortran_pts[1].value - 4.5) < 1.0e-12)

  // Duplicate coordinates rejected by default, averaged cleanly under Average policy
  let dup_csv = "x,y,value\n1,2,10\n1,2,20\n4,5,30\n"
  assert_true(
    @pykrige.parse_points_2d_csv(dup_csv, duplicate_policy=Reject)
    is Err(DuplicateCoordinates(0, 1, _)),
  )
  let avg_pts = @pykrige.parse_points_2d_csv(dup_csv, duplicate_policy=Average).unwrap()
  assert_eq(avg_pts.length(), 2)
  assert_true(@pykrige.abs_f64(avg_pts[0].value - 15.0) < 1.0e-12)
}

///|
test "LOOCV and KrigingAuditCertificate certify valid models and fail closed on gate breach" {
  let trend_pts = @pykrige.synthetic_linear_trend_2d()
  let ok = @pykrige.OrdinaryKriging2D::new(
    trend_pts,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let uk = @pykrige.UniversalKriging2D::new(
    trend_pts,
    drift=RegionalLinear,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()

  let cert_ok = @pykrige.audit_ok2d(ok).unwrap()
  let cert_uk = @pykrige.audit_uk2d(uk).unwrap()
  assert_true(cert_ok.certified)
  assert_true(cert_uk.certified)
  assert_true(cert_uk.max_weight_sum_err < 1.0e-10)
  assert_true(cert_uk.max_drift_repro_err < 1.0e-10)
  assert_true(cert_uk.max_exact_value_err < 1.0e-10)
  assert_true(cert_uk.max_exact_variance_err < 1.0e-10)
  assert_eq(cert_uk.input_sha256_hex.length(), 64)
  // On strong linear hydraulic trend, UK2D outperforms OK2D in LOOCV RMSE
  assert_true(cert_uk.loocv_rmse < cert_ok.loocv_rmse)

  // Tight RMSE gate must fail closed (certified == false with explicit finding)
  let failed_cert = @pykrige.audit_ok2d(ok, max_loocv_rmse=Some(1.0e-6)).unwrap()
  assert_false(failed_cert.certified)
  assert_true(!failed_cert.findings.is_empty())

  // 3D audit certificates (OK3D and UK3D)
  let pts3 = @pykrige.synthetic_subsurface_3d()
  let ok3 = @pykrige.OrdinaryKriging3D::new(pts3, variogram_kind=Spherical).unwrap()
  let uk3 = @pykrige.UniversalKriging3D::new(
    pts3,
    drift=RegionalLinear,
    variogram_kind=Spherical,
  ).unwrap()
  let c3_ok = @pykrige.audit_ok3d(ok3).unwrap()
  let c3_uk = @pykrige.audit_uk3d(uk3).unwrap()
  assert_true(c3_ok.certified)
  assert_true(c3_uk.certified)
}

///|
test "snapshot diff helper passes identical grids and flags perturbed candidate" {
  let pts = @pykrige.synthetic_elevation_2d()
  let ok = @pykrige.OrdinaryKriging2D::new(pts, variogram_kind=Spherical).unwrap()
  let xs = @pykrige.linspace(10.0, 90.0, 5).unwrap()
  let ys = @pykrige.linspace(10.0, 90.0, 5).unwrap()
  let g1 = ok.execute_grid(xs, ys).unwrap()
  let g2 = ok.execute_grid(xs, ys).unwrap()
  let pass_diff = @pykrige.diff_grid_2d(g1, g2, tolerance=1.0e-12).unwrap()
  assert_true(pass_diff.passed)
  assert_eq(pass_diff.max_pred_abs_diff, 0.0)

  let z_bad = g2.z.copy()
  z_bad[7] = z_bad[7] + 0.05
  let g_bad : @pykrige.Grid2DResult = { ..g2, z: z_bad, }
  let fail_diff = @pykrige.diff_grid_2d(g1, g_bad, tolerance=1.0e-6).unwrap()
  assert_false(fail_diff.passed)
  assert_eq(fail_diff.failing_indices, [7])
}

///|
test "SVG and offline HTML report renderers produce valid XML-escaped visual outputs" {
  let pts = @pykrige.synthetic_elevation_2d()
  let ok = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let fit = ok.fit_result().unwrap()
  let xs = @pykrige.linspace(5.0, 95.0, 12).unwrap()
  let ys = @pykrige.linspace(5.0, 95.0, 12).unwrap()
  let grid = ok.execute_grid(xs, ys).unwrap()
  let cert = @pykrige.audit_ok2d(ok).unwrap()
  let cv = @pykrige.loocv_ok2d(ok).unwrap()

  let svg_v = @pykrige.render_variogram_svg(
    fit,
    title="Variogram <Test & \"Safe\">",
  ).unwrap()
  assert_true(svg_v.has_prefix("<svg "))
  assert_true(svg_v.contains("&lt;Test &amp; &quot;Safe&quot;&gt;"))
  assert_true(svg_v.contains("</svg>"))

  let svg_map = @pykrige.render_kriging_2d_svg(
    grid,
    pts,
    cert=Some(cert),
    title="Elevation Map <2D>",
  ).unwrap()
  assert_true(svg_map.has_prefix("<svg "))
  assert_true(svg_map.contains("CERTIFIED"))
  assert_true(svg_map.contains("<line "))

  let html = @pykrige.render_html_report(
    fit,
    grid,
    pts,
    cert,
    cv,
    title="Offline Geo Report",
  ).unwrap()
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("CERTIFIED"))
  assert_true(html.contains("<table>"))
  assert_true(html.contains(cert.input_sha256_hex))
}
