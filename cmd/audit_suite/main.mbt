///|
/// Deterministic multi-scenario geostatistics audit & oracle parity suite.
/// Emits one JSONL object per scenario to stdout so `verification/verify_oracle.py`
/// and `verification/verify_pykrige.py` can cross-verify every solver across JS, Wasm-GC, and Native.
fn main {
  let doc5 = @pykrige.pykrige_doc_example_2d()
  let q2_doc : Array[@pykrige.Query2D] = [
    { x: 0.3, y: 1.2, },
    { x: 1.5, y: 1.8, },
    { x: 2.7, y: 2.9, },
    { x: 4.1, y: 4.2, },
  ]

  // 1..6: All 6 standard PyKrige variogram models on canonical 5-point fixture
  let model_cases : Array[(String, @pykrige.VariogramModel)] = [
    (
      "ok2d_linear",
      @pykrige.VariogramModel::linear(slope=0.35, nugget=0.02).unwrap(),
    ),
    (
      "ok2d_power",
      @pykrige.VariogramModel::power(scale=0.28, exponent=1.25, nugget=0.01).unwrap(),
    ),
    (
      "ok2d_gaussian",
      @pykrige.VariogramModel::gaussian(psill=0.65, range=4.2, nugget=0.02).unwrap(),
    ),
    (
      "ok2d_spherical",
      @pykrige.VariogramModel::spherical(psill=0.65, range=4.2, nugget=0.02).unwrap(),
    ),
    (
      "ok2d_exponential",
      @pykrige.VariogramModel::exponential(psill=0.65, range=4.2, nugget=0.02).unwrap(),
    ),
    (
      "ok2d_hole_effect",
      @pykrige.VariogramModel::hole_effect(psill=0.55, range=7.5, nugget=0.02).unwrap(),
    ),
  ]

  for entry in model_cases {
    let (case_name, model) = entry
    let ok = @pykrige.OrdinaryKriging2D::new(
      doc5,
      variogram_model=Some(model),
      exact_values=true,
    ).unwrap()
    let res = ok.predict_points(q2_doc).unwrap()
    let cv = @pykrige.loocv_ok2d(ok).unwrap()
    let cert = @pykrige.audit_ok2d(ok).unwrap()
    let rec : Json = {
      "case": ToJson::to_json(case_name),
      "kind": ToJson::to_json("ok2d"),
      "model": ToJson::to_json(model),
      "exact_values": ToJson::to_json(true),
      "predictions": ToJson::to_json(res.predictions),
      "variances": ToJson::to_json(res.variances),
      "loocv": ToJson::to_json(cv),
      "certified": ToJson::to_json(cert.certified),
      "max_exact_value_err": ToJson::to_json(cert.max_exact_value_err),
    }
    println(rec.stringify())
  }

  // 7: Non-exact nugget filtering (`exact_values=false`)
  let sph_nug = @pykrige.VariogramModel::spherical(
    psill=0.65,
    range=4.2,
    nugget=0.15,
  ).unwrap()
  let ok_smooth = @pykrige.OrdinaryKriging2D::new(
    doc5,
    variogram_model=Some(sph_nug),
    exact_values=false,
  ).unwrap()
  let res_smooth = ok_smooth.predict_points(q2_doc).unwrap()
  let rec_smooth : Json = {
    "case": ToJson::to_json("ok2d_spherical_non_exact"),
    "kind": ToJson::to_json("ok2d"),
    "model": ToJson::to_json(sph_nug),
    "exact_values": ToJson::to_json(false),
    "predictions": ToJson::to_json(res_smooth.predictions),
    "variances": ToJson::to_json(res_smooth.variances),
  }
  println(rec_smooth.stringify())

  // 8: 2D Anisotropy (scaling=2.2, angle=35 deg)
  let aniso2 : @pykrige.Anisotropy2D = { scaling: 2.2, angle_deg: 35.0, }
  let ok_aniso = @pykrige.OrdinaryKriging2D::new(
    doc5,
    variogram_model=Some(model_cases[3].1),
    anisotropy=aniso2,
    exact_values=true,
  ).unwrap()
  let res_aniso = ok_aniso.predict_points(q2_doc).unwrap()
  let rec_aniso : Json = {
    "case": ToJson::to_json("ok2d_anisotropic"),
    "kind": ToJson::to_json("ok2d_aniso"),
    "model": ToJson::to_json(model_cases[3].1),
    "anisotropy": ToJson::to_json(aniso2),
    "predictions": ToJson::to_json(res_aniso.predictions),
    "variances": ToJson::to_json(res_aniso.variances),
  }
  println(rec_aniso.stringify())

  // 9: 2D k-NN moving neighborhood + pseudo_inv parity on elevation_2d
  let elev = @pykrige.synthetic_elevation_2d()
  let q2_elev : Array[@pykrige.Query2D] = [
    { x: 25.0, y: 25.0, },
    { x: 50.0, y: 50.0, },
    { x: 75.0, y: 75.0, },
  ]
  let elev_mod = @pykrige.VariogramModel::spherical(
    psill=180.0,
    range=55.0,
    nugget=1.0,
  ).unwrap()
  let ok_knn = @pykrige.OrdinaryKriging2D::new(
    elev,
    variogram_model=Some(elev_mod),
    n_closest_points=Some(8),
  ).unwrap()
  let ok_pinv = @pykrige.OrdinaryKriging2D::new(
    elev,
    variogram_model=Some(elev_mod),
    pseudo_inv=true,
  ).unwrap()
  let res_knn = ok_knn.predict_points(q2_elev).unwrap()
  let res_pinv = ok_pinv.predict_points(q2_elev).unwrap()
  let rec_knn : Json = {
    "case": ToJson::to_json("ok2d_elevation_knn8_and_pinv"),
    "kind": ToJson::to_json("ok2d_elev"),
    "model": ToJson::to_json(elev_mod),
    "knn_predictions": ToJson::to_json(res_knn.predictions),
    "knn_variances": ToJson::to_json(res_knn.variances),
    "pinv_predictions": ToJson::to_json(res_pinv.predictions),
    "pinv_variances": ToJson::to_json(res_pinv.variances),
  }
  println(rec_knn.stringify())

  // 10 & 11: 2D Universal Kriging (RegionalLinear & RegionalQuadratic) on linear_trend_2d
  let trend = @pykrige.synthetic_linear_trend_2d()
  let trend_mod = @pykrige.VariogramModel::spherical(
    psill=12.0,
    range=45.0,
    nugget=0.2,
  ).unwrap()
  let uk2_lin = @pykrige.UniversalKriging2D::new(
    trend,
    drift=RegionalLinear,
    variogram_model=Some(trend_mod),
  ).unwrap()
  let uk2_quad = @pykrige.UniversalKriging2D::new(
    trend,
    drift=RegionalQuadratic,
    variogram_model=Some(trend_mod),
  ).unwrap()
  let res_uk_lin = uk2_lin.predict_points(q2_elev).unwrap()
  let res_uk_quad = uk2_quad.predict_points(q2_elev).unwrap()
  let cv_uk_lin = @pykrige.loocv_uk2d(uk2_lin).unwrap()
  let cert_uk_lin = @pykrige.audit_uk2d(uk2_lin).unwrap()
  let rec_uk2 : Json = {
    "case": ToJson::to_json("uk2d_linear_and_quadratic"),
    "kind": ToJson::to_json("uk2d"),
    "model": ToJson::to_json(trend_mod),
    "lin_predictions": ToJson::to_json(res_uk_lin.predictions),
    "lin_variances": ToJson::to_json(res_uk_lin.variances),
    "quad_predictions": ToJson::to_json(res_uk_quad.predictions),
    "quad_variances": ToJson::to_json(res_uk_quad.variances),
    "loocv": ToJson::to_json(cv_uk_lin),
    "certified": ToJson::to_json(cert_uk_lin.certified),
  }
  println(rec_uk2.stringify())

  // 12 & 13: 3D Ordinary Kriging (anisotropic + k-NN) and 3D Universal Kriging (linear + quadratic)
  let sub3 = @pykrige.synthetic_subsurface_3d()
  let q3 : Array[@pykrige.Query3D] = [
    { x: 10.0, y: 12.0, z: 5.0, },
    { x: 35.0, y: 40.0, z: 20.0, },
    { x: 65.0, y: 60.0, z: 32.0, },
  ]
  let mod3 = @pykrige.VariogramModel::spherical(
    psill=45.0,
    range=55.0,
    nugget=0.5,
  ).unwrap()
  let aniso3 : @pykrige.Anisotropy3D = {
    scaling_y: 1.3,
    scaling_z: 2.0,
    angle_x_deg: 15.0,
    angle_y_deg: -10.0,
    angle_z_deg: 25.0,
  }
  let ok3 = @pykrige.OrdinaryKriging3D::new(
    sub3,
    variogram_model=Some(mod3),
    anisotropy=aniso3,
  ).unwrap()
  let ok3_knn = @pykrige.OrdinaryKriging3D::new(
    sub3,
    variogram_model=Some(mod3),
    anisotropy=aniso3,
    n_closest_points=Some(10),
  ).unwrap()
  let uk3_lin = @pykrige.UniversalKriging3D::new(
    sub3,
    drift=RegionalLinear,
    variogram_model=Some(mod3),
  ).unwrap()
  let uk3_quad = @pykrige.UniversalKriging3D::new(
    sub3,
    drift=RegionalQuadratic,
    variogram_model=Some(mod3),
  ).unwrap()
  let r_ok3 = ok3.predict_points(q3).unwrap()
  let r_ok3_knn = ok3_knn.predict_points(q3).unwrap()
  let r_uk3_lin = uk3_lin.predict_points(q3).unwrap()
  let r_uk3_quad = uk3_quad.predict_points(q3).unwrap()
  let cv_ok3 = @pykrige.loocv_ok3d(ok3).unwrap()
  let cert_uk3 = @pykrige.audit_uk3d(uk3_lin).unwrap()
  let rec_3d : Json = {
    "case": ToJson::to_json("kriging_3d_ok_uk"),
    "kind": ToJson::to_json("krige3d"),
    "model": ToJson::to_json(mod3),
    "anisotropy": ToJson::to_json(aniso3),
    "ok3_predictions": ToJson::to_json(r_ok3.predictions),
    "ok3_variances": ToJson::to_json(r_ok3.variances),
    "ok3_knn_predictions": ToJson::to_json(r_ok3_knn.predictions),
    "ok3_knn_variances": ToJson::to_json(r_ok3_knn.variances),
    "uk3_lin_predictions": ToJson::to_json(r_uk3_lin.predictions),
    "uk3_lin_variances": ToJson::to_json(r_uk3_lin.variances),
    "uk3_quad_predictions": ToJson::to_json(r_uk3_quad.predictions),
    "uk3_quad_variances": ToJson::to_json(r_uk3_quad.variances),
    "ok3_loocv": ToJson::to_json(cv_ok3),
    "uk3_certified": ToJson::to_json(cert_uk3.certified),
  }
  println(rec_3d.stringify())

  // 14: Experimental variograms (Matheron + Cressie-Hawkins) + Physical unit invariance (M/KM/CM/FT)
  let exp_m = @pykrige.experimental_variogram_2d(
    elev,
    nlags=6,
    estimator=Matheron,
  ).unwrap()
  let exp_ch = @pykrige.experimental_variogram_2d(
    elev,
    nlags=6,
    estimator=CressieHawkins,
  ).unwrap()
  let p_km = @pykrige.parse_points_2d_csv(
    @pykrige.format_points_2d_csv(elev, coord_unit=Kilometers),
  ).unwrap()
  let p_ft = @pykrige.parse_points_2d_csv(
    @pykrige.format_points_2d_csv(elev, coord_unit=Feet),
  ).unwrap()
  let ok_m = @pykrige.OrdinaryKriging2D::new(
    elev,
    variogram_model=Some(elev_mod),
  ).unwrap()
  let ok_km = @pykrige.OrdinaryKriging2D::new(
    p_km,
    variogram_model=Some(elev_mod),
  ).unwrap()
  let ok_ft = @pykrige.OrdinaryKriging2D::new(
    p_ft,
    variogram_model=Some(elev_mod),
  ).unwrap()
  let (zm, sm) = ok_m.predict_point(42.0, 58.0).unwrap()
  let (zkm, skm) = ok_km.predict_point(42.0, 58.0).unwrap()
  let (zft, sft) = ok_ft.predict_point(42.0, 58.0).unwrap()
  let rec_var : Json = {
    "case": ToJson::to_json("variogram_and_unit_invariance"),
    "kind": ToJson::to_json("variogram_units"),
    "matheron": ToJson::to_json(exp_m),
    "cressie_hawkins": ToJson::to_json(exp_ch),
    "unit_m": ToJson::to_json([zm, sm]),
    "unit_km": ToJson::to_json([zkm, skm]),
    "unit_ft": ToJson::to_json([zft, sft]),
  }
  println(rec_var.stringify())

  // 13: 2D & 3D Kriging with External Drift (KED) + native LOOCV & Audit Certificates
  let ext2_samp : Array[Double] = Array::makei(elev.length(), fn(i) {
    0.04 * elev[i].x - 0.02 * elev[i].y
  })
  let ext2_q : Array[Array[Double]] = Array::makei(q2_elev.length(), fn(i) {
    [0.04 * q2_elev[i].x - 0.02 * q2_elev[i].y]
  })
  let ked2 = @pykrige.UniversalKriging2D::new_with_external_drift(
    elev,
    [ext2_samp],
    variogram_model=Some(elev_mod),
  ).unwrap()
  let res_ked2 = ked2.predict_points_external(q2_elev, ext2_q).unwrap()
  let cv_ked2 = @pykrige.loocv_uk2d(ked2).unwrap()
  let cert_ked2 = @pykrige.audit_uk2d(ked2).unwrap()

  let ext3_samp : Array[Double] = Array::makei(sub3.length(), fn(i) {
    0.05 * sub3[i].x + 0.12 * sub3[i].z
  })
  let ext3_q : Array[Array[Double]] = Array::makei(q3.length(), fn(i) {
    [0.05 * q3[i].x + 0.12 * q3[i].z]
  })
  let ked3 = @pykrige.UniversalKriging3D::new_with_external_drift(
    sub3,
    [ext3_samp],
    variogram_model=Some(mod3),
  ).unwrap()
  let res_ked3 = ked3.predict_points_external(q3, ext3_q).unwrap()
  let cv_ked3 = @pykrige.loocv_uk3d(ked3).unwrap()
  let cert_ked3 = @pykrige.audit_uk3d(ked3).unwrap()

  let rec_ked : Json = {
    "case": ToJson::to_json("ked_2d_and_3d"),
    "kind": ToJson::to_json("ked"),
    "model2": ToJson::to_json(elev_mod),
    "model3": ToJson::to_json(mod3),
    "ked2_predictions": ToJson::to_json(res_ked2.predictions),
    "ked2_variances": ToJson::to_json(res_ked2.variances),
    "ked2_loocv": ToJson::to_json(cv_ked2),
    "ked2_certified": ToJson::to_json(cert_ked2.certified),
    "ked3_predictions": ToJson::to_json(res_ked3.predictions),
    "ked3_variances": ToJson::to_json(res_ked3.variances),
    "ked3_loocv": ToJson::to_json(cv_ked3),
    "ked3_certified": ToJson::to_json(cert_ked3.certified),
  }
  println(rec_ked.stringify())

  // 14: 3D non-exact + 3D pseudo_inv + UTF-16 LE BOM quoted-CSV invariance + 3D directional variogram
  let mod3_nug = @pykrige.VariogramModel::spherical(
    psill=45.0,
    range=55.0,
    nugget=2.5,
  ).unwrap()
  let ok3_ne = @pykrige.OrdinaryKriging3D::new(
    sub3,
    variogram_model=Some(mod3_nug),
    exact_values=false,
  ).unwrap()
  let ok3_pi = @pykrige.OrdinaryKriging3D::new(
    sub3,
    variogram_model=Some(mod3),
    pseudo_inv=true,
  ).unwrap()
  let r_ok3_ne = ok3_ne.predict_points(q3).unwrap()
  let r_ok3_pi = ok3_pi.predict_points(q3).unwrap()

  // Encode KM CSV with UTF-16 LE BOM and verify 0-drift parity against M baseline
  let csv_km_txt = @pykrige.format_points_2d_csv(elev, coord_unit=Kilometers)
  let u16le : FixedArray[Byte] = FixedArray::make(
    2 + csv_km_txt.length() * 2,
    b'\x00',
  )
  u16le[0] = b'\xFF'
  u16le[1] = b'\xFE'
  for i in 0..<csv_km_txt.length() {
    let cu = csv_km_txt[i].to_int()
    u16le[2 + i * 2] = (cu & 0xFF).to_byte()
    u16le[2 + i * 2 + 1] = ((cu >> 8) & 0xFF).to_byte()
  }
  let p_u16 = @pykrige.parse_points_2d_bytes(Bytes::from_array(u16le)).unwrap()
  let ok_u16 = @pykrige.OrdinaryKriging2D::new(
    p_u16,
    variogram_model=Some(elev_mod),
  ).unwrap()
  let (zu16, su16) = ok_u16.predict_point(42.0, 58.0).unwrap()
  let exp3_vert = @pykrige.experimental_variogram_3d(
    sub3,
    nlags=4,
    estimator=Matheron,
    azimuth_deg=Some(0.0),
    dip_deg=Some(90.0),
    tolerance_deg=25.0,
  ).unwrap()

  let rec_ext3 : Json = {
    "case": ToJson::to_json("krige3d_non_exact_pinv_utf16_dir3d"),
    "kind": ToJson::to_json("krige3d_extra"),
    "model3_nug": ToJson::to_json(mod3_nug),
    "model3": ToJson::to_json(mod3),
    "ok3_ne_predictions": ToJson::to_json(r_ok3_ne.predictions),
    "ok3_ne_variances": ToJson::to_json(r_ok3_ne.variances),
    "ok3_pi_predictions": ToJson::to_json(r_ok3_pi.predictions),
    "ok3_pi_variances": ToJson::to_json(r_ok3_pi.variances),
    "unit_m": ToJson::to_json([zm, sm]),
    "unit_utf16le_km": ToJson::to_json([zu16, su16]),
    "exp3_vertical": ToJson::to_json(exp3_vert),
  }
  println(rec_ext3.stringify())
}
