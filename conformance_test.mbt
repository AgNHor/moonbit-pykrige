///|
test "3D anisotropy exhibits exact rotational equivariance around Z and X axes" {
  let pts = @pykrige.synthetic_subsurface_3d()
  let theta = 30.0
  let rad = theta * @pykrige.DEG_TO_RAD
  let c = @math.cos(rad)
  let s = @math.sin(rad)
  let rot_pts : Array[@pykrige.Point3D] = Array::makei(pts.length(), fn(i) {
    {
      x: pts[i].x * c - pts[i].y * s,
      y: pts[i].x * s + pts[i].y * c,
      z: pts[i].z,
      value: pts[i].value,
    }
  })
  let qx = 45.0
  let qy = 35.0
  let qz = 22.0
  let rqx = qx * c - qy * s
  let rqy = qx * s + qy * c

  let model = @pykrige.VariogramModel::gaussian(
    psill=30.0,
    range=45.0,
    nugget=0.2,
  ).unwrap()
  let ok1 = @pykrige.OrdinaryKriging3D::new(pts, variogram_model=Some(model), anisotropy={
    scaling_y: 2.2,
    scaling_z: 1.5,
    angle_x_deg: 0.0,
    angle_y_deg: 0.0,
    angle_z_deg: 12.0,
  }).unwrap()
  let ok2 = @pykrige.OrdinaryKriging3D::new(
    rot_pts,
    variogram_model=Some(model),
    anisotropy={
      scaling_y: 2.2,
      scaling_z: 1.5,
      angle_x_deg: 0.0,
      angle_y_deg: 0.0,
      angle_z_deg: 12.0 + theta,
    },
  ).unwrap()
  let (p1, v1) = ok1.predict_point(qx, qy, qz).unwrap()
  let (p2, v2) = ok2.predict_point(rqx, rqy, qz).unwrap()
  assert_true(@pykrige.abs_f64(p1 - p2) < 1.0e-11)
  assert_true(@pykrige.abs_f64(v1 - v2) < 1.0e-11)
}

///|
test "UniversalKriging3D reproduces exact 3D quadratic polynomial, custom drift, and external drift" {
  let base = @pykrige.synthetic_subsurface_3d()
  let quad_fn = fn(x : Double, y : Double, z : Double) -> Double {
    2.0 +
    0.3 * x -
    0.2 * y +
    0.4 * z +
    0.01 * x * x -
    0.008 * y * y +
    0.02 * z * z +
    0.005 * x * y -
    0.004 * x * z +
    0.006 * y * z
  }
  let qpts : Array[@pykrige.Point3D] = Array::makei(base.length(), fn(i) {
    let p = base[i]
    { x: p.x, y: p.y, z: p.z, value: quad_fn(p.x, p.y, p.z), }
  })
  let model = @pykrige.VariogramModel::spherical(
    psill=10.0,
    range=60.0,
    nugget=0.0,
  ).unwrap()
  let uk3q = @pykrige.UniversalKriging3D::new(
    qpts,
    drift=RegionalQuadratic,
    variogram_model=Some(model),
  ).unwrap()
  let (pq, _) = uk3q.predict_point(41.0, 62.0, 19.0).unwrap()
  assert_true(@pykrige.abs_f64(pq - quad_fn(41.0, 62.0, 19.0)) < 1.0e-9)

  // Custom 3D drift
  let cpts : Array[@pykrige.Point3D] = Array::makei(base.length(), fn(i) {
    let p = base[i]
    { x: p.x, y: p.y, z: p.z, value: 7.0 + 2.0 * @math.cos(p.z * 0.1), }
  })
  let uk3c = @pykrige.UniversalKriging3D::new_with_custom_drift(
    cpts,
    [fn(_, _, z) { @math.cos(z * 0.1) }],
    variogram_model=Some(model),
  ).unwrap()
  let (pc, _) = uk3c.predict_point(35.0, 44.0, 17.5).unwrap()
  assert_true(
    @pykrige.abs_f64(pc - (7.0 + 2.0 * @math.cos(17.5 * 0.1))) < 1.0e-10,
  )

  // 3D external drift (KED)
  let ext : Array[Double] = Array::makei(base.length(), fn(i) {
    base[i].z * base[i].z + 0.5 * base[i].x
  })
  let epts : Array[@pykrige.Point3D] = Array::makei(base.length(), fn(i) {
    { x: base[i].x, y: base[i].y, z: base[i].z, value: 1.5 + 0.8 * ext[i], }
  })
  let uk3e = @pykrige.UniversalKriging3D::new_with_external_drift(
    epts,
    [ext],
    variogram_model=Some(model),
  ).unwrap()
  let cov = 18.0 * 18.0 + 0.5 * 40.0
  let det = uk3e.predict_detail_external(40.0, 50.0, 18.0, [cov]).unwrap()
  assert_true(@pykrige.abs_f64(det.prediction - (1.5 + 0.8 * cov)) < 1.0e-10)
}

///|
test "3D CSV parser enforces physical unit invariance across M, KM, CM, FT with BOM/CRLF" {
  let pts3 = @pykrige.synthetic_subsurface_3d()
  let csv_m = @pykrige.format_points_3d_csv(pts3, coord_unit=Meters)
  let csv_km = @pykrige.format_points_3d_csv(pts3, coord_unit=Kilometers)
  let csv_ft = "\u{FEFF}" +
    @pykrige.format_points_3d_csv(pts3, coord_unit=Feet).replace_all(
      old="\n",
      new="\r\n",
    )

  let pm = @pykrige.parse_points_3d_csv(csv_m).unwrap()
  let pkm = @pykrige.parse_points_3d_csv(csv_km).unwrap()
  let pft = @pykrige.parse_points_3d_csv(csv_ft).unwrap()

  let model = @pykrige.VariogramModel::exponential(
    psill=35.0,
    range=50.0,
    nugget=0.3,
  ).unwrap()
  let o1 = @pykrige.OrdinaryKriging3D::new(pm, variogram_model=Some(model)).unwrap()
  let o2 = @pykrige.OrdinaryKriging3D::new(pkm, variogram_model=Some(model)).unwrap()
  let o3 = @pykrige.OrdinaryKriging3D::new(pft, variogram_model=Some(model)).unwrap()

  let (z1, s1) = o1.predict_point(45.0, 50.0, 22.0).unwrap()
  let (z2, s2) = o2.predict_point(45.0, 50.0, 22.0).unwrap()
  let (z3, s3) = o3.predict_point(45.0, 50.0, 22.0).unwrap()
  assert_true(@pykrige.abs_f64(z1 - z2) < 1.0e-12)
  assert_true(@pykrige.abs_f64(s1 - s2) < 1.0e-12)
  assert_true(@pykrige.abs_f64(z1 - z3) < 1.0e-11)
  assert_true(@pykrige.abs_f64(s1 - s3) < 1.0e-11)
}

///|
test "collinear 2D points fail closed under LU RegionalLinear UK2D but solve under pseudo_inv" {
  // All points lie on y = 2.0 (rank-deficient for [1, x, y] drift)
  let collin : Array[@pykrige.Point2D] = [
    { x: 0.0, y: 2.0, value: 1.0, },
    { x: 2.0, y: 2.0, value: 3.0, },
    { x: 4.0, y: 2.0, value: 5.0, },
    { x: 6.0, y: 2.0, value: 7.0, },
    { x: 8.0, y: 2.0, value: 9.0, },
  ]
  let model = @pykrige.VariogramModel::spherical(
    psill=2.0,
    range=5.0,
    nugget=0.0,
  ).unwrap()
  assert_true(
    @pykrige.UniversalKriging2D::new(
      collin,
      drift=RegionalLinear,
      variogram_model=Some(model),
      pseudo_inv=false,
    )
    is Err(SingularMatrix(_)),
  )
  let uk_pinv = @pykrige.UniversalKriging2D::new(
    collin,
    drift=RegionalLinear,
    variogram_model=Some(model),
    pseudo_inv=true,
  ).unwrap()
  let (p, _) = uk_pinv.predict_point(3.0, 2.0).unwrap()
  assert_true(@pykrige.abs_f64(p - 4.0) < 1.0e-10)
}

///|
test "fail-closed boundary checks reject insufficient points, bad k-NN, non-finite queries, and bad anisotropy" {
  let one_pt : Array[@pykrige.Point2D] = [{ x: 1.0, y: 2.0, value: 3.0, }]
  assert_true(
    @pykrige.OrdinaryKriging2D::new(one_pt) is Err(InsufficientData(_, _, _)),
  )

  let pts = @pykrige.pykrige_doc_example_2d()
  let model = @pykrige.VariogramModel::linear(slope=0.3, nugget=0.0).unwrap()
  assert_true(
    @pykrige.OrdinaryKriging2D::new(
      pts,
      variogram_model=Some(model),
      n_closest_points=Some(1),
    )
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.OrdinaryKriging2D::new(pts, variogram_model=Some(model), anisotropy={
      scaling: 0.0,
      angle_deg: 0.0,
    })
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.UniversalKriging2D::new(
      pts,
      drift=RegionalQuadratic,
      variogram_model=Some(model),
    )
    is Err(InsufficientData(_, _, _)),
  )

  let ok = @pykrige.OrdinaryKriging2D::new(pts, variogram_model=Some(model)).unwrap()
  assert_true(ok.predict_point(0.0 / 0.0, 1.0) is Err(InvalidInput(_)))
  assert_true(ok.execute_grid([], [1.0]) is Err(InvalidInput(_)))
}

///|
test "LOOCV achieves near-zero RMSE on noiseless exact polynomial fields" {
  let base = @pykrige.synthetic_linear_trend_2d()
  let pure_const : Array[@pykrige.Point2D] = Array::makei(base.length(), fn(i) {
    { x: base[i].x, y: base[i].y, value: 42.5, }
  })
  let pure_lin : Array[@pykrige.Point2D] = Array::makei(base.length(), fn(i) {
    {
      x: base[i].x,
      y: base[i].y,
      value: 10.0 + 0.5 * base[i].x - 0.3 * base[i].y,
    }
  })
  let model = @pykrige.VariogramModel::spherical(
    psill=5.0,
    range=45.0,
    nugget=0.0,
  ).unwrap()

  let ok = @pykrige.OrdinaryKriging2D::new(
    pure_const,
    variogram_model=Some(model),
  ).unwrap()
  let cv_ok = @pykrige.loocv_ok2d(ok).unwrap()
  assert_true(cv_ok.rmse < 1.0e-11)
  assert_true(cv_ok.mae < 1.0e-11)

  let uk = @pykrige.UniversalKriging2D::new(
    pure_lin,
    drift=RegionalLinear,
    variogram_model=Some(model),
  ).unwrap()
  let cv_uk = @pykrige.loocv_uk2d(uk).unwrap()
  assert_true(cv_uk.rmse < 1.0e-11)
  assert_true(cv_uk.r_squared > 0.9999999999)
}

///|
test "dataset registry returns all built-in datasets and rejects unknown names" {
  let names2 = @pykrige.available_datasets_2d()
  assert_eq(names2.length(), 4)
  for name in names2 {
    let pts = @pykrige.dataset_2d_by_name(name).unwrap()
    assert_true(pts.length() >= 5)
  }
  assert_true(
    @pykrige.dataset_2d_by_name("nonexistent") is Err(InvalidInput(_)),
  )

  let names3 = @pykrige.available_datasets_3d()
  assert_eq(names3.length(), 1)
  assert_eq(@pykrige.dataset_3d_by_name("subsurface_3d").unwrap().length(), 24)
  assert_true(@pykrige.dataset_3d_by_name("unknown_3d") is Err(InvalidInput(_)))
}
