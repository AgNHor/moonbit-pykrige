///|
test "OrdinaryKriging2D satisfies exactness, unbiasedness, and grid layout across all 6 models" {
  let pts = @pykrige.pykrige_doc_example_2d()
  let models : Array[@pykrige.VariogramModel] = [
    @pykrige.VariogramModel::linear(slope=0.25, nugget=0.0).unwrap(),
    @pykrige.VariogramModel::power(scale=0.2, exponent=1.2, nugget=0.0).unwrap(),
    @pykrige.VariogramModel::gaussian(psill=0.6, range=4.0, nugget=0.0).unwrap(),
    @pykrige.VariogramModel::spherical(psill=0.6, range=4.0, nugget=0.0).unwrap(),
    @pykrige.VariogramModel::exponential(psill=0.6, range=4.0, nugget=0.0).unwrap(),
    @pykrige.VariogramModel::hole_effect(psill=0.5, range=8.0, nugget=0.0).unwrap(),
  ]
  for m in models {
    let ok = @pykrige.OrdinaryKriging2D::new(
      pts,
      variogram_model=Some(m),
      exact_values=true,
    ).unwrap()
    for p in pts {
      let d = ok.predict_detail(p.x, p.y).unwrap()
      assert_true(@pykrige.abs_f64(d.prediction - p.value) < 1.0e-11)
      assert_true(@pykrige.abs_f64(d.variance) < 1.0e-11)
      let mut wsum = 0.0
      for w in d.weights {
        wsum = wsum + w
      }
      assert_true(@pykrige.abs_f64(wsum - 1.0) < 1.0e-11)
    }
    let grid = ok.execute_grid([0.0, 2.5, 5.0], [0.0, 2.5, 5.0]).unwrap()
    assert_eq(grid.nx, 3)
    assert_eq(grid.ny, 3)
    assert_eq(grid.z.length(), 9)
    assert_eq(grid.ss.length(), 9)
  }
}

///|
test "OrdinaryKriging2D exact_values=false smooths noisy observations when nugget > 0" {
  let pts = @pykrige.pykrige_doc_example_2d()
  let model = @pykrige.VariogramModel::spherical(
    psill=0.6,
    range=4.5,
    nugget=0.2,
  ).unwrap()
  let ok_exact = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    exact_values=true,
  ).unwrap()
  let ok_smooth = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    exact_values=false,
  ).unwrap()

  let (z_ex, ss_ex) = ok_exact.predict_point(pts[0].x, pts[0].y).unwrap()
  let (z_sm, ss_sm) = ok_smooth.predict_point(pts[0].x, pts[0].y).unwrap()
  assert_true(@pykrige.abs_f64(z_ex - pts[0].value) < 1.0e-12)
  assert_true(@pykrige.abs_f64(ss_ex) < 1.0e-12)
  // Non-exact mode filters nugget noise: prediction shifts toward neighbors and variance > 0
  assert_true(@pykrige.abs_f64(z_sm - pts[0].value) > 1.0e-3)
  assert_true(ss_sm > 0.1)
}

///|
test "OrdinaryKriging2D pseudo_inv and k-NN match global LU solver" {
  let pts = @pykrige.synthetic_elevation_2d()
  let model = @pykrige.VariogramModel::spherical(
    psill=180.0,
    range=55.0,
    nugget=1.0,
  ).unwrap()
  let ok_lu = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    pseudo_inv=false,
  ).unwrap()
  let ok_pinv = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    pseudo_inv=true,
  ).unwrap()
  let ok_knn_all = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    n_closest_points=Some(pts.length()),
  ).unwrap()
  let ok_knn_8 = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_model=Some(model),
    n_closest_points=Some(8),
  ).unwrap()

  let queries : Array[@pykrige.Query2D] = [
    { x: 25.0, y: 25.0, },
    { x: 50.0, y: 50.0, },
    { x: 75.0, y: 80.0, },
  ]
  for q in queries {
    let (p_lu, v_lu) = ok_lu.predict_point(q.x, q.y).unwrap()
    let (p_pi, v_pi) = ok_pinv.predict_point(q.x, q.y).unwrap()
    let (p_ka, v_ka) = ok_knn_all.predict_point(q.x, q.y).unwrap()
    assert_true(@pykrige.abs_f64(p_lu - p_pi) < 1.0e-10)
    assert_true(@pykrige.abs_f64(v_lu - v_pi) < 1.0e-10)
    assert_true(@pykrige.abs_f64(p_lu - p_ka) < 1.0e-12)
    assert_true(@pykrige.abs_f64(v_lu - v_ka) < 1.0e-12)

    let d8 = ok_knn_8.predict_detail(q.x, q.y).unwrap()
    let mut non_zero = 0
    let mut wsum = 0.0
    for w in d8.weights {
      wsum = wsum + w
      if @pykrige.abs_f64(w) > 1.0e-15 {
        non_zero = non_zero + 1
      }
    }
    assert_true(non_zero <= 8)
    assert_true(@pykrige.abs_f64(wsum - 1.0) < 1.0e-11)
    assert_true(d8.variance > 0.0)
  }
}

///|
test "UniversalKriging2D reproduces exact linear, quadratic, custom, and external drift fields" {
  let base_coords : Array[(Double, Double)] = [
    (0.0, 0.0),
    (3.0, 0.5),
    (6.0, 0.2),
    (0.4, 3.1),
    (3.2, 2.8),
    (5.8, 3.3),
    (0.2, 6.0),
    (2.9, 5.7),
    (6.1, 6.2),
    (1.7, 4.4),
  ]
  let model = @pykrige.VariogramModel::spherical(
    psill=2.0,
    range=8.0,
    nugget=0.0,
  ).unwrap()

  // 1. Constant drift UK2D == OK2D
  let pts_lin : Array[@pykrige.Point2D] = Array::makei(base_coords.length(), fn(
    i,
  ) {
    let (x, y) = base_coords[i]
    { x, y, value: 12.5 + 3.4 * x - 2.1 * y, }
  })
  let ok = @pykrige.OrdinaryKriging2D::new(pts_lin, variogram_model=Some(model)).unwrap()
  let uk_const = @pykrige.UniversalKriging2D::new(
    pts_lin,
    drift=Constant,
    variogram_model=Some(model),
  ).unwrap()
  let (po, vo) = ok.predict_point(2.5, 4.1).unwrap()
  let (pc, vc) = uk_const.predict_point(2.5, 4.1).unwrap()
  assert_true(@pykrige.abs_f64(po - pc) < 1.0e-12)
  assert_true(@pykrige.abs_f64(vo - vc) < 1.0e-12)

  // 2. RegionalLinear UK2D reproduces exact linear plane anywhere (even far extrapolation)
  let uk_lin = @pykrige.UniversalKriging2D::new(
    pts_lin,
    drift=RegionalLinear,
    variogram_model=Some(model),
  ).unwrap()
  let (p_ext, _) = uk_lin.predict_point(15.0, -4.0).unwrap()
  let true_ext = 12.5 + 3.4 * 15.0 - 2.1 * -4.0
  assert_true(@pykrige.abs_f64(p_ext - true_ext) < 1.0e-11)

  // 3. RegionalQuadratic UK2D reproduces exact quadratic polynomial everywhere
  let pts_quad : Array[@pykrige.Point2D] = Array::makei(base_coords.length(), fn(
    i,
  ) {
    let (x, y) = base_coords[i]
    {
      x,
      y,
      value: 5.0 - 1.2 * x + 2.3 * y + 0.4 * x * x - 0.3 * x * y + 0.5 * y * y,
    }
  })
  let uk_quad = @pykrige.UniversalKriging2D::new(
    pts_quad,
    drift=RegionalQuadratic,
    variogram_model=Some(model),
  ).unwrap()
  let (pq, _) = uk_quad.predict_point(4.2, 1.9).unwrap()
  let true_q = 5.0 -
    1.2 * 4.2 +
    2.3 * 1.9 +
    0.4 * 4.2 * 4.2 -
    0.3 * 4.2 * 1.9 +
    0.5 * 1.9 * 1.9
  assert_true(@pykrige.abs_f64(pq - true_q) < 1.0e-11)

  // 4. Custom functional drift reproduces exact sin(x) + cos(y) trend
  let pts_cus : Array[@pykrige.Point2D] = Array::makei(base_coords.length(), fn(
    i,
  ) {
    let (x, y) = base_coords[i]
    { x, y, value: 10.0 + 3.0 * @math.sin(x) - 2.0 * @math.cos(y), }
  })
  let uk_cus = @pykrige.UniversalKriging2D::new_with_custom_drift(
    pts_cus,
    [fn(x, _) { @math.sin(x) }, fn(_, y) { @math.cos(y) }],
    variogram_model=Some(model),
  ).unwrap()
  let (p_cus, _) = uk_cus.predict_point(2.2, 3.7).unwrap()
  let true_cus = 10.0 + 3.0 * @math.sin(2.2) - 2.0 * @math.cos(3.7)
  assert_true(@pykrige.abs_f64(p_cus - true_cus) < 1.0e-11)

  // 5. External drift (KED) reproduces linear covariate exactness
  let ext_col : Array[Double] = Array::makei(base_coords.length(), fn(i) {
    let (x, y) = base_coords[i]
    x * x + y
  })
  let pts_ext : Array[@pykrige.Point2D] = Array::makei(base_coords.length(), fn(
    i,
  ) {
    let (x, y) = base_coords[i]
    { x, y, value: 4.0 + 2.5 * ext_col[i], }
  })
  let uk_ext = @pykrige.UniversalKriging2D::new_with_external_drift(
    pts_ext,
    [ext_col],
    variogram_model=Some(model),
  ).unwrap()
  let target_cov = 2.0 * 2.0 + 5.0
  let det_ext = uk_ext.predict_detail_external(2.0, 5.0, [target_cov]).unwrap()
  assert_true(
    @pykrige.abs_f64(det_ext.prediction - (4.0 + 2.5 * target_cov)) < 1.0e-11,
  )
}

///|
test "UniversalKriging2D is invariant under large UTM coordinate translation (+500,000 m)" {
  let pts = @pykrige.synthetic_linear_trend_2d()
  let shifted : Array[@pykrige.Point2D] = Array::makei(pts.length(), fn(i) {
    { x: pts[i].x + 500000.0, y: pts[i].y + 4200000.0, value: pts[i].value, }
  })
  let model = @pykrige.VariogramModel::spherical(
    psill=12.0,
    range=45.0,
    nugget=0.2,
  ).unwrap()
  let uk1 = @pykrige.UniversalKriging2D::new(
    pts,
    drift=RegionalQuadratic,
    variogram_model=Some(model),
  ).unwrap()
  let uk2 = @pykrige.UniversalKriging2D::new(
    shifted,
    drift=RegionalQuadratic,
    variogram_model=Some(model),
  ).unwrap()
  let (p1, v1) = uk1.predict_point(47.0, 53.0).unwrap()
  let (p2, v2) = uk2.predict_point(500047.0, 4200053.0).unwrap()
  assert_true(@pykrige.abs_f64(p1 - p2) < 1.0e-11)
  assert_true(@pykrige.abs_f64(v1 - v2) < 1.0e-11)
}

///|
test "2D anisotropy exhibits exact rotational equivariance" {
  let pts = @pykrige.pykrige_doc_example_2d()
  let theta = 37.0
  let rad = theta * @pykrige.DEG_TO_RAD
  let c = @math.cos(rad)
  let s = @math.sin(rad)
  let rot_pts : Array[@pykrige.Point2D] = Array::makei(pts.length(), fn(i) {
    {
      x: pts[i].x * c - pts[i].y * s,
      y: pts[i].x * s + pts[i].y * c,
      value: pts[i].value,
    }
  })
  let qx = 2.4
  let qy = 2.1
  let rqx = qx * c - qy * s
  let rqy = qx * s + qy * c

  let model = @pykrige.VariogramModel::exponential(
    psill=0.8,
    range=4.0,
    nugget=0.05,
  ).unwrap()
  let ok1 = @pykrige.OrdinaryKriging2D::new(pts, variogram_model=Some(model), anisotropy={
    scaling: 2.5,
    angle_deg: 15.0,
  }).unwrap()
  let ok2 = @pykrige.OrdinaryKriging2D::new(
    rot_pts,
    variogram_model=Some(model),
    anisotropy={ scaling: 2.5, angle_deg: 15.0 + theta, },
  ).unwrap()
  let (p1, v1) = ok1.predict_point(qx, qy).unwrap()
  let (p2, v2) = ok2.predict_point(rqx, rqy).unwrap()
  assert_true(@pykrige.abs_f64(p1 - p2) < 1.0e-11)
  assert_true(@pykrige.abs_f64(v1 - v2) < 1.0e-11)
}

///|
test "OrdinaryKriging3D and UniversalKriging3D global, k-NN, anisotropy, and 3D grid" {
  let pts = @pykrige.synthetic_subsurface_3d()
  let model = @pykrige.VariogramModel::spherical(
    psill=45.0,
    range=55.0,
    nugget=0.5,
  ).unwrap()
  let aniso3d : @pykrige.Anisotropy3D = {
    scaling_y: 1.2,
    scaling_z: 2.0,
    angle_x_deg: 10.0,
    angle_y_deg: 0.0,
    angle_z_deg: 25.0,
  }

  let ok3d = @pykrige.OrdinaryKriging3D::new(
    pts,
    variogram_model=Some(model),
    anisotropy=aniso3d,
    exact_values=true,
  ).unwrap()
  let (p0, v0) = ok3d.predict_point(pts[0].x, pts[0].y, pts[0].z).unwrap()
  assert_true(@pykrige.abs_f64(p0 - pts[0].value) < 1.0e-11)
  assert_true(@pykrige.abs_f64(v0) < 1.0e-11)

  let ok3d_knn = @pykrige.OrdinaryKriging3D::new(
    pts,
    variogram_model=Some(model),
    anisotropy=aniso3d,
    n_closest_points=Some(10),
  ).unwrap()
  let d_knn = ok3d_knn.predict_detail(50.0, 50.0, 25.0).unwrap()
  let mut wsum = 0.0
  for w in d_knn.weights {
    wsum = wsum + w
  }
  assert_true(@pykrige.abs_f64(wsum - 1.0) < 1.0e-11)
  assert_true(d_knn.variance > 0.0)

  // 3D grid execution shape (nz * ny * nx)
  let grid3 = ok3d
    .execute_grid([20.0, 50.0, 80.0], [20.0, 60.0], [10.0, 35.0])
    .unwrap()
  assert_eq(grid3.nx, 3)
  assert_eq(grid3.ny, 2)
  assert_eq(grid3.nz, 2)
  assert_eq(grid3.z.length(), 12)

  // UniversalKriging3D reproduces exact 3D affine function
  let lin3d : Array[@pykrige.Point3D] = Array::makei(pts.length(), fn(i) {
    let p = pts[i]
    { x: p.x, y: p.y, z: p.z, value: 3.0 + 0.5 * p.x - 0.25 * p.y + 1.2 * p.z, }
  })
  let uk3d = @pykrige.UniversalKriging3D::new(
    lin3d,
    drift=RegionalLinear,
    variogram_model=Some(model),
  ).unwrap()
  let (pu3, _) = uk3d.predict_point(40.0, 35.0, 22.0).unwrap()
  let true_u3 = 3.0 + 0.5 * 40.0 - 0.25 * 35.0 + 1.2 * 22.0
  assert_true(@pykrige.abs_f64(pu3 - true_u3) < 1.0e-11)
}
