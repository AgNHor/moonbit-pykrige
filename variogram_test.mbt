///|
test "all 6 PyKrige variogram models match exact closed-form formulas" {
  // 1. Linear: slope * d + nugget
  let lin = @pykrige.VariogramModel::linear(slope=0.5, nugget=0.2).unwrap()
  assert_true(
    @pykrige.abs_f64(@pykrige.eval_variogram(lin, 4.0).unwrap() - 2.2) < 1.0e-14,
  )

  // 2. Power: scale * d^exp + nugget
  let pwr = @pykrige.VariogramModel::power(scale=1.2, exponent=1.5, nugget=0.1).unwrap()
  let expected_pwr = 1.2 * 8.0 + 0.1
  assert_true(
    @pykrige.abs_f64(@pykrige.eval_variogram(pwr, 4.0).unwrap() - expected_pwr) <
    1.0e-13,
  )

  // 3. Gaussian: psill * (1 - exp(-(d / (4/7 * range))^2)) + nugget
  let gau = @pykrige.VariogramModel::gaussian(psill=2.0, range=7.0, nugget=0.3).unwrap()
  // At d = 4.0, d / (4/7 * 7) = 1.0 -> 2 * (1 - exp(-1)) + 0.3
  let expected_gau = 2.0 * (1.0 - @math.exp(-1.0)) + 0.3
  assert_true(
    @pykrige.abs_f64(@pykrige.eval_variogram(gau, 4.0).unwrap() - expected_gau) <
    1.0e-14,
  )

  // 4. Spherical: piecewise cubic below range, flat sill above range
  let sph = @pykrige.VariogramModel::spherical(
    psill=4.0,
    range=10.0,
    nugget=0.5,
  ).unwrap()
  // At d = 5.0 (r = 0.5): 4 * (0.75 - 0.0625) + 0.5 = 3.25
  assert_true(
    @pykrige.abs_f64(@pykrige.eval_variogram(sph, 5.0).unwrap() - 3.25) <
    1.0e-14,
  )
  assert_true(
    @pykrige.abs_f64(@pykrige.eval_variogram(sph, 15.0).unwrap() - 4.5) <
    1.0e-14,
  )

  // 5. Exponential: psill * (1 - exp(-d / (range / 3))) + nugget
  let exp_m = @pykrige.VariogramModel::exponential(
    psill=3.0,
    range=9.0,
    nugget=0.1,
  ).unwrap()
  let expected_exp = 3.0 * (1.0 - @math.exp(-1.0)) + 0.1
  assert_true(
    @pykrige.abs_f64(
      @pykrige.eval_variogram(exp_m, 3.0).unwrap() - expected_exp,
    ) <
    1.0e-14,
  )

  // 6. Hole-effect: psill * (1 - (1 - d/(range/3)) * exp(-d/(range/3))) + nugget
  let hole = @pykrige.VariogramModel::hole_effect(
    psill=2.0,
    range=6.0,
    nugget=0.25,
  ).unwrap()
  // At d = 4.0, u = 4 / 2 = 2 -> 2 * (1 + exp(-2)) + 0.25 (overshoots sill!)
  let expected_hole = 2.0 * (1.0 + @math.exp(-2.0)) + 0.25
  assert_true(
    @pykrige.abs_f64(
      @pykrige.eval_variogram(hole, 4.0).unwrap() - expected_hole,
    ) <
    1.0e-14,
  )
}

///|
test "variogram model validation rejects invalid parameters and sill < nugget" {
  assert_true(
    @pykrige.VariogramModel::spherical(psill=-1.0, range=5.0, nugget=0.0)
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.VariogramModel::spherical(psill=1.0, range=0.0, nugget=0.0)
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.VariogramModel::power(scale=1.0, exponent=2.0, nugget=0.0)
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.VariogramModel::from_sill_range_nugget(
      Spherical,
      sill=1.0,
      range=5.0,
      nugget=2.0,
    )
    is Err(InvalidParameters(_)),
  )
  assert_true(
    @pykrige.VariogramModelKind::parse("matern_unknown")
    is Err(InvalidVariogramModel(_)),
  )
}

///|
test "Cressie-Hawkins robust estimator resists single spatial outlier compared to Matheron" {
  let clean = @pykrige.synthetic_elevation_2d()
  let contaminated = clean.copy()
  // Inject a large +250m outlier spike at one interior station
  contaminated[12] = {
    x: contaminated[12].x,
    y: contaminated[12].y,
    value: contaminated[12].value + 250.0,
  }
  let m_clean = @pykrige.experimental_variogram_2d(
    clean,
    nlags=6,
    estimator=Matheron,
  ).unwrap()
  let m_dirty = @pykrige.experimental_variogram_2d(
    contaminated,
    nlags=6,
    estimator=Matheron,
  ).unwrap()
  let c_clean = @pykrige.experimental_variogram_2d(
    clean,
    nlags=6,
    estimator=CressieHawkins,
  ).unwrap()
  let c_dirty = @pykrige.experimental_variogram_2d(
    contaminated,
    nlags=6,
    estimator=CressieHawkins,
  ).unwrap()

  let m_ratio = m_dirty.semivariance[1] / m_clean.semivariance[1]
  let c_ratio = c_dirty.semivariance[1] / c_clean.semivariance[1]
  // Matheron variance inflates dramatically more than Cressie-Hawkins robust estimate
  assert_true(m_ratio > c_ratio * 2.0)
}

///|
test "directional 2D semivariogram detects 45-degree anisotropy axis" {
  let pts = @pykrige.synthetic_anisotropic_vein_2d()
  let along = @pykrige.experimental_variogram_2d(
    pts,
    nlags=4,
    azimuth_deg=Some(45.0),
    tolerance_deg=25.0,
  ).unwrap()
  let across = @pykrige.experimental_variogram_2d(
    pts,
    nlags=4,
    azimuth_deg=Some(135.0),
    tolerance_deg=25.0,
  ).unwrap()
  // Along the 45-degree vein strike, short-range semivariance is much smaller than across it
  assert_true(along.semivariance[0] < across.semivariance[0])
}

///|
test "Levenberg-Marquardt auto-fit accurately recovers all 6 noiseless theoretical models" {
  let lags : Array[Double] = [
    1.0, 2.0, 3.5, 5.0, 7.0, 9.5, 12.0, 15.0, 18.0, 22.0,
  ]
  let counts : Array[Int32] = [20, 25, 30, 35, 40, 42, 38, 30, 22, 16]
  let truth : Array[@pykrige.VariogramModel] = [
    @pykrige.VariogramModel::linear(slope=0.35, nugget=0.4).unwrap(),
    @pykrige.VariogramModel::power(scale=0.5, exponent=1.15, nugget=0.2).unwrap(),
    @pykrige.VariogramModel::gaussian(psill=4.0, range=11.0, nugget=0.3).unwrap(),
    @pykrige.VariogramModel::spherical(psill=5.0, range=14.0, nugget=0.25).unwrap(),
    @pykrige.VariogramModel::exponential(psill=3.5, range=12.0, nugget=0.15).unwrap(),
    @pykrige.VariogramModel::hole_effect(psill=3.0, range=10.0, nugget=0.2).unwrap(),
  ]
  for m in truth {
    let gamma = @pykrige.eval_variogram_array(m, lags).unwrap()
    let exp : @pykrige.ExperimentalVariogram = {
      lags,
      semivariance: gamma,
      pair_counts: counts,
      estimator: Matheron,
      max_distance: 22.0,
      azimuth_deg: None,
      dip_deg: None,
      tolerance_deg: None,
    }
    let fit = @pykrige.fit_variogram(exp, m.kind, weight=false).unwrap()
    assert_true(fit.r_squared > 0.9999)
    assert_true(fit.rmse < 1.0e-3)
    for k in 0..<m.params.length() {
      assert_true(@pykrige.abs_f64(fit.model.params[k] - m.params[k]) < 1.0e-2)
    }
  }
}

///|
test "3D directional experimental semivariogram computes non-empty lag bins" {
  let pts = @pykrige.synthetic_subsurface_3d()
  let omni = @pykrige.experimental_variogram_3d(pts, nlags=6).unwrap()
  let horiz = @pykrige.experimental_variogram_3d(
    pts,
    nlags=4,
    azimuth_deg=Some(0.0),
    dip_deg=Some(0.0),
    tolerance_deg=30.0,
  ).unwrap()
  assert_true(omni.lags.length() >= 4)
  assert_true(horiz.lags.length() >= 2)
}
