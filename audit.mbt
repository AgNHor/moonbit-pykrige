///|
fn finalize_loocv(
  observed : Array[Double],
  predicted : Array[Double],
  variances : Array[Double],
) -> Result[LoocvResult, KrigingError] {
  let n = observed.length()
  if n == 0 || predicted.length() != n || variances.length() != n {
    return Err(InvalidInput("LOOCV arrays must be non-empty and equal length"))
  }
  let residuals : Array[Double] = Array::make(n, 0.0)
  let mut sum_err = 0.0
  let mut sum_abs = 0.0
  let mut sum_sq = 0.0
  let mut sum_obs = 0.0
  let mut sum_std_sq = 0.0
  let mut valid_var_count = 0

  for i in 0..<n {
    if !is_finite(observed[i]) ||
      !is_finite(predicted[i]) ||
      !is_finite(variances[i]) {
      return Err(
        NumericalFailure(
          "Non-finite value encountered during LOOCV at sample " + i.to_string(),
        ),
      )
    }
    let err = predicted[i] - observed[i]
    residuals[i] = err
    sum_err = sum_err + err
    sum_abs = sum_abs + abs_f64(err)
    sum_sq = sum_sq + err * err
    sum_obs = sum_obs + observed[i]
    if variances[i] > 1.0e-15 {
      sum_std_sq = sum_std_sq + err * err / variances[i]
      valid_var_count = valid_var_count + 1
    }
  }
  let nf = n.to_double()
  let mean_obs = sum_obs / nf
  let mut sst = 0.0
  for i in 0..<n {
    let d = observed[i] - mean_obs
    sst = sst + d * d
  }
  let rmse = (sum_sq / nf).sqrt()
  let mae = sum_abs / nf
  let me = sum_err / nf
  let r_squared = if sst > 1.0e-18 {
    1.0 - sum_sq / sst
  } else if sum_sq <= 1.0e-18 {
    1.0
  } else {
    0.0
  }
  let msdr = if valid_var_count > 0 {
    sum_std_sq / valid_var_count.to_double()
  } else {
    0.0
  }

  Ok({
    count: n,
    observed,
    predicted,
    variances,
    residuals,
    rmse,
    mae,
    me,
    r_squared,
    msdr,
  })
}

///|
/// Leave-One-Out Cross-Validation (LOOCV) for a 2D Ordinary Kriging solver.
/// Fails closed if any leave-one-out sub-problem fails to solve.
pub fn loocv_ok2d(ok : OrdinaryKriging2D) -> Result[LoocvResult, KrigingError] {
  let n = ok.points.length()
  if n < 3 {
    return Err(InsufficientData(3, n, "2D Ordinary Kriging LOOCV"))
  }
  let observed : Array[Double] = Array::make(n, 0.0)
  let predicted : Array[Double] = Array::make(n, 0.0)
  let variances : Array[Double] = Array::make(n, 0.0)

  for i in 0..<n {
    let sub : Array[Point2D] = []
    for j in 0..<n {
      if j != i {
        sub.push(ok.points[j])
      }
    }
    let sub_knn = match ok.n_closest_points {
      Some(k) => Some(if k < sub.length() { k } else { sub.length() })
      None => None
    }
    let sub_ok = match
      OrdinaryKriging2D::new(
        sub,
        variogram_model=Some(ok.model),
        anisotropy=ok.anisotropy,
        exact_values=ok.exact_values,
        pseudo_inv=ok.pseudo_inv,
        pseudo_inv_eps=ok.pseudo_inv_eps,
        n_closest_points=sub_knn,
      ) {
      Err(e) => return Err(e)
      Ok(m) => m
    }
    let (p, v) = match sub_ok.predict_point(ok.points[i].x, ok.points[i].y) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    observed[i] = ok.points[i].value
    predicted[i] = p
    variances[i] = v
  }
  finalize_loocv(observed, predicted, variances)
}

///|
/// Leave-One-Out Cross-Validation (LOOCV) for a 2D Universal Kriging solver
/// (supports polynomial, custom functional, and external drift KED).
pub fn loocv_uk2d(uk : UniversalKriging2D) -> Result[LoocvResult, KrigingError] {
  let n = uk.points.length()
  let min_req = uk.drift_count + 2
  if n < min_req {
    return Err(InsufficientData(min_req, n, "2D Universal Kriging LOOCV"))
  }
  let observed : Array[Double] = Array::make(n, 0.0)
  let predicted : Array[Double] = Array::make(n, 0.0)
  let variances : Array[Double] = Array::make(n, 0.0)

  for i in 0..<n {
    let sub : Array[Point2D] = []
    for j in 0..<n {
      if j != i {
        sub.push(uk.points[j])
      }
    }
    let sub_knn = match uk.n_closest_points {
      Some(k) => Some(if k < sub.length() { k } else { sub.length() })
      None => None
    }
    let (p, v) = if uk.has_external {
      let ext_cols_n = uk.drift_count - 1
      let sub_cols : Array[Array[Double]] = Array::makei(ext_cols_n, fn(c) {
        let col : Array[Double] = []
        for j in 0..<n {
          if j != i {
            col.push(uk.sample_drift[j][c + 1])
          }
        }
        col
      })
      let target_ext : Array[Double] = Array::makei(ext_cols_n, fn(c) {
        uk.sample_drift[i][c + 1]
      })
      let sub_uk = match
        UniversalKriging2D::new_with_external_drift(
          sub,
          sub_cols,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match
        sub_uk.predict_point_external(
          uk.points[i].x,
          uk.points[i].y,
          target_ext,
        ) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    } else if uk.custom_fns.is_empty() {
      let sub_uk = match
        UniversalKriging2D::new(
          sub,
          drift=uk.drift_kind,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match sub_uk.predict_point(uk.points[i].x, uk.points[i].y) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    } else {
      let sub_uk = match
        UniversalKriging2D::new_with_custom_drift(
          sub,
          uk.custom_fns,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match sub_uk.predict_point(uk.points[i].x, uk.points[i].y) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    }
    observed[i] = uk.points[i].value
    predicted[i] = p
    variances[i] = v
  }
  finalize_loocv(observed, predicted, variances)
}

///|
/// Leave-One-Out Cross-Validation (LOOCV) for a 3D Ordinary Kriging solver.
pub fn loocv_ok3d(ok : OrdinaryKriging3D) -> Result[LoocvResult, KrigingError] {
  let n = ok.points.length()
  if n < 3 {
    return Err(InsufficientData(3, n, "3D Ordinary Kriging LOOCV"))
  }
  let observed : Array[Double] = Array::make(n, 0.0)
  let predicted : Array[Double] = Array::make(n, 0.0)
  let variances : Array[Double] = Array::make(n, 0.0)

  for i in 0..<n {
    let sub : Array[Point3D] = []
    for j in 0..<n {
      if j != i {
        sub.push(ok.points[j])
      }
    }
    let sub_knn = match ok.n_closest_points {
      Some(k) => Some(if k < sub.length() { k } else { sub.length() })
      None => None
    }
    let sub_ok = match
      OrdinaryKriging3D::new(
        sub,
        variogram_model=Some(ok.model),
        anisotropy=ok.anisotropy,
        exact_values=ok.exact_values,
        pseudo_inv=ok.pseudo_inv,
        pseudo_inv_eps=ok.pseudo_inv_eps,
        n_closest_points=sub_knn,
      ) {
      Err(e) => return Err(e)
      Ok(m) => m
    }
    let (p, v) = match
      sub_ok.predict_point(ok.points[i].x, ok.points[i].y, ok.points[i].z) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    observed[i] = ok.points[i].value
    predicted[i] = p
    variances[i] = v
  }
  finalize_loocv(observed, predicted, variances)
}

///|
/// Leave-One-Out Cross-Validation (LOOCV) for a 3D Universal Kriging solver
/// (supports polynomial, custom functional, and external drift KED).
pub fn loocv_uk3d(uk : UniversalKriging3D) -> Result[LoocvResult, KrigingError] {
  let n = uk.points.length()
  let min_req = uk.drift_count + 2
  if n < min_req {
    return Err(InsufficientData(min_req, n, "3D Universal Kriging LOOCV"))
  }
  let observed : Array[Double] = Array::make(n, 0.0)
  let predicted : Array[Double] = Array::make(n, 0.0)
  let variances : Array[Double] = Array::make(n, 0.0)

  for i in 0..<n {
    let sub : Array[Point3D] = []
    for j in 0..<n {
      if j != i {
        sub.push(uk.points[j])
      }
    }
    let sub_knn = match uk.n_closest_points {
      Some(k) => Some(if k < sub.length() { k } else { sub.length() })
      None => None
    }
    let (p, v) = if uk.has_external {
      let ext_cols_n = uk.drift_count - 1
      let sub_cols : Array[Array[Double]] = Array::makei(ext_cols_n, fn(c) {
        let col : Array[Double] = []
        for j in 0..<n {
          if j != i {
            col.push(uk.sample_drift[j][c + 1])
          }
        }
        col
      })
      let target_ext : Array[Double] = Array::makei(ext_cols_n, fn(c) {
        uk.sample_drift[i][c + 1]
      })
      let sub_uk = match
        UniversalKriging3D::new_with_external_drift(
          sub,
          sub_cols,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match
        sub_uk.predict_point_external(
          uk.points[i].x,
          uk.points[i].y,
          uk.points[i].z,
          target_ext,
        ) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    } else if uk.custom_fns.is_empty() {
      let sub_uk = match
        UniversalKriging3D::new(
          sub,
          drift=uk.drift_kind,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match
        sub_uk.predict_point(uk.points[i].x, uk.points[i].y, uk.points[i].z) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    } else {
      let sub_uk = match
        UniversalKriging3D::new_with_custom_drift(
          sub,
          uk.custom_fns,
          variogram_model=Some(uk.model),
          anisotropy=uk.anisotropy,
          exact_values=uk.exact_values,
          pseudo_inv=uk.pseudo_inv,
          pseudo_inv_eps=uk.pseudo_inv_eps,
          n_closest_points=sub_knn,
        ) {
        Err(e) => return Err(e)
        Ok(m) => m
      }
      match
        sub_uk.predict_point(uk.points[i].x, uk.points[i].y, uk.points[i].z) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
    }
    observed[i] = uk.points[i].value
    predicted[i] = p
    variances[i] = v
  }
  finalize_loocv(observed, predicted, variances)
}

///|
/// Independent mathematical integrity & cross-validation audit for `OrdinaryKriging2D`.
/// Never swallows sub-errors; fails (`certified = false`) on any violated invariant or gate.
pub fn audit_ok2d(
  ok : OrdinaryKriging2D,
  max_loocv_rmse~ : Double? = None,
  min_loocv_r_squared~ : Double? = None,
  exact_tol~ : Double = 1.0e-10,
  unbiased_tol~ : Double = 1.0e-9,
) -> Result[KrigingAuditCertificate, KrigingError] {
  let n = ok.points.length()
  if n < 3 {
    return Err(InsufficientData(3, n, "OrdinaryKriging2D audit"))
  }
  let findings : Array[String] = []
  let mut max_w_err = 0.0
  let mut max_val_err = 0.0
  let mut max_var_err = 0.0
  let mut min_var = 1.0e300
  let mut non_finite = 0

  // 1. Verify every sample node
  for i in 0..<n {
    let p = ok.points[i]
    let d = match ok.predict_detail(p.x, p.y) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    if d.variance < min_var {
      min_var = d.variance
    }
    if ok.exact_values || ok.model.nugget() == 0.0 {
      let ve = abs_f64(d.prediction - p.value)
      let se = abs_f64(d.variance)
      if ve > max_val_err {
        max_val_err = ve
      }
      if se > max_var_err {
        max_var_err = se
      }
    }
  }

  // 2. Verify interior midpoint queries between consecutive samples + centroid
  let mut cx = 0.0
  let mut cy = 0.0
  for p in ok.points {
    cx = cx + p.x
    cy = cy + p.y
  }
  cx = cx / n.to_double()
  cy = cy / n.to_double()
  let probes : Array[Query2D] = [{ x: cx, y: cy, }]
  for i in 0..<(n - 1) {
    probes.push({
      x: 0.5 * (ok.points[i].x + ok.points[i + 1].x),
      y: 0.5 * (ok.points[i].y + ok.points[i + 1].y),
    })
  }
  for q in probes {
    let d = match ok.predict_detail(q.x, q.y) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    if d.variance < min_var {
      min_var = d.variance
    }
  }

  // 3. Full Leave-One-Out Cross-Validation
  let cv = match loocv_ok2d(ok) {
    Err(e) => return Err(e)
    Ok(res) => res
  }
  for v in cv.variances {
    if v < min_var {
      min_var = v
    }
  }

  // 4. Evaluate hard mathematical invariants & optional quality gates
  if non_finite > 0 {
    findings.push(
      "Detected non-finite outputs/weights (" + non_finite.to_string() + ")",
    )
  }
  if max_w_err > unbiased_tol {
    findings.push(
      "Unbiasedness violation: max |sum(lambda) - 1| = " + max_w_err.to_string(),
    )
  }
  if (ok.exact_values || ok.model.nugget() == 0.0) && max_val_err > exact_tol {
    findings.push(
      "Exact interpolation value violation: max |z*(x_i) - z_i| = " +
      max_val_err.to_string(),
    )
  }
  if (ok.exact_values || ok.model.nugget() == 0.0) && max_var_err > exact_tol {
    findings.push(
      "Exact interpolation variance violation: max |ss(x_i)| = " +
      max_var_err.to_string(),
    )
  }
  if min_var < -exact_tol {
    findings.push(
      "Negative kriging variance detected: min(ss) = " + min_var.to_string(),
    )
  }
  match max_loocv_rmse {
    Some(lim) =>
      if cv.rmse > lim {
        findings.push(
          "LOOCV RMSE " +
          cv.rmse.to_string() +
          " exceeds threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  match min_loocv_r_squared {
    Some(lim) =>
      if cv.r_squared < lim {
        findings.push(
          "LOOCV R^2 " +
          cv.r_squared.to_string() +
          " below threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }

  let fit_r2 = match ok.fit_result {
    Some(fr) => fr.r_squared
    None => 1.0
  }

  Ok({
    certified: findings.is_empty(),
    dimension: 2,
    kriging_method: "ordinary_2d",
    variogram_model: ok.model.kind.name(),
    sample_count: n,
    exact_values: ok.exact_values,
    max_weight_sum_err: max_w_err,
    max_drift_repro_err: max_w_err,
    max_exact_value_err: max_val_err,
    max_exact_variance_err: max_var_err,
    min_variance: min_var,
    non_finite_count: non_finite,
    loocv_rmse: cv.rmse,
    loocv_mae: cv.mae,
    loocv_r_squared: cv.r_squared,
    loocv_msdr: cv.msdr,
    variogram_fit_r_squared: fit_r2,
    input_sha256_hex: sha256_points_2d_hex(ok.points),
    findings,
  })
}

///|
/// Independent mathematical integrity & cross-validation audit for `UniversalKriging2D`.
/// Additionally verifies exact drift-basis reproduction `sum(lambda_i * f_m(x_i)) == f_m(x_0)`.
pub fn audit_uk2d(
  uk : UniversalKriging2D,
  max_loocv_rmse~ : Double? = None,
  min_loocv_r_squared~ : Double? = None,
  exact_tol~ : Double = 1.0e-10,
  unbiased_tol~ : Double = 1.0e-9,
) -> Result[KrigingAuditCertificate, KrigingError] {
  let n = uk.points.length()
  let min_req = uk.drift_count + 2
  if n < min_req {
    return Err(InsufficientData(min_req, n, "UniversalKriging2D audit"))
  }
  let findings : Array[String] = []
  let mut max_w_err = 0.0
  let mut max_drift_err = 0.0
  let mut max_val_err = 0.0
  let mut max_var_err = 0.0
  let mut min_var = 1.0e300
  let mut non_finite = 0

  let check_detail = fn(
    d : PointPredictionDetail,
    target_drift : Array[Double],
    expected_val : Double?,
  ) -> Unit {
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    // Check exact reproduction of every drift basis function f_m
    for m in 0..<uk.drift_count {
      let mut repro = 0.0
      for j in 0..<n {
        repro = repro + d.weights[j] * uk.sample_drift[j][m]
      }
      let de = abs_f64(repro - target_drift[m])
      if de > max_drift_err {
        max_drift_err = de
      }
    }
    if d.variance < min_var {
      min_var = d.variance
    }
    match expected_val {
      Some(zv) =>
        if uk.exact_values || uk.model.nugget() == 0.0 {
          let ve = abs_f64(d.prediction - zv)
          let se = abs_f64(d.variance)
          if ve > max_val_err {
            max_val_err = ve
          }
          if se > max_var_err {
            max_var_err = se
          }
        }
      None => ()
    }
  }

  if uk.has_external {
    let ext_n = uk.drift_count - 1
    for i in 0..<n {
      let p = uk.points[i]
      let target_ext : Array[Double] = Array::makei(ext_n, fn(c) {
        uk.sample_drift[i][c + 1]
      })
      let d = match uk.predict_detail_external(p.x, p.y, target_ext) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      check_detail(d, uk.sample_drift[i], Some(p.value))
    }
    // Midpoint probes using linearly interpolated external covariates
    for i in 0..<(n - 1) {
      let mid_ext : Array[Double] = Array::makei(ext_n, fn(c) {
        0.5 * (uk.sample_drift[i][c + 1] + uk.sample_drift[i + 1][c + 1])
      })
      let mid_drift : Array[Double] = Array::makei(uk.drift_count, fn(m) {
        if m == 0 {
          1.0
        } else {
          mid_ext[m - 1]
        }
      })
      let d = match
        uk.predict_detail_external(
          0.5 * (uk.points[i].x + uk.points[i + 1].x),
          0.5 * (uk.points[i].y + uk.points[i + 1].y),
          mid_ext,
        ) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      check_detail(d, mid_drift, None)
    }
  } else {
    let check_point = fn(
      x : Double,
      y : Double,
      expected_val : Double?,
    ) -> Result[Unit, KrigingError] {
      let d = match uk.predict_detail(x, y) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      let target_drift = match uk.eval_drift(x, y) {
        Err(e) => return Err(e)
        Ok(v) => v
      }
      check_detail(d, target_drift, expected_val)
      Ok(())
    }

    for i in 0..<n {
      let p = uk.points[i]
      match check_point(p.x, p.y, Some(p.value)) {
        Err(e) => return Err(e)
        Ok(_) => ()
      }
    }
    let mut cx = 0.0
    let mut cy = 0.0
    for p in uk.points {
      cx = cx + p.x
      cy = cy + p.y
    }
    cx = cx / n.to_double()
    cy = cy / n.to_double()
    match check_point(cx, cy, None) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
    for i in 0..<(n - 1) {
      match
        check_point(
          0.5 * (uk.points[i].x + uk.points[i + 1].x),
          0.5 * (uk.points[i].y + uk.points[i + 1].y),
          None,
        ) {
        Err(e) => return Err(e)
        Ok(_) => ()
      }
    }
  }

  let cv = match loocv_uk2d(uk) {
    Err(e) => return Err(e)
    Ok(res) => res
  }
  for v in cv.variances {
    if v < min_var {
      min_var = v
    }
  }

  if non_finite > 0 {
    findings.push(
      "Detected non-finite outputs/weights (" + non_finite.to_string() + ")",
    )
  }
  if max_w_err > unbiased_tol {
    findings.push(
      "Unbiasedness violation: max |sum(lambda) - 1| = " + max_w_err.to_string(),
    )
  }
  if max_drift_err > unbiased_tol {
    findings.push(
      "Universal drift reproduction violation: max |sum(lambda*f_m) - f_m(x0)| = " +
      max_drift_err.to_string(),
    )
  }
  if (uk.exact_values || uk.model.nugget() == 0.0) && max_val_err > exact_tol {
    findings.push(
      "Exact interpolation value violation: max |z*(x_i) - z_i| = " +
      max_val_err.to_string(),
    )
  }
  if (uk.exact_values || uk.model.nugget() == 0.0) && max_var_err > exact_tol {
    findings.push(
      "Exact interpolation variance violation: max |ss(x_i)| = " +
      max_var_err.to_string(),
    )
  }
  if min_var < -exact_tol {
    findings.push(
      "Negative kriging variance detected: min(ss) = " + min_var.to_string(),
    )
  }
  match max_loocv_rmse {
    Some(lim) =>
      if cv.rmse > lim {
        findings.push(
          "LOOCV RMSE " +
          cv.rmse.to_string() +
          " exceeds threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  match min_loocv_r_squared {
    Some(lim) =>
      if cv.r_squared < lim {
        findings.push(
          "LOOCV R^2 " +
          cv.r_squared.to_string() +
          " below threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  let fit_r2 = match uk.fit_result {
    Some(fr) => fr.r_squared
    None => 1.0
  }

  let uk2_method = if uk.has_external {
    "universal_2d_external"
  } else if !uk.custom_fns.is_empty() {
    "universal_2d_custom"
  } else {
    "universal_2d_" + uk.drift_kind.name()
  }

  Ok({
    certified: findings.is_empty(),
    dimension: 2,
    kriging_method: uk2_method,
    variogram_model: uk.model.kind.name(),
    sample_count: n,
    exact_values: uk.exact_values,
    max_weight_sum_err: max_w_err,
    max_drift_repro_err: max_drift_err,
    max_exact_value_err: max_val_err,
    max_exact_variance_err: max_var_err,
    min_variance: min_var,
    non_finite_count: non_finite,
    loocv_rmse: cv.rmse,
    loocv_mae: cv.mae,
    loocv_r_squared: cv.r_squared,
    loocv_msdr: cv.msdr,
    variogram_fit_r_squared: fit_r2,
    input_sha256_hex: sha256_points_2d_hex(uk.points),
    findings,
  })
}

///|
/// Independent mathematical integrity & cross-validation audit for `OrdinaryKriging3D`.
pub fn audit_ok3d(
  ok : OrdinaryKriging3D,
  max_loocv_rmse~ : Double? = None,
  min_loocv_r_squared~ : Double? = None,
  exact_tol~ : Double = 1.0e-10,
  unbiased_tol~ : Double = 1.0e-9,
) -> Result[KrigingAuditCertificate, KrigingError] {
  let n = ok.points.length()
  if n < 3 {
    return Err(InsufficientData(3, n, "OrdinaryKriging3D audit"))
  }
  let findings : Array[String] = []
  let mut max_w_err = 0.0
  let mut max_val_err = 0.0
  let mut max_var_err = 0.0
  let mut min_var = 1.0e300
  let mut non_finite = 0

  for i in 0..<n {
    let p = ok.points[i]
    let d = match ok.predict_detail(p.x, p.y, p.z) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    if d.variance < min_var {
      min_var = d.variance
    }
    if ok.exact_values || ok.model.nugget() == 0.0 {
      let ve = abs_f64(d.prediction - p.value)
      let se = abs_f64(d.variance)
      if ve > max_val_err {
        max_val_err = ve
      }
      if se > max_var_err {
        max_var_err = se
      }
    }
  }

  let mut cx = 0.0
  let mut cy = 0.0
  let mut cz = 0.0
  for p in ok.points {
    cx = cx + p.x
    cy = cy + p.y
    cz = cz + p.z
  }
  cx = cx / n.to_double()
  cy = cy / n.to_double()
  cz = cz / n.to_double()
  let probes : Array[Query3D] = [{ x: cx, y: cy, z: cz, }]
  for i in 0..<(n - 1) {
    probes.push({
      x: 0.5 * (ok.points[i].x + ok.points[i + 1].x),
      y: 0.5 * (ok.points[i].y + ok.points[i + 1].y),
      z: 0.5 * (ok.points[i].z + ok.points[i + 1].z),
    })
  }
  for q in probes {
    let d = match ok.predict_detail(q.x, q.y, q.z) {
      Err(e) => return Err(e)
      Ok(res) => res
    }
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    if d.variance < min_var {
      min_var = d.variance
    }
  }

  let cv = match loocv_ok3d(ok) {
    Err(e) => return Err(e)
    Ok(res) => res
  }
  for v in cv.variances {
    if v < min_var {
      min_var = v
    }
  }

  if non_finite > 0 {
    findings.push(
      "Detected non-finite outputs/weights (" + non_finite.to_string() + ")",
    )
  }
  if max_w_err > unbiased_tol {
    findings.push(
      "Unbiasedness violation: max |sum(lambda) - 1| = " + max_w_err.to_string(),
    )
  }
  if (ok.exact_values || ok.model.nugget() == 0.0) && max_val_err > exact_tol {
    findings.push(
      "Exact interpolation value violation: max |z*(x_i) - z_i| = " +
      max_val_err.to_string(),
    )
  }
  if (ok.exact_values || ok.model.nugget() == 0.0) && max_var_err > exact_tol {
    findings.push(
      "Exact interpolation variance violation: max |ss(x_i)| = " +
      max_var_err.to_string(),
    )
  }
  if min_var < -exact_tol {
    findings.push(
      "Negative kriging variance detected: min(ss) = " + min_var.to_string(),
    )
  }
  match max_loocv_rmse {
    Some(lim) =>
      if cv.rmse > lim {
        findings.push(
          "LOOCV RMSE " +
          cv.rmse.to_string() +
          " exceeds threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  match min_loocv_r_squared {
    Some(lim) =>
      if cv.r_squared < lim {
        findings.push(
          "LOOCV R^2 " +
          cv.r_squared.to_string() +
          " below threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  let fit_r2 = match ok.fit_result {
    Some(fr) => fr.r_squared
    None => 1.0
  }

  Ok({
    certified: findings.is_empty(),
    dimension: 3,
    kriging_method: "ordinary_3d",
    variogram_model: ok.model.kind.name(),
    sample_count: n,
    exact_values: ok.exact_values,
    max_weight_sum_err: max_w_err,
    max_drift_repro_err: max_w_err,
    max_exact_value_err: max_val_err,
    max_exact_variance_err: max_var_err,
    min_variance: min_var,
    non_finite_count: non_finite,
    loocv_rmse: cv.rmse,
    loocv_mae: cv.mae,
    loocv_r_squared: cv.r_squared,
    loocv_msdr: cv.msdr,
    variogram_fit_r_squared: fit_r2,
    input_sha256_hex: sha256_points_3d_hex(ok.points),
    findings,
  })
}

///|
/// Independent mathematical integrity & cross-validation audit for `UniversalKriging3D`.
pub fn audit_uk3d(
  uk : UniversalKriging3D,
  max_loocv_rmse~ : Double? = None,
  min_loocv_r_squared~ : Double? = None,
  exact_tol~ : Double = 1.0e-10,
  unbiased_tol~ : Double = 1.0e-9,
) -> Result[KrigingAuditCertificate, KrigingError] {
  let n = uk.points.length()
  let min_req = uk.drift_count + 2
  if n < min_req {
    return Err(InsufficientData(min_req, n, "UniversalKriging3D audit"))
  }
  let findings : Array[String] = []
  let mut max_w_err = 0.0
  let mut max_drift_err = 0.0
  let mut max_val_err = 0.0
  let mut max_var_err = 0.0
  let mut min_var = 1.0e300
  let mut non_finite = 0

  let check_detail = fn(
    d : PointPredictionDetail,
    target_drift : Array[Double],
    expected_val : Double?,
  ) -> Unit {
    if !is_finite(d.prediction) || !is_finite(d.variance) {
      non_finite = non_finite + 1
    }
    let mut w_sum = 0.0
    for w in d.weights {
      if !is_finite(w) {
        non_finite = non_finite + 1
      }
      w_sum = w_sum + w
    }
    let w_err = abs_f64(w_sum - 1.0)
    if w_err > max_w_err {
      max_w_err = w_err
    }
    for m in 0..<uk.drift_count {
      let mut repro = 0.0
      for j in 0..<n {
        repro = repro + d.weights[j] * uk.sample_drift[j][m]
      }
      let de = abs_f64(repro - target_drift[m])
      if de > max_drift_err {
        max_drift_err = de
      }
    }
    if d.variance < min_var {
      min_var = d.variance
    }
    match expected_val {
      Some(zv) =>
        if uk.exact_values || uk.model.nugget() == 0.0 {
          let ve = abs_f64(d.prediction - zv)
          let se = abs_f64(d.variance)
          if ve > max_val_err {
            max_val_err = ve
          }
          if se > max_var_err {
            max_var_err = se
          }
        }
      None => ()
    }
  }

  if uk.has_external {
    let ext_n = uk.drift_count - 1
    for i in 0..<n {
      let p = uk.points[i]
      let target_ext : Array[Double] = Array::makei(ext_n, fn(c) {
        uk.sample_drift[i][c + 1]
      })
      let d = match uk.predict_detail_external(p.x, p.y, p.z, target_ext) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      check_detail(d, uk.sample_drift[i], Some(p.value))
    }
    for i in 0..<(n - 1) {
      let mid_ext : Array[Double] = Array::makei(ext_n, fn(c) {
        0.5 * (uk.sample_drift[i][c + 1] + uk.sample_drift[i + 1][c + 1])
      })
      let mid_drift : Array[Double] = Array::makei(uk.drift_count, fn(m) {
        if m == 0 {
          1.0
        } else {
          mid_ext[m - 1]
        }
      })
      let d = match
        uk.predict_detail_external(
          0.5 * (uk.points[i].x + uk.points[i + 1].x),
          0.5 * (uk.points[i].y + uk.points[i + 1].y),
          0.5 * (uk.points[i].z + uk.points[i + 1].z),
          mid_ext,
        ) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      check_detail(d, mid_drift, None)
    }
  } else {
    let check_point = fn(
      x : Double,
      y : Double,
      z : Double,
      expected_val : Double?,
    ) -> Result[Unit, KrigingError] {
      let d = match uk.predict_detail(x, y, z) {
        Err(e) => return Err(e)
        Ok(res) => res
      }
      let target_drift = match uk.eval_drift(x, y, z) {
        Err(e) => return Err(e)
        Ok(v) => v
      }
      check_detail(d, target_drift, expected_val)
      Ok(())
    }

    for i in 0..<n {
      let p = uk.points[i]
      match check_point(p.x, p.y, p.z, Some(p.value)) {
        Err(e) => return Err(e)
        Ok(_) => ()
      }
    }
    let mut cx = 0.0
    let mut cy = 0.0
    let mut cz = 0.0
    for p in uk.points {
      cx = cx + p.x
      cy = cy + p.y
      cz = cz + p.z
    }
    cx = cx / n.to_double()
    cy = cy / n.to_double()
    cz = cz / n.to_double()
    match check_point(cx, cy, cz, None) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
    for i in 0..<(n - 1) {
      match
        check_point(
          0.5 * (uk.points[i].x + uk.points[i + 1].x),
          0.5 * (uk.points[i].y + uk.points[i + 1].y),
          0.5 * (uk.points[i].z + uk.points[i + 1].z),
          None,
        ) {
        Err(e) => return Err(e)
        Ok(_) => ()
      }
    }
  }

  let cv = match loocv_uk3d(uk) {
    Err(e) => return Err(e)
    Ok(res) => res
  }
  for v in cv.variances {
    if v < min_var {
      min_var = v
    }
  }

  if non_finite > 0 {
    findings.push(
      "Detected non-finite outputs/weights (" + non_finite.to_string() + ")",
    )
  }
  if max_w_err > unbiased_tol {
    findings.push(
      "Unbiasedness violation: max |sum(lambda) - 1| = " + max_w_err.to_string(),
    )
  }
  if max_drift_err > unbiased_tol {
    findings.push(
      "3D Universal drift reproduction violation: max err = " +
      max_drift_err.to_string(),
    )
  }
  if (uk.exact_values || uk.model.nugget() == 0.0) && max_val_err > exact_tol {
    findings.push(
      "Exact interpolation value violation: max |z*(x_i) - z_i| = " +
      max_val_err.to_string(),
    )
  }
  if (uk.exact_values || uk.model.nugget() == 0.0) && max_var_err > exact_tol {
    findings.push(
      "Exact interpolation variance violation: max |ss(x_i)| = " +
      max_var_err.to_string(),
    )
  }
  if min_var < -exact_tol {
    findings.push(
      "Negative kriging variance detected: min(ss) = " + min_var.to_string(),
    )
  }
  match max_loocv_rmse {
    Some(lim) =>
      if cv.rmse > lim {
        findings.push(
          "LOOCV RMSE " +
          cv.rmse.to_string() +
          " exceeds threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  match min_loocv_r_squared {
    Some(lim) =>
      if cv.r_squared < lim {
        findings.push(
          "LOOCV R^2 " +
          cv.r_squared.to_string() +
          " below threshold " +
          lim.to_string(),
        )
      }
    None => ()
  }
  let fit_r2 = match uk.fit_result {
    Some(fr) => fr.r_squared
    None => 1.0
  }

  let uk3_method = if uk.has_external {
    "universal_3d_external"
  } else if !uk.custom_fns.is_empty() {
    "universal_3d_custom"
  } else {
    "universal_3d_" + uk.drift_kind.name()
  }

  Ok({
    certified: findings.is_empty(),
    dimension: 3,
    kriging_method: uk3_method,
    variogram_model: uk.model.kind.name(),
    sample_count: n,
    exact_values: uk.exact_values,
    max_weight_sum_err: max_w_err,
    max_drift_repro_err: max_drift_err,
    max_exact_value_err: max_val_err,
    max_exact_variance_err: max_var_err,
    min_variance: min_var,
    non_finite_count: non_finite,
    loocv_rmse: cv.rmse,
    loocv_mae: cv.mae,
    loocv_r_squared: cv.r_squared,
    loocv_msdr: cv.msdr,
    variogram_fit_r_squared: fit_r2,
    input_sha256_hex: sha256_points_3d_hex(uk.points),
    findings,
  })
}

///|
/// Snapshot regression diff helper comparing baseline vs candidate predictions and variances.
pub fn diff_kriging_results(
  baseline : KrigingResult,
  candidate : KrigingResult,
  tolerance~ : Double = 1.0e-9,
) -> Result[SnapshotDiffResult, KrigingError] {
  if !is_finite(tolerance) || tolerance < 0.0 {
    return Err(InvalidParameters("Diff tolerance must be finite and >= 0"))
  }
  let n = baseline.predictions.length()
  if n == 0 ||
    baseline.variances.length() != n ||
    candidate.predictions.length() != n ||
    candidate.variances.length() != n {
    return Err(
      InvalidInput(
        "Snapshot diff requires non-empty baseline and candidate arrays of identical length",
      ),
    )
  }
  let mut max_p = 0.0
  let mut max_v = 0.0
  let mut sum_sq_p = 0.0
  let failing : Array[Int32] = []

  for i in 0..<n {
    let bp = baseline.predictions[i]
    let cp = candidate.predictions[i]
    let bv = baseline.variances[i]
    let cv = candidate.variances[i]
    if !is_finite(bp) || !is_finite(cp) || !is_finite(bv) || !is_finite(cv) {
      failing.push(i)
      continue
    }
    let dp = abs_f64(bp - cp)
    let dv = abs_f64(bv - cv)
    if dp > max_p {
      max_p = dp
    }
    if dv > max_v {
      max_v = dv
    }
    sum_sq_p = sum_sq_p + dp * dp
    if dp > tolerance || dv > tolerance {
      failing.push(i)
    }
  }
  let rmse = (sum_sq_p / n.to_double()).sqrt()
  let passed = failing.is_empty()
  let summary = if passed {
    "PASS snapshot diff (" +
    n.to_string() +
    " points, max_pred_diff=" +
    max_p.to_string() +
    ", max_var_diff=" +
    max_v.to_string() +
    " <= " +
    tolerance.to_string() +
    ")"
  } else {
    "FAIL snapshot diff (" +
    failing.length().to_string() +
    "/" +
    n.to_string() +
    " points exceeded tolerance " +
    tolerance.to_string() +
    ", max_pred_diff=" +
    max_p.to_string() +
    ", max_var_diff=" +
    max_v.to_string() +
    ")"
  }
  Ok({
    passed,
    count: n,
    max_pred_abs_diff: max_p,
    max_var_abs_diff: max_v,
    rmse_pred_diff: rmse,
    tolerance,
    failing_indices: failing,
    summary,
  })
}

///|
/// Snapshot regression diff helper for 2D regular grids.
pub fn diff_grid_2d(
  baseline : Grid2DResult,
  candidate : Grid2DResult,
  tolerance~ : Double = 1.0e-9,
) -> Result[SnapshotDiffResult, KrigingError] {
  if baseline.nx != candidate.nx || baseline.ny != candidate.ny {
    return Err(
      InvalidInput(
        "Grid2D dimensions mismatch: baseline (" +
        baseline.nx.to_string() +
        "x" +
        baseline.ny.to_string() +
        ") vs candidate (" +
        candidate.nx.to_string() +
        "x" +
        candidate.ny.to_string() +
        ")",
      ),
    )
  }
  diff_kriging_results(
    { predictions: baseline.z, variances: baseline.ss, },
    { predictions: candidate.z, variances: candidate.ss, },
    tolerance~,
  )
}

///|
/// Snapshot regression diff helper for 3D regular volumes.
pub fn diff_grid_3d(
  baseline : Grid3DResult,
  candidate : Grid3DResult,
  tolerance~ : Double = 1.0e-9,
) -> Result[SnapshotDiffResult, KrigingError] {
  if baseline.nx != candidate.nx ||
    baseline.ny != candidate.ny ||
    baseline.nz != candidate.nz {
    return Err(InvalidInput("Grid3D dimensions mismatch"))
  }
  diff_kriging_results(
    { predictions: baseline.z, variances: baseline.ss, },
    { predictions: candidate.z, variances: candidate.ss, },
    tolerance~,
  )
}
