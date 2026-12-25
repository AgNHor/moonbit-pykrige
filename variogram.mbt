///|
/// Evaluate a validated theoretical variogram model at non-negative distance `d`
/// without repeating model arity checks (hot-path helper for kriging matrix assembly).
pub fn eval_variogram_unchecked(model : VariogramModel, d : Double) -> Double {
  let dist = if d < 0.0 { -d } else { d }
  match model.kind {
    Linear => model.params[0] * dist + model.params[1]
    Power =>
      if dist == 0.0 {
        model.params[2]
      } else {
        model.params[0] * @math.pow(dist, model.params[1]) + model.params[2]
      }
    Gaussian => {
      let psill = model.params[0]
      let eff_range = model.params[1] * GAUSSIAN_RANGE_FACTOR
      let nugget = model.params[2]
      let ratio = dist / eff_range
      psill * (1.0 - @math.exp(-(ratio * ratio))) + nugget
    }
    Spherical => {
      let psill = model.params[0]
      let range = model.params[1]
      let nugget = model.params[2]
      if dist <= range {
        let r = dist / range
        psill * (1.5 * r - 0.5 * r * r * r) + nugget
      } else {
        psill + nugget
      }
    }
    Exponential => {
      let psill = model.params[0]
      let eff_range = model.params[1] * EXPONENTIAL_RANGE_FACTOR
      let nugget = model.params[2]
      psill * (1.0 - @math.exp(-dist / eff_range)) + nugget
    }
    HoleEffect => {
      let psill = model.params[0]
      let eff_range = model.params[1] * EXPONENTIAL_RANGE_FACTOR
      let nugget = model.params[2]
      let u = dist / eff_range
      psill * (1.0 - (1.0 - u) * @math.exp(-u)) + nugget
    }
  }
}

///|
/// Evaluate a theoretical variogram model at distance `d >= 0` with full fail-closed validation.
/// Formulas match `GeoStat-Framework/PyKrige` (`variogram_models.py`) identically.
pub fn eval_variogram(
  model : VariogramModel,
  d : Double,
) -> Result[Double, KrigingError] {
  match validate_variogram_model(model) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if !is_finite(d) || d < 0.0 {
    return Err(InvalidInput("Variogram distance must be finite and >= 0"))
  }
  let v = eval_variogram_unchecked(model, d)
  if !is_finite(v) {
    return Err(NumericalFailure("Non-finite variogram value"))
  }
  Ok(v)
}

///|
/// Evaluate a theoretical variogram model over an array of non-negative distances.
pub fn eval_variogram_array(
  model : VariogramModel,
  distances : Array[Double],
) -> Result[Array[Double], KrigingError] {
  match validate_variogram_model(model) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let out : Array[Double] = Array::make(distances.length(), 0.0)
  for i in 0..<distances.length() {
    let d = distances[i]
    if !is_finite(d) || d < 0.0 {
      return Err(
        InvalidInput(
          "Variogram distance must be finite and >= 0 at index " + i.to_string(),
        ),
      )
    }
    out[i] = eval_variogram_unchecked(model, d)
  }
  Ok(out)
}

///|
/// Compute analytical partial derivatives `d gamma(d) / d params` for Levenberg-Marquardt fitting.
fn variogram_jacobian_row(
  kind : VariogramModelKind,
  params : Array[Double],
  d : Double,
) -> Array[Double] {
  match kind {
    Linear => [d, 1.0]
    Power => {
      let scale = params[0]
      let exp = params[1]
      if d <= 1.0e-15 {
        [0.0, 0.0, 1.0]
      } else {
        let dp = @math.pow(d, exp)
        [dp, scale * dp * @math.ln(d), 1.0]
      }
    }
    Gaussian => {
      let psill = params[0]
      let range = params[1]
      let eff = range * GAUSSIAN_RANGE_FACTOR
      let u = d / eff
      let e = @math.exp(-(u * u))
      [1.0 - e, -2.0 * psill * e * (u * u) / range, 1.0]
    }
    Spherical => {
      let psill = params[0]
      let range = params[1]
      if d <= range {
        let r = d / range
        let r3 = r * r * r
        [1.5 * r - 0.5 * r3, psill * (-1.5 * r + 1.5 * r3) / range, 1.0]
      } else {
        [1.0, 0.0, 1.0]
      }
    }
    Exponential => {
      let psill = params[0]
      let range = params[1]
      let eff = range * EXPONENTIAL_RANGE_FACTOR
      let u = d / eff
      let e = @math.exp(-u)
      [1.0 - e, -psill * e * u / range, 1.0]
    }
    HoleEffect => {
      let psill = params[0]
      let range = params[1]
      let eff = range * EXPONENTIAL_RANGE_FACTOR
      let u = d / eff
      let e = @math.exp(-u)
      [1.0 - (1.0 - u) * e, -psill * u * (2.0 - u) * e / range, 1.0]
    }
  }
}

///|
/// Undirected 2D angle alignment check (`|cos(theta - az)| >= cos(tol)`).
fn pair_matches_direction_2d(
  dx : Double,
  dy : Double,
  dist : Double,
  cos_az : Double,
  sin_az : Double,
  cos_tol : Double,
) -> Bool {
  if dist <= 0.0 {
    return false
  }
  let dot = (dx * cos_az + dy * sin_az) / dist
  abs_f64(dot) >= cos_tol
}

///|
/// Undirected 3D direction alignment check (`|u . v| >= cos(tol)`).
fn pair_matches_direction_3d(
  dx : Double,
  dy : Double,
  dz : Double,
  dist : Double,
  ux : Double,
  uy : Double,
  uz : Double,
  cos_tol : Double,
) -> Bool {
  if dist <= 0.0 {
    return false
  }
  let dot = (dx * ux + dy * uy + dz * uz) / dist
  abs_f64(dot) >= cos_tol
}

///|
/// Aggregate pair distances and absolute value differences into an `ExperimentalVariogram`.
fn build_experimental_bins(
  pair_dists : Array[Double],
  pair_abs_dz : Array[Double],
  nlags : Int32,
  estimator : VariogramEstimator,
  max_distance : Double?,
  azimuth_deg : Double?,
  dip_deg : Double?,
  tolerance_deg : Double?,
) -> Result[ExperimentalVariogram, KrigingError] {
  if nlags < 1 {
    return Err(InvalidParameters("nlags must be >= 1"))
  }
  let n_pairs = pair_dists.length()
  if n_pairs == 0 {
    return Err(
      InsufficientData(
        1, 0, "matching sample pairs for experimental semivariogram",
      ),
    )
  }
  let mut data_max_d = 0.0
  for d in pair_dists {
    if d > data_max_d {
      data_max_d = d
    }
  }
  let dmax = match max_distance {
    Some(md) => {
      if !is_finite(md) || md <= 0.0 {
        return Err(InvalidParameters("max_distance must be finite and > 0"))
      }
      md
    }
    None => data_max_d
  }
  if dmax <= 0.0 {
    return Err(
      InvalidInput("All sample points coincide (max pairwise distance is 0)"),
    )
  }

  let bin_width = dmax / nlags.to_double()
  let sum_d : Array[Double] = Array::make(nlags, 0.0)
  let sum_sq : Array[Double] = Array::make(nlags, 0.0)
  let sum_sqrt : Array[Double] = Array::make(nlags, 0.0)
  let counts : Array[Int32] = Array::make(nlags, 0)

  for k in 0..<n_pairs {
    let d = pair_dists[k]
    if d <= 0.0 || d > dmax + 1.0e-12 * dmax {
      continue
    }
    let mut b = (d / bin_width).to_int()
    if b < 0 {
      b = 0
    }
    if b >= nlags {
      b = nlags - 1
    }
    let dz = pair_abs_dz[k]
    sum_d[b] = sum_d[b] + d
    sum_sq[b] = sum_sq[b] + dz * dz
    sum_sqrt[b] = sum_sqrt[b] + dz.sqrt()
    counts[b] = counts[b] + 1
  }

  let lags : Array[Double] = []
  let semivariance : Array[Double] = []
  let pair_counts : Array[Int32] = []
  for b in 0..<nlags {
    let cnt = counts[b]
    if cnt <= 0 {
      continue
    }
    let n_f = cnt.to_double()
    lags.push(sum_d[b] / n_f)
    let gamma = match estimator {
      Matheron => 0.5 * sum_sq[b] / n_f
      CressieHawkins => {
        let m_sqrt = sum_sqrt[b] / n_f
        let m2 = m_sqrt * m_sqrt
        let m4 = m2 * m2
        let denom = 2.0 * (0.457 + 0.494 / n_f + 0.045 / (n_f * n_f))
        m4 / denom
      }
    }
    semivariance.push(gamma)
    pair_counts.push(cnt)
  }

  if lags.is_empty() {
    return Err(
      InsufficientData(
        1, 0, "non-empty lag bins within max_distance for experimental semivariogram",
      ),
    )
  }

  Ok({
    lags,
    semivariance,
    pair_counts,
    estimator,
    max_distance: dmax,
    azimuth_deg,
    dip_deg,
    tolerance_deg,
  })
}

///|
/// Compute an omnidirectional or directional 2D experimental semivariogram.
/// Supports both classical `Matheron` and robust `CressieHawkins` estimators and 2D anisotropy.
pub fn experimental_variogram_2d(
  points : Array[Point2D],
  nlags~ : Int32 = 6,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  max_distance~ : Double? = None,
  azimuth_deg~ : Double? = None,
  tolerance_deg~ : Double = 22.5,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ExperimentalVariogram, KrigingError] {
  let clean = match
    prepare_points_2d(points, min_required=2, duplicate_policy~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  let (adj, _) = match adjust_points_2d(clean, anisotropy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let mut use_dir = false
  let mut cos_az = 1.0
  let mut sin_az = 0.0
  let mut cos_tol = 0.0
  let mut tol_opt : Double? = None
  match azimuth_deg {
    Some(az) => {
      if !is_finite(az) ||
        !is_finite(tolerance_deg) ||
        tolerance_deg <= 0.0 ||
        tolerance_deg > 90.0 {
        return Err(
          InvalidParameters(
            "Directional variogram requires finite azimuth and 0 < tolerance_deg <= 90",
          ),
        )
      }
      use_dir = true
      cos_az = @math.cos(az * DEG_TO_RAD)
      sin_az = @math.sin(az * DEG_TO_RAD)
      cos_tol = @math.cos(tolerance_deg * DEG_TO_RAD)
      tol_opt = Some(tolerance_deg)
    }
    None => ()
  }

  let n = adj.length()
  let pair_dists : Array[Double] = []
  let pair_abs_dz : Array[Double] = []
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = adj[j].x - adj[i].x
      let dy = adj[j].y - adj[i].y
      let d = (dx * dx + dy * dy).sqrt()
      if use_dir &&
        !pair_matches_direction_2d(dx, dy, d, cos_az, sin_az, cos_tol) {
        continue
      }
      pair_dists.push(d)
      pair_abs_dz.push(abs_f64(adj[j].value - adj[i].value))
    }
  }

  build_experimental_bins(
    pair_dists,
    pair_abs_dz,
    nlags,
    estimator,
    max_distance,
    azimuth_deg,
    None,
    tol_opt,
  )
}

///|
/// Compute an omnidirectional or directional 3D experimental semivariogram.
/// Supports `Matheron` and `CressieHawkins` estimators, 3D anisotropy, and optional azimuth/dip filtering.
pub fn experimental_variogram_3d(
  points : Array[Point3D],
  nlags~ : Int32 = 6,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  max_distance~ : Double? = None,
  azimuth_deg~ : Double? = None,
  dip_deg~ : Double? = None,
  tolerance_deg~ : Double = 22.5,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ExperimentalVariogram, KrigingError] {
  let clean = match
    prepare_points_3d(points, min_required=2, duplicate_policy~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  let (adj, _) = match adjust_points_3d(clean, anisotropy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let mut use_dir = false
  let mut ux = 1.0
  let mut uy = 0.0
  let mut uz = 0.0
  let mut cos_tol = 0.0
  let mut tol_opt : Double? = None
  let mut az_out : Double? = None
  let mut dip_out : Double? = None
  match (azimuth_deg, dip_deg) {
    (None, None) => ()
    (az_o, dip_o) => {
      let az = match az_o {
        Some(v) => v
        None => 0.0
      }
      let dip = match dip_o {
        Some(v) => v
        None => 0.0
      }
      if !is_finite(az) ||
        !is_finite(dip) ||
        !is_finite(tolerance_deg) ||
        tolerance_deg <= 0.0 ||
        tolerance_deg > 90.0 {
        return Err(
          InvalidParameters(
            "Directional 3D variogram requires finite azimuth/dip and 0 < tolerance_deg <= 90",
          ),
        )
      }
      use_dir = true
      let az_r = az * DEG_TO_RAD
      let dip_r = dip * DEG_TO_RAD
      let cd = @math.cos(dip_r)
      ux = cd * @math.cos(az_r)
      uy = cd * @math.sin(az_r)
      uz = @math.sin(dip_r)
      cos_tol = @math.cos(tolerance_deg * DEG_TO_RAD)
      tol_opt = Some(tolerance_deg)
      az_out = Some(az)
      dip_out = Some(dip)
    }
  }

  let n = adj.length()
  let pair_dists : Array[Double] = []
  let pair_abs_dz : Array[Double] = []
  for i in 0..<n {
    for j in (i + 1)..<n {
      let dx = adj[j].x - adj[i].x
      let dy = adj[j].y - adj[i].y
      let dz = adj[j].z - adj[i].z
      let d = (dx * dx + dy * dy + dz * dz).sqrt()
      if use_dir &&
        !pair_matches_direction_3d(dx, dy, dz, d, ux, uy, uz, cos_tol) {
        continue
      }
      pair_dists.push(d)
      pair_abs_dz.push(abs_f64(adj[j].value - adj[i].value))
    }
  }

  build_experimental_bins(
    pair_dists, pair_abs_dz, nlags, estimator, max_distance, az_out, dip_out, tol_opt,
  )
}

///|
/// Project candidate parameters into strict geostatistical domain bounds during LM optimization.
fn clamp_variogram_params(
  kind : VariogramModelKind,
  params : Array[Double],
  min_range : Double,
  max_range : Double,
) -> Array[Double] {
  let out = params.copy()
  match kind {
    Linear => {
      if out[0] < 0.0 {
        out[0] = 0.0
      }
      if out[1] < 0.0 {
        out[1] = 0.0
      }
      if out[0] == 0.0 && out[1] == 0.0 {
        out[0] = 1.0e-12
      }
    }
    Power => {
      if out[0] < 1.0e-12 {
        out[0] = 1.0e-12
      }
      if out[1] < 0.05 {
        out[1] = 0.05
      }
      if out[1] > 1.95 {
        out[1] = 1.95
      }
      if out[2] < 0.0 {
        out[2] = 0.0
      }
    }
    Gaussian | Spherical | Exponential | HoleEffect => {
      if out[0] < 1.0e-12 {
        out[0] = 1.0e-12
      }
      if out[1] < min_range {
        out[1] = min_range
      }
      if out[1] > max_range {
        out[1] = max_range
      }
      if out[2] < 0.0 {
        out[2] = 0.0
      }
    }
  }
  out
}

///|
/// Run a single damped Levenberg-Marquardt trajectory from `init_params`.
fn run_lm_start(
  kind : VariogramModelKind,
  lags : Array[Double],
  semivar : Array[Double],
  weights : Array[Double],
  init_params : Array[Double],
  min_range : Double,
  max_range : Double,
  max_iters : Int32,
) -> (Array[Double], Double, Int32, Bool) {
  let m = lags.length()
  let p = init_params.length()
  let mut cur = clamp_variogram_params(kind, init_params, min_range, max_range)
  let eval_cost = fn(par : Array[Double]) -> Double {
    let model : VariogramModel = { kind, params: par, }
    let mut s = 0.0
    for i in 0..<m {
      let pred = eval_variogram_unchecked(model, lags[i])
      let r = pred - semivar[i]
      s = s + weights[i] * r * r
    }
    s
  }
  let mut cost = eval_cost(cur)
  let mut lambda = 1.0e-2
  let mut converged = false
  let mut iters = 0

  for iter in 0..<max_iters {
    iters = iter + 1
    let jtj : Array[Double] = Array::make(p * p, 0.0)
    let jtr : Array[Double] = Array::make(p, 0.0)
    let model : VariogramModel = { kind, params: cur, }
    for i in 0..<m {
      let pred = eval_variogram_unchecked(model, lags[i])
      let res = semivar[i] - pred
      let w = weights[i]
      let jrow = variogram_jacobian_row(kind, cur, lags[i])
      for a in 0..<p {
        jtr[a] = jtr[a] + w * jrow[a] * res
        for b in 0..<p {
          jtj[a * p + b] = jtj[a * p + b] + w * jrow[a] * jrow[b]
        }
      }
    }

    let mut accepted = false
    for _ in 0..<12 {
      let lhs = jtj.copy()
      for a in 0..<p {
        let diag = lhs[a * p + a]
        let damp = if diag > 1.0e-12 { diag } else { 1.0 }
        lhs[a * p + a] = diag + lambda * damp
      }
      match solve_linear_system(lhs, jtr, p) {
        Err(_) => lambda = lambda * 10.0
        Ok(step) => {
          let cand_raw : Array[Double] = Array::makei(p, fn(k) {
            cur[k] + step[k]
          })
          let cand = clamp_variogram_params(
            kind, cand_raw, min_range, max_range,
          )
          let cand_cost = eval_cost(cand)
          if is_finite(cand_cost) && cand_cost < cost {
            let rel_imp = (cost - cand_cost) / (cost + 1.0e-15)
            cur = cand
            cost = cand_cost
            lambda = if lambda > 1.0e-9 { lambda * 0.3 } else { 1.0e-9 }
            accepted = true
            if rel_imp < 1.0e-12 {
              converged = true
            }
            break
          } else {
            lambda = lambda * 5.0
          }
        }
      }
    }
    if converged {
      break
    }
    if !accepted {
      converged = true
      break
    }
  }
  (cur, cost, iters, converged)
}

///|
/// Automatically fit any of the 6 PyKrige variogram models to an `ExperimentalVariogram`
/// using multi-start damped Levenberg-Marquardt weighted nonlinear least squares.
/// When `weight = true`, shorter lags and higher pair counts receive stronger weight
/// (combining PyKrige short-lag priority with Cressie pair-count stability).
pub fn fit_variogram(
  experimental : ExperimentalVariogram,
  kind : VariogramModelKind,
  weight~ : Bool = true,
  max_iters~ : Int32 = 80,
) -> Result[VariogramFitResult, KrigingError] {
  let m = experimental.lags.length()
  if m == 0 ||
    experimental.semivariance.length() != m ||
    experimental.pair_counts.length() != m {
    return Err(
      InvalidInput("Experimental variogram arrays are empty or mismatched"),
    )
  }
  let lags = experimental.lags
  let semivar = experimental.semivariance

  let mut max_lag = lags[0]
  let mut min_lag = lags[0]
  let mut max_gamma = semivar[0]
  let mut min_gamma = semivar[0]
  let mut mean_gamma = 0.0
  for i in 0..<m {
    if lags[i] > max_lag {
      max_lag = lags[i]
    }
    if lags[i] < min_lag {
      min_lag = lags[i]
    }
    if semivar[i] > max_gamma {
      max_gamma = semivar[i]
    }
    if semivar[i] < min_gamma {
      min_gamma = semivar[i]
    }
    mean_gamma = mean_gamma + semivar[i]
  }
  mean_gamma = mean_gamma / m.to_double()
  if max_lag <= 0.0 {
    return Err(InvalidInput("Experimental variogram lags must be > 0"))
  }

  // Compute lag fitting weights (normalized to sum to m)
  let weights : Array[Double] = Array::make(m, 1.0)
  if weight {
    let mut w_sum = 0.0
    for i in 0..<m {
      let lag_prio = (m - i).to_double() / m.to_double()
      let pair_w = experimental.pair_counts[i].to_double().sqrt()
      let wi = (0.25 + lag_prio * lag_prio) * pair_w
      weights[i] = wi
      w_sum = w_sum + wi
    }
    if w_sum > 0.0 {
      let scale = m.to_double() / w_sum
      for i in 0..<m {
        weights[i] = weights[i] * scale
      }
    }
  }

  let scale_gamma = if max_gamma > 1.0e-12 { max_gamma } else { 1.0 }
  let min_range = if min_lag * 1.0e-2 > 1.0e-9 {
    min_lag * 1.0e-2
  } else {
    1.0e-9
  }
  let max_range = max_lag * 6.0

  // Multi-start initial guesses tailored to each variogram family
  let starts : Array[Array[Double]] = match kind {
    Linear => {
      let s0 = scale_gamma / max_lag
      let n0 = if min_gamma > 0.0 { min_gamma * 0.5 } else { 0.0 }
      [[s0, 0.0], [s0 * 0.7, n0], [s0 * 1.2, 0.0]]
    }
    Power => {
      let s0 = scale_gamma / max_lag
      let n0 = if min_gamma > 0.0 { min_gamma * 0.3 } else { 0.0 }
      [
        [s0, 1.0, 0.0],
        [scale_gamma / max_lag.sqrt(), 0.5, 0.0],
        [scale_gamma / @math.pow(max_lag, 1.5), 1.5, 0.0],
        [s0 * 0.8, 1.0, n0],
      ]
    }
    Gaussian | Spherical | Exponential | HoleEffect => {
      let nug_hi = if min_gamma > 0.0 { min_gamma * 0.4 } else { 0.0 }
      let psill_hi = if scale_gamma > nug_hi {
        scale_gamma - nug_hi
      } else {
        scale_gamma * 0.8
      }
      [
        [scale_gamma, max_lag * 0.35, 0.0],
        [scale_gamma, max_lag * 0.75, 0.0],
        [scale_gamma * 1.15, max_lag * 1.25, 0.0],
        [psill_hi, max_lag * 0.6, nug_hi],
      ]
    }
  }

  let mut best_params = starts[0]
  let mut best_wsse = 1.0e300
  let mut best_iters = 0
  let mut best_conv = false

  for st in starts {
    let (par, wsse, iters, conv) = run_lm_start(
      kind, lags, semivar, weights, st, min_range, max_range, max_iters,
    )
    if wsse < best_wsse {
      best_wsse = wsse
      best_params = par
      best_iters = iters
      best_conv = conv
    }
  }

  let model : VariogramModel = { kind, params: best_params, }
  match validate_variogram_model(model) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }

  let mut sse = 0.0
  let mut sst = 0.0
  for i in 0..<m {
    let pred = eval_variogram_unchecked(model, lags[i])
    let r = semivar[i] - pred
    sse = sse + r * r
    let d_mean = semivar[i] - mean_gamma
    sst = sst + d_mean * d_mean
  }
  let rmse = (sse / m.to_double()).sqrt()
  let r_squared = if sst > 1.0e-18 {
    1.0 - sse / sst
  } else if sse <= 1.0e-18 {
    1.0
  } else {
    0.0
  }

  Ok({
    model,
    experimental,
    sse,
    weighted_sse: best_wsse,
    rmse,
    r_squared,
    iterations: best_iters,
    converged: best_conv,
  })
}

///|
/// Convenience end-to-end 2D experimental variogram + automatic parameter fit.
pub fn fit_variogram_2d(
  points : Array[Point2D],
  kind : VariogramModelKind,
  nlags~ : Int32 = 6,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  weight~ : Bool = true,
  azimuth_deg~ : Double? = None,
  tolerance_deg~ : Double = 22.5,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[VariogramFitResult, KrigingError] {
  match
    experimental_variogram_2d(
      points,
      nlags~,
      estimator~,
      anisotropy~,
      azimuth_deg~,
      tolerance_deg~,
      duplicate_policy~,
    ) {
    Err(e) => Err(e)
    Ok(exp) => fit_variogram(exp, kind, weight~)
  }
}

///|
/// Convenience end-to-end 3D experimental variogram + automatic parameter fit.
pub fn fit_variogram_3d(
  points : Array[Point3D],
  kind : VariogramModelKind,
  nlags~ : Int32 = 6,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  weight~ : Bool = true,
  azimuth_deg~ : Double? = None,
  dip_deg~ : Double? = None,
  tolerance_deg~ : Double = 22.5,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[VariogramFitResult, KrigingError] {
  match
    experimental_variogram_3d(
      points,
      nlags~,
      estimator~,
      anisotropy~,
      azimuth_deg~,
      dip_deg~,
      tolerance_deg~,
      duplicate_policy~,
    ) {
    Err(e) => Err(e)
    Ok(exp) => fit_variogram(exp, kind, weight~)
  }
}
