///|
/// Opaque internal pre-factored solver backend (either pivoted LU or Jacobi Moore-Penrose pseudo-inverse).
pub enum GlobalSolver {
  Lu(LuFactor)
  Pinv(SymmetricPseudoInv)
}

///|
fn build_global_solver(
  mat : Array[Double],
  dim : Int32,
  pseudo_inv : Bool,
  pseudo_inv_eps : Double,
) -> Result[GlobalSolver, KrigingError] {
  if pseudo_inv {
    match symmetric_jacobi_pinv(mat, dim, rcond=pseudo_inv_eps) {
      Err(e) => Err(e)
      Ok(p) => Ok(Pinv(p))
    }
  } else {
    match lu_factorize(mat, dim) {
      Err(e) => Err(e)
      Ok(f) => Ok(Lu(f))
    }
  }
}

///|
fn solve_with_global(
  solver : GlobalSolver,
  rhs : Array[Double],
) -> Result[Array[Double], KrigingError] {
  match solver {
    Lu(f) => lu_solve(f, rhs)
    Pinv(p) => pinv_solve(p, rhs)
  }
}

///|
fn solve_local_system(
  mat : Array[Double],
  rhs : Array[Double],
  dim : Int32,
  pseudo_inv : Bool,
  pseudo_inv_eps : Double,
) -> Result[Array[Double], KrigingError] {
  if pseudo_inv {
    match symmetric_jacobi_pinv(mat, dim, rcond=pseudo_inv_eps) {
      Err(e) => Err(e)
      Ok(p) => pinv_solve(p, rhs)
    }
  } else {
    solve_linear_system(mat, rhs, dim)
  }
}

///|
/// 2D Ordinary Kriging solver (matching `GeoStat-Framework/PyKrige` `OrdinaryKriging`).
/// Supports all 6 variogram models (auto-fitted or explicit), 2D geometric anisotropy,
/// global pre-factored LU / Jacobi Moore-Penrose pseudo-inverse, moving-neighborhood k-NN,
/// and exact (`exact_values=true`) vs nugget-filtered (`exact_values=false`) prediction.
pub struct OrdinaryKriging2D {
  points : Array[Point2D]
  adjusted : Array[Point2D]
  transform : AnisotropyTransform2D
  anisotropy : Anisotropy2D
  model : VariogramModel
  fit_result : VariogramFitResult?
  exact_values : Bool
  pseudo_inv : Bool
  pseudo_inv_eps : Double
  n_closest_points : Int32?
  solver : GlobalSolver?
}

///|
/// Return the fitted or explicit variogram model used by this solver.
pub fn OrdinaryKriging2D::model(self : OrdinaryKriging2D) -> VariogramModel {
  self.model
}

///|
/// Return the automatic variogram fit diagnostics, if the variogram was auto-fitted.
pub fn OrdinaryKriging2D::fit_result(
  self : OrdinaryKriging2D,
) -> VariogramFitResult? {
  self.fit_result
}

///|
/// Return the number of deduplicated sample observations.
pub fn OrdinaryKriging2D::sample_count(self : OrdinaryKriging2D) -> Int32 {
  self.points.length()
}

///|
/// Return a copy of the validated sample observations.
pub fn OrdinaryKriging2D::points(self : OrdinaryKriging2D) -> Array[Point2D] {
  self.points.copy()
}

///|
/// Construct and factorize a 2D Ordinary Kriging model.
/// If `variogram_model` is `None`, automatically fits `variogram_kind` via weighted Levenberg-Marquardt.
pub fn OrdinaryKriging2D::new(
  points : Array[Point2D],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[OrdinaryKriging2D, KrigingError] {
  let clean = match
    prepare_points_2d(points, min_required=2, duplicate_policy~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  let (adjusted, transform) = match adjust_points_2d(clean, anisotropy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let n = adjusted.length()
  match n_closest_points {
    Some(k) =>
      if k < 2 {
        return Err(
          InvalidParameters(
            "n_closest_points must be >= 2 for Ordinary Kriging",
          ),
        )
      }
    None => ()
  }
  let (model, fit_result) = match variogram_model {
    Some(m) =>
      match validate_variogram_model(m) {
        Err(e) => return Err(e)
        Ok(_) => (m, None)
      }
    None =>
      match
        fit_variogram_2d(
          clean,
          variogram_kind,
          nlags~,
          estimator~,
          anisotropy~,
          weight~,
          duplicate_policy~,
        ) {
        Err(e) => return Err(e)
        Ok(fr) => (fr.model, Some(fr))
      }
  }

  let use_knn = match n_closest_points {
    Some(k) => k < n
    None => false
  }
  let solver : GlobalSolver? = if use_knn {
    None
  } else {
    let dim = n + 1
    let mat : Array[Double] = Array::make(dim * dim, 0.0)
    for i in 0..<n {
      let xi = adjusted[i].x
      let yi = adjusted[i].y
      mat[i * dim + n] = 1.0
      mat[n * dim + i] = 1.0
      for j in (i + 1)..<n {
        let dx = xi - adjusted[j].x
        let dy = yi - adjusted[j].y
        let d = (dx * dx + dy * dy).sqrt()
        let v = -eval_variogram_unchecked(model, d)
        mat[i * dim + j] = v
        mat[j * dim + i] = v
      }
    }
    match build_global_solver(mat, dim, pseudo_inv, pseudo_inv_eps) {
      Err(e) => return Err(e)
      Ok(s) => Some(s)
    }
  }

  Ok({
    points: clean,
    adjusted,
    transform,
    anisotropy,
    model,
    fit_result,
    exact_values,
    pseudo_inv,
    pseudo_inv_eps,
    n_closest_points,
    solver,
  })
}

///|
/// Predict value, kriging variance, full weight vector, and Lagrange multiplier at `(x, y)`.
pub fn OrdinaryKriging2D::predict_detail(
  self : OrdinaryKriging2D,
  x : Double,
  y : Double,
) -> Result[PointPredictionDetail, KrigingError] {
  if !is_finite(x) || !is_finite(y) {
    return Err(InvalidInput("Query coordinate (x, y) must be finite"))
  }
  let (qx, qy) = self.transform.apply(x, y)
  let n = self.adjusted.length()

  match self.solver {
    Some(global_solver) => {
      let dim = n + 1
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for i in 0..<n {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        let d = (dx * dx + dy * dy).sqrt()
        if self.exact_values && d <= KRIGING_EPS {
          rhs[i] = 0.0
        } else {
          rhs[i] = -eval_variogram_unchecked(self.model, d)
        }
      }
      rhs[n] = 1.0
      let sol = match solve_with_global(global_solver, rhs) {
        Err(e) => return Err(e)
        Ok(s) => s
      }
      let weights : Array[Double] = Array::makei(n, fn(i) { sol[i] })
      let mut pred = 0.0
      let mut ss = 0.0
      for i in 0..<n {
        pred = pred + sol[i] * self.adjusted[i].value
        ss = ss - sol[i] * rhs[i]
      }
      ss = ss - sol[n] * rhs[n]
      Ok({
        prediction: pred,
        variance: ss,
        weights,
        lagrange_multipliers: [sol[n]],
      })
    }
    None => {
      let k = match self.n_closest_points {
        Some(v) => if v < n { v } else { n }
        None => n
      }
      let dists_sq : Array[Double] = Array::makei(n, fn(i) {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        dx * dx + dy * dy
      })
      let nbrs = select_k_nearest(dists_sq, k)
      let dim = k + 1
      let mat : Array[Double] = Array::make(dim * dim, 0.0)
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for a in 0..<k {
        let ia = nbrs[a]
        let xa = self.adjusted[ia].x
        let ya = self.adjusted[ia].y
        mat[a * dim + k] = 1.0
        mat[k * dim + a] = 1.0
        for b in (a + 1)..<k {
          let ib = nbrs[b]
          let dx = xa - self.adjusted[ib].x
          let dy = ya - self.adjusted[ib].y
          let d = (dx * dx + dy * dy).sqrt()
          let v = -eval_variogram_unchecked(self.model, d)
          mat[a * dim + b] = v
          mat[b * dim + a] = v
        }
        let dq = dists_sq[ia].sqrt()
        if self.exact_values && dq <= KRIGING_EPS {
          rhs[a] = 0.0
        } else {
          rhs[a] = -eval_variogram_unchecked(self.model, dq)
        }
      }
      rhs[k] = 1.0
      let sol = match
        solve_local_system(mat, rhs, dim, self.pseudo_inv, self.pseudo_inv_eps) {
        Err(e) => return Err(e)
        Ok(s) => s
      }
      let weights : Array[Double] = Array::make(n, 0.0)
      let mut pred = 0.0
      let mut ss = 0.0
      for a in 0..<k {
        let ia = nbrs[a]
        weights[ia] = sol[a]
        pred = pred + sol[a] * self.adjusted[ia].value
        ss = ss - sol[a] * rhs[a]
      }
      ss = ss - sol[k] * rhs[k]
      Ok({
        prediction: pred,
        variance: ss,
        weights,
        lagrange_multipliers: [sol[k]],
      })
    }
  }
}

///|
/// Predict `(z_star, kriging_variance)` at a single 2D coordinate `(x, y)`.
pub fn OrdinaryKriging2D::predict_point(
  self : OrdinaryKriging2D,
  x : Double,
  y : Double,
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail(x, y) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 2D query points.
pub fn OrdinaryKriging2D::predict_points(
  self : OrdinaryKriging2D,
  queries : Array[Query2D],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  let preds : Array[Double] = Array::make(m, 0.0)
  let vars : Array[Double] = Array::make(m, 0.0)
  for i in 0..<m {
    match self.predict_detail(queries[i].x, queries[i].y) {
      Err(e) => return Err(e)
      Ok(d) => {
        preds[i] = d.prediction
        vars[i] = d.variance
      }
    }
  }
  Ok({ predictions: preds, variances: vars, })
}

///|
/// Evaluate 2D Ordinary Kriging over a regular `ny x nx` grid (row-major `iy * nx + ix`).
pub fn OrdinaryKriging2D::execute_grid(
  self : OrdinaryKriging2D,
  xs : Array[Double],
  ys : Array[Double],
) -> Result[Grid2DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  if nx == 0 || ny == 0 {
    return Err(InvalidInput("Grid axes xs and ys must be non-empty"))
  }
  let total = nx * ny
  let z : Array[Double] = Array::make(total, 0.0)
  let ss : Array[Double] = Array::make(total, 0.0)
  for iy in 0..<ny {
    for ix in 0..<nx {
      match self.predict_detail(xs[ix], ys[iy]) {
        Err(e) => return Err(e)
        Ok(d) => {
          let idx = iy * nx + ix
          z[idx] = d.prediction
          ss[idx] = d.variance
        }
      }
    }
  }
  Ok({ xs: xs.copy(), ys: ys.copy(), nx, ny, z, ss, })
}

///|
/// Opaque 2D polynomial drift coordinate normalizer (affine-invariant basis conditioning).
pub struct DriftNorm2D {
  mx : Double
  my : Double
  sx : Double
  sy : Double
}

///|
fn compute_drift_norm_2d(points : Array[Point2D]) -> DriftNorm2D {
  let n = points.length().to_double()
  let mut sx = 0.0
  let mut sy = 0.0
  for p in points {
    sx = sx + p.x
    sy = sy + p.y
  }
  let mx = sx / n
  let my = sy / n
  let mut rx = 0.0
  let mut ry = 0.0
  for p in points {
    let dx = abs_f64(p.x - mx)
    let dy = abs_f64(p.y - my)
    if dx > rx {
      rx = dx
    }
    if dy > ry {
      ry = dy
    }
  }
  {
    mx,
    my,
    sx: if rx > 1.0e-12 {
      rx
    } else {
      1.0
    },
    sy: if ry > 1.0e-12 {
      ry
    } else {
      1.0
    },
  }
}

///|
fn eval_poly_drift_2d(
  kind : DriftKind,
  norm : DriftNorm2D,
  x : Double,
  y : Double,
) -> Array[Double] {
  match kind {
    Constant => [1.0]
    RegionalLinear => {
      let u = (x - norm.mx) / norm.sx
      let v = (y - norm.my) / norm.sy
      [1.0, u, v]
    }
    RegionalQuadratic => {
      let u = (x - norm.mx) / norm.sx
      let v = (y - norm.my) / norm.sy
      [1.0, u, v, u * u, u * v, v * v]
    }
  }
}

///|
/// Number of drift terms (including constant term `1`) for 2D `DriftKind`.
pub fn drift_term_count_2d(kind : DriftKind) -> Int32 {
  match kind {
    Constant => 1
    RegionalLinear => 3
    RegionalQuadratic => 6
  }
}

///|
/// 2D Universal Kriging solver supporting constant, regional linear, regional quadratic,
/// custom functional drift `(Double, Double) -> Double`, and external drift (KED).
pub struct UniversalKriging2D {
  points : Array[Point2D]
  adjusted : Array[Point2D]
  transform : AnisotropyTransform2D
  anisotropy : Anisotropy2D
  model : VariogramModel
  fit_result : VariogramFitResult?
  drift_kind : DriftKind
  exact_values : Bool
  pseudo_inv : Bool
  pseudo_inv_eps : Double
  n_closest_points : Int32?
  drift_count : Int32
  drift_norm : DriftNorm2D
  custom_fns : Array[(Double, Double) -> Double]
  sample_drift : Array[Array[Double]]
  has_external : Bool
  solver : GlobalSolver?
}

///|
/// Return the fitted or explicit variogram model used by this 2D Universal Kriging solver.
pub fn UniversalKriging2D::model(self : UniversalKriging2D) -> VariogramModel {
  self.model
}

///|
/// Return the automatic variogram fit diagnostics, if auto-fitted.
pub fn UniversalKriging2D::fit_result(
  self : UniversalKriging2D,
) -> VariogramFitResult? {
  self.fit_result
}

///|
/// Return the number of sample observations.
pub fn UniversalKriging2D::sample_count(self : UniversalKriging2D) -> Int32 {
  self.points.length()
}

///|
/// Return the total number of drift basis terms (including the constant unbiasedness term).
pub fn UniversalKriging2D::drift_term_count(self : UniversalKriging2D) -> Int32 {
  self.drift_count
}

///|
/// Return a copy of the validated sample observations.
pub fn UniversalKriging2D::points(self : UniversalKriging2D) -> Array[Point2D] {
  self.points.copy()
}

///|
fn build_uk2d_core(
  points : Array[Point2D],
  variogram_kind : VariogramModelKind,
  variogram_model : VariogramModel?,
  nlags : Int32,
  weight : Bool,
  estimator : VariogramEstimator,
  anisotropy : Anisotropy2D,
  drift_kind : DriftKind,
  custom_fns : Array[(Double, Double) -> Double],
  external_cols : Array[Array[Double]]?,
  exact_values : Bool,
  pseudo_inv : Bool,
  pseudo_inv_eps : Double,
  n_closest_points : Int32?,
  duplicate_policy : DuplicatePolicy,
) -> Result[UniversalKriging2D, KrigingError] {
  let (base_terms, has_external) = match external_cols {
    Some(cols) => (1 + cols.length(), true)
    None =>
      if custom_fns.is_empty() {
        (drift_term_count_2d(drift_kind), false)
      } else {
        (1 + custom_fns.length(), false)
      }
  }
  let min_req = if base_terms + 1 > 2 { base_terms + 1 } else { 2 }
  let clean = match
    prepare_points_2d(points, min_required=min_req, duplicate_policy~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  match external_cols {
    Some(cols) =>
      if clean.length() != points.length() {
        return Err(
          InvalidInput(
            "External drift columns require duplicate-free sample arrays",
          ),
        )
      } else {
        for c in cols {
          if c.length() != clean.length() {
            return Err(
              InvalidInput(
                "External drift column length must match sample count",
              ),
            )
          }
          for v in c {
            if !is_finite(v) {
              return Err(InvalidInput("External drift values must be finite"))
            }
          }
        }
      }
    None => ()
  }
  let (adjusted, transform) = match adjust_points_2d(clean, anisotropy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let n = adjusted.length()
  match n_closest_points {
    Some(k) =>
      if k < base_terms {
        return Err(
          InvalidParameters(
            "n_closest_points (" +
            k.to_string() +
            ") must be >= drift term count (" +
            base_terms.to_string() +
            ")",
          ),
        )
      }
    None => ()
  }
  let (model, fit_result) = match variogram_model {
    Some(m) =>
      match validate_variogram_model(m) {
        Err(e) => return Err(e)
        Ok(_) => (m, None)
      }
    None =>
      match
        fit_variogram_2d(
          clean,
          variogram_kind,
          nlags~,
          estimator~,
          anisotropy~,
          weight~,
          duplicate_policy~,
        ) {
        Err(e) => return Err(e)
        Ok(fr) => (fr.model, Some(fr))
      }
  }

  let norm = compute_drift_norm_2d(clean)
  let sample_drift : Array[Array[Double]] = Array::makei(n, fn(i) {
    match external_cols {
      Some(cols) => {
        let row : Array[Double] = Array::make(base_terms, 1.0)
        for c_idx in 0..<cols.length() {
          row[c_idx + 1] = cols[c_idx][i]
        }
        row
      }
      None =>
        if custom_fns.is_empty() {
          eval_poly_drift_2d(drift_kind, norm, clean[i].x, clean[i].y)
        } else {
          let row : Array[Double] = Array::make(base_terms, 1.0)
          for f_idx in 0..<custom_fns.length() {
            row[f_idx + 1] = custom_fns[f_idx](clean[i].x, clean[i].y)
          }
          row
        }
    }
  })
  for i in 0..<n {
    for v in sample_drift[i] {
      if !is_finite(v) {
        return Err(
          NumericalFailure(
            "Non-finite drift evaluation at 2D sample index " + i.to_string(),
          ),
        )
      }
    }
  }

  let use_knn = match n_closest_points {
    Some(k) => k < n
    None => false
  }
  let solver : GlobalSolver? = if use_knn {
    None
  } else {
    let dim = n + base_terms
    let mat : Array[Double] = Array::make(dim * dim, 0.0)
    for i in 0..<n {
      let xi = adjusted[i].x
      let yi = adjusted[i].y
      for j in (i + 1)..<n {
        let dx = xi - adjusted[j].x
        let dy = yi - adjusted[j].y
        let d = (dx * dx + dy * dy).sqrt()
        let v = -eval_variogram_unchecked(model, d)
        mat[i * dim + j] = v
        mat[j * dim + i] = v
      }
      for m in 0..<base_terms {
        let fv = sample_drift[i][m]
        mat[i * dim + (n + m)] = fv
        mat[(n + m) * dim + i] = fv
      }
    }
    match build_global_solver(mat, dim, pseudo_inv, pseudo_inv_eps) {
      Err(e) => return Err(e)
      Ok(s) => Some(s)
    }
  }

  Ok({
    points: clean,
    adjusted,
    transform,
    anisotropy,
    model,
    fit_result,
    drift_kind,
    exact_values,
    pseudo_inv,
    pseudo_inv_eps,
    n_closest_points,
    drift_count: base_terms,
    drift_norm: norm,
    custom_fns,
    sample_drift,
    has_external,
    solver,
  })
}

///|
/// Construct a 2D Universal Kriging solver with built-in polynomial drift
/// (`Constant`, `RegionalLinear`, or `RegionalQuadratic`).
pub fn UniversalKriging2D::new(
  points : Array[Point2D],
  drift~ : DriftKind = RegionalLinear,
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[UniversalKriging2D, KrigingError] {
  build_uk2d_core(
    points,
    variogram_kind,
    variogram_model,
    nlags,
    weight,
    estimator,
    anisotropy,
    drift,
    [],
    None,
    exact_values,
    pseudo_inv,
    pseudo_inv_eps,
    n_closest_points,
    duplicate_policy,
  )
}

///|
/// Construct a 2D Universal Kriging solver with custom functional drift basis functions
/// `drift_fns` (the constant unbiasedness term `1` is automatically prepended).
pub fn UniversalKriging2D::new_with_custom_drift(
  points : Array[Point2D],
  drift_fns : Array[(Double, Double) -> Double],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[UniversalKriging2D, KrigingError] {
  if drift_fns.is_empty() {
    return Err(
      InvalidParameters(
        "new_with_custom_drift requires at least one drift function",
      ),
    )
  }
  build_uk2d_core(
    points,
    variogram_kind,
    variogram_model,
    nlags,
    weight,
    estimator,
    anisotropy,
    Constant,
    drift_fns,
    None,
    exact_values,
    pseudo_inv,
    pseudo_inv_eps,
    n_closest_points,
    duplicate_policy,
  )
}

///|
/// Construct a 2D Kriging with External Drift (KED) solver using explicit covariate columns
/// aligned with `points`.
pub fn UniversalKriging2D::new_with_external_drift(
  points : Array[Point2D],
  external_drift_columns : Array[Array[Double]],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy2D = Anisotropy2D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
) -> Result[UniversalKriging2D, KrigingError] {
  if external_drift_columns.is_empty() {
    return Err(
      InvalidParameters(
        "new_with_external_drift requires at least one external drift column",
      ),
    )
  }
  build_uk2d_core(
    points,
    variogram_kind,
    variogram_model,
    nlags,
    weight,
    estimator,
    anisotropy,
    Constant,
    [],
    Some(external_drift_columns),
    exact_values,
    pseudo_inv,
    pseudo_inv_eps,
    n_closest_points,
    Reject,
  )
}

///|
fn UniversalKriging2D::solve_with_drift_vec(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
  drift_vec : Array[Double],
) -> Result[PointPredictionDetail, KrigingError] {
  if !is_finite(x) || !is_finite(y) {
    return Err(InvalidInput("Query coordinate (x, y) must be finite"))
  }
  let m = self.drift_count
  if drift_vec.length() != m {
    return Err(InvalidInput("Target drift vector length mismatch"))
  }
  for v in drift_vec {
    if !is_finite(v) {
      return Err(InvalidInput("Target drift values must be finite"))
    }
  }
  let (qx, qy) = self.transform.apply(x, y)
  let n = self.adjusted.length()

  match self.solver {
    Some(global_solver) => {
      let dim = n + m
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for i in 0..<n {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        let d = (dx * dx + dy * dy).sqrt()
        if self.exact_values && d <= KRIGING_EPS {
          rhs[i] = 0.0
        } else {
          rhs[i] = -eval_variogram_unchecked(self.model, d)
        }
      }
      for j in 0..<m {
        rhs[n + j] = drift_vec[j]
      }
      let sol = match solve_with_global(global_solver, rhs) {
        Err(e) => return Err(e)
        Ok(s) => s
      }
      let weights : Array[Double] = Array::makei(n, fn(i) { sol[i] })
      let mults : Array[Double] = Array::makei(m, fn(j) { sol[n + j] })
      let mut pred = 0.0
      let mut ss = 0.0
      for i in 0..<n {
        pred = pred + sol[i] * self.adjusted[i].value
        ss = ss - sol[i] * rhs[i]
      }
      for j in 0..<m {
        ss = ss - sol[n + j] * rhs[n + j]
      }
      Ok({
        prediction: pred,
        variance: ss,
        weights,
        lagrange_multipliers: mults,
      })
    }
    None => {
      let k = match self.n_closest_points {
        Some(v) => if v < n { v } else { n }
        None => n
      }
      let dists_sq : Array[Double] = Array::makei(n, fn(i) {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        dx * dx + dy * dy
      })
      let nbrs = select_k_nearest(dists_sq, k)
      let dim = k + m
      let mat : Array[Double] = Array::make(dim * dim, 0.0)
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for a in 0..<k {
        let ia = nbrs[a]
        let xa = self.adjusted[ia].x
        let ya = self.adjusted[ia].y
        for b in (a + 1)..<k {
          let ib = nbrs[b]
          let dx = xa - self.adjusted[ib].x
          let dy = ya - self.adjusted[ib].y
          let d = (dx * dx + dy * dy).sqrt()
          let v = -eval_variogram_unchecked(self.model, d)
          mat[a * dim + b] = v
          mat[b * dim + a] = v
        }
        for j in 0..<m {
          let fv = self.sample_drift[ia][j]
          mat[a * dim + (k + j)] = fv
          mat[(k + j) * dim + a] = fv
        }
        let dq = dists_sq[ia].sqrt()
        if self.exact_values && dq <= KRIGING_EPS {
          rhs[a] = 0.0
        } else {
          rhs[a] = -eval_variogram_unchecked(self.model, dq)
        }
      }
      for j in 0..<m {
        rhs[k + j] = drift_vec[j]
      }
      let sol = match
        solve_local_system(mat, rhs, dim, self.pseudo_inv, self.pseudo_inv_eps) {
        Err(e) => return Err(e)
        Ok(s) => s
      }
      let weights : Array[Double] = Array::make(n, 0.0)
      let mults : Array[Double] = Array::makei(m, fn(j) { sol[k + j] })
      let mut pred = 0.0
      let mut ss = 0.0
      for a in 0..<k {
        let ia = nbrs[a]
        weights[ia] = sol[a]
        pred = pred + sol[a] * self.adjusted[ia].value
        ss = ss - sol[a] * rhs[a]
      }
      for j in 0..<m {
        ss = ss - sol[k + j] * rhs[k + j]
      }
      Ok({
        prediction: pred,
        variance: ss,
        weights,
        lagrange_multipliers: mults,
      })
    }
  }
}

///|
/// Evaluate the drift basis vector `[f_0(x, y), ..., f_{m-1}(x, y)]` for polynomial or custom drift.
pub fn UniversalKriging2D::eval_drift(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
) -> Result[Array[Double], KrigingError] {
  if self.has_external {
    return Err(
      InvalidInput(
        "External drift model requires predict_point_external / predict_detail_external",
      ),
    )
  }
  if self.custom_fns.is_empty() {
    Ok(eval_poly_drift_2d(self.drift_kind, self.drift_norm, x, y))
  } else {
    let out : Array[Double] = Array::make(self.drift_count, 1.0)
    for i in 0..<self.custom_fns.length() {
      out[i + 1] = self.custom_fns[i](x, y)
    }
    Ok(out)
  }
}

///|
/// Predict value, kriging variance, weights, and Lagrange multipliers at `(x, y)` (polynomial or custom drift).
pub fn UniversalKriging2D::predict_detail(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
) -> Result[PointPredictionDetail, KrigingError] {
  match self.eval_drift(x, y) {
    Err(e) => Err(e)
    Ok(dv) => self.solve_with_drift_vec(x, y, dv)
  }
}

///|
/// Predict value, kriging variance, weights, and multipliers for an external-drift (KED) model.
pub fn UniversalKriging2D::predict_detail_external(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
  external_values : Array[Double],
) -> Result[PointPredictionDetail, KrigingError] {
  if !self.has_external {
    return Err(
      InvalidInput(
        "predict_detail_external can only be called on a model created via new_with_external_drift",
      ),
    )
  }
  if external_values.length() + 1 != self.drift_count {
    return Err(InvalidInput("External drift target covariate count mismatch"))
  }
  let dv : Array[Double] = Array::make(self.drift_count, 1.0)
  for i in 0..<external_values.length() {
    dv[i + 1] = external_values[i]
  }
  self.solve_with_drift_vec(x, y, dv)
}

///|
/// Predict `(z_star, kriging_variance)` for a 2D external-drift (KED) model.
pub fn UniversalKriging2D::predict_point_external(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
  external_values : Array[Double],
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail_external(x, y, external_values) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 2D KED query points and per-query covariates.
pub fn UniversalKriging2D::predict_points_external(
  self : UniversalKriging2D,
  queries : Array[Query2D],
  external_targets : Array[Array[Double]],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  if external_targets.length() != m {
    return Err(
      InvalidInput(
        "External drift target rows length must match 2D queries length",
      ),
    )
  }
  let preds : Array[Double] = Array::make(m, 0.0)
  let vars : Array[Double] = Array::make(m, 0.0)
  for i in 0..<m {
    match
      self.predict_detail_external(
        queries[i].x,
        queries[i].y,
        external_targets[i],
      ) {
      Err(e) => return Err(e)
      Ok(d) => {
        preds[i] = d.prediction
        vars[i] = d.variance
      }
    }
  }
  Ok({ predictions: preds, variances: vars, })
}

///|
/// Evaluate 2D Universal Kriging with External Drift (KED) over a regular `ny x nx` grid
/// using row-major per-cell covariate vectors (`external_grid.length() == nx * ny`).
pub fn UniversalKriging2D::execute_grid_external(
  self : UniversalKriging2D,
  xs : Array[Double],
  ys : Array[Double],
  external_grid : Array[Array[Double]],
) -> Result[Grid2DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  if nx == 0 || ny == 0 {
    return Err(InvalidInput("Grid axes xs and ys must be non-empty"))
  }
  let total = nx * ny
  if external_grid.length() != total {
    return Err(
      InvalidInput(
        "External drift grid length must equal nx * ny (" +
        total.to_string() +
        ")",
      ),
    )
  }
  let z : Array[Double] = Array::make(total, 0.0)
  let ss : Array[Double] = Array::make(total, 0.0)
  for iy in 0..<ny {
    for ix in 0..<nx {
      let idx = iy * nx + ix
      match self.predict_detail_external(xs[ix], ys[iy], external_grid[idx]) {
        Err(e) => return Err(e)
        Ok(d) => {
          z[idx] = d.prediction
          ss[idx] = d.variance
        }
      }
    }
  }
  Ok({ xs: xs.copy(), ys: ys.copy(), nx, ny, z, ss, })
}

///|
/// Predict `(z_star, kriging_variance)` at `(x, y)`.
pub fn UniversalKriging2D::predict_point(
  self : UniversalKriging2D,
  x : Double,
  y : Double,
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail(x, y) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 2D query points.
pub fn UniversalKriging2D::predict_points(
  self : UniversalKriging2D,
  queries : Array[Query2D],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  let preds : Array[Double] = Array::make(m, 0.0)
  let vars : Array[Double] = Array::make(m, 0.0)
  for i in 0..<m {
    match self.predict_detail(queries[i].x, queries[i].y) {
      Err(e) => return Err(e)
      Ok(d) => {
        preds[i] = d.prediction
        vars[i] = d.variance
      }
    }
  }
  Ok({ predictions: preds, variances: vars, })
}

///|
/// Evaluate 2D Universal Kriging over a regular `ny x nx` grid (row-major `iy * nx + ix`).
pub fn UniversalKriging2D::execute_grid(
  self : UniversalKriging2D,
  xs : Array[Double],
  ys : Array[Double],
) -> Result[Grid2DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  if nx == 0 || ny == 0 {
    return Err(InvalidInput("Grid axes xs and ys must be non-empty"))
  }
  let total = nx * ny
  let z : Array[Double] = Array::make(total, 0.0)
  let ss : Array[Double] = Array::make(total, 0.0)
  for iy in 0..<ny {
    for ix in 0..<nx {
      match self.predict_detail(xs[ix], ys[iy]) {
        Err(e) => return Err(e)
        Ok(d) => {
          let idx = iy * nx + ix
          z[idx] = d.prediction
          ss[idx] = d.variance
        }
      }
    }
  }
  Ok({ xs: xs.copy(), ys: ys.copy(), nx, ny, z, ss, })
}
