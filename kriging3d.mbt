///|
/// 3D Ordinary Kriging solver (matching `GeoStat-Framework/PyKrige` `OrdinaryKriging3D`).
/// Supports all 6 variogram models (auto-fitted or explicit), 3D X/Y/Z anisotropy,
/// global LU / Jacobi pseudo-inverse, moving-neighborhood k-NN, and `exact_values`.
pub struct OrdinaryKriging3D {
  points : Array[Point3D]
  adjusted : Array[Point3D]
  transform : AnisotropyTransform3D
  anisotropy : Anisotropy3D
  model : VariogramModel
  fit_result : VariogramFitResult?
  exact_values : Bool
  pseudo_inv : Bool
  pseudo_inv_eps : Double
  n_closest_points : Int32?
  solver : GlobalSolver?
}

///|
/// Return the fitted or explicit variogram model used by this 3D Ordinary Kriging solver.
pub fn OrdinaryKriging3D::model(self : OrdinaryKriging3D) -> VariogramModel {
  self.model
}

///|
/// Return the automatic variogram fit diagnostics, if auto-fitted.
pub fn OrdinaryKriging3D::fit_result(
  self : OrdinaryKriging3D,
) -> VariogramFitResult? {
  self.fit_result
}

///|
/// Return the number of 3D sample observations.
pub fn OrdinaryKriging3D::sample_count(self : OrdinaryKriging3D) -> Int32 {
  self.points.length()
}

///|
/// Return a copy of the validated 3D sample observations.
pub fn OrdinaryKriging3D::points(self : OrdinaryKriging3D) -> Array[Point3D] {
  self.points.copy()
}

///|
/// Construct and factorize a 3D Ordinary Kriging model.
pub fn OrdinaryKriging3D::new(
  points : Array[Point3D],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[OrdinaryKriging3D, KrigingError] {
  let clean = match
    prepare_points_3d(points, min_required=2, duplicate_policy~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  let (adjusted, transform) = match adjust_points_3d(clean, anisotropy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let n = adjusted.length()
  match n_closest_points {
    Some(k) =>
      if k < 2 {
        return Err(
          InvalidParameters(
            "n_closest_points must be >= 2 for 3D Ordinary Kriging",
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
        fit_variogram_3d(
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
      let zi = adjusted[i].z
      mat[i * dim + n] = 1.0
      mat[n * dim + i] = 1.0
      for j in (i + 1)..<n {
        let dx = xi - adjusted[j].x
        let dy = yi - adjusted[j].y
        let dz = zi - adjusted[j].z
        let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
/// Predict value, kriging variance, weights, and Lagrange multiplier at 3D coordinate `(x, y, z)`.
pub fn OrdinaryKriging3D::predict_detail(
  self : OrdinaryKriging3D,
  x : Double,
  y : Double,
  z : Double,
) -> Result[PointPredictionDetail, KrigingError] {
  if !is_finite(x) || !is_finite(y) || !is_finite(z) {
    return Err(InvalidInput("Query coordinate (x, y, z) must be finite"))
  }
  let (qx, qy, qz) = self.transform.apply(x, y, z)
  let n = self.adjusted.length()

  match self.solver {
    Some(global_solver) => {
      let dim = n + 1
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for i in 0..<n {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        let dz = qz - self.adjusted[i].z
        let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
        let dz = qz - self.adjusted[i].z
        dx * dx + dy * dy + dz * dz
      })
      let nbrs = select_k_nearest(dists_sq, k)
      let dim = k + 1
      let mat : Array[Double] = Array::make(dim * dim, 0.0)
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for a in 0..<k {
        let ia = nbrs[a]
        let xa = self.adjusted[ia].x
        let ya = self.adjusted[ia].y
        let za = self.adjusted[ia].z
        mat[a * dim + k] = 1.0
        mat[k * dim + a] = 1.0
        for b in (a + 1)..<k {
          let ib = nbrs[b]
          let dx = xa - self.adjusted[ib].x
          let dy = ya - self.adjusted[ib].y
          let dz = za - self.adjusted[ib].z
          let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
/// Predict `(z_star, kriging_variance)` at `(x, y, z)`.
pub fn OrdinaryKriging3D::predict_point(
  self : OrdinaryKriging3D,
  x : Double,
  y : Double,
  z : Double,
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail(x, y, z) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 3D query points.
pub fn OrdinaryKriging3D::predict_points(
  self : OrdinaryKriging3D,
  queries : Array[Query3D],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  let preds : Array[Double] = Array::make(m, 0.0)
  let vars : Array[Double] = Array::make(m, 0.0)
  for i in 0..<m {
    match self.predict_detail(queries[i].x, queries[i].y, queries[i].z) {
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
/// Evaluate 3D Ordinary Kriging over a regular `nz x ny x nx` volume
/// (row-major `(iz * ny + iy) * nx + ix`, matching PyKrige `(nz, ny, nx)`).
pub fn OrdinaryKriging3D::execute_grid(
  self : OrdinaryKriging3D,
  xs : Array[Double],
  ys : Array[Double],
  zs : Array[Double],
) -> Result[Grid3DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  let nz = zs.length()
  if nx == 0 || ny == 0 || nz == 0 {
    return Err(InvalidInput("3D grid axes xs, ys, zs must be non-empty"))
  }
  let total = nx * ny * nz
  let z_out : Array[Double] = Array::make(total, 0.0)
  let ss_out : Array[Double] = Array::make(total, 0.0)
  for iz in 0..<nz {
    for iy in 0..<ny {
      for ix in 0..<nx {
        match self.predict_detail(xs[ix], ys[iy], zs[iz]) {
          Err(e) => return Err(e)
          Ok(d) => {
            let idx = (iz * ny + iy) * nx + ix
            z_out[idx] = d.prediction
            ss_out[idx] = d.variance
          }
        }
      }
    }
  }
  Ok({
    xs: xs.copy(),
    ys: ys.copy(),
    zs: zs.copy(),
    nx,
    ny,
    nz,
    z: z_out,
    ss: ss_out,
  })
}

///|
/// Opaque 3D polynomial drift coordinate normalizer (affine-invariant basis conditioning).
pub struct DriftNorm3D {
  mx : Double
  my : Double
  mz : Double
  sx : Double
  sy : Double
  sz : Double
}

///|
fn compute_drift_norm_3d(points : Array[Point3D]) -> DriftNorm3D {
  let n = points.length().to_double()
  let mut sx = 0.0
  let mut sy = 0.0
  let mut sz = 0.0
  for p in points {
    sx = sx + p.x
    sy = sy + p.y
    sz = sz + p.z
  }
  let mx = sx / n
  let my = sy / n
  let mz = sz / n
  let mut rx = 0.0
  let mut ry = 0.0
  let mut rz = 0.0
  for p in points {
    let dx = abs_f64(p.x - mx)
    let dy = abs_f64(p.y - my)
    let dz = abs_f64(p.z - mz)
    if dx > rx {
      rx = dx
    }
    if dy > ry {
      ry = dy
    }
    if dz > rz {
      rz = dz
    }
  }
  {
    mx,
    my,
    mz,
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
    sz: if rz > 1.0e-12 {
      rz
    } else {
      1.0
    },
  }
}

///|
fn eval_poly_drift_3d(
  kind : DriftKind,
  norm : DriftNorm3D,
  x : Double,
  y : Double,
  z : Double,
) -> Array[Double] {
  match kind {
    Constant => [1.0]
    RegionalLinear => {
      let u = (x - norm.mx) / norm.sx
      let v = (y - norm.my) / norm.sy
      let w = (z - norm.mz) / norm.sz
      [1.0, u, v, w]
    }
    RegionalQuadratic => {
      let u = (x - norm.mx) / norm.sx
      let v = (y - norm.my) / norm.sy
      let w = (z - norm.mz) / norm.sz
      [1.0, u, v, w, u * u, v * v, w * w, u * v, u * w, v * w]
    }
  }
}

///|
/// Number of drift terms (including constant term `1`) for 3D `DriftKind`.
pub fn drift_term_count_3d(kind : DriftKind) -> Int32 {
  match kind {
    Constant => 1
    RegionalLinear => 4
    RegionalQuadratic => 10
  }
}

///|
/// 3D Universal Kriging solver supporting constant, regional linear, regional quadratic,
/// custom functional drift `(Double, Double, Double) -> Double`, and external drift (KED).
pub struct UniversalKriging3D {
  points : Array[Point3D]
  adjusted : Array[Point3D]
  transform : AnisotropyTransform3D
  anisotropy : Anisotropy3D
  model : VariogramModel
  fit_result : VariogramFitResult?
  drift_kind : DriftKind
  exact_values : Bool
  pseudo_inv : Bool
  pseudo_inv_eps : Double
  n_closest_points : Int32?
  drift_count : Int32
  drift_norm : DriftNorm3D
  custom_fns : Array[(Double, Double, Double) -> Double]
  sample_drift : Array[Array[Double]]
  has_external : Bool
  solver : GlobalSolver?
}

///|
/// Return the fitted or explicit variogram model used by this 3D Universal Kriging solver.
pub fn UniversalKriging3D::model(self : UniversalKriging3D) -> VariogramModel {
  self.model
}

///|
/// Return the automatic variogram fit diagnostics, if auto-fitted.
pub fn UniversalKriging3D::fit_result(
  self : UniversalKriging3D,
) -> VariogramFitResult? {
  self.fit_result
}

///|
/// Return the number of 3D sample observations.
pub fn UniversalKriging3D::sample_count(self : UniversalKriging3D) -> Int32 {
  self.points.length()
}

///|
/// Return the total number of 3D drift basis terms (including the constant unbiasedness term).
pub fn UniversalKriging3D::drift_term_count(self : UniversalKriging3D) -> Int32 {
  self.drift_count
}

///|
/// Return a copy of the validated 3D sample observations.
pub fn UniversalKriging3D::points(self : UniversalKriging3D) -> Array[Point3D] {
  self.points.copy()
}

///|
fn build_uk3d_core(
  points : Array[Point3D],
  variogram_kind : VariogramModelKind,
  variogram_model : VariogramModel?,
  nlags : Int32,
  weight : Bool,
  estimator : VariogramEstimator,
  anisotropy : Anisotropy3D,
  drift_kind : DriftKind,
  custom_fns : Array[(Double, Double, Double) -> Double],
  external_cols : Array[Array[Double]]?,
  exact_values : Bool,
  pseudo_inv : Bool,
  pseudo_inv_eps : Double,
  n_closest_points : Int32?,
  duplicate_policy : DuplicatePolicy,
) -> Result[UniversalKriging3D, KrigingError] {
  let (base_terms, has_external) = match external_cols {
    Some(cols) => (1 + cols.length(), true)
    None =>
      if custom_fns.is_empty() {
        (drift_term_count_3d(drift_kind), false)
      } else {
        (1 + custom_fns.length(), false)
      }
  }
  let min_req = if base_terms + 1 > 2 { base_terms + 1 } else { 2 }
  let clean = match
    prepare_points_3d(points, min_required=min_req, duplicate_policy~) {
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
  let (adjusted, transform) = match adjust_points_3d(clean, anisotropy) {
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
            ") must be >= 3D drift term count (" +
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
        fit_variogram_3d(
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

  let norm = compute_drift_norm_3d(clean)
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
          eval_poly_drift_3d(
            drift_kind,
            norm,
            clean[i].x,
            clean[i].y,
            clean[i].z,
          )
        } else {
          let row : Array[Double] = Array::make(base_terms, 1.0)
          for f_idx in 0..<custom_fns.length() {
            row[f_idx + 1] = custom_fns[f_idx](
              clean[i].x,
              clean[i].y,
              clean[i].z,
            )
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
            "Non-finite drift evaluation at 3D sample index " + i.to_string(),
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
      let zi = adjusted[i].z
      for j in (i + 1)..<n {
        let dx = xi - adjusted[j].x
        let dy = yi - adjusted[j].y
        let dz = zi - adjusted[j].z
        let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
/// Construct a 3D Universal Kriging solver with built-in polynomial drift.
pub fn UniversalKriging3D::new(
  points : Array[Point3D],
  drift~ : DriftKind = RegionalLinear,
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[UniversalKriging3D, KrigingError] {
  build_uk3d_core(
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
/// Construct a 3D Universal Kriging solver with custom functional drift basis functions.
pub fn UniversalKriging3D::new_with_custom_drift(
  points : Array[Point3D],
  drift_fns : Array[(Double, Double, Double) -> Double],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[UniversalKriging3D, KrigingError] {
  if drift_fns.is_empty() {
    return Err(
      InvalidParameters(
        "new_with_custom_drift requires at least one 3D drift function",
      ),
    )
  }
  build_uk3d_core(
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
/// Construct a 3D Kriging with External Drift (KED) solver.
pub fn UniversalKriging3D::new_with_external_drift(
  points : Array[Point3D],
  external_drift_columns : Array[Array[Double]],
  variogram_kind~ : VariogramModelKind = Linear,
  variogram_model~ : VariogramModel? = None,
  nlags~ : Int32 = 6,
  weight~ : Bool = false,
  estimator~ : VariogramEstimator = Matheron,
  anisotropy~ : Anisotropy3D = Anisotropy3D::isotropic(),
  exact_values~ : Bool = true,
  pseudo_inv~ : Bool = false,
  pseudo_inv_eps~ : Double = 1.0e-12,
  n_closest_points~ : Int32? = None,
) -> Result[UniversalKriging3D, KrigingError] {
  if external_drift_columns.is_empty() {
    return Err(
      InvalidParameters(
        "new_with_external_drift requires at least one external drift column",
      ),
    )
  }
  build_uk3d_core(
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
fn UniversalKriging3D::solve_with_drift_vec(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
  drift_vec : Array[Double],
) -> Result[PointPredictionDetail, KrigingError] {
  if !is_finite(x) || !is_finite(y) || !is_finite(z) {
    return Err(InvalidInput("Query coordinate (x, y, z) must be finite"))
  }
  let m = self.drift_count
  if drift_vec.length() != m {
    return Err(InvalidInput("Target 3D drift vector length mismatch"))
  }
  for v in drift_vec {
    if !is_finite(v) {
      return Err(InvalidInput("Target 3D drift values must be finite"))
    }
  }
  let (qx, qy, qz) = self.transform.apply(x, y, z)
  let n = self.adjusted.length()

  match self.solver {
    Some(global_solver) => {
      let dim = n + m
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for i in 0..<n {
        let dx = qx - self.adjusted[i].x
        let dy = qy - self.adjusted[i].y
        let dz = qz - self.adjusted[i].z
        let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
        let dz = qz - self.adjusted[i].z
        dx * dx + dy * dy + dz * dz
      })
      let nbrs = select_k_nearest(dists_sq, k)
      let dim = k + m
      let mat : Array[Double] = Array::make(dim * dim, 0.0)
      let rhs : Array[Double] = Array::make(dim, 0.0)
      for a in 0..<k {
        let ia = nbrs[a]
        let xa = self.adjusted[ia].x
        let ya = self.adjusted[ia].y
        let za = self.adjusted[ia].z
        for b in (a + 1)..<k {
          let ib = nbrs[b]
          let dx = xa - self.adjusted[ib].x
          let dy = ya - self.adjusted[ib].y
          let dz = za - self.adjusted[ib].z
          let d = (dx * dx + dy * dy + dz * dz).sqrt()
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
/// Evaluate 3D drift basis vector at `(x, y, z)`.
pub fn UniversalKriging3D::eval_drift(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
) -> Result[Array[Double], KrigingError] {
  if self.has_external {
    return Err(
      InvalidInput(
        "External drift model requires predict_point_external / predict_detail_external",
      ),
    )
  }
  if self.custom_fns.is_empty() {
    Ok(eval_poly_drift_3d(self.drift_kind, self.drift_norm, x, y, z))
  } else {
    let out : Array[Double] = Array::make(self.drift_count, 1.0)
    for i in 0..<self.custom_fns.length() {
      out[i + 1] = self.custom_fns[i](x, y, z)
    }
    Ok(out)
  }
}

///|
/// Predict value, variance, weights, and multipliers at `(x, y, z)`.
pub fn UniversalKriging3D::predict_detail(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
) -> Result[PointPredictionDetail, KrigingError] {
  match self.eval_drift(x, y, z) {
    Err(e) => Err(e)
    Ok(dv) => self.solve_with_drift_vec(x, y, z, dv)
  }
}

///|
/// Predict value, variance, weights, and multipliers for a 3D external-drift (KED) model.
pub fn UniversalKriging3D::predict_detail_external(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
  external_values : Array[Double],
) -> Result[PointPredictionDetail, KrigingError] {
  if !self.has_external {
    return Err(
      InvalidInput(
        "predict_detail_external requires a model built via new_with_external_drift",
      ),
    )
  }
  if external_values.length() + 1 != self.drift_count {
    return Err(
      InvalidInput("3D external drift target covariate count mismatch"),
    )
  }
  let dv : Array[Double] = Array::make(self.drift_count, 1.0)
  for i in 0..<external_values.length() {
    dv[i + 1] = external_values[i]
  }
  self.solve_with_drift_vec(x, y, z, dv)
}

///|
/// Predict `(z_star, kriging_variance)` for a 3D external-drift (KED) model.
pub fn UniversalKriging3D::predict_point_external(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
  external_values : Array[Double],
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail_external(x, y, z, external_values) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 3D KED query points and per-query covariates.
pub fn UniversalKriging3D::predict_points_external(
  self : UniversalKriging3D,
  queries : Array[Query3D],
  external_targets : Array[Array[Double]],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  if external_targets.length() != m {
    return Err(
      InvalidInput(
        "External drift target rows length must match 3D queries length",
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
        queries[i].z,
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
/// Evaluate 3D Universal Kriging with External Drift (KED) over a regular `nz x ny x nx` volume
/// using row-major per-voxel covariate vectors (`external_grid.length() == nx * ny * nz`).
pub fn UniversalKriging3D::execute_grid_external(
  self : UniversalKriging3D,
  xs : Array[Double],
  ys : Array[Double],
  zs : Array[Double],
  external_grid : Array[Array[Double]],
) -> Result[Grid3DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  let nz = zs.length()
  if nx == 0 || ny == 0 || nz == 0 {
    return Err(InvalidInput("3D grid axes xs, ys, zs must be non-empty"))
  }
  let total = nx * ny * nz
  if external_grid.length() != total {
    return Err(
      InvalidInput(
        "3D external drift grid length must equal nx * ny * nz (" +
        total.to_string() +
        ")",
      ),
    )
  }
  let z_out : Array[Double] = Array::make(total, 0.0)
  let ss_out : Array[Double] = Array::make(total, 0.0)
  for iz in 0..<nz {
    for iy in 0..<ny {
      for ix in 0..<nx {
        let idx = (iz * ny + iy) * nx + ix
        match
          self.predict_detail_external(
            xs[ix],
            ys[iy],
            zs[iz],
            external_grid[idx],
          ) {
          Err(e) => return Err(e)
          Ok(d) => {
            z_out[idx] = d.prediction
            ss_out[idx] = d.variance
          }
        }
      }
    }
  }
  Ok({
    xs: xs.copy(),
    ys: ys.copy(),
    zs: zs.copy(),
    nx,
    ny,
    nz,
    z: z_out,
    ss: ss_out,
  })
}

///|
/// Predict `(z_star, kriging_variance)` at `(x, y, z)`.
pub fn UniversalKriging3D::predict_point(
  self : UniversalKriging3D,
  x : Double,
  y : Double,
  z : Double,
) -> Result[(Double, Double), KrigingError] {
  match self.predict_detail(x, y, z) {
    Err(e) => Err(e)
    Ok(d) => Ok((d.prediction, d.variance))
  }
}

///|
/// Predict values and kriging variances for an array of 3D query points.
pub fn UniversalKriging3D::predict_points(
  self : UniversalKriging3D,
  queries : Array[Query3D],
) -> Result[KrigingResult, KrigingError] {
  let m = queries.length()
  let preds : Array[Double] = Array::make(m, 0.0)
  let vars : Array[Double] = Array::make(m, 0.0)
  for i in 0..<m {
    match self.predict_detail(queries[i].x, queries[i].y, queries[i].z) {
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
/// Evaluate 3D Universal Kriging over a regular `nz x ny x nx` volume
/// (row-major `(iz * ny + iy) * nx + ix`).
pub fn UniversalKriging3D::execute_grid(
  self : UniversalKriging3D,
  xs : Array[Double],
  ys : Array[Double],
  zs : Array[Double],
) -> Result[Grid3DResult, KrigingError] {
  let nx = xs.length()
  let ny = ys.length()
  let nz = zs.length()
  if nx == 0 || ny == 0 || nz == 0 {
    return Err(InvalidInput("3D grid axes xs, ys, zs must be non-empty"))
  }
  let total = nx * ny * nz
  let z_out : Array[Double] = Array::make(total, 0.0)
  let ss_out : Array[Double] = Array::make(total, 0.0)
  for iz in 0..<nz {
    for iy in 0..<ny {
      for ix in 0..<nx {
        match self.predict_detail(xs[ix], ys[iy], zs[iz]) {
          Err(e) => return Err(e)
          Ok(d) => {
            let idx = (iz * ny + iy) * nx + ix
            z_out[idx] = d.prediction
            ss_out[idx] = d.variance
          }
        }
      }
    }
  }
  Ok({
    xs: xs.copy(),
    ys: ys.copy(),
    zs: zs.copy(),
    nx,
    ny,
    nz,
    z: z_out,
    ss: ss_out,
  })
}
