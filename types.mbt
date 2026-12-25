///|
/// Default numerical tolerance for zero-distance coincidence checks (`1e-10`).
pub const KRIGING_EPS : Double = 1.0e-10

///|
/// Mathematical constant pi.
pub const PI : Double = 3.14159265358979323846

///|
/// Degrees to radians conversion factor (`PI / 180.0`).
pub const DEG_TO_RAD : Double = 0.01745329251994329577

///|
/// PyKrige Gaussian variogram practical-range scaling factor (`4.0 / 7.0`).
pub const GAUSSIAN_RANGE_FACTOR : Double = 0.5714285714285714

///|
/// PyKrige Exponential and Hole-Effect practical-range scaling factor (`1.0 / 3.0`).
pub const EXPONENTIAL_RANGE_FACTOR : Double = 0.3333333333333333

///|
/// Structured error diagnostics returned across variogram fitting, kriging solvers,
/// fail-closed CSV/geo-table parsing, and audit gates.
#derive(Debug, Eq, ToJson)
pub(all) enum KrigingError {
  /// Fail-closed CSV / geo-table parse error with 1-based line number.
  ParseError(Int32, String)
  /// Invalid argument or domain constraint violation.
  InvalidInput(String)
  /// Insufficient sample points for the requested estimator, model, or drift basis.
  InsufficientData(Int32, Int32, String)
  /// Coincident sample locations detected under `DuplicatePolicy::Reject`.
  DuplicateCoordinates(Int32, Int32, Double)
  /// Unrecognized variogram model name or configuration.
  InvalidVariogramModel(String)
  /// Invalid variogram or anisotropy parameter values (e.g. negative sill/range/nugget, NaN/Inf).
  InvalidParameters(String)
  /// Singular or rank-deficient kriging linear system.
  SingularMatrix(String)
  /// Numerical divergence or non-finite output detected.
  NumericalFailure(String)
  /// Audit certificate gate failed.
  AuditFailed(String)
}

///|
/// 2D spatial observation `(x, y, value)`.
#derive(Debug, Eq, ToJson)
pub(all) struct Point2D {
  x : Double
  y : Double
  value : Double
}

///|
/// 3D spatial observation `(x, y, z, value)`.
#derive(Debug, Eq, ToJson)
pub(all) struct Point3D {
  x : Double
  y : Double
  z : Double
  value : Double
}

///|
/// 2D prediction query coordinate `(x, y)`.
#derive(Debug, Eq, ToJson)
pub(all) struct Query2D {
  x : Double
  y : Double
}

///|
/// 3D prediction query coordinate `(x, y, z)`.
#derive(Debug, Eq, ToJson)
pub(all) struct Query3D {
  x : Double
  y : Double
  z : Double
}

///|
/// Experimental semivariogram estimator family.
#derive(Debug, Eq, ToJson)
pub(all) enum VariogramEstimator {
  /// Classical Matheron estimator: `0.5 * mean((z_i - z_j)^2)`.
  Matheron
  /// Robust Cressie-Hawkins fourth-root estimator resistant to spatial outliers.
  CressieHawkins
}

///|
/// Six standard theoretical variogram models matching `GeoStat-Framework/PyKrige`.
#derive(Debug, Eq, ToJson)
pub(all) enum VariogramModelKind {
  Linear
  Power
  Gaussian
  Spherical
  Exponential
  HoleEffect
}

///|
/// Parameterized theoretical variogram model.
/// Parameter layout follows PyKrige conventions:
/// - `Linear`: `[slope, nugget]`
/// - `Power`: `[scale, exponent, nugget]`
/// - `Gaussian`: `[psill, range, nugget]`
/// - `Spherical`: `[psill, range, nugget]`
/// - `Exponential`: `[psill, range, nugget]`
/// - `HoleEffect`: `[psill, range, nugget]`
#derive(Debug, Eq, ToJson)
pub(all) struct VariogramModel {
  kind : VariogramModelKind
  params : Array[Double]
}

///|
/// 2D geometric anisotropy specification (`anisotropy_scaling`, CCW `anisotropy_angle` in degrees).
#derive(Debug, Eq, ToJson)
pub(all) struct Anisotropy2D {
  scaling : Double
  angle_deg : Double
}

///|
/// 3D geometric anisotropy specification (CCW X/Y/Z axis rotations in degrees, Y/Z stretching).
#derive(Debug, Eq, ToJson)
pub(all) struct Anisotropy3D {
  scaling_y : Double
  scaling_z : Double
  angle_x_deg : Double
  angle_y_deg : Double
  angle_z_deg : Double
}

///|
/// Built-in polynomial drift basis for Universal Kriging.
#derive(Debug, Eq, ToJson)
pub(all) enum DriftKind {
  /// Constant unknown mean (`[1]`), equivalent to Ordinary Kriging.
  Constant
  /// Regional linear drift (`[1, x, y]` in 2D; `[1, x, y, z]` in 3D).
  RegionalLinear
  /// Regional quadratic drift (`[1, x, y, x^2, xy, y^2]` in 2D; 10 terms in 3D).
  RegionalQuadratic
}

///|
/// Handling policy for coincident sample coordinates within `KRIGING_EPS`.
#derive(Debug, Eq, ToJson)
pub(all) enum DuplicatePolicy {
  /// Fail closed with `KrigingError::DuplicateCoordinates` (default).
  Reject
  /// Merge coincident observations by averaging their values deterministically.
  Average
}

///|
/// Supported coordinate length units for fail-closed geo-table normalization (all normalized to meters).
#derive(Debug, Eq, ToJson)
pub(all) enum CoordUnit {
  Meters
  Kilometers
  Centimeters
  Feet
}

///|
/// Binned experimental semivariogram output.
#derive(Debug, Eq, ToJson)
pub(all) struct ExperimentalVariogram {
  lags : Array[Double]
  semivariance : Array[Double]
  pair_counts : Array[Int32]
  estimator : VariogramEstimator
  max_distance : Double
  azimuth_deg : Double?
  dip_deg : Double?
  tolerance_deg : Double?
}

///|
/// Automatic variogram nonlinear least-squares fit result.
#derive(Debug, Eq, ToJson)
pub(all) struct VariogramFitResult {
  model : VariogramModel
  experimental : ExperimentalVariogram
  sse : Double
  weighted_sse : Double
  rmse : Double
  r_squared : Double
  iterations : Int32
  converged : Bool
}

///|
/// Pointwise kriging prediction result (`predictions` and kriging error `variances`).
#derive(Debug, Eq, ToJson)
pub(all) struct KrigingResult {
  predictions : Array[Double]
  variances : Array[Double]
}

///|
/// Single-point kriging output exposing the full weight vector and Lagrange multipliers for auditing.
#derive(Debug, Eq, ToJson)
pub(all) struct PointPredictionDetail {
  prediction : Double
  variance : Double
  weights : Array[Double]
  lagrange_multipliers : Array[Double]
}

///|
/// 2D regular-grid kriging result (`z` and `ss` stored row-major `iy * nx + ix`, matching PyKrige `(ny, nx)`).
#derive(Debug, Eq, ToJson)
pub(all) struct Grid2DResult {
  xs : Array[Double]
  ys : Array[Double]
  nx : Int32
  ny : Int32
  z : Array[Double]
  ss : Array[Double]
}

///|
/// 3D regular-grid kriging result (`z` and `ss` stored row-major `(iz * ny + iy) * nx + ix`, matching PyKrige `(nz, ny, nx)`).
#derive(Debug, Eq, ToJson)
pub(all) struct Grid3DResult {
  xs : Array[Double]
  ys : Array[Double]
  zs : Array[Double]
  nx : Int32
  ny : Int32
  nz : Int32
  z : Array[Double]
  ss : Array[Double]
}

///|
/// Leave-One-Out Cross-Validation (LOOCV) summary and per-sample diagnostics.
#derive(Debug, Eq, ToJson)
pub(all) struct LoocvResult {
  count : Int32
  observed : Array[Double]
  predicted : Array[Double]
  variances : Array[Double]
  residuals : Array[Double]
  rmse : Double
  mae : Double
  me : Double
  r_squared : Double
  msdr : Double
}

///|
/// Independent geostatistical quality and mathematical integrity audit certificate.
#derive(Debug, Eq, ToJson)
pub(all) struct KrigingAuditCertificate {
  certified : Bool
  dimension : Int32
  kriging_method : String
  variogram_model : String
  sample_count : Int32
  exact_values : Bool
  max_weight_sum_err : Double
  max_drift_repro_err : Double
  max_exact_value_err : Double
  max_exact_variance_err : Double
  min_variance : Double
  non_finite_count : Int32
  loocv_rmse : Double
  loocv_mae : Double
  loocv_r_squared : Double
  loocv_msdr : Double
  variogram_fit_r_squared : Double
  input_sha256_hex : String
  findings : Array[String]
}

///|
/// Regression snapshot comparison result between baseline and candidate predictions/variances.
#derive(Debug, Eq, ToJson)
pub(all) struct SnapshotDiffResult {
  passed : Bool
  count : Int32
  max_pred_abs_diff : Double
  max_var_abs_diff : Double
  rmse_pred_diff : Double
  tolerance : Double
  failing_indices : Array[Int32]
  summary : String
}

///|
/// Return `true` iff `x` is neither NaN nor ±Infinity.
pub fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Return absolute value of a `Double`.
pub fn abs_f64(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// Default isotropic 2D anisotropy configuration (`scaling = 1.0`, `angle_deg = 0.0`).
pub fn Anisotropy2D::isotropic() -> Anisotropy2D {
  { scaling: 1.0, angle_deg: 0.0, }
}

///|
/// Default isotropic 3D anisotropy configuration (`scaling_y = 1.0`, `scaling_z = 1.0`, zero angles).
pub fn Anisotropy3D::isotropic() -> Anisotropy3D {
  {
    scaling_y: 1.0,
    scaling_z: 1.0,
    angle_x_deg: 0.0,
    angle_y_deg: 0.0,
    angle_z_deg: 0.0,
  }
}

///|
/// Canonical lowercase PyKrige name for a `VariogramModelKind`.
pub fn VariogramModelKind::name(self : VariogramModelKind) -> String {
  match self {
    Linear => "linear"
    Power => "power"
    Gaussian => "gaussian"
    Spherical => "spherical"
    Exponential => "exponential"
    HoleEffect => "hole-effect"
  }
}

///|
/// Parse a variogram model kind from its canonical PyKrige name (fail-closed).
pub fn VariogramModelKind::parse(
  raw : String,
) -> Result[VariogramModelKind, KrigingError] {
  match raw.trim().to_lower() {
    "linear" => Ok(Linear)
    "power" => Ok(Power)
    "gaussian" => Ok(Gaussian)
    "spherical" => Ok(Spherical)
    "exponential" => Ok(Exponential)
    "hole-effect" | "hole_effect" | "holeeffect" => Ok(HoleEffect)
    _ =>
      Err(
        InvalidVariogramModel(
          "Unknown variogram model '" +
          raw +
          "'; expected one of linear, power, gaussian, spherical, exponential, hole-effect",
        ),
      )
  }
}

///|
/// Canonical lowercase name for `VariogramEstimator`.
pub fn VariogramEstimator::name(self : VariogramEstimator) -> String {
  match self {
    Matheron => "matheron"
    CressieHawkins => "cressie-hawkins"
  }
}

///|
/// Parse a variogram estimator name (fail-closed).
pub fn VariogramEstimator::parse(
  raw : String,
) -> Result[VariogramEstimator, KrigingError] {
  match raw.trim().to_lower() {
    "matheron" | "classical" => Ok(Matheron)
    "cressie-hawkins" | "cressie_hawkins" | "cressie" | "robust" =>
      Ok(CressieHawkins)
    _ =>
      Err(
        InvalidInput(
          "Unknown variogram estimator '" +
          raw +
          "'; expected matheron or cressie-hawkins",
        ),
      )
  }
}

///|
/// Canonical lowercase name for `DriftKind`.
pub fn DriftKind::name(self : DriftKind) -> String {
  match self {
    Constant => "constant"
    RegionalLinear => "regional_linear"
    RegionalQuadratic => "regional_quadratic"
  }
}

///|
/// Parse a Universal Kriging drift specification (fail-closed).
pub fn DriftKind::parse(raw : String) -> Result[DriftKind, KrigingError] {
  match raw.trim().to_lower() {
    "constant" | "none" | "ok" => Ok(Constant)
    "linear" | "regional_linear" | "regional-linear" => Ok(RegionalLinear)
    "quadratic" | "regional_quadratic" | "regional-quadratic" =>
      Ok(RegionalQuadratic)
    _ =>
      Err(
        InvalidInput(
          "Unknown drift kind '" +
          raw +
          "'; expected constant, regional_linear, or regional_quadratic",
        ),
      )
  }
}

///|
/// Length unit conversion factor to meters.
pub fn CoordUnit::to_meters_factor(self : CoordUnit) -> Double {
  match self {
    Meters => 1.0
    Kilometers => 1000.0
    Centimeters => 0.01
    Feet => 0.3048
  }
}

///|
/// Parse a coordinate unit directive strictly (fail-closed).
pub fn CoordUnit::parse(raw : String) -> Result[CoordUnit, KrigingError] {
  match raw.trim().to_upper() {
    "M" | "METER" | "METERS" | "METRE" | "METRES" => Ok(Meters)
    "KM" | "KILOMETER" | "KILOMETERS" | "KILOMETRE" | "KILOMETRES" =>
      Ok(Kilometers)
    "CM" | "CENTIMETER" | "CENTIMETERS" => Ok(Centimeters)
    "FT" | "FOOT" | "FEET" => Ok(Feet)
    _ =>
      Err(
        InvalidInput(
          "Unsupported coordinate unit '" + raw + "'; expected M, KM, CM, or FT",
        ),
      )
  }
}

///|
/// Construct a validated `Linear` variogram model `gamma(d) = slope * d + nugget`.
pub fn VariogramModel::linear(
  slope~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = { kind: Linear, params: [slope, nugget], }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a validated `Power` variogram model `gamma(d) = scale * d^exponent + nugget`.
pub fn VariogramModel::power(
  scale~ : Double,
  exponent~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = { kind: Power, params: [scale, exponent, nugget], }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a validated `Gaussian` variogram model.
pub fn VariogramModel::gaussian(
  psill~ : Double,
  range~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = { kind: Gaussian, params: [psill, range, nugget], }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a validated `Spherical` variogram model.
pub fn VariogramModel::spherical(
  psill~ : Double,
  range~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = { kind: Spherical, params: [psill, range, nugget], }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a validated `Exponential` variogram model.
pub fn VariogramModel::exponential(
  psill~ : Double,
  range~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = {
    kind: Exponential,
    params: [psill, range, nugget],
  }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a validated `HoleEffect` variogram model.
pub fn VariogramModel::hole_effect(
  psill~ : Double,
  range~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  let m : VariogramModel = { kind: HoleEffect, params: [psill, range, nugget], }
  match validate_variogram_model(m) {
    Ok(_) => Ok(m)
    Err(e) => Err(e)
  }
}

///|
/// Construct a bounded variogram model (`Gaussian`, `Spherical`, `Exponential`, or `HoleEffect`)
/// from full `sill`, `range`, and `nugget` (PyKrige dictionary convention: `psill = sill - nugget`).
pub fn VariogramModel::from_sill_range_nugget(
  kind : VariogramModelKind,
  sill~ : Double,
  range~ : Double,
  nugget~ : Double = 0.0,
) -> Result[VariogramModel, KrigingError] {
  match kind {
    Linear | Power =>
      Err(
        InvalidParameters(
          "from_sill_range_nugget only applies to bounded models (gaussian, spherical, exponential, hole-effect)",
        ),
      )
    _ => {
      if !is_finite(sill) || !is_finite(nugget) || sill < nugget {
        return Err(
          InvalidParameters(
            "Bounded variogram requires finite sill >= nugget >= 0",
          ),
        )
      }
      let m : VariogramModel = { kind, params: [sill - nugget, range, nugget], }
      match validate_variogram_model(m) {
        Ok(_) => Ok(m)
        Err(e) => Err(e)
      }
    }
  }
}

///|
/// Return the nugget parameter of a validated variogram model.
pub fn VariogramModel::nugget(self : VariogramModel) -> Double {
  match self.kind {
    Linear => if self.params.length() >= 2 { self.params[1] } else { 0.0 }
    _ => if self.params.length() >= 3 { self.params[2] } else { 0.0 }
  }
}

///|
/// Validate variogram model parameter arity, finiteness, and geostatistical positivity bounds.
pub fn validate_variogram_model(
  model : VariogramModel,
) -> Result[Unit, KrigingError] {
  for p in model.params {
    if !is_finite(p) {
      return Err(
        InvalidParameters("Variogram parameter must be finite (got NaN or Inf)"),
      )
    }
  }
  match model.kind {
    Linear => {
      if model.params.length() != 2 {
        return Err(
          InvalidParameters(
            "Linear variogram requires exactly 2 parameters [slope, nugget]",
          ),
        )
      }
      if model.params[0] < 0.0 || model.params[1] < 0.0 {
        return Err(
          InvalidParameters(
            "Linear variogram requires slope >= 0 and nugget >= 0",
          ),
        )
      }
      if model.params[0] == 0.0 && model.params[1] == 0.0 {
        return Err(
          InvalidParameters(
            "Linear variogram cannot have both slope == 0 and nugget == 0",
          ),
        )
      }
      Ok(())
    }
    Power => {
      if model.params.length() != 3 {
        return Err(
          InvalidParameters(
            "Power variogram requires exactly 3 parameters [scale, exponent, nugget]",
          ),
        )
      }
      if model.params[0] < 0.0 || model.params[2] < 0.0 {
        return Err(
          InvalidParameters(
            "Power variogram requires scale >= 0 and nugget >= 0",
          ),
        )
      }
      if model.params[1] <= 0.0 || model.params[1] >= 2.0 {
        return Err(
          InvalidParameters(
            "Power variogram requires 0 < exponent < 2 for conditional negative definiteness",
          ),
        )
      }
      if model.params[0] == 0.0 && model.params[2] == 0.0 {
        return Err(
          InvalidParameters(
            "Power variogram cannot have both scale == 0 and nugget == 0",
          ),
        )
      }
      Ok(())
    }
    Gaussian | Spherical | Exponential | HoleEffect => {
      if model.params.length() != 3 {
        return Err(
          InvalidParameters(
            model.kind.name() +
            " variogram requires exactly 3 parameters [psill, range, nugget]",
          ),
        )
      }
      if model.params[0] < 0.0 || model.params[2] < 0.0 {
        return Err(
          InvalidParameters(
            model.kind.name() + " variogram requires psill >= 0 and nugget >= 0",
          ),
        )
      }
      if model.params[1] <= 0.0 {
        return Err(
          InvalidParameters(model.kind.name() + " variogram requires range > 0"),
        )
      }
      if model.params[0] == 0.0 && model.params[2] == 0.0 {
        return Err(
          InvalidParameters(
            model.kind.name() +
            " variogram cannot have both psill == 0 and nugget == 0",
          ),
        )
      }
      Ok(())
    }
  }
}

///|
/// Validate 2D anisotropy parameters (positive finite scaling, finite rotation angle).
pub fn validate_anisotropy_2d(
  aniso : Anisotropy2D,
) -> Result[Unit, KrigingError] {
  if !is_finite(aniso.scaling) || aniso.scaling <= 0.0 {
    return Err(
      InvalidParameters("2D anisotropy scaling must be finite and > 0"),
    )
  }
  if !is_finite(aniso.angle_deg) {
    return Err(InvalidParameters("2D anisotropy angle must be finite"))
  }
  Ok(())
}

///|
/// Validate 3D anisotropy parameters (positive finite Y/Z scaling, finite X/Y/Z rotation angles).
pub fn validate_anisotropy_3d(
  aniso : Anisotropy3D,
) -> Result[Unit, KrigingError] {
  if !is_finite(aniso.scaling_y) || aniso.scaling_y <= 0.0 {
    return Err(
      InvalidParameters("3D anisotropy scaling_y must be finite and > 0"),
    )
  }
  if !is_finite(aniso.scaling_z) || aniso.scaling_z <= 0.0 {
    return Err(
      InvalidParameters("3D anisotropy scaling_z must be finite and > 0"),
    )
  }
  if !is_finite(aniso.angle_x_deg) ||
    !is_finite(aniso.angle_y_deg) ||
    !is_finite(aniso.angle_z_deg) {
    return Err(InvalidParameters("3D anisotropy angles must be finite"))
  }
  Ok(())
}

///|
/// Validate and optionally deduplicate 2D observations under `DuplicatePolicy`.
pub fn prepare_points_2d(
  points : Array[Point2D],
  min_required~ : Int32 = 2,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point2D], KrigingError] {
  if points.length() < min_required {
    return Err(
      InsufficientData(min_required, points.length(), "2D kriging observations"),
    )
  }
  for i in 0..<points.length() {
    let p = points[i]
    if !is_finite(p.x) || !is_finite(p.y) || !is_finite(p.value) {
      return Err(
        InvalidInput(
          "Non-finite coordinate or value at 2D sample index " + i.to_string(),
        ),
      )
    }
  }
  let eps_sq = KRIGING_EPS * KRIGING_EPS
  match duplicate_policy {
    Reject => {
      for i in 0..<points.length() {
        for j in (i + 1)..<points.length() {
          let dx = points[i].x - points[j].x
          let dy = points[i].y - points[j].y
          let d2 = dx * dx + dy * dy
          if d2 <= eps_sq {
            return Err(DuplicateCoordinates(i, j, d2.sqrt()))
          }
        }
      }
      Ok(points.copy())
    }
    Average => {
      let used : Array[Bool] = Array::make(points.length(), false)
      let out : Array[Point2D] = []
      for i in 0..<points.length() {
        if used[i] {
          continue
        }
        used[i] = true
        let mut sx = points[i].x
        let mut sy = points[i].y
        let mut sv = points[i].value
        let mut cnt = 1
        for j in (i + 1)..<points.length() {
          if used[j] {
            continue
          }
          let dx = points[i].x - points[j].x
          let dy = points[i].y - points[j].y
          if dx * dx + dy * dy <= eps_sq {
            used[j] = true
            sx = sx + points[j].x
            sy = sy + points[j].y
            sv = sv + points[j].value
            cnt = cnt + 1
          }
        }
        let inv = 1.0 / cnt.to_double()
        out.push({ x: sx * inv, y: sy * inv, value: sv * inv, })
      }
      if out.length() < min_required {
        return Err(
          InsufficientData(
            min_required,
            out.length(),
            "2D observations after duplicate averaging",
          ),
        )
      }
      Ok(out)
    }
  }
}

///|
/// Validate and optionally deduplicate 3D observations under `DuplicatePolicy`.
pub fn prepare_points_3d(
  points : Array[Point3D],
  min_required~ : Int32 = 2,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point3D], KrigingError] {
  if points.length() < min_required {
    return Err(
      InsufficientData(min_required, points.length(), "3D kriging observations"),
    )
  }
  for i in 0..<points.length() {
    let p = points[i]
    if !is_finite(p.x) ||
      !is_finite(p.y) ||
      !is_finite(p.z) ||
      !is_finite(p.value) {
      return Err(
        InvalidInput(
          "Non-finite coordinate or value at 3D sample index " + i.to_string(),
        ),
      )
    }
  }
  let eps_sq = KRIGING_EPS * KRIGING_EPS
  match duplicate_policy {
    Reject => {
      for i in 0..<points.length() {
        for j in (i + 1)..<points.length() {
          let dx = points[i].x - points[j].x
          let dy = points[i].y - points[j].y
          let dz = points[i].z - points[j].z
          let d2 = dx * dx + dy * dy + dz * dz
          if d2 <= eps_sq {
            return Err(DuplicateCoordinates(i, j, d2.sqrt()))
          }
        }
      }
      Ok(points.copy())
    }
    Average => {
      let used : Array[Bool] = Array::make(points.length(), false)
      let out : Array[Point3D] = []
      for i in 0..<points.length() {
        if used[i] {
          continue
        }
        used[i] = true
        let mut sx = points[i].x
        let mut sy = points[i].y
        let mut sz = points[i].z
        let mut sv = points[i].value
        let mut cnt = 1
        for j in (i + 1)..<points.length() {
          if used[j] {
            continue
          }
          let dx = points[i].x - points[j].x
          let dy = points[i].y - points[j].y
          let dz = points[i].z - points[j].z
          if dx * dx + dy * dy + dz * dz <= eps_sq {
            used[j] = true
            sx = sx + points[j].x
            sy = sy + points[j].y
            sz = sz + points[j].z
            sv = sv + points[j].value
            cnt = cnt + 1
          }
        }
        let inv = 1.0 / cnt.to_double()
        out.push({ x: sx * inv, y: sy * inv, z: sz * inv, value: sv * inv, })
      }
      if out.length() < min_required {
        return Err(
          InsufficientData(
            min_required,
            out.length(),
            "3D observations after duplicate averaging",
          ),
        )
      }
      Ok(out)
    }
  }
}
