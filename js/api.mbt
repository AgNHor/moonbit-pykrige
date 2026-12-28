///|
const SCHEMA_V1 : String = "moonbit.pykrige.v1"

///|
fn error_envelope(e : @pykrige.KrigingError) -> Json {
  {
    "ok": ToJson::to_json(false),
    "schema": ToJson::to_json(SCHEMA_V1),
    "error": ToJson::to_json(e),
  }
}

///|
fn parse_dup_policy(
  raw : String,
) -> Result[@pykrige.DuplicatePolicy, @pykrige.KrigingError] {
  match raw.trim().to_lower() {
    "" | "reject" => Ok(@pykrige.Reject)
    "average" | "mean" => Ok(@pykrige.Average)
    _ =>
      Err(
        @pykrige.InvalidParameters(
          "Unknown duplicate policy '" + raw + "'; expected reject or average",
        ),
      )
  }
}

///|
fn parse_opt_int_knn(v : Int32) -> Int32? {
  if v > 0 {
    Some(v)
  } else {
    None
  }
}

///|
fn parse_opt_threshold(v : Double) -> Double? {
  if @pykrige.is_finite(v) && v >= 0.0 {
    Some(v)
  } else {
    None
  }
}

///|
fn parse_opt_r2_threshold(v : Double) -> Double? {
  if @pykrige.is_finite(v) && v > -1.0e100 {
    Some(v)
  } else {
    None
  }
}

///|
fn compute_bounds_2d(
  pts : Array[@pykrige.Point2D],
) -> (Double, Double, Double, Double) {
  let mut min_x = pts[0].x
  let mut max_x = pts[0].x
  let mut min_y = pts[0].y
  let mut max_y = pts[0].y
  for p in pts {
    if p.x < min_x {
      min_x = p.x
    }
    if p.x > max_x {
      max_x = p.x
    }
    if p.y < min_y {
      min_y = p.y
    }
    if p.y > max_y {
      max_y = p.y
    }
  }
  (min_x, max_x, min_y, max_y)
}

///|
fn compute_bounds_3d(
  pts : Array[@pykrige.Point3D],
) -> (Double, Double, Double, Double, Double, Double) {
  let mut min_x = pts[0].x
  let mut max_x = pts[0].x
  let mut min_y = pts[0].y
  let mut max_y = pts[0].y
  let mut min_z = pts[0].z
  let mut max_z = pts[0].z
  for p in pts {
    if p.x < min_x {
      min_x = p.x
    }
    if p.x > max_x {
      max_x = p.x
    }
    if p.y < min_y {
      min_y = p.y
    }
    if p.y > max_y {
      max_y = p.y
    }
    if p.z < min_z {
      min_z = p.z
    }
    if p.z > max_z {
      max_z = p.z
    }
  }
  (min_x, max_x, min_y, max_y, min_z, max_z)
}

///|
/// Export a built-in benchmark dataset as canonical `# UNIT: M` CSV text wrapped in JSON.
#export_name("dataset_csv_json")
pub fn dataset_csv_json(name : String) -> String {
  let out : Json = match @pykrige.dataset_2d_by_name(name) {
    Ok(pts2) =>
      {
        "ok": ToJson::to_json(true),
        "schema": ToJson::to_json(SCHEMA_V1),
        "dimension": ToJson::to_json(2),
        "dataset": ToJson::to_json(name),
        "csv": ToJson::to_json(@pykrige.format_points_2d_csv(pts2)),
      }
    Err(_) =>
      match @pykrige.dataset_3d_by_name(name) {
        Ok(pts3) =>
          {
            "ok": ToJson::to_json(true),
            "schema": ToJson::to_json(SCHEMA_V1),
            "dimension": ToJson::to_json(3),
            "dataset": ToJson::to_json(name),
            "csv": ToJson::to_json(@pykrige.format_points_3d_csv(pts3)),
          }
        Err(e) => error_envelope(e)
      }
  }
  out.stringify()
}

///|
/// Compute 2D experimental semivariogram and automatic variogram fit from CSV text.
#export_name("variogram_2d_json")
pub fn variogram_2d_json(
  csv_text : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  aniso_scaling : Double,
  aniso_angle : Double,
  weight : Bool,
  azimuth_deg : Double,
  use_azimuth : Bool,
  tolerance_deg : Double,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _) => error_envelope(e)
    (_, Err(e), _) => error_envelope(e)
    (_, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let az : Double? = if use_azimuth { Some(azimuth_deg) } else { None }
          match
            @pykrige.fit_variogram_2d(
              tbl.points,
              kind,
              nlags~,
              estimator=est,
              anisotropy={ scaling: aniso_scaling, angle_deg: aniso_angle, },
              weight~,
              azimuth_deg=az,
              tolerance_deg~,
              duplicate_policy=dp,
            ) {
            Err(e) => error_envelope(e)
            Ok(fit) =>
              {
                "ok": ToJson::to_json(true),
                "schema": ToJson::to_json(SCHEMA_V1),
                "dimension": ToJson::to_json(2),
                "coord_unit": ToJson::to_json(tbl.coord_unit),
                "sample_count": ToJson::to_json(tbl.points.length()),
                "fit": ToJson::to_json(fit),
              }
          }
        }
      }
  }
  out.stringify()
}

///|
/// Compute 3D experimental semivariogram and automatic variogram fit from CSV text
/// (supports optional 3D directional azimuth/dip/tolerance filtering).
#export_name("variogram_3d_json")
pub fn variogram_3d_json(
  csv_text : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  sy : Double,
  sz : Double,
  ax : Double,
  ay : Double,
  az : Double,
  weight : Bool,
  azimuth_deg : Double,
  use_azimuth : Bool,
  dip_deg : Double,
  use_dip : Bool,
  tolerance_deg : Double,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _) => error_envelope(e)
    (_, Err(e), _) => error_envelope(e)
    (_, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(dp)) =>
      match @pykrige.parse_table_3d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let az_opt : Double? = if use_azimuth {
            Some(azimuth_deg)
          } else {
            None
          }
          let dip_opt : Double? = if use_dip { Some(dip_deg) } else { None }
          match
            @pykrige.fit_variogram_3d(
              tbl.points,
              kind,
              nlags~,
              estimator=est,
              anisotropy={
                scaling_y: sy,
                scaling_z: sz,
                angle_x_deg: ax,
                angle_y_deg: ay,
                angle_z_deg: az,
              },
              weight~,
              azimuth_deg=az_opt,
              dip_deg=dip_opt,
              tolerance_deg~,
              duplicate_policy=dp,
            ) {
            Err(e) => error_envelope(e)
            Ok(fit) =>
              {
                "ok": ToJson::to_json(true),
                "schema": ToJson::to_json(SCHEMA_V1),
                "dimension": ToJson::to_json(3),
                "coord_unit": ToJson::to_json(tbl.coord_unit),
                "sample_count": ToJson::to_json(tbl.points.length()),
                "fit": ToJson::to_json(fit),
              }
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run 2D Ordinary or Universal Kriging over a regular `nx x ny` grid from CSV input.
#export_name("krige_2d_json")
pub fn krige_2d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  aniso_scaling : Double,
  aniso_angle : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  nx : Int32,
  ny : Int32,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let (x0, x1, y0, y1) = compute_bounds_2d(tbl.points)
          match (@pykrige.linspace(x0, x1, nx), @pykrige.linspace(y0, y1, ny)) {
            (Err(e), _) => error_envelope(e)
            (_, Err(e)) => error_envelope(e)
            (Ok(xs), Ok(ys)) => {
              let aniso : @pykrige.Anisotropy2D = {
                scaling: aniso_scaling,
                angle_deg: aniso_angle,
              }
              let knn = parse_opt_int_knn(n_closest)
              match method_name.trim().to_lower() {
                "ok" | "ordinary" =>
                  match
                    @pykrige.OrdinaryKriging2D::new(
                      tbl.points,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      anisotropy=aniso,
                      exact_values~,
                      pseudo_inv~,
                      n_closest_points=knn,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(ok) =>
                      match ok.execute_grid(xs, ys) {
                        Err(e) => error_envelope(e)
                        Ok(grid) =>
                          {
                            "ok": ToJson::to_json(true),
                            "schema": ToJson::to_json(SCHEMA_V1),
                            "dimension": ToJson::to_json(2),
                            "method": ToJson::to_json("ok"),
                            "coord_unit": ToJson::to_json(tbl.coord_unit),
                            "model": ToJson::to_json(ok.model()),
                            "grid": ToJson::to_json(grid),
                          }
                      }
                  }
                "uk" | "universal" =>
                  match
                    @pykrige.UniversalKriging2D::new(
                      tbl.points,
                      drift~,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      anisotropy=aniso,
                      exact_values~,
                      pseudo_inv~,
                      n_closest_points=knn,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(uk) =>
                      match uk.execute_grid(xs, ys) {
                        Err(e) => error_envelope(e)
                        Ok(grid) =>
                          {
                            "ok": ToJson::to_json(true),
                            "schema": ToJson::to_json(SCHEMA_V1),
                            "dimension": ToJson::to_json(2),
                            "method": ToJson::to_json("uk"),
                            "drift": ToJson::to_json(drift.name()),
                            "coord_unit": ToJson::to_json(tbl.coord_unit),
                            "model": ToJson::to_json(uk.model()),
                            "grid": ToJson::to_json(grid),
                          }
                      }
                  }
                _ =>
                  error_envelope(
                    @pykrige.InvalidParameters(
                      "Unknown method '" + method_name + "'; expected ok or uk",
                    ),
                  )
              }
            }
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run 3D Ordinary or Universal Kriging over a regular `nx x ny x nz` volume from CSV input.
#export_name("krige_3d_json")
pub fn krige_3d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  sy : Double,
  sz : Double,
  ax : Double,
  ay : Double,
  az : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  nx : Int32,
  ny : Int32,
  nz : Int32,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_3d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let (x0, x1, y0, y1, z0, z1) = compute_bounds_3d(tbl.points)
          match
            (
              @pykrige.linspace(x0, x1, nx),
              @pykrige.linspace(y0, y1, ny),
              @pykrige.linspace(z0, z1, nz),
            ) {
            (Err(e), _, _) => error_envelope(e)
            (_, Err(e), _) => error_envelope(e)
            (_, _, Err(e)) => error_envelope(e)
            (Ok(xs), Ok(ys), Ok(zs)) => {
              let aniso : @pykrige.Anisotropy3D = {
                scaling_y: sy,
                scaling_z: sz,
                angle_x_deg: ax,
                angle_y_deg: ay,
                angle_z_deg: az,
              }
              let knn = parse_opt_int_knn(n_closest)
              match method_name.trim().to_lower() {
                "ok" | "ordinary" =>
                  match
                    @pykrige.OrdinaryKriging3D::new(
                      tbl.points,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      anisotropy=aniso,
                      exact_values~,
                      pseudo_inv~,
                      n_closest_points=knn,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(ok) =>
                      match ok.execute_grid(xs, ys, zs) {
                        Err(e) => error_envelope(e)
                        Ok(grid) =>
                          {
                            "ok": ToJson::to_json(true),
                            "schema": ToJson::to_json(SCHEMA_V1),
                            "dimension": ToJson::to_json(3),
                            "method": ToJson::to_json("ok"),
                            "coord_unit": ToJson::to_json(tbl.coord_unit),
                            "model": ToJson::to_json(ok.model()),
                            "grid": ToJson::to_json(grid),
                          }
                      }
                  }
                "uk" | "universal" =>
                  match
                    @pykrige.UniversalKriging3D::new(
                      tbl.points,
                      drift~,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      anisotropy=aniso,
                      exact_values~,
                      pseudo_inv~,
                      n_closest_points=knn,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(uk) =>
                      match uk.execute_grid(xs, ys, zs) {
                        Err(e) => error_envelope(e)
                        Ok(grid) =>
                          {
                            "ok": ToJson::to_json(true),
                            "schema": ToJson::to_json(SCHEMA_V1),
                            "dimension": ToJson::to_json(3),
                            "method": ToJson::to_json("uk"),
                            "drift": ToJson::to_json(drift.name()),
                            "coord_unit": ToJson::to_json(tbl.coord_unit),
                            "model": ToJson::to_json(uk.model()),
                            "grid": ToJson::to_json(grid),
                          }
                      }
                  }
                _ =>
                  error_envelope(
                    @pykrige.InvalidParameters(
                      "Unknown method '" + method_name + "'; expected ok or uk",
                    ),
                  )
              }
            }
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run Leave-One-Out Cross-Validation on 2D CSV data.
#export_name("loocv_2d_json")
pub fn loocv_2d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  aniso_scaling : Double,
  aniso_angle : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let aniso : @pykrige.Anisotropy2D = {
            scaling: aniso_scaling,
            angle_deg: aniso_angle,
          }
          let knn = parse_opt_int_knn(n_closest)
          match method_name.trim().to_lower() {
            "ok" | "ordinary" =>
              match
                @pykrige.OrdinaryKriging2D::new(
                  tbl.points,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(ok) =>
                  match @pykrige.loocv_ok2d(ok) {
                    Err(e) => error_envelope(e)
                    Ok(cv) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "dimension": ToJson::to_json(2),
                        "method": ToJson::to_json("ok"),
                        "model": ToJson::to_json(ok.model()),
                        "loocv": ToJson::to_json(cv),
                      }
                  }
              }
            "uk" | "universal" =>
              match
                @pykrige.UniversalKriging2D::new(
                  tbl.points,
                  drift~,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(uk) =>
                  match @pykrige.loocv_uk2d(uk) {
                    Err(e) => error_envelope(e)
                    Ok(cv) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "dimension": ToJson::to_json(2),
                        "method": ToJson::to_json("uk"),
                        "drift": ToJson::to_json(drift.name()),
                        "model": ToJson::to_json(uk.model()),
                        "loocv": ToJson::to_json(cv),
                      }
                  }
              }
            _ =>
              error_envelope(
                @pykrige.InvalidParameters(
                  "Unknown method '" + method_name + "'; expected ok or uk",
                ),
              )
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run Leave-One-Out Cross-Validation on 3D CSV data.
#export_name("loocv_3d_json")
pub fn loocv_3d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  sy : Double,
  sz : Double,
  ax : Double,
  ay : Double,
  az : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_3d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let aniso : @pykrige.Anisotropy3D = {
            scaling_y: sy,
            scaling_z: sz,
            angle_x_deg: ax,
            angle_y_deg: ay,
            angle_z_deg: az,
          }
          let knn = parse_opt_int_knn(n_closest)
          match method_name.trim().to_lower() {
            "ok" | "ordinary" =>
              match
                @pykrige.OrdinaryKriging3D::new(
                  tbl.points,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(ok) =>
                  match @pykrige.loocv_ok3d(ok) {
                    Err(e) => error_envelope(e)
                    Ok(cv) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "dimension": ToJson::to_json(3),
                        "method": ToJson::to_json("ok"),
                        "model": ToJson::to_json(ok.model()),
                        "loocv": ToJson::to_json(cv),
                      }
                  }
              }
            "uk" | "universal" =>
              match
                @pykrige.UniversalKriging3D::new(
                  tbl.points,
                  drift~,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(uk) =>
                  match @pykrige.loocv_uk3d(uk) {
                    Err(e) => error_envelope(e)
                    Ok(cv) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "dimension": ToJson::to_json(3),
                        "method": ToJson::to_json("uk"),
                        "drift": ToJson::to_json(drift.name()),
                        "model": ToJson::to_json(uk.model()),
                        "loocv": ToJson::to_json(cv),
                      }
                  }
              }
            _ =>
              error_envelope(
                @pykrige.InvalidParameters(
                  "Unknown method '" + method_name + "'; expected ok or uk",
                ),
              )
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run independent geostatistical audit certificate on 2D CSV observations.
#export_name("audit_2d_json")
pub fn audit_2d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  aniso_scaling : Double,
  aniso_angle : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  max_rmse : Double,
  min_r2 : Double,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let aniso : @pykrige.Anisotropy2D = {
            scaling: aniso_scaling,
            angle_deg: aniso_angle,
          }
          let knn = parse_opt_int_knn(n_closest)
          let lim_rmse = parse_opt_threshold(max_rmse)
          let lim_r2 = parse_opt_r2_threshold(min_r2)
          match method_name.trim().to_lower() {
            "ok" | "ordinary" =>
              match
                @pykrige.OrdinaryKriging2D::new(
                  tbl.points,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(ok) =>
                  match
                    @pykrige.audit_ok2d(
                      ok,
                      max_loocv_rmse=lim_rmse,
                      min_loocv_r_squared=lim_r2,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(cert) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "model": ToJson::to_json(ok.model()),
                        "audit": ToJson::to_json(cert),
                      }
                  }
              }
            "uk" | "universal" =>
              match
                @pykrige.UniversalKriging2D::new(
                  tbl.points,
                  drift~,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(uk) =>
                  match
                    @pykrige.audit_uk2d(
                      uk,
                      max_loocv_rmse=lim_rmse,
                      min_loocv_r_squared=lim_r2,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(cert) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "model": ToJson::to_json(uk.model()),
                        "audit": ToJson::to_json(cert),
                      }
                  }
              }
            _ =>
              error_envelope(
                @pykrige.InvalidParameters(
                  "Unknown method '" + method_name + "'; expected ok or uk",
                ),
              )
          }
        }
      }
  }
  out.stringify()
}

///|
/// Run independent geostatistical audit certificate on 3D CSV observations.
#export_name("audit_3d_json")
pub fn audit_3d_json(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  sy : Double,
  sz : Double,
  ax : Double,
  ay : Double,
  az : Double,
  exact_values : Bool,
  pseudo_inv : Bool,
  n_closest : Int32,
  max_rmse : Double,
  min_r2 : Double,
  dup_policy : String,
) -> String {
  let out : Json = match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_3d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e)
        Ok(tbl) => {
          let aniso : @pykrige.Anisotropy3D = {
            scaling_y: sy,
            scaling_z: sz,
            angle_x_deg: ax,
            angle_y_deg: ay,
            angle_z_deg: az,
          }
          let knn = parse_opt_int_knn(n_closest)
          let lim_rmse = parse_opt_threshold(max_rmse)
          let lim_r2 = parse_opt_r2_threshold(min_r2)
          match method_name.trim().to_lower() {
            "ok" | "ordinary" =>
              match
                @pykrige.OrdinaryKriging3D::new(
                  tbl.points,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(ok) =>
                  match
                    @pykrige.audit_ok3d(
                      ok,
                      max_loocv_rmse=lim_rmse,
                      min_loocv_r_squared=lim_r2,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(cert) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "model": ToJson::to_json(ok.model()),
                        "audit": ToJson::to_json(cert),
                      }
                  }
              }
            "uk" | "universal" =>
              match
                @pykrige.UniversalKriging3D::new(
                  tbl.points,
                  drift~,
                  variogram_kind=kind,
                  nlags~,
                  estimator=est,
                  anisotropy=aniso,
                  exact_values~,
                  pseudo_inv~,
                  n_closest_points=knn,
                  duplicate_policy=dp,
                ) {
                Err(e) => error_envelope(e)
                Ok(uk) =>
                  match
                    @pykrige.audit_uk3d(
                      uk,
                      max_loocv_rmse=lim_rmse,
                      min_loocv_r_squared=lim_r2,
                    ) {
                    Err(e) => error_envelope(e)
                    Ok(cert) =>
                      {
                        "ok": ToJson::to_json(true),
                        "schema": ToJson::to_json(SCHEMA_V1),
                        "model": ToJson::to_json(uk.model()),
                        "audit": ToJson::to_json(cert),
                      }
                  }
              }
            _ =>
              error_envelope(
                @pykrige.InvalidParameters(
                  "Unknown method '" + method_name + "'; expected ok or uk",
                ),
              )
          }
        }
      }
  }
  out.stringify()
}

///|
fn parse_csv_f64_list(
  raw : String,
  label : String,
) -> Result[Array[Double], @pykrige.KrigingError] {
  let trimmed = raw.trim().to_owned()
  if trimmed.is_empty() {
    return Err(@pykrige.InvalidInput("Empty numeric array for '" + label + "'"))
  }
  let out : Array[Double] = []
  let mut start = 0
  let n = trimmed.length()
  for i in 0..<=n {
    if i == n || trimmed[i].to_int() == 44 {
      let tok = trimmed.unsafe_substring(start~, end=i)
      match @pykrige.parse_strict_f64(tok, out.length() + 1, label) {
        Err(e) => return Err(e)
        Ok(v) => out.push(v)
      }
      start = i + 1
    }
  }
  Ok(out)
}

///|
/// Compare two snapshot prediction/variance arrays (comma-separated numbers) under tolerance `tol`.
#export_name("diff_arrays_json")
pub fn diff_arrays_json(
  base_preds_csv : String,
  base_vars_csv : String,
  cand_preds_csv : String,
  cand_vars_csv : String,
  tolerance : Double,
) -> String {
  let out : Json = match
    (
      parse_csv_f64_list(base_preds_csv, "baseline.predictions"),
      parse_csv_f64_list(base_vars_csv, "baseline.variances"),
      parse_csv_f64_list(cand_preds_csv, "candidate.predictions"),
      parse_csv_f64_list(cand_vars_csv, "candidate.variances"),
    ) {
    (Err(e), _, _, _) => error_envelope(e)
    (_, Err(e), _, _) => error_envelope(e)
    (_, _, Err(e), _) => error_envelope(e)
    (_, _, _, Err(e)) => error_envelope(e)
    (Ok(bp), Ok(bv), Ok(cp), Ok(cv)) =>
      match
        @pykrige.diff_kriging_results(
          { predictions: bp, variances: bv, },
          { predictions: cp, variances: cv, },
          tolerance~,
        ) {
        Err(e) => error_envelope(e)
        Ok(d) =>
          {
            "ok": ToJson::to_json(true),
            "schema": ToJson::to_json(SCHEMA_V1),
            "diff": ToJson::to_json(d),
          }
      }
  }
  out.stringify()
}

///|
/// Render either a 2D kriging contour+uncertainty map (`mode = "map"`) or a fitted
/// semivariogram SVG (`mode = "variogram"`) directly from 2D CSV input.
#export_name("render_svg_2d")
pub fn render_svg_2d(
  csv_text : String,
  mode : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  nx : Int32,
  ny : Int32,
  title : String,
  dup_policy : String,
) -> String {
  match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e).stringify()
    (_, Err(e), _, _) => error_envelope(e).stringify()
    (_, _, Err(e), _) => error_envelope(e).stringify()
    (_, _, _, Err(e)) => error_envelope(e).stringify()
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e).stringify()
        Ok(tbl) => {
          let m_low = mode.trim().to_lower()
          if m_low == "variogram" {
            match
              @pykrige.fit_variogram_2d(
                tbl.points,
                kind,
                nlags~,
                estimator=est,
                duplicate_policy=dp,
              ) {
              Err(e) => error_envelope(e).stringify()
              Ok(fit) =>
                match @pykrige.render_variogram_svg(fit, title~) {
                  Err(e) => error_envelope(e).stringify()
                  Ok(svg) => svg
                }
            }
          } else if m_low == "map" || m_low == "" {
            let (x0, x1, y0, y1) = compute_bounds_2d(tbl.points)
            match
              (@pykrige.linspace(x0, x1, nx), @pykrige.linspace(y0, y1, ny)) {
              (Err(e), _) => error_envelope(e).stringify()
              (_, Err(e)) => error_envelope(e).stringify()
              (Ok(xs), Ok(ys)) =>
                match method_name.trim().to_lower() {
                  "ok" | "ordinary" =>
                    match
                      @pykrige.OrdinaryKriging2D::new(
                        tbl.points,
                        variogram_kind=kind,
                        nlags~,
                        estimator=est,
                        duplicate_policy=dp,
                      ) {
                      Err(e) => error_envelope(e).stringify()
                      Ok(ok) =>
                        match
                          (ok.execute_grid(xs, ys), @pykrige.audit_ok2d(ok)) {
                          (Err(e), _) => error_envelope(e).stringify()
                          (_, Err(e)) => error_envelope(e).stringify()
                          (Ok(grid), Ok(cert)) =>
                            match
                              @pykrige.render_kriging_2d_svg(
                                grid,
                                tbl.points,
                                cert=Some(cert),
                                title~,
                              ) {
                              Err(e) => error_envelope(e).stringify()
                              Ok(svg) => svg
                            }
                        }
                    }
                  "uk" | "universal" =>
                    match
                      @pykrige.UniversalKriging2D::new(
                        tbl.points,
                        drift~,
                        variogram_kind=kind,
                        nlags~,
                        estimator=est,
                        duplicate_policy=dp,
                      ) {
                      Err(e) => error_envelope(e).stringify()
                      Ok(uk) =>
                        match
                          (uk.execute_grid(xs, ys), @pykrige.audit_uk2d(uk)) {
                          (Err(e), _) => error_envelope(e).stringify()
                          (_, Err(e)) => error_envelope(e).stringify()
                          (Ok(grid), Ok(cert)) =>
                            match
                              @pykrige.render_kriging_2d_svg(
                                grid,
                                tbl.points,
                                cert=Some(cert),
                                title~,
                              ) {
                              Err(e) => error_envelope(e).stringify()
                              Ok(svg) => svg
                            }
                        }
                    }
                  _ =>
                    error_envelope(
                      @pykrige.InvalidParameters(
                        "Unknown method '" +
                        method_name +
                        "'; expected ok or uk",
                      ),
                    ).stringify()
                }
            }
          } else {
            error_envelope(
              @pykrige.InvalidParameters(
                "Unknown SVG mode '" + mode + "'; expected map or variogram",
              ),
            ).stringify()
          }
        }
      }
  }
}

///|
/// Render a complete self-contained offline HTML5 report directly from 2D CSV input.
#export_name("render_html_2d")
pub fn render_html_2d(
  csv_text : String,
  method_name : String,
  drift_name : String,
  model_name : String,
  nlags : Int32,
  estimator_name : String,
  nx : Int32,
  ny : Int32,
  title : String,
  dup_policy : String,
) -> String {
  match
    (
      @pykrige.VariogramModelKind::parse(model_name),
      @pykrige.VariogramEstimator::parse(estimator_name),
      @pykrige.DriftKind::parse(drift_name),
      parse_dup_policy(dup_policy),
    ) {
    (Err(e), _, _, _) => error_envelope(e).stringify()
    (_, Err(e), _, _) => error_envelope(e).stringify()
    (_, _, Err(e), _) => error_envelope(e).stringify()
    (_, _, _, Err(e)) => error_envelope(e).stringify()
    (Ok(kind), Ok(est), Ok(drift), Ok(dp)) =>
      match @pykrige.parse_table_2d_csv(csv_text, duplicate_policy=dp) {
        Err(e) => error_envelope(e).stringify()
        Ok(tbl) => {
          let (x0, x1, y0, y1) = compute_bounds_2d(tbl.points)
          match (@pykrige.linspace(x0, x1, nx), @pykrige.linspace(y0, y1, ny)) {
            (Err(e), _) => error_envelope(e).stringify()
            (_, Err(e)) => error_envelope(e).stringify()
            (Ok(xs), Ok(ys)) =>
              match method_name.trim().to_lower() {
                "ok" | "ordinary" =>
                  match
                    @pykrige.OrdinaryKriging2D::new(
                      tbl.points,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e).stringify()
                    Ok(ok) =>
                      match
                        (
                          ok.fit_result(),
                          ok.execute_grid(xs, ys),
                          @pykrige.audit_ok2d(ok),
                          @pykrige.loocv_ok2d(ok),
                        ) {
                        (Some(fit), Ok(grid), Ok(cert), Ok(cv)) =>
                          match
                            @pykrige.render_html_report(
                              fit,
                              grid,
                              tbl.points,
                              cert,
                              cv,
                              title~,
                            ) {
                            Err(e) => error_envelope(e).stringify()
                            Ok(html) => html
                          }
                        (_, Err(e), _, _) => error_envelope(e).stringify()
                        (_, _, Err(e), _) => error_envelope(e).stringify()
                        (_, _, _, Err(e)) => error_envelope(e).stringify()
                        (None, _, _, _) =>
                          error_envelope(
                            @pykrige.InvalidInput(
                              "Missing variogram fit result",
                            ),
                          ).stringify()
                      }
                  }
                "uk" | "universal" =>
                  match
                    @pykrige.UniversalKriging2D::new(
                      tbl.points,
                      drift~,
                      variogram_kind=kind,
                      nlags~,
                      estimator=est,
                      duplicate_policy=dp,
                    ) {
                    Err(e) => error_envelope(e).stringify()
                    Ok(uk) =>
                      match
                        (
                          uk.fit_result(),
                          uk.execute_grid(xs, ys),
                          @pykrige.audit_uk2d(uk),
                          @pykrige.loocv_uk2d(uk),
                        ) {
                        (Some(fit), Ok(grid), Ok(cert), Ok(cv)) =>
                          match
                            @pykrige.render_html_report(
                              fit,
                              grid,
                              tbl.points,
                              cert,
                              cv,
                              title~,
                            ) {
                            Err(e) => error_envelope(e).stringify()
                            Ok(html) => html
                          }
                        (_, Err(e), _, _) => error_envelope(e).stringify()
                        (_, _, Err(e), _) => error_envelope(e).stringify()
                        (_, _, _, Err(e)) => error_envelope(e).stringify()
                        (None, _, _, _) =>
                          error_envelope(
                            @pykrige.InvalidInput(
                              "Missing variogram fit result",
                            ),
                          ).stringify()
                      }
                  }
                _ =>
                  error_envelope(
                    @pykrige.InvalidParameters(
                      "Unknown method '" + method_name + "'; expected ok or uk",
                    ),
                  ).stringify()
              }
          }
        }
      }
  }
  // Unreachable because all match branches return String
}
