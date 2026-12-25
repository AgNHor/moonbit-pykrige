///|
/// Internal precomputed 2D anisotropy transform matching PyKrige's `_adjust_for_anisotropy`.
pub struct AnisotropyTransform2D {
  center_x : Double
  center_y : Double
  cos_a : Double
  sin_a : Double
  scaling : Double
  is_identity : Bool
}

///|
/// Internal precomputed 3D anisotropy transform matching PyKrige's 3D X->Y->Z CCW axis rotation
/// followed by Y and Z coordinate stretching.
pub struct AnisotropyTransform3D {
  center_x : Double
  center_y : Double
  center_z : Double
  r00 : Double
  r01 : Double
  r02 : Double
  r10 : Double
  r11 : Double
  r12 : Double
  r20 : Double
  r21 : Double
  r22 : Double
  scaling_y : Double
  scaling_z : Double
  is_identity : Bool
}

///|
/// Build a 2D anisotropy coordinate transform centered on the arithmetic mean of `points`.
pub fn AnisotropyTransform2D::from_points(
  points : Array[Point2D],
  aniso : Anisotropy2D,
) -> Result[AnisotropyTransform2D, KrigingError] {
  match validate_anisotropy_2d(aniso) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if points.is_empty() {
    return Err(
      InvalidInput("Cannot compute anisotropy center from empty points"),
    )
  }
  let mut sx = 0.0
  let mut sy = 0.0
  for p in points {
    sx = sx + p.x
    sy = sy + p.y
  }
  let inv = 1.0 / points.length().to_double()
  let rad = aniso.angle_deg * DEG_TO_RAD
  let is_identity = aniso.scaling == 1.0 && aniso.angle_deg == 0.0
  Ok({
    center_x: sx * inv,
    center_y: sy * inv,
    cos_a: @math.cos(rad),
    sin_a: @math.sin(rad),
    scaling: aniso.scaling,
    is_identity,
  })
}

///|
/// Transform a 2D coordinate `(x, y)` into the isotropic adjusted frame.
pub fn AnisotropyTransform2D::apply(
  self : AnisotropyTransform2D,
  x : Double,
  y : Double,
) -> (Double, Double) {
  if self.is_identity {
    return (x, y)
  }
  let dx = x - self.center_x
  let dy = y - self.center_y
  let rx = dx * self.cos_a + dy * self.sin_a
  let ry = -dx * self.sin_a + dy * self.cos_a
  (rx + self.center_x, self.scaling * ry + self.center_y)
}

///|
/// Transform an array of 2D sample points into isotropic adjusted coordinates (preserving values).
pub fn adjust_points_2d(
  points : Array[Point2D],
  aniso : Anisotropy2D,
) -> Result[(Array[Point2D], AnisotropyTransform2D), KrigingError] {
  match AnisotropyTransform2D::from_points(points, aniso) {
    Err(e) => Err(e)
    Ok(tr) => {
      let out : Array[Point2D] = Array::makei(points.length(), fn(i) {
        let (ax, ay) = tr.apply(points[i].x, points[i].y)
        { x: ax, y: ay, value: points[i].value, }
      })
      Ok((out, tr))
    }
  }
}

///|
/// Build a 3D anisotropy coordinate transform centered on the arithmetic mean of `points`.
/// Applies sequential CCW coordinate-axis rotations: X (`angle_x_deg`), then Y (`angle_y_deg`),
/// then Z (`angle_z_deg`), followed by stretching along rotated Y (`scaling_y`) and Z (`scaling_z`).
pub fn AnisotropyTransform3D::from_points(
  points : Array[Point3D],
  aniso : Anisotropy3D,
) -> Result[AnisotropyTransform3D, KrigingError] {
  match validate_anisotropy_3d(aniso) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if points.is_empty() {
    return Err(
      InvalidInput("Cannot compute 3D anisotropy center from empty points"),
    )
  }
  let mut sx = 0.0
  let mut sy = 0.0
  let mut sz = 0.0
  for p in points {
    sx = sx + p.x
    sy = sy + p.y
    sz = sz + p.z
  }
  let inv = 1.0 / points.length().to_double()
  let ax = aniso.angle_x_deg * DEG_TO_RAD
  let ay = aniso.angle_y_deg * DEG_TO_RAD
  let az = aniso.angle_z_deg * DEG_TO_RAD

  let cx = @math.cos(ax)
  let s_x = @math.sin(ax)
  let cy = @math.cos(ay)
  let s_y = @math.sin(ay)
  let cz = @math.cos(az)
  let s_z = @math.sin(az)

  // R = Rz(-az) * Ry(-ay) * Rx(-ax)
  // Compute R_yx = Ry(-ay) * Rx(-ax):
  // Ry(-ay) = [[cy, 0, -s_y], [0, 1, 0], [s_y, 0, cy]]
  // Rx(-ax) = [[1, 0, 0], [0, cx, s_x], [0, -s_x, cx]]
  let yx00 = cy
  let yx01 = s_y * s_x
  let yx02 = -s_y * cx
  let yx10 = 0.0
  let yx11 = cx
  let yx12 = s_x
  let yx20 = s_y
  let yx21 = -cy * s_x
  let yx22 = cy * cx

  // Rz(-az) = [[cz, s_z, 0], [-s_z, cz, 0], [0, 0, 1]]
  let r00 = cz * yx00 + s_z * yx10
  let r01 = cz * yx01 + s_z * yx11
  let r02 = cz * yx02 + s_z * yx12
  let r10 = -s_z * yx00 + cz * yx10
  let r11 = -s_z * yx01 + cz * yx11
  let r12 = -s_z * yx02 + cz * yx12
  let r20 = yx20
  let r21 = yx21
  let r22 = yx22

  let is_identity = aniso.scaling_y == 1.0 &&
    aniso.scaling_z == 1.0 &&
    aniso.angle_x_deg == 0.0 &&
    aniso.angle_y_deg == 0.0 &&
    aniso.angle_z_deg == 0.0

  Ok({
    center_x: sx * inv,
    center_y: sy * inv,
    center_z: sz * inv,
    r00,
    r01,
    r02,
    r10,
    r11,
    r12,
    r20,
    r21,
    r22,
    scaling_y: aniso.scaling_y,
    scaling_z: aniso.scaling_z,
    is_identity,
  })
}

///|
/// Transform a 3D coordinate `(x, y, z)` into the isotropic adjusted frame.
pub fn AnisotropyTransform3D::apply(
  self : AnisotropyTransform3D,
  x : Double,
  y : Double,
  z : Double,
) -> (Double, Double, Double) {
  if self.is_identity {
    return (x, y, z)
  }
  let dx = x - self.center_x
  let dy = y - self.center_y
  let dz = z - self.center_z
  let rx = self.r00 * dx + self.r01 * dy + self.r02 * dz
  let ry = self.r10 * dx + self.r11 * dy + self.r12 * dz
  let rz = self.r20 * dx + self.r21 * dy + self.r22 * dz
  (
    rx + self.center_x,
    self.scaling_y * ry + self.center_y,
    self.scaling_z * rz + self.center_z,
  )
}

///|
/// Transform an array of 3D sample points into isotropic adjusted coordinates (preserving values).
pub fn adjust_points_3d(
  points : Array[Point3D],
  aniso : Anisotropy3D,
) -> Result[(Array[Point3D], AnisotropyTransform3D), KrigingError] {
  match AnisotropyTransform3D::from_points(points, aniso) {
    Err(e) => Err(e)
    Ok(tr) => {
      let out : Array[Point3D] = Array::makei(points.length(), fn(i) {
        let (ax, ay, az) = tr.apply(points[i].x, points[i].y, points[i].z)
        { x: ax, y: ay, z: az, value: points[i].value, }
      })
      Ok((out, tr))
    }
  }
}
