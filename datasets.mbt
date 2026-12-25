///|
/// Canonical 5-point 2D fixture from the `GeoStat-Framework/PyKrige` quickstart documentation
/// (re-encoded factual coordinate tuples for direct 1:1 numerical parity verification).
pub fn pykrige_doc_example_2d() -> Array[Point2D] {
  [
    { x: 0.3, y: 1.2, value: 0.47, },
    { x: 1.9, y: 0.6, value: 0.56, },
    { x: 1.1, y: 3.2, value: 0.74, },
    { x: 3.3, y: 4.4, value: 1.47, },
    { x: 4.7, y: 3.8, value: 1.74, },
  ]
}

///|
/// Original 25-point analytical 2D topographic DEM elevation dataset (meters).
/// Generated from a smooth two-ridge Gaussian terrain surface for Ordinary Kriging benchmarks.
pub fn synthetic_elevation_2d() -> Array[Point2D] {
  let coords : Array[(Double, Double)] = [
    (5.0, 8.0),
    (22.0, 12.0),
    (45.0, 6.0),
    (68.0, 14.0),
    (92.0, 9.0),
    (11.0, 31.0),
    (34.0, 27.0),
    (53.0, 33.0),
    (77.0, 29.0),
    (95.0, 36.0),
    (7.0, 54.0),
    (28.0, 49.0),
    (51.0, 52.0),
    (72.0, 56.0),
    (91.0, 51.0),
    (14.0, 74.0),
    (36.0, 71.0),
    (58.0, 76.0),
    (80.0, 72.0),
    (96.0, 78.0),
    (9.0, 93.0),
    (31.0, 91.0),
    (54.0, 95.0),
    (76.0, 92.0),
    (93.0, 94.0),
  ]
  Array::makei(coords.length(), fn(i) {
    let (x, y) = coords[i]
    let dx1 = (x - 35.0) / 30.0
    let dy1 = (y - 42.0) / 26.0
    let dx2 = (x - 76.0) / 24.0
    let dy2 = (y - 72.0) / 28.0
    let elev = 120.0 +
      48.0 * @math.exp(-(dx1 * dx1 + dy1 * dy1)) +
      36.0 * @math.exp(-(dx2 * dx2 + dy2 * dy2)) +
      0.08 * x -
      0.05 * y
    { x, y, value: elev, }
  })
}

///|
/// Original 24-point 45-degree anisotropic mineral grade field (2.5x continuity along NE-SW axis).
pub fn synthetic_anisotropic_vein_2d() -> Array[Point2D] {
  let coords : Array[(Double, Double)] = [
    (10.0, 10.0),
    (25.0, 18.0),
    (40.0, 35.0),
    (55.0, 50.0),
    (70.0, 68.0),
    (85.0, 82.0),
    (15.0, 35.0),
    (30.0, 52.0),
    (48.0, 70.0),
    (65.0, 86.0),
    (35.0, 12.0),
    (52.0, 26.0),
    (72.0, 44.0),
    (88.0, 60.0),
    (8.0, 62.0),
    (22.0, 78.0),
    (42.0, 92.0),
    (60.0, 14.0),
    (78.0, 22.0),
    (92.0, 34.0),
    (28.0, 28.0),
    (46.0, 46.0),
    (64.0, 62.0),
    (80.0, 76.0),
  ]
  let c45 = 0.7071067811865476
  Array::makei(coords.length(), fn(i) {
    let (x, y) = coords[i]
    let dx = x - 50.0
    let dy = y - 50.0
    let along = (dx + dy) * c45
    let across = (-dx + dy) * c45
    let grade = 2.5 +
      6.0 * @math.exp(-(along * along / 3200.0 + across * across / 512.0))
    { x, y, value: grade, }
  })
}

///|
/// Original 20-point regional hydraulic head dataset with strong linear drift (`50 + 0.18x - 0.12y`)
/// plus correlated stationary Gaussian mound (benchmarks Universal Kriging vs Ordinary Kriging).
pub fn synthetic_linear_trend_2d() -> Array[Point2D] {
  let coords : Array[(Double, Double)] = [
    (4.0, 7.0),
    (26.0, 11.0),
    (52.0, 8.0),
    (78.0, 15.0),
    (96.0, 6.0),
    (12.0, 32.0),
    (38.0, 29.0),
    (61.0, 35.0),
    (85.0, 31.0),
    (18.0, 56.0),
    (44.0, 52.0),
    (67.0, 58.0),
    (91.0, 54.0),
    (9.0, 77.0),
    (33.0, 74.0),
    (57.0, 79.0),
    (82.0, 76.0),
    (21.0, 94.0),
    (54.0, 92.0),
    (89.0, 95.0),
  ]
  Array::makei(coords.length(), fn(i) {
    let (x, y) = coords[i]
    let dx = (x - 50.0) / 28.0
    let dy = (y - 48.0) / 28.0
    let head = 50.0 +
      0.18 * x -
      0.12 * y +
      4.5 * @math.exp(-(dx * dx + dy * dy))
    { x, y, value: head, }
  })
}

///|
/// Original 24-point 3D layered subsurface borehole sampling dataset (x, y, depth z, concentration).
pub fn synthetic_subsurface_3d() -> Array[Point3D] {
  let coords : Array[(Double, Double, Double)] = [
    (10.0, 12.0, 5.0),
    (10.0, 12.0, 25.0),
    (10.0, 12.0, 48.0),
    (48.0, 14.0, 6.0),
    (48.0, 14.0, 27.0),
    (48.0, 14.0, 46.0),
    (88.0, 16.0, 8.0),
    (88.0, 16.0, 26.0),
    (88.0, 16.0, 49.0),
    (18.0, 52.0, 7.0),
    (18.0, 52.0, 24.0),
    (18.0, 52.0, 45.0),
    (54.0, 49.0, 9.0),
    (54.0, 49.0, 28.0),
    (54.0, 49.0, 47.0),
    (86.0, 55.0, 5.0),
    (86.0, 55.0, 25.0),
    (86.0, 55.0, 48.0),
    (22.0, 88.0, 6.0),
    (22.0, 88.0, 29.0),
    (22.0, 88.0, 46.0),
    (74.0, 86.0, 8.0),
    (74.0, 86.0, 26.0),
    (74.0, 86.0, 47.0),
  ]
  Array::makei(coords.length(), fn(i) {
    let (x, y, z) = coords[i]
    let dx = (x - 52.0) / 34.0
    let dy = (y - 48.0) / 34.0
    let dz = (z - 26.0) / 15.0
    let conc = 15.0 +
      28.0 * @math.exp(-(dx * dx + dy * dy + dz * dz)) +
      0.06 * x -
      0.04 * y +
      0.15 * z
    { x, y, z, value: conc, }
  })
}

///|
/// List built-in 2D benchmark dataset names.
pub fn available_datasets_2d() -> Array[String] {
  ["elevation_2d", "anisotropic_vein_2d", "linear_trend_2d", "pykrige_doc_2d"]
}

///|
/// List built-in 3D benchmark dataset names.
pub fn available_datasets_3d() -> Array[String] {
  ["subsurface_3d"]
}

///|
/// Retrieve a built-in 2D benchmark dataset by name (fail-closed on unknown names).
pub fn dataset_2d_by_name(
  name : String,
) -> Result[Array[Point2D], KrigingError] {
  match name.trim().to_lower() {
    "elevation_2d" | "synthetic_elevation_2d" => Ok(synthetic_elevation_2d())
    "anisotropic_vein_2d" | "synthetic_anisotropic_vein_2d" =>
      Ok(synthetic_anisotropic_vein_2d())
    "linear_trend_2d" | "synthetic_linear_trend_2d" =>
      Ok(synthetic_linear_trend_2d())
    "pykrige_doc_2d" | "pykrige_doc_example_2d" => Ok(pykrige_doc_example_2d())
    _ =>
      Err(
        InvalidInput(
          "Unknown 2D dataset '" +
          name +
          "'; expected elevation_2d, anisotropic_vein_2d, linear_trend_2d, or pykrige_doc_2d",
        ),
      )
  }
}

///|
/// Retrieve a built-in 3D benchmark dataset by name (fail-closed on unknown names).
pub fn dataset_3d_by_name(
  name : String,
) -> Result[Array[Point3D], KrigingError] {
  match name.trim().to_lower() {
    "subsurface_3d" | "synthetic_subsurface_3d" | "borehole_3d" =>
      Ok(synthetic_subsurface_3d())
    _ =>
      Err(
        InvalidInput(
          "Unknown 3D dataset '" + name + "'; expected subsurface_3d",
        ),
      )
  }
}
