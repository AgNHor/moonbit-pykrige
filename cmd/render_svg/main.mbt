///|
/// Render a dual-panel 2D kriging prediction + uncertainty SVG map with contours to stdout.
fn main {
  let pts = @pykrige.synthetic_elevation_2d()
  let ok = @pykrige.OrdinaryKriging2D::new(
    pts,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let xs = @pykrige.linspace(5.0, 95.0, 28).unwrap()
  let ys = @pykrige.linspace(5.0, 95.0, 28).unwrap()
  let grid = ok.execute_grid(xs, ys).unwrap()
  let cert = @pykrige.audit_ok2d(ok).unwrap()
  let svg = @pykrige.render_kriging_2d_svg(
    grid,
    pts,
    cert=Some(cert),
    title="MoonBit PyKrige — Synthetic 2D Elevation DEM (Spherical OK)",
  ).unwrap()
  println(svg)
}
