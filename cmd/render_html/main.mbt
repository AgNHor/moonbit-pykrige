///|
/// Render a complete zero-dependency offline HTML5 geostatistical audit report to stdout.
fn main {
  let pts = @pykrige.synthetic_linear_trend_2d()
  let uk = @pykrige.UniversalKriging2D::new(
    pts,
    drift=RegionalLinear,
    variogram_kind=Spherical,
    nlags=6,
  ).unwrap()
  let fit = uk.fit_result().unwrap()
  let xs = @pykrige.linspace(4.0, 96.0, 24).unwrap()
  let ys = @pykrige.linspace(6.0, 95.0, 24).unwrap()
  let grid = uk.execute_grid(xs, ys).unwrap()
  let cert = @pykrige.audit_uk2d(uk).unwrap()
  let cv = @pykrige.loocv_uk2d(uk).unwrap()
  let html = @pykrige.render_html_report(
    fit,
    grid,
    pts,
    cert,
    cv,
    title="MoonBit PyKrige — Hydraulic Head Universal Kriging Report",
  ).unwrap()
  println(html)
}
