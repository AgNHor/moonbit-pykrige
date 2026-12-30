///|
/// Escape XML/HTML special characters so arbitrary titles and labels are safe in SVG/HTML output.
fn xml_escape(text : String) -> String {
  let sb = StringBuilder(capacity=text.length() + 16)
  for ch in text {
    match ch {
      '&' => sb.write_string("&amp;")
      '<' => sb.write_string("&lt;")
      '>' => sb.write_string("&gt;")
      '"' => sb.write_string("&quot;")
      '\'' => sb.write_string("&#39;")
      _ => sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
/// Format a finite floating-point value with `decimals` fixed fractional digits (`1..=4`).
fn fmt_fixed(v : Double, decimals : Int32) -> String {
  if !is_finite(v) {
    return "0.0"
  }
  let scale = match decimals {
    1 => 10.0
    2 => 100.0
    3 => 1000.0
    _ => 10000.0
  }
  let neg = v < 0.0
  let abs_v = if neg { -v } else { v }
  let scaled = (abs_v * scale + 0.5).to_int64()
  let denom = scale.to_int64()
  let whole = scaled / denom
  let frac = scaled % denom
  let frac_str = frac.to_string()
  let sb = StringBuilder(capacity=20)
  if neg && scaled > 0L {
    sb.write_char('-')
  }
  sb.write_string(whole.to_string())
  sb.write_char('.')
  let pad = decimals - frac_str.length()
  for _ in 0..<pad {
    sb.write_char('0')
  }
  sb.write_string(frac_str)
  sb.to_string()
}

///|
fn clamp01(t : Double) -> Double {
  if t < 0.0 {
    0.0
  } else if t > 1.0 {
    1.0
  } else {
    t
  }
}

///|
fn rgb_hex(r : Int32, g : Int32, b : Int32) -> String {
  let hex = "0123456789abcdef"
  let cl = fn(x : Int32) -> Int32 {
    if x < 0 {
      0
    } else if x > 255 {
      255
    } else {
      x
    }
  }
  let cr = cl(r)
  let cg = cl(g)
  let cb = cl(b)
  let sb = StringBuilder(capacity=7)
  sb.write_char('#')
  sb.write_char(hex[(cr >> 4) & 15].to_int().unsafe_to_char())
  sb.write_char(hex[cr & 15].to_int().unsafe_to_char())
  sb.write_char(hex[(cg >> 4) & 15].to_int().unsafe_to_char())
  sb.write_char(hex[cg & 15].to_int().unsafe_to_char())
  sb.write_char(hex[(cb >> 4) & 15].to_int().unsafe_to_char())
  sb.write_char(hex[cb & 15].to_int().unsafe_to_char())
  sb.to_string()
}

///|
fn lerp_palette(stops : Array[(Int32, Int32, Int32)], t : Double) -> String {
  let u = clamp01(t)
  let segs = stops.length() - 1
  let pos = u * segs.to_double()
  let mut idx = pos.to_int()
  if idx >= segs {
    idx = segs - 1
  }
  let frac = pos - idx.to_double()
  let (r0, g0, b0) = stops[idx]
  let (r1, g1, b1) = stops[idx + 1]
  let r = (r0.to_double() + (r1 - r0).to_double() * frac + 0.5).to_int()
  let g = (g0.to_double() + (g1 - g0).to_double() * frac + 0.5).to_int()
  let b = (b0.to_double() + (b1 - b0).to_double() * frac + 0.5).to_int()
  rgb_hex(r, g, b)
}

///|
/// Perceptually uniform Viridis-inspired color ramp for predicted field values.
fn viridis_color(t : Double) -> String {
  let stops : Array[(Int32, Int32, Int32)] = [
    (68, 1, 84),
    (59, 82, 139),
    (33, 145, 140),
    (94, 201, 98),
    (253, 231, 37),
  ]
  lerp_palette(stops, t)
}

///|
/// Warm Magma/Amber color ramp for kriging uncertainty (standard deviation).
fn uncertainty_color(t : Double) -> String {
  let stops : Array[(Int32, Int32, Int32)] = [
    (24, 18, 43),
    (114, 31, 129),
    (205, 64, 113),
    (249, 142, 9),
    (252, 245, 179),
  ]
  lerp_palette(stops, t)
}

///|
/// Format variogram model parameters as a concise label string.
fn format_model_params(model : VariogramModel) -> String {
  match model.kind {
    Linear =>
      "slope=" +
      fmt_fixed(model.params[0], 4) +
      ", nugget=" +
      fmt_fixed(model.params[1], 4)
    Power =>
      "scale=" +
      fmt_fixed(model.params[0], 4) +
      ", exp=" +
      fmt_fixed(model.params[1], 3) +
      ", nugget=" +
      fmt_fixed(model.params[2], 4)
    _ =>
      "psill=" +
      fmt_fixed(model.params[0], 3) +
      ", range=" +
      fmt_fixed(model.params[1], 3) +
      ", nugget=" +
      fmt_fixed(model.params[2], 3)
  }
}

///|
/// Render a standalone, zero-dependency SVG plot of an experimental semivariogram and its
/// fitted theoretical variogram curve (including nugget/sill/range guides and fit metrics).
pub fn render_variogram_svg(
  fit : VariogramFitResult,
  title~ : String = "MoonBit PyKrige — Fitted Semivariogram",
) -> Result[String, KrigingError] {
  let exp = fit.experimental
  let m = exp.lags.length()
  if m == 0 {
    return Err(InvalidInput("Cannot render variogram SVG with zero lags"))
  }
  let mut max_h = exp.max_distance
  let mut max_g = 0.0
  let mut max_cnt = 1
  for i in 0..<m {
    if exp.lags[i] > max_h {
      max_h = exp.lags[i]
    }
    if exp.semivariance[i] > max_g {
      max_g = exp.semivariance[i]
    }
    if exp.pair_counts[i] > max_cnt {
      max_cnt = exp.pair_counts[i]
    }
  }
  let curve_steps = 120
  let curve_h : Array[Double] = Array::makei(curve_steps + 1, fn(i) {
    max_h * i.to_double() / curve_steps.to_double()
  })
  let curve_g : Array[Double] = Array::makei(curve_steps + 1, fn(i) {
    let g = eval_variogram_unchecked(fit.model, curve_h[i])
    if g > max_g {
      max_g = g
    }
    g
  })
  if max_h <= 0.0 {
    max_h = 1.0
  }
  if max_g <= 0.0 {
    max_g = 1.0
  }
  let y_top = max_g * 1.12

  let width = 760
  let height = 430
  let px0 = 80.0
  let py0 = 68.0
  let pw = 640.0
  let ph = 285.0
  let map_x = fn(h : Double) -> Double { px0 + h / max_h * pw }
  let map_y = fn(g : Double) -> Double { py0 + ph - g / y_top * ph }

  let sb = StringBuilder(capacity=4096)
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect width=\"100%\" height=\"100%\" fill=\"#0f172a\" rx=\"10\"/>\n",
  )
  sb.write_string(
    "<text x=\"24\" y=\"32\" fill=\"#f8fafc\" font-family=\"monospace\" font-size=\"17\" font-weight=\"bold\">" +
    xml_escape(title) +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"24\" y=\"52\" fill=\"#94a3b8\" font-family=\"monospace\" font-size=\"12\">Model: " +
    xml_escape(fit.model.kind.name()) +
    " (" +
    xml_escape(format_model_params(fit.model)) +
    ") | Estimator: " +
    xml_escape(exp.estimator.name()) +
    " | R^2=" +
    fmt_fixed(fit.r_squared, 4) +
    " | RMSE=" +
    fmt_fixed(fit.rmse, 4) +
    "</text>\n",
  )

  // Plot frame & gridlines
  sb.write_string(
    "<rect x=\"" +
    fmt_fixed(px0, 1) +
    "\" y=\"" +
    fmt_fixed(py0, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"#1e293b\" stroke=\"#334155\" stroke-width=\"1.2\"/>\n",
  )
  for k in 0..<=4 {
    let frac = k.to_double() / 4.0
    let gy = py0 + ph - frac * ph
    let gv = frac * y_top
    sb.write_string(
      "<line x1=\"" +
      fmt_fixed(px0, 1) +
      "\" y1=\"" +
      fmt_fixed(gy, 1) +
      "\" x2=\"" +
      fmt_fixed(px0 + pw, 1) +
      "\" y2=\"" +
      fmt_fixed(gy, 1) +
      "\" stroke=\"#334155\" stroke-dasharray=\"3,3\" stroke-width=\"0.9\"/>\n",
    )
    sb.write_string(
      "<text x=\"" +
      fmt_fixed(px0 - 8.0, 1) +
      "\" y=\"" +
      fmt_fixed(gy + 4.0, 1) +
      "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\" text-anchor=\"end\">" +
      fmt_fixed(gv, 2) +
      "</text>\n",
    )

    let gx = px0 + frac * pw
    let hv = frac * max_h
    sb.write_string(
      "<line x1=\"" +
      fmt_fixed(gx, 1) +
      "\" y1=\"" +
      fmt_fixed(py0, 1) +
      "\" x2=\"" +
      fmt_fixed(gx, 1) +
      "\" y2=\"" +
      fmt_fixed(py0 + ph, 1) +
      "\" stroke=\"#334155\" stroke-dasharray=\"3,3\" stroke-width=\"0.9\"/>\n",
    )
    sb.write_string(
      "<text x=\"" +
      fmt_fixed(gx, 1) +
      "\" y=\"" +
      fmt_fixed(py0 + ph + 18.0, 1) +
      "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\" text-anchor=\"middle\">" +
      fmt_fixed(hv, 2) +
      "</text>\n",
    )
  }

  // Sill & range guides for bounded models
  match fit.model.kind {
    Gaussian | Spherical | Exponential | HoleEffect => {
      let sill = fit.model.params[0] + fit.model.params[2]
      let range = fit.model.params[1]
      let sy = map_y(sill)
      sb.write_string(
        "<line x1=\"" +
        fmt_fixed(px0, 1) +
        "\" y1=\"" +
        fmt_fixed(sy, 1) +
        "\" x2=\"" +
        fmt_fixed(px0 + pw, 1) +
        "\" y2=\"" +
        fmt_fixed(sy, 1) +
        "\" stroke=\"#f59e0b\" stroke-dasharray=\"6,4\" stroke-width=\"1.2\"/>\n",
      )
      if range <= max_h {
        let rx = map_x(range)
        sb.write_string(
          "<line x1=\"" +
          fmt_fixed(rx, 1) +
          "\" y1=\"" +
          fmt_fixed(py0, 1) +
          "\" x2=\"" +
          fmt_fixed(rx, 1) +
          "\" y2=\"" +
          fmt_fixed(py0 + ph, 1) +
          "\" stroke=\"#38bdf8\" stroke-dasharray=\"6,4\" stroke-width=\"1.2\"/>\n",
        )
      }
    }
    Linear | Power => ()
  }

  // Theoretical curve polyline
  sb.write_string(
    "<polyline fill=\"none\" stroke=\"#22d3ee\" stroke-width=\"2.6\" points=\"",
  )
  for i in 0..<=curve_steps {
    if i > 0 {
      sb.write_char(' ')
    }
    sb.write_string(
      fmt_fixed(map_x(curve_h[i]), 1) + "," + fmt_fixed(map_y(curve_g[i]), 1),
    )
  }
  sb.write_string("\"/>\n")

  // Experimental points scaled by pair count
  for i in 0..<m {
    let cx = map_x(exp.lags[i])
    let cy = map_y(exp.semivariance[i])
    let rad = 3.5 +
      4.5 * (exp.pair_counts[i].to_double() / max_cnt.to_double()).sqrt()
    sb.write_string(
      "<circle cx=\"" +
      fmt_fixed(cx, 1) +
      "\" cy=\"" +
      fmt_fixed(cy, 1) +
      "\" r=\"" +
      fmt_fixed(rad, 1) +
      "\" fill=\"#f97316\" stroke=\"#fff7ed\" stroke-width=\"1.2\"/>\n",
    )
  }

  // Axis labels
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(px0 + pw * 0.5, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + ph + 44.0, 1) +
    "\" fill=\"#e2e8f0\" font-family=\"monospace\" font-size=\"12\" text-anchor=\"middle\">Lag Distance h</text>\n",
  )
  sb.write_string(
    "<text x=\"22\" y=\"" +
    fmt_fixed(py0 + ph * 0.5, 1) +
    "\" fill=\"#e2e8f0\" font-family=\"monospace\" font-size=\"12\" text-anchor=\"middle\" transform=\"rotate(-90 22 " +
    fmt_fixed(py0 + ph * 0.5, 1) +
    ")\">Semivariance gamma(h)</text>\n",
  )
  sb.write_string("</svg>\n")
  Ok(sb.to_string())
}

///|
/// Emit marching-squares contour line segments for a single iso-level across a 2D scalar grid.
fn append_contour_segments(
  sb : StringBuilder,
  values : Array[Double],
  nx : Int32,
  ny : Int32,
  level : Double,
  px0 : Double,
  py0 : Double,
  pw : Double,
  ph : Double,
) -> Unit {
  if nx < 2 || ny < 2 {
    return
  }
  let dx = pw / (nx - 1).to_double()
  let dy = ph / (ny - 1).to_double()
  let interp = fn(v0 : Double, v1 : Double) -> Double {
    let d = v1 - v0
    if abs_f64(d) <= 1.0e-15 {
      0.5
    } else {
      clamp01((level - v0) / d)
    }
  }
  for iy in 0..<(ny - 1) {
    for ix in 0..<(nx - 1) {
      let v00 = values[iy * nx + ix]
      let v10 = values[iy * nx + (ix + 1)]
      let v11 = values[(iy + 1) * nx + (ix + 1)]
      let v01 = values[(iy + 1) * nx + ix]
      let x0 = px0 + ix.to_double() * dx
      let x1 = x0 + dx
      // y increases upward in spatial coordinates -> flip for SVG y-down
      let y0 = py0 + ph - iy.to_double() * dy
      let y1 = y0 - dy

      let pts : Array[(Double, Double)] = []
      if (v00 < level && v10 >= level) || (v00 >= level && v10 < level) {
        let t = interp(v00, v10)
        pts.push((x0 + t * (x1 - x0), y0))
      }
      if (v10 < level && v11 >= level) || (v10 >= level && v11 < level) {
        let t = interp(v10, v11)
        pts.push((x1, y0 + t * (y1 - y0)))
      }
      if (v01 < level && v11 >= level) || (v01 >= level && v11 < level) {
        let t = interp(v01, v11)
        pts.push((x0 + t * (x1 - x0), y1))
      }
      if (v00 < level && v01 >= level) || (v00 >= level && v01 < level) {
        let t = interp(v00, v01)
        pts.push((x0, y0 + t * (y1 - y0)))
      }
      if pts.length() == 2 {
        let (ax, ay) = pts[0]
        let (bx, by) = pts[1]
        sb.write_string(
          "<line x1=\"" +
          fmt_fixed(ax, 1) +
          "\" y1=\"" +
          fmt_fixed(ay, 1) +
          "\" x2=\"" +
          fmt_fixed(bx, 1) +
          "\" y2=\"" +
          fmt_fixed(by, 1) +
          "\" stroke=\"#ffffff\" stroke-opacity=\"0.65\" stroke-width=\"1.0\"/>\n",
        )
      } else if pts.length() == 4 {
        let (ax, ay) = pts[0]
        let (bx, by) = pts[1]
        let (cx, cy) = pts[2]
        let (ex, ey) = pts[3]
        sb.write_string(
          "<line x1=\"" +
          fmt_fixed(ax, 1) +
          "\" y1=\"" +
          fmt_fixed(ay, 1) +
          "\" x2=\"" +
          fmt_fixed(bx, 1) +
          "\" y2=\"" +
          fmt_fixed(by, 1) +
          "\" stroke=\"#ffffff\" stroke-opacity=\"0.65\" stroke-width=\"1.0\"/>\n",
        )
        sb.write_string(
          "<line x1=\"" +
          fmt_fixed(cx, 1) +
          "\" y1=\"" +
          fmt_fixed(cy, 1) +
          "\" x2=\"" +
          fmt_fixed(ex, 1) +
          "\" y2=\"" +
          fmt_fixed(ey, 1) +
          "\" stroke=\"#ffffff\" stroke-opacity=\"0.65\" stroke-width=\"1.0\"/>\n",
        )
      }
    }
  }
}

///|
/// Render a standalone, zero-dependency dual-panel SVG figure showing:
/// - Left: 2D kriging prediction surface `z*(x, y)` (Viridis heatmap + marching-squares contours + stations)
/// - Right: 2D kriging uncertainty standard deviation `sqrt(ss(x, y))` (Magma heatmap + stations)
/// with calibrated colorbars and optional `KrigingAuditCertificate` badge.
pub fn render_kriging_2d_svg(
  grid : Grid2DResult,
  points : Array[Point2D],
  cert~ : KrigingAuditCertificate? = None,
  title~ : String = "MoonBit PyKrige — 2D Kriging Prediction & Uncertainty",
) -> Result[String, KrigingError] {
  if grid.nx <= 0 ||
    grid.ny <= 0 ||
    grid.z.length() != grid.nx * grid.ny ||
    grid.ss.length() != grid.nx * grid.ny {
    return Err(InvalidInput("Invalid Grid2DResult dimensions for SVG export"))
  }
  let total = grid.nx * grid.ny
  let stds : Array[Double] = Array::makei(total, fn(i) {
    let v = grid.ss[i]
    if v > 0.0 {
      v.sqrt()
    } else {
      0.0
    }
  })

  let mut z_min = grid.z[0]
  let mut z_max = grid.z[0]
  let mut s_min = stds[0]
  let mut s_max = stds[0]
  for i in 0..<total {
    if grid.z[i] < z_min {
      z_min = grid.z[i]
    }
    if grid.z[i] > z_max {
      z_max = grid.z[i]
    }
    if stds[i] < s_min {
      s_min = stds[i]
    }
    if stds[i] > s_max {
      s_max = stds[i]
    }
  }
  let z_span = if z_max - z_min > 1.0e-12 { z_max - z_min } else { 1.0 }
  let s_span = if s_max - s_min > 1.0e-12 { s_max - s_min } else { 1.0 }

  let x_min = grid.xs[0]
  let x_max = grid.xs[grid.nx - 1]
  let y_min = grid.ys[0]
  let y_max = grid.ys[grid.ny - 1]
  let x_span = if abs_f64(x_max - x_min) > 1.0e-12 {
    x_max - x_min
  } else {
    1.0
  }
  let y_span = if abs_f64(y_max - y_min) > 1.0e-12 {
    y_max - y_min
  } else {
    1.0
  }

  let width = 1140
  let height = 560
  let py0 = 96.0
  let pw = 420.0
  let ph = 380.0
  let left_x0 = 68.0
  let right_x0 = 612.0
  let cell_w = pw / grid.nx.to_double()
  let cell_h = ph / grid.ny.to_double()

  let sb = StringBuilder(capacity=16384)
  sb.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\">\n",
  )
  sb.write_string(
    "<rect width=\"100%\" height=\"100%\" fill=\"#0f172a\" rx=\"10\"/>\n",
  )
  sb.write_string(
    "<text x=\"24\" y=\"34\" fill=\"#f8fafc\" font-family=\"monospace\" font-size=\"18\" font-weight=\"bold\">" +
    xml_escape(title) +
    "</text>\n",
  )

  match cert {
    Some(c) => {
      let badge_bg = if c.certified { "#065f46" } else { "#991b1b" }
      let badge_txt = if c.certified { "CERTIFIED" } else { "AUDIT FAILED" }
      sb.write_string(
        "<rect x=\"960\" y=\"14\" width=\"156\" height=\"28\" rx=\"6\" fill=\"" +
        badge_bg +
        "\"/>\n",
      )
      sb.write_string(
        "<text x=\"1038\" y=\"33\" fill=\"#ffffff\" font-family=\"monospace\" font-size=\"13\" font-weight=\"bold\" text-anchor=\"middle\">" +
        badge_txt +
        "</text>\n",
      )
      sb.write_string(
        "<text x=\"24\" y=\"56\" fill=\"#94a3b8\" font-family=\"monospace\" font-size=\"12\">Method: " +
        xml_escape(c.kriging_method) +
        " | Model: " +
        xml_escape(c.variogram_model) +
        " | Samples: " +
        c.sample_count.to_string() +
        " | LOOCV RMSE=" +
        fmt_fixed(c.loocv_rmse, 4) +
        " | R^2=" +
        fmt_fixed(c.loocv_r_squared, 4) +
        " | SHA256=" +
        c.input_sha256_hex.unsafe_substring(start=0, end=12) +
        "</text>\n",
      )
    }
    None =>
      sb.write_string(
        "<text x=\"24\" y=\"56\" fill=\"#94a3b8\" font-family=\"monospace\" font-size=\"12\">Grid: " +
        grid.nx.to_string() +
        " x " +
        grid.ny.to_string() +
        " | Observations: " +
        points.length().to_string() +
        " | z* range: [" +
        fmt_fixed(z_min, 2) +
        ", " +
        fmt_fixed(z_max, 2) +
        "]</text>\n",
      )
  }

  // Panel headers
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(left_x0, 1) +
    "\" y=\"84\" fill=\"#e2e8f0\" font-family=\"monospace\" font-size=\"13\" font-weight=\"bold\">Predicted Field z*(x, y) + Iso-Contours</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(right_x0, 1) +
    "\" y=\"84\" fill=\"#e2e8f0\" font-family=\"monospace\" font-size=\"13\" font-weight=\"bold\">Kriging Uncertainty sigma(x, y) = sqrt(ss)</text>\n",
  )

  // Left & Right heatmap cells (spatial y increases upwards)
  for iy in 0..<grid.ny {
    let ry = py0 + ph - (iy + 1).to_double() * cell_h
    for ix in 0..<grid.nx {
      let idx = iy * grid.nx + ix
      let lx = left_x0 + ix.to_double() * cell_w
      let rx = right_x0 + ix.to_double() * cell_w
      let tz = (grid.z[idx] - z_min) / z_span
      let ts = (stds[idx] - s_min) / s_span
      sb.write_string(
        "<rect x=\"" +
        fmt_fixed(lx, 1) +
        "\" y=\"" +
        fmt_fixed(ry, 1) +
        "\" width=\"" +
        fmt_fixed(cell_w + 0.6, 1) +
        "\" height=\"" +
        fmt_fixed(cell_h + 0.6, 1) +
        "\" fill=\"" +
        viridis_color(tz) +
        "\"/>\n",
      )
      sb.write_string(
        "<rect x=\"" +
        fmt_fixed(rx, 1) +
        "\" y=\"" +
        fmt_fixed(ry, 1) +
        "\" width=\"" +
        fmt_fixed(cell_w + 0.6, 1) +
        "\" height=\"" +
        fmt_fixed(cell_h + 0.6, 1) +
        "\" fill=\"" +
        uncertainty_color(ts) +
        "\"/>\n",
      )
    }
  }

  // 6 marching-squares contour levels on left prediction panel
  for k in 1..<=6 {
    let level = z_min + z_span * k.to_double() / 7.0
    append_contour_segments(
      sb,
      grid.z,
      grid.nx,
      grid.ny,
      level,
      left_x0,
      py0,
      pw,
      ph,
    )
  }

  // Overlay observation pins on both panels
  for p in points {
    let tx = (p.x - x_min) / x_span
    let ty = (p.y - y_min) / y_span
    if tx >= -0.02 && tx <= 1.02 && ty >= -0.02 && ty <= 1.02 {
      let lx = left_x0 + clamp01(tx) * pw
      let rx = right_x0 + clamp01(tx) * pw
      let cy = py0 + ph - clamp01(ty) * ph
      sb.write_string(
        "<circle cx=\"" +
        fmt_fixed(lx, 1) +
        "\" cy=\"" +
        fmt_fixed(cy, 1) +
        "\" r=\"3.6\" fill=\"#ffffff\" stroke=\"#0f172a\" stroke-width=\"1.2\"/>\n",
      )
      sb.write_string(
        "<circle cx=\"" +
        fmt_fixed(rx, 1) +
        "\" cy=\"" +
        fmt_fixed(cy, 1) +
        "\" r=\"3.6\" fill=\"#38bdf8\" stroke=\"#0f172a\" stroke-width=\"1.2\"/>\n",
      )
    }
  }

  // Frames & colorbars
  sb.write_string(
    "<rect x=\"" +
    fmt_fixed(left_x0, 1) +
    "\" y=\"" +
    fmt_fixed(py0, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"none\" stroke=\"#cbd5e1\" stroke-width=\"1.2\"/>\n",
  )
  sb.write_string(
    "<rect x=\"" +
    fmt_fixed(right_x0, 1) +
    "\" y=\"" +
    fmt_fixed(py0, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"none\" stroke=\"#cbd5e1\" stroke-width=\"1.2\"/>\n",
  )

  let cb_steps = 40
  let cb_h = ph / cb_steps.to_double()
  for k in 0..<cb_steps {
    let t = k.to_double() / (cb_steps - 1).to_double()
    let cy = py0 + ph - (k + 1).to_double() * cb_h
    sb.write_string(
      "<rect x=\"" +
      fmt_fixed(left_x0 + pw + 12.0, 1) +
      "\" y=\"" +
      fmt_fixed(cy, 1) +
      "\" width=\"16\" height=\"" +
      fmt_fixed(cb_h + 0.6, 1) +
      "\" fill=\"" +
      viridis_color(t) +
      "\"/>\n",
    )
    sb.write_string(
      "<rect x=\"" +
      fmt_fixed(right_x0 + pw + 12.0, 1) +
      "\" y=\"" +
      fmt_fixed(cy, 1) +
      "\" width=\"16\" height=\"" +
      fmt_fixed(cb_h + 0.6, 1) +
      "\" fill=\"" +
      uncertainty_color(t) +
      "\"/>\n",
    )
  }
  // Colorbar min/mid/max labels
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(left_x0 + pw + 34.0, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + 10.0, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\">" +
    fmt_fixed(z_max, 2) +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(left_x0 + pw + 34.0, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + ph, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\">" +
    fmt_fixed(z_min, 2) +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(right_x0 + pw + 34.0, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + 10.0, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\">" +
    fmt_fixed(s_max, 2) +
    "</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(right_x0 + pw + 34.0, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + ph, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\">" +
    fmt_fixed(s_min, 2) +
    "</text>\n",
  )

  // Axis range footers
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(left_x0 + pw * 0.5, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + ph + 28.0, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\" text-anchor=\"middle\">X: [" +
    fmt_fixed(x_min, 1) +
    ", " +
    fmt_fixed(x_max, 1) +
    "] | Y: [" +
    fmt_fixed(y_min, 1) +
    ", " +
    fmt_fixed(y_max, 1) +
    "]</text>\n",
  )
  sb.write_string(
    "<text x=\"" +
    fmt_fixed(right_x0 + pw * 0.5, 1) +
    "\" y=\"" +
    fmt_fixed(py0 + ph + 28.0, 1) +
    "\" fill=\"#cbd5e1\" font-family=\"monospace\" font-size=\"11\" text-anchor=\"middle\">White/Cyan dots = sample stations (exact sigma=0 when exact_values=true)</text>\n",
  )
  sb.write_string("</svg>\n")
  Ok(sb.to_string())
}

///|
/// Render a self-contained, zero-external-dependency offline HTML5 geostatistical audit report
/// embedding the fitted semivariogram SVG, dual-panel 2D kriging prediction & uncertainty SVG,
/// mathematical audit invariants, and Leave-One-Out Cross-Validation residual table.
pub fn render_html_report(
  fit : VariogramFitResult,
  grid : Grid2DResult,
  points : Array[Point2D],
  cert : KrigingAuditCertificate,
  loocv : LoocvResult,
  title~ : String = "MoonBit PyKrige — Geostatistical Interpolation & Audit Report",
) -> Result[String, KrigingError] {
  let vario_svg = match
    render_variogram_svg(fit, title=title + " (Semivariogram)") {
    Err(e) => return Err(e)
    Ok(s) => s
  }
  let map_svg = match
    render_kriging_2d_svg(grid, points, cert=Some(cert), title~) {
    Err(e) => return Err(e)
    Ok(s) => s
  }
  let badge_cls = if cert.certified { "badge-pass" } else { "badge-fail" }
  let badge_label = if cert.certified { "CERTIFIED" } else { "AUDIT FAILED" }

  let sb = StringBuilder(capacity=24576)
  sb.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  sb.write_string("<meta charset=\"utf-8\"/>\n")
  sb.write_string(
    "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"/>\n",
  )
  sb.write_string("<title>" + xml_escape(title) + "</title>\n")
  sb.write_string(
    "<style>body{margin:0;padding:24px;background:#0b1120;color:#e2e8f0;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;line-height:1.5}.wrap{max-width:1200px;margin:0 auto}.hdr{display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid #334155;padding-bottom:14px;margin-bottom:20px}.badge-pass{background:#065f46;color:#ecfdf5;padding:6px 14px;border-radius:6px;font-weight:700}.badge-fail{background:#991b1b;color:#fef2f2;padding:6px 14px;border-radius:6px;font-weight:700}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:12px;margin-bottom:22px}.card{background:#111827;border:1px solid #1f2937;border-radius:8px;padding:12px 14px}.card .k{color:#94a3b8;font-size:12px}.card .v{color:#f8fafc;font-size:18px;font-weight:700;margin-top:4px}.panel{background:#111827;border:1px solid #1f2937;border-radius:10px;padding:16px;margin-bottom:20px;overflow-x:auto}table{width:100%;border-collapse:collapse;font-size:12px}th,td{border-bottom:1px solid #1f2937;padding:6px 8px;text-align:right}th{color:#94a3b8;text-align:right}td:first-child,th:first-child{text-align:left}</style>\n",
  )
  sb.write_string("</head>\n<body>\n<div class=\"wrap\">\n")
  sb.write_string(
    "<div class=\"hdr\"><div><h1 style=\"margin:0;font-size:20px\">" +
    xml_escape(title) +
    "</h1><div style=\"color:#94a3b8;font-size:12px\">Method: " +
    xml_escape(cert.kriging_method) +
    " | Variogram: " +
    xml_escape(cert.variogram_model) +
    " (" +
    xml_escape(format_model_params(fit.model)) +
    ") | Input SHA-256: " +
    cert.input_sha256_hex +
    "</div></div><span class=\"" +
    badge_cls +
    "\">" +
    badge_label +
    "</span></div>\n",
  )

  sb.write_string("<div class=\"grid\">\n")
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">Samples</div><div class=\"v\">" +
    cert.sample_count.to_string() +
    "</div></div>\n",
  )
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">LOOCV RMSE</div><div class=\"v\">" +
    fmt_fixed(loocv.rmse, 4) +
    "</div></div>\n",
  )
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">LOOCV R^2</div><div class=\"v\">" +
    fmt_fixed(loocv.r_squared, 4) +
    "</div></div>\n",
  )
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">LOOCV MSDR</div><div class=\"v\">" +
    fmt_fixed(loocv.msdr, 4) +
    "</div></div>\n",
  )
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">Max |sum(w)-1|</div><div class=\"v\">" +
    cert.max_weight_sum_err.to_string() +
    "</div></div>\n",
  )
  sb.write_string(
    "<div class=\"card\"><div class=\"k\">Max Exact Node Err</div><div class=\"v\">" +
    cert.max_exact_value_err.to_string() +
    "</div></div>\n",
  )
  sb.write_string("</div>\n")

  sb.write_string(
    "<div class=\"panel\"><h2 style=\"margin-top:0;font-size:15px\">1. 2D Kriging Prediction &amp; Uncertainty Surface</h2>\n" +
    map_svg +
    "</div>\n",
  )
  sb.write_string(
    "<div class=\"panel\"><h2 style=\"margin-top:0;font-size:15px\">2. Experimental &amp; Fitted Theoretical Semivariogram</h2>\n" +
    vario_svg +
    "</div>\n",
  )

  sb.write_string(
    "<div class=\"panel\"><h2 style=\"margin-top:0;font-size:15px\">3. Leave-One-Out Cross-Validation (LOOCV) Residuals</h2>\n",
  )
  sb.write_string(
    "<table><thead><tr><th>#</th><th>X</th><th>Y</th><th>Observed</th><th>Predicted</th><th>Residual</th><th>Kriging Var</th></tr></thead><tbody>\n",
  )
  let limit = if loocv.count < points.length() {
    loocv.count
  } else {
    points.length()
  }
  for i in 0..<limit {
    sb.write_string(
      "<tr><td>" +
      (i + 1).to_string() +
      "</td><td>" +
      fmt_fixed(points[i].x, 3) +
      "</td><td>" +
      fmt_fixed(points[i].y, 3) +
      "</td><td>" +
      fmt_fixed(loocv.observed[i], 4) +
      "</td><td>" +
      fmt_fixed(loocv.predicted[i], 4) +
      "</td><td>" +
      fmt_fixed(loocv.residuals[i], 4) +
      "</td><td>" +
      fmt_fixed(loocv.variances[i], 4) +
      "</td></tr>\n",
    )
  }
  sb.write_string("</tbody></table></div>\n")
  sb.write_string("</div>\n</body>\n</html>\n")
  Ok(sb.to_string())
}
