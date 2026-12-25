///|
/// Parsed 2D geo-table result carrying normalized meter coordinates and declared source unit.
#derive(Debug, Eq, ToJson)
pub(all) struct ParsedTable2D {
  points : Array[Point2D]
  coord_unit : CoordUnit
  scale_to_meters : Double
}

///|
/// Parsed 3D geo-table result carrying normalized meter coordinates and declared source unit.
#derive(Debug, Eq, ToJson)
pub(all) struct ParsedTable3D {
  points : Array[Point3D]
  coord_unit : CoordUnit
  scale_to_meters : Double
}

///|
/// Strip leading UTF-8 BOM (`U+FEFF`) if present.
fn strip_utf8_bom(text : String) -> String {
  if text.length() > 0 && text[0].to_int() == 0xFEFF {
    text.unsafe_substring(start=1, end=text.length())
  } else {
    text
  }
}

///|
/// Split text on LF/CRLF line endings into individual trimmed-CR lines.
fn split_lines_crlf(text : String) -> Array[String] {
  let clean = strip_utf8_bom(text)
  let out : Array[String] = []
  let mut start = 0
  let n = clean.length()
  let mut i = 0
  while i < n {
    let cu = clean[i].to_int()
    if cu == 10 { // '\n'
      let end_idx = if i > start && clean[i - 1].to_int() == 13 {
        i - 1
      } else {
        i
      }
      out.push(clean.unsafe_substring(start~, end=end_idx))
      start = i + 1
    }
    i = i + 1
  }
  if start <= n {
    let end_idx = if n > start && clean[n - 1].to_int() == 13 {
      n - 1
    } else {
      n
    }
    out.push(clean.unsafe_substring(start~, end=end_idx))
  }
  out
}

///|
/// Split a data line by comma or semicolon (or whitespace if no delimiter present).
fn split_csv_fields(line : String) -> Array[String] {
  let has_comma = line.contains(",")
  let has_semi = !has_comma && line.contains(";")
  let fields : Array[String] = []
  if has_comma || has_semi {
    let sep = if has_comma { 44 } else { 59 } // ',' or ';'
    let mut start = 0
    let n = line.length()
    for i in 0..<n {
      if line[i].to_int() == sep {
        fields.push(line.unsafe_substring(start~, end=i).trim().to_owned())
        start = i + 1
      }
    }
    fields.push(line.unsafe_substring(start~, end=n).trim().to_owned())
  } else {
    let n = line.length()
    let mut i = 0
    while i < n {
      while i < n && (line[i].to_int() == 32 || line[i].to_int() == 9) {
        i = i + 1
      }
      if i >= n {
        break
      }
      let start = i
      while i < n && line[i].to_int() != 32 && line[i].to_int() != 9 {
        i = i + 1
      }
      fields.push(line.unsafe_substring(start~, end=i))
    }
  }
  fields
}

///|
/// Parse a strict finite floating-point token (supports optional Fortran `D`/`d` exponent).
/// Fails closed on empty string, NaN, Inf, or trailing non-numeric characters.
pub fn parse_strict_f64(
  token : String,
  line_no : Int32,
  field_name : String,
) -> Result[Double, KrigingError] {
  let t = token.trim().to_owned()
  if t.is_empty() {
    return Err(
      ParseError(line_no, "Empty numeric field for '" + field_name + "'"),
    )
  }
  let low = t.to_lower()
  if low == "nan" ||
    low == "+nan" ||
    low == "-nan" ||
    low == "inf" ||
    low == "+inf" ||
    low == "-inf" ||
    low == "infinity" ||
    low == "+infinity" ||
    low == "-infinity" {
    return Err(
      ParseError(
        line_no,
        "Non-finite literal '" + t + "' rejected for '" + field_name + "'",
      ),
    )
  }
  // Normalize Fortran D/d exponent (e.g. 1.25D+02 -> 1.25e+02)
  let sb = StringBuilder(capacity=t.length())
  for ch in t {
    if ch == 'D' || ch == 'd' {
      sb.write_char('e')
    } else {
      sb.write_char(ch)
    }
  }
  let normalized = sb.to_string()
  let parsed : Result[Double, Error] = Ok(@string.parse_double(normalized)) catch {
    e => Err(e)
  }
  match parsed {
    Err(_) =>
      Err(
        ParseError(
          line_no,
          "Invalid floating-point value '" + t + "' for '" + field_name + "'",
        ),
      )
    Ok(v) =>
      if !is_finite(v) {
        Err(
          ParseError(
            line_no,
            "Overflow/non-finite float '" + t + "' for '" + field_name + "'",
          ),
        )
      } else {
        Ok(v)
      }
  }
}

///|
/// Parse a `# KEY: VALUE` directive line strictly (fail-closed on unknown directives or units).
/// Plain free-form comments without `:` are permitted as metadata notes.
fn parse_directive_line(
  trimmed : String,
  line_no : Int32,
  current_unit : CoordUnit,
) -> Result[CoordUnit, KrigingError] {
  // trimmed starts with '#'
  let body = trimmed
    .unsafe_substring(start=1, end=trimmed.length())
    .trim()
    .to_owned()
  if body.is_empty() {
    return Ok(current_unit)
  }
  // Find ':' separator
  let mut colon_idx = -1
  for i in 0..<body.length() {
    if body[i].to_int() == 58 { // ':'
      colon_idx = i
      break
    }
  }
  if colon_idx < 0 {
    return Ok(current_unit)
  }
  let raw_key = body
    .unsafe_substring(start=0, end=colon_idx)
    .trim()
    .to_upper()
    .to_owned()
  let raw_val = body
    .unsafe_substring(start=colon_idx + 1, end=body.length())
    .trim()
    .to_owned()
  if raw_key == "UNIT" || raw_key == "COORD_UNIT" || raw_key == "UNITS" {
    match CoordUnit::parse(raw_val) {
      Ok(u) => Ok(u)
      Err(_) =>
        Err(
          ParseError(
            line_no,
            "Unsupported coordinate unit directive '# " +
            raw_key +
            ": " +
            raw_val +
            "' (expected M, KM, CM, or FT)",
          ),
        )
    }
  } else if raw_key == "CRS" ||
    raw_key == "NAME" ||
    raw_key == "SOURCE" ||
    raw_key == "DESCRIPTION" ||
    raw_key == "VALUE_UNIT" {
    if raw_val.is_empty() {
      Err(
        ParseError(
          line_no,
          "Empty value for metadata directive '# " + raw_key + ":'",
        ),
      )
    } else {
      Ok(current_unit)
    }
  } else {
    Err(
      ParseError(
        line_no,
        "Unsupported semantic directive '# " +
        raw_key +
        ": " +
        raw_val +
        "' (fail-closed parser rejects unrecognized directives)",
      ),
    )
  }
}

///|
/// Return `true` if `fields` looks like a textual CSV header row (starts with an alphabetic token).
fn is_header_row(fields : Array[String]) -> Bool {
  if fields.is_empty() {
    return false
  }
  let first = fields[0].trim().to_owned()
  if first.is_empty() {
    return false
  }
  let c0 = first[0].to_int()
  (c0 >= 65 && c0 <= 90) || (c0 >= 97 && c0 <= 122) || c0 == 95
}

///|
/// Strictly parse a 2D geo-table CSV (`x, y, value`) with UTF-8 BOM/CRLF support,
/// `# UNIT: M|KM|CM|FT` physical coordinate normalization, and 1-based line diagnostics.
pub fn parse_table_2d_csv(
  text : String,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ParsedTable2D, KrigingError] {
  let lines = split_lines_crlf(text)
  let mut coord_unit = Meters
  let mut seen_data_or_header = false
  let raw_points : Array[Point2D] = []

  for idx in 0..<lines.length() {
    let line_no = idx + 1
    let trimmed = lines[idx].trim().to_owned()
    if trimmed.is_empty() {
      continue
    }
    if trimmed.has_prefix("#") {
      match parse_directive_line(trimmed, line_no, coord_unit) {
        Err(e) => return Err(e)
        Ok(u) => {
          coord_unit = u
          continue
        }
      }
    }
    let fields = split_csv_fields(trimmed)
    if fields.length() != 3 {
      return Err(
        ParseError(
          line_no,
          "Expected 3 columns (x, y, value) for 2D CSV, found " +
          fields.length().to_string(),
        ),
      )
    }
    if !seen_data_or_header && is_header_row(fields) {
      seen_data_or_header = true
      continue
    }
    seen_data_or_header = true
    let x = match parse_strict_f64(fields[0], line_no, "x") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let y = match parse_strict_f64(fields[1], line_no, "y") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let value = match parse_strict_f64(fields[2], line_no, "value") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let scale = coord_unit.to_meters_factor()
    raw_points.push({ x: x * scale, y: y * scale, value, })
  }

  if raw_points.is_empty() {
    return Err(ParseError(1, "No valid 2D data rows found in CSV input"))
  }
  match prepare_points_2d(raw_points, min_required=2, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(pts) =>
      Ok({
        points: pts,
        coord_unit,
        scale_to_meters: coord_unit.to_meters_factor(),
      })
  }
}

///|
/// Convenience wrapper returning only the normalized `Array[Point2D]`.
pub fn parse_points_2d_csv(
  text : String,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point2D], KrigingError] {
  match parse_table_2d_csv(text, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(t) => Ok(t.points)
  }
}

///|
/// Strictly parse a 3D geo-table CSV (`x, y, z, value`) with UTF-8 BOM/CRLF support,
/// `# UNIT: M|KM|CM|FT` physical coordinate normalization, and 1-based line diagnostics.
pub fn parse_table_3d_csv(
  text : String,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ParsedTable3D, KrigingError] {
  let lines = split_lines_crlf(text)
  let mut coord_unit = Meters
  let mut seen_data_or_header = false
  let raw_points : Array[Point3D] = []

  for idx in 0..<lines.length() {
    let line_no = idx + 1
    let trimmed = lines[idx].trim().to_owned()
    if trimmed.is_empty() {
      continue
    }
    if trimmed.has_prefix("#") {
      match parse_directive_line(trimmed, line_no, coord_unit) {
        Err(e) => return Err(e)
        Ok(u) => {
          coord_unit = u
          continue
        }
      }
    }
    let fields = split_csv_fields(trimmed)
    if fields.length() != 4 {
      return Err(
        ParseError(
          line_no,
          "Expected 4 columns (x, y, z, value) for 3D CSV, found " +
          fields.length().to_string(),
        ),
      )
    }
    if !seen_data_or_header && is_header_row(fields) {
      seen_data_or_header = true
      continue
    }
    seen_data_or_header = true
    let x = match parse_strict_f64(fields[0], line_no, "x") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let y = match parse_strict_f64(fields[1], line_no, "y") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let z = match parse_strict_f64(fields[2], line_no, "z") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let value = match parse_strict_f64(fields[3], line_no, "value") {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    let scale = coord_unit.to_meters_factor()
    raw_points.push({ x: x * scale, y: y * scale, z: z * scale, value, })
  }

  if raw_points.is_empty() {
    return Err(ParseError(1, "No valid 3D data rows found in CSV input"))
  }
  match prepare_points_3d(raw_points, min_required=2, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(pts) =>
      Ok({
        points: pts,
        coord_unit,
        scale_to_meters: coord_unit.to_meters_factor(),
      })
  }
}

///|
/// Convenience wrapper returning only the normalized `Array[Point3D]`.
pub fn parse_points_3d_csv(
  text : String,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point3D], KrigingError] {
  match parse_table_3d_csv(text, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(t) => Ok(t.points)
  }
}

///|
/// Serialize 2D observations to a canonical CSV table with `# UNIT: M` header.
pub fn format_points_2d_csv(
  points : Array[Point2D],
  coord_unit~ : CoordUnit = Meters,
) -> String {
  let inv = 1.0 / coord_unit.to_meters_factor()
  let unit_str = match coord_unit {
    Meters => "M"
    Kilometers => "KM"
    Centimeters => "CM"
    Feet => "FT"
  }
  let sb = StringBuilder(capacity=points.length() * 36 + 48)
  sb.write_string("# UNIT: " + unit_str + "\n")
  sb.write_string("x,y,value\n")
  for p in points {
    sb.write_string((p.x * inv).to_string())
    sb.write_char(',')
    sb.write_string((p.y * inv).to_string())
    sb.write_char(',')
    sb.write_string(p.value.to_string())
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
/// Serialize 3D observations to a canonical CSV table with `# UNIT: M` header.
pub fn format_points_3d_csv(
  points : Array[Point3D],
  coord_unit~ : CoordUnit = Meters,
) -> String {
  let inv = 1.0 / coord_unit.to_meters_factor()
  let unit_str = match coord_unit {
    Meters => "M"
    Kilometers => "KM"
    Centimeters => "CM"
    Feet => "FT"
  }
  let sb = StringBuilder(capacity=points.length() * 48 + 48)
  sb.write_string("# UNIT: " + unit_str + "\n")
  sb.write_string("x,y,z,value\n")
  for p in points {
    sb.write_string((p.x * inv).to_string())
    sb.write_char(',')
    sb.write_string((p.y * inv).to_string())
    sb.write_char(',')
    sb.write_string((p.z * inv).to_string())
    sb.write_char(',')
    sb.write_string(p.value.to_string())
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
/// Generate `count` linearly spaced coordinates from `start` to `stop` inclusive.
pub fn linspace(
  start : Double,
  stop : Double,
  count : Int32,
) -> Result[Array[Double], KrigingError] {
  if !is_finite(start) || !is_finite(stop) {
    return Err(InvalidParameters("linspace endpoints must be finite"))
  }
  if count < 1 {
    return Err(InvalidParameters("linspace count must be >= 1"))
  }
  if count == 1 {
    return Ok([start])
  }
  let step = (stop - start) / (count - 1).to_double()
  let out : Array[Double] = Array::makei(count, fn(i) {
    if i == count - 1 {
      stop
    } else {
      start + i.to_double() * step
    }
  })
  Ok(out)
}
