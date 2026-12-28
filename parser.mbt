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
/// Strictly decode raw UTF-8 (with or without BOM) or UTF-16 LE/BE BOM bytes into a `String`.
/// Fails closed on empty input, truncated sequences, overlong UTF-8, lone UTF-16 surrogates,
/// or embedded NUL bytes (never silently replaces malformed bytes with `U+FFFD`).
pub fn decode_strict_text_bytes(raw : Bytes) -> Result[String, KrigingError] {
  let n = raw.length()
  if n == 0 {
    return Err(ParseError(1, "Empty byte input"))
  }
  // UTF-16 LE BOM (FF FE)
  if n >= 2 && raw[0] == b'\xFF' && raw[1] == b'\xFE' {
    if (n - 2) % 2 != 0 {
      return Err(
        ParseError(1, "Truncated UTF-16 LE byte stream (odd byte length)"),
      )
    }
    let sb = StringBuilder(capacity=(n - 2) / 2)
    let mut i = 2
    while i < n {
      let u = raw[i].to_int() | (raw[i + 1].to_int() << 8)
      i = i + 2
      if u == 0 {
        return Err(
          ParseError(
            1,
            "Unexpected NUL code unit in UTF-16 LE input at byte " +
            (i - 2).to_string(),
          ),
        )
      }
      if u >= 0xD800 && u <= 0xDBFF {
        if i + 1 >= n {
          return Err(
            ParseError(1, "Unpaired trailing high surrogate in UTF-16 LE input"),
          )
        }
        let u2 = raw[i].to_int() | (raw[i + 1].to_int() << 8)
        i = i + 2
        if u2 < 0xDC00 || u2 > 0xDFFF {
          return Err(ParseError(1, "Invalid surrogate pair in UTF-16 LE input"))
        }
        let cp = 0x10000 + ((u - 0xD800) << 10) + (u2 - 0xDC00)
        sb.write_char(cp.unsafe_to_char())
      } else if u >= 0xDC00 && u <= 0xDFFF {
        return Err(ParseError(1, "Unpaired low surrogate in UTF-16 LE input"))
      } else {
        sb.write_char(u.unsafe_to_char())
      }
    }
    return Ok(sb.to_string())
  }
  // UTF-16 BE BOM (FE FF)
  if n >= 2 && raw[0] == b'\xFE' && raw[1] == b'\xFF' {
    if (n - 2) % 2 != 0 {
      return Err(
        ParseError(1, "Truncated UTF-16 BE byte stream (odd byte length)"),
      )
    }
    let sb = StringBuilder(capacity=(n - 2) / 2)
    let mut i = 2
    while i < n {
      let u = (raw[i].to_int() << 8) | raw[i + 1].to_int()
      i = i + 2
      if u == 0 {
        return Err(
          ParseError(
            1,
            "Unexpected NUL code unit in UTF-16 BE input at byte " +
            (i - 2).to_string(),
          ),
        )
      }
      if u >= 0xD800 && u <= 0xDBFF {
        if i + 1 >= n {
          return Err(
            ParseError(1, "Unpaired trailing high surrogate in UTF-16 BE input"),
          )
        }
        let u2 = (raw[i].to_int() << 8) | raw[i + 1].to_int()
        i = i + 2
        if u2 < 0xDC00 || u2 > 0xDFFF {
          return Err(ParseError(1, "Invalid surrogate pair in UTF-16 BE input"))
        }
        let cp = 0x10000 + ((u - 0xD800) << 10) + (u2 - 0xDC00)
        sb.write_char(cp.unsafe_to_char())
      } else if u >= 0xDC00 && u <= 0xDFFF {
        return Err(ParseError(1, "Unpaired low surrogate in UTF-16 BE input"))
      } else {
        sb.write_char(u.unsafe_to_char())
      }
    }
    return Ok(sb.to_string())
  }
  // Strict RFC 3629 UTF-8 (strip optional UTF-8 BOM EF BB BF)
  let mut i = if n >= 3 &&
    raw[0] == b'\xEF' &&
    raw[1] == b'\xBB' &&
    raw[2] == b'\xBF' {
    3
  } else {
    0
  }
  let sb = StringBuilder(capacity=n - i)
  while i < n {
    let b0 = raw[i].to_int()
    if b0 == 0 {
      return Err(
        ParseError(
          1,
          "Unexpected NUL byte in UTF-8 input at offset " + i.to_string(),
        ),
      )
    }
    if b0 < 0x80 {
      sb.write_char(b0.unsafe_to_char())
      i = i + 1
    } else if b0 >= 0xC2 && b0 <= 0xDF {
      if i + 1 >= n {
        return Err(
          ParseError(
            1,
            "Truncated 2-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      if (b1 & 0xC0) != 0x80 {
        return Err(
          ParseError(
            1,
            "Invalid UTF-8 continuation byte at offset " + i.to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x1F) << 6) | (b1 & 0x3F)
      sb.write_char(cp.unsafe_to_char())
      i = i + 2
    } else if b0 >= 0xE0 && b0 <= 0xEF {
      if i + 2 >= n {
        return Err(
          ParseError(
            1,
            "Truncated 3-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      if (b1 & 0xC0) != 0x80 ||
        (b2 & 0xC0) != 0x80 ||
        (b0 == 0xE0 && b1 < 0xA0) ||
        (b0 == 0xED && b1 >= 0xA0) {
        return Err(
          ParseError(
            1,
            "Invalid 3-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x0F) << 12) | ((b1 & 0x3F) << 6) | (b2 & 0x3F)
      sb.write_char(cp.unsafe_to_char())
      i = i + 3
    } else if b0 >= 0xF0 && b0 <= 0xF4 {
      if i + 3 >= n {
        return Err(
          ParseError(
            1,
            "Truncated 4-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      let b3 = raw[i + 3].to_int()
      if (b1 & 0xC0) != 0x80 ||
        (b2 & 0xC0) != 0x80 ||
        (b3 & 0xC0) != 0x80 ||
        (b0 == 0xF0 && b1 < 0x90) ||
        (b0 == 0xF4 && b1 >= 0x90) {
        return Err(
          ParseError(
            1,
            "Invalid 4-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x07) << 18) |
        ((b1 & 0x3F) << 12) |
        ((b2 & 0x3F) << 6) |
        (b3 & 0x3F)
      sb.write_char(cp.unsafe_to_char())
      i = i + 4
    } else {
      return Err(
        ParseError(1, "Invalid UTF-8 lead byte at offset " + i.to_string()),
      )
    }
  }
  Ok(sb.to_string())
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
/// Strictly split a data line by comma, semicolon, or whitespace, supporting RFC-4180 double-quoted
/// fields (common in Excel/QGIS/pandas CSV exports) and failing closed on unterminated quotes.
fn split_csv_fields_strict(
  line : String,
  line_no : Int32,
) -> Result[Array[String], KrigingError] {
  let has_comma = line.contains(",")
  let has_semi = !has_comma && line.contains(";")
  let fields : Array[String] = []
  let n = line.length()
  if has_comma || has_semi {
    let sep = if has_comma { 44 } else { 59 } // ',' or ';'
    let mut i = 0
    while true {
      // Skip leading spaces/tabs before a field
      while i < n && (line[i].to_int() == 32 || line[i].to_int() == 9) {
        i = i + 1
      }
      if i < n && line[i].to_int() == 34 { // '"'
        i = i + 1
        let sb = StringBuilder(capacity=16)
        let mut closed = false
        while i < n {
          let cu = line[i].to_int()
          if cu == 34 {
            if i + 1 < n && line[i + 1].to_int() == 34 {
              sb.write_char('"')
              i = i + 2
            } else {
              closed = true
              i = i + 1
              break
            }
          } else {
            sb.write_char(cu.unsafe_to_char())
            i = i + 1
          }
        }
        if !closed {
          return Err(ParseError(line_no, "Unterminated quoted CSV field"))
        }
        while i < n && (line[i].to_int() == 32 || line[i].to_int() == 9) {
          i = i + 1
        }
        fields.push(sb.to_string().trim().to_owned())
        if i >= n {
          break
        }
        if line[i].to_int() != sep {
          return Err(
            ParseError(
              line_no, "Unexpected trailing characters after quoted CSV field",
            ),
          )
        }
        i = i + 1
      } else {
        let start = i
        while i < n && line[i].to_int() != sep {
          if line[i].to_int() == 34 {
            return Err(
              ParseError(line_no, "Unexpected quote inside unquoted CSV field"),
            )
          }
          i = i + 1
        }
        fields.push(line.unsafe_substring(start~, end=i).trim().to_owned())
        if i >= n {
          break
        }
        i = i + 1
      }
    }
  } else {
    let mut i = 0
    while i < n {
      while i < n && (line[i].to_int() == 32 || line[i].to_int() == 9) {
        i = i + 1
      }
      if i >= n {
        break
      }
      if line[i].to_int() == 34 {
        i = i + 1
        let sb = StringBuilder(capacity=16)
        let mut closed = false
        while i < n {
          let cu = line[i].to_int()
          if cu == 34 {
            if i + 1 < n && line[i + 1].to_int() == 34 {
              sb.write_char('"')
              i = i + 2
            } else {
              closed = true
              i = i + 1
              break
            }
          } else {
            sb.write_char(cu.unsafe_to_char())
            i = i + 1
          }
        }
        if !closed {
          return Err(ParseError(line_no, "Unterminated quoted field"))
        }
        fields.push(sb.to_string().trim().to_owned())
      } else {
        let start = i
        while i < n && line[i].to_int() != 32 && line[i].to_int() != 9 {
          i = i + 1
        }
        fields.push(line.unsafe_substring(start~, end=i))
      }
    }
  }
  Ok(fields)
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
/// Return `true` if `crs_upper` declares a geographic angular degree CRS incompatible
/// with Cartesian Euclidean kriging without prior projection.
fn is_geographic_degree_crs(crs_upper : String) -> Bool {
  crs_upper.contains("EPSG:4326") ||
  crs_upper.contains("EPSG:4269") ||
  crs_upper.contains("EPSG:4267") ||
  crs_upper.contains("CRS84") ||
  crs_upper.contains("WGS84") ||
  crs_upper.contains("WGS 84") ||
  crs_upper.contains("WGS_84") ||
  crs_upper.contains("LONLAT") ||
  crs_upper.contains("LATLON") ||
  crs_upper.contains("GEOGRAPHIC")
}

///|
/// Parse a `# KEY: VALUE` directive line strictly (fail-closed on unknown directives, unknown units,
/// mid-file/conflicting `# UNIT:` changes, or unprojected geographic degree `# CRS:`).
/// Plain free-form comments without `:` are permitted as metadata notes.
fn parse_directive_line(
  trimmed : String,
  line_no : Int32,
  declared_unit : CoordUnit?,
  seen_data : Bool,
) -> Result[CoordUnit?, KrigingError] {
  // trimmed starts with '#'
  let body = trimmed
    .unsafe_substring(start=1, end=trimmed.length())
    .trim()
    .to_owned()
  if body.is_empty() {
    return Ok(declared_unit)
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
    return Ok(declared_unit)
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
    if seen_data {
      return Err(
        ParseError(
          line_no,
          "Coordinate unit directive '# " +
          raw_key +
          ": " +
          raw_val +
          "' must appear before data rows (mid-file unit switching is rejected)",
        ),
      )
    }
    match CoordUnit::parse(raw_val) {
      Ok(u) =>
        match declared_unit {
          Some(prev) =>
            if prev != u {
              Err(
                ParseError(
                  line_no,
                  "Conflicting coordinate unit directive '# " +
                  raw_key +
                  ": " +
                  raw_val +
                  "' contradicts earlier unit declaration",
                ),
              )
            } else {
              Ok(Some(u))
            }
          None => Ok(Some(u))
        }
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
  } else if raw_key == "CRS" {
    if raw_val.is_empty() {
      Err(ParseError(line_no, "Empty value for metadata directive '# CRS:'"))
    } else if is_geographic_degree_crs(raw_val.to_upper()) {
      Err(
        ParseError(
          line_no,
          "Geographic degree CRS '# CRS: " +
          raw_val +
          "' is rejected by Cartesian Euclidean kriging; project coordinates to a planar metric CRS (e.g. UTM) first",
        ),
      )
    } else {
      Ok(declared_unit)
    }
  } else if raw_key == "NAME" ||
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
      Ok(declared_unit)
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
  let mut declared_unit : CoordUnit? = None
  let mut seen_data_or_header = false
  let raw_points : Array[Point2D] = []

  for idx in 0..<lines.length() {
    let line_no = idx + 1
    let trimmed = lines[idx].trim().to_owned()
    if trimmed.is_empty() {
      continue
    }
    if trimmed.has_prefix("#") {
      match
        parse_directive_line(
          trimmed,
          line_no,
          declared_unit,
          !raw_points.is_empty(),
        ) {
        Err(e) => return Err(e)
        Ok(u) => {
          declared_unit = u
          continue
        }
      }
    }
    let fields = match split_csv_fields_strict(trimmed, line_no) {
      Err(e) => return Err(e)
      Ok(f) => f
    }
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
    let coord_unit = match declared_unit {
      Some(u) => u
      None => Meters
    }
    let scale = coord_unit.to_meters_factor()
    raw_points.push({ x: x * scale, y: y * scale, value, })
  }

  if raw_points.is_empty() {
    return Err(ParseError(1, "No valid 2D data rows found in CSV input"))
  }
  let final_unit = match declared_unit {
    Some(u) => u
    None => Meters
  }
  match prepare_points_2d(raw_points, min_required=2, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(pts) =>
      Ok({
        points: pts,
        coord_unit: final_unit,
        scale_to_meters: final_unit.to_meters_factor(),
      })
  }
}

///|
/// Strictly decode UTF-8 / UTF-16 LE/BE BOM bytes and parse a 2D geo-table CSV.
pub fn parse_table_2d_bytes(
  raw : Bytes,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ParsedTable2D, KrigingError] {
  match decode_strict_text_bytes(raw) {
    Err(e) => Err(e)
    Ok(text) => parse_table_2d_csv(text, duplicate_policy~)
  }
}

///|
/// Convenience wrapper returning only normalized `Array[Point2D]` from UTF-8 / UTF-16 bytes.
pub fn parse_points_2d_bytes(
  raw : Bytes,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point2D], KrigingError] {
  match parse_table_2d_bytes(raw, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(t) => Ok(t.points)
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
  let mut declared_unit : CoordUnit? = None
  let mut seen_data_or_header = false
  let raw_points : Array[Point3D] = []

  for idx in 0..<lines.length() {
    let line_no = idx + 1
    let trimmed = lines[idx].trim().to_owned()
    if trimmed.is_empty() {
      continue
    }
    if trimmed.has_prefix("#") {
      match
        parse_directive_line(
          trimmed,
          line_no,
          declared_unit,
          !raw_points.is_empty(),
        ) {
        Err(e) => return Err(e)
        Ok(u) => {
          declared_unit = u
          continue
        }
      }
    }
    let fields = match split_csv_fields_strict(trimmed, line_no) {
      Err(e) => return Err(e)
      Ok(f) => f
    }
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
    let coord_unit = match declared_unit {
      Some(u) => u
      None => Meters
    }
    let scale = coord_unit.to_meters_factor()
    raw_points.push({ x: x * scale, y: y * scale, z: z * scale, value, })
  }

  if raw_points.is_empty() {
    return Err(ParseError(1, "No valid 3D data rows found in CSV input"))
  }
  let final_unit = match declared_unit {
    Some(u) => u
    None => Meters
  }
  match prepare_points_3d(raw_points, min_required=2, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(pts) =>
      Ok({
        points: pts,
        coord_unit: final_unit,
        scale_to_meters: final_unit.to_meters_factor(),
      })
  }
}

///|
/// Strictly decode UTF-8 / UTF-16 LE/BE BOM bytes and parse a 3D geo-table CSV.
pub fn parse_table_3d_bytes(
  raw : Bytes,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[ParsedTable3D, KrigingError] {
  match decode_strict_text_bytes(raw) {
    Err(e) => Err(e)
    Ok(text) => parse_table_3d_csv(text, duplicate_policy~)
  }
}

///|
/// Convenience wrapper returning only normalized `Array[Point3D]` from UTF-8 / UTF-16 bytes.
pub fn parse_points_3d_bytes(
  raw : Bytes,
  duplicate_policy~ : DuplicatePolicy = Reject,
) -> Result[Array[Point3D], KrigingError] {
  match parse_table_3d_bytes(raw, duplicate_policy~) {
    Err(e) => Err(e)
    Ok(t) => Ok(t.points)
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
