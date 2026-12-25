///|
/// Pre-factored dense `n x n` LU decomposition with partial pivoting (`P * A = L * U`).
pub struct LuFactor {
  n : Int32
  lu : Array[Double]
  pivots : Array[Int32]
  min_pivot : Double
  max_pivot : Double
}

///|
/// Pre-computed symmetric Moore-Penrose pseudo-inverse via cyclic Jacobi eigendecomposition.
pub struct SymmetricPseudoInv {
  n : Int32
  pinv : Array[Double]
  rank : Int32
  min_nonzero_eig : Double
  max_abs_eig : Double
}

///|
/// Factorize a dense row-major `n x n` matrix `a` using Gaussian elimination with partial pivoting.
/// Fails closed with `KrigingError::SingularMatrix` if any pivot drops below relative tolerance.
pub fn lu_factorize(
  a : Array[Double],
  n : Int32,
) -> Result[LuFactor, KrigingError] {
  if n <= 0 || a.length() != n * n {
    return Err(
      InvalidInput("lu_factorize expects a square n x n matrix with n > 0"),
    )
  }
  let lu = a.copy()
  let mut max_entry = 0.0
  for v in lu {
    if !is_finite(v) {
      return Err(NumericalFailure("Non-finite entry in linear system matrix"))
    }
    let av = abs_f64(v)
    if av > max_entry {
      max_entry = av
    }
  }
  if max_entry == 0.0 {
    return Err(SingularMatrix("Zero matrix cannot be factorized"))
  }
  let pivots : Array[Int32] = Array::makei(n, fn(i) { i })
  let tol = 1.0e-13 * max_entry
  let mut min_piv = max_entry
  let mut max_piv = 0.0

  for k in 0..<n {
    let mut best_row = k
    let mut best_abs = abs_f64(lu[k * n + k])
    for i in (k + 1)..<n {
      let av = abs_f64(lu[i * n + k])
      if av > best_abs {
        best_abs = av
        best_row = i
      }
    }
    if best_abs <= tol {
      return Err(
        SingularMatrix(
          "Singular or ill-conditioned kriging matrix at pivot column " +
          k.to_string() +
          " (|pivot|=" +
          best_abs.to_string() +
          ")",
        ),
      )
    }
    if best_abs < min_piv {
      min_piv = best_abs
    }
    if best_abs > max_piv {
      max_piv = best_abs
    }
    if best_row != k {
      let tmp_p = pivots[k]
      pivots[k] = pivots[best_row]
      pivots[best_row] = tmp_p
      let row_k = k * n
      let row_b = best_row * n
      for j in 0..<n {
        let tmp = lu[row_k + j]
        lu[row_k + j] = lu[row_b + j]
        lu[row_b + j] = tmp
      }
    }
    let piv = lu[k * n + k]
    for i in (k + 1)..<n {
      let factor = lu[i * n + k] / piv
      lu[i * n + k] = factor
      let row_i = i * n
      let row_k = k * n
      for j in (k + 1)..<n {
        lu[row_i + j] = lu[row_i + j] - factor * lu[row_k + j]
      }
    }
  }
  Ok({ n, lu, pivots, min_pivot: min_piv, max_pivot: max_piv, })
}

///|
/// Solve `A * x = b` using a pre-factored `LuFactor` in `O(n^2)` time.
pub fn lu_solve(
  factor : LuFactor,
  b : Array[Double],
) -> Result[Array[Double], KrigingError] {
  let n = factor.n
  if b.length() != n {
    return Err(InvalidInput("RHS vector length mismatch in lu_solve"))
  }
  let x : Array[Double] = Array::make(n, 0.0)
  for i in 0..<n {
    let v = b[factor.pivots[i]]
    if !is_finite(v) {
      return Err(NumericalFailure("Non-finite RHS entry in lu_solve"))
    }
    x[i] = v
  }
  // Forward substitution (unit lower triangular L)
  for i in 1..<n {
    let mut sum = x[i]
    let row_i = i * n
    for j in 0..<i {
      sum = sum - factor.lu[row_i + j] * x[j]
    }
    x[i] = sum
  }
  // Back substitution (upper triangular U)
  let mut i = n - 1
  while i >= 0 {
    let mut sum = x[i]
    let row_i = i * n
    for j in (i + 1)..<n {
      sum = sum - factor.lu[row_i + j] * x[j]
    }
    let diag = factor.lu[row_i + i]
    let xi = sum / diag
    if !is_finite(xi) {
      return Err(NumericalFailure("Non-finite solution produced in lu_solve"))
    }
    x[i] = xi
    i = i - 1
  }
  Ok(x)
}

///|
/// One-shot dense linear system solver `A * x = b` via LU with partial pivoting.
pub fn solve_linear_system(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Result[Array[Double], KrigingError] {
  match lu_factorize(a, n) {
    Err(e) => Err(e)
    Ok(fac) => lu_solve(fac, b)
  }
}

///|
/// Compute the exact Moore-Penrose pseudo-inverse of a real symmetric `n x n` matrix `a`
/// via cyclic Jacobi eigendecomposition (`A = V * diag(lambda) * V^T`, `A^+ = V * diag(lambda^+) * V^T`).
/// Matches PyKrige's `pseudo_inv=True` regularized solver for near-singular kriging systems.
pub fn symmetric_jacobi_pinv(
  a : Array[Double],
  n : Int32,
  rcond~ : Double = 1.0e-12,
) -> Result[SymmetricPseudoInv, KrigingError] {
  if n <= 0 || a.length() != n * n {
    return Err(
      InvalidInput("symmetric_jacobi_pinv expects a square n x n matrix"),
    )
  }
  if !is_finite(rcond) || rcond < 0.0 {
    return Err(InvalidParameters("rcond must be finite and >= 0"))
  }
  let m = a.copy()
  let mut norm_sq = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let v = m[i * n + j]
      if !is_finite(v) {
        return Err(
          NumericalFailure("Non-finite entry in symmetric_jacobi_pinv"),
        )
      }
      norm_sq = norm_sq + v * v
    }
  }
  // Symmetrize explicitly against tiny floating rounding asymmetries
  for i in 0..<n {
    for j in (i + 1)..<n {
      let avg = 0.5 * (m[i * n + j] + m[j * n + i])
      m[i * n + j] = avg
      m[j * n + i] = avg
    }
  }
  let frob = norm_sq.sqrt()
  if frob == 0.0 {
    return Err(SingularMatrix("Zero matrix has zero rank"))
  }
  let v : Array[Double] = Array::make(n * n, 0.0)
  for i in 0..<n {
    v[i * n + i] = 1.0
  }

  let sweep_tol = 1.0e-14 * frob
  let max_sweeps = 80
  for _ in 0..<max_sweeps {
    let mut max_off = 0.0
    for p in 0..<n {
      for q in (p + 1)..<n {
        let apq = abs_f64(m[p * n + q])
        if apq > max_off {
          max_off = apq
        }
      }
    }
    if max_off <= sweep_tol {
      break
    }
    for p in 0..<n {
      for q in (p + 1)..<n {
        let apq = m[p * n + q]
        if abs_f64(apq) <= sweep_tol * 0.1 {
          continue
        }
        let app = m[p * n + p]
        let aqq = m[q * n + q]
        let tau = (aqq - app) / (2.0 * apq)
        let t = if tau >= 0.0 {
          1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
          -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        }
        let c = 1.0 / (1.0 + t * t).sqrt()
        let s = t * c

        m[p * n + p] = app - t * apq
        m[q * n + q] = aqq + t * apq
        m[p * n + q] = 0.0
        m[q * n + p] = 0.0

        for r in 0..<n {
          if r != p && r != q {
            let arp = m[r * n + p]
            let arq = m[r * n + q]
            let nrp = c * arp - s * arq
            let nrq = s * arp + c * arq
            m[r * n + p] = nrp
            m[p * n + r] = nrp
            m[r * n + q] = nrq
            m[q * n + r] = nrq
          }
        }
        for r in 0..<n {
          let vrp = v[r * n + p]
          let vrq = v[r * n + q]
          v[r * n + p] = c * vrp - s * vrq
          v[r * n + q] = s * vrp + c * vrq
        }
      }
    }
  }

  let eigs : Array[Double] = Array::makei(n, fn(i) { m[i * n + i] })
  let mut max_abs = 0.0
  for e in eigs {
    let ae = abs_f64(e)
    if ae > max_abs {
      max_abs = ae
    }
  }
  let cutoff = rcond * max_abs
  let inv_eigs : Array[Double] = Array::make(n, 0.0)
  let mut rank = 0
  let mut min_nz = max_abs
  for k in 0..<n {
    let ae = abs_f64(eigs[k])
    if ae > cutoff {
      inv_eigs[k] = 1.0 / eigs[k]
      rank = rank + 1
      if ae < min_nz {
        min_nz = ae
      }
    }
  }
  if rank == 0 {
    return Err(SingularMatrix("All eigenvalues fell below rcond threshold"))
  }

  let pinv : Array[Double] = Array::make(n * n, 0.0)
  for i in 0..<n {
    for j in i..<n {
      let mut sum = 0.0
      let ri = i * n
      let rj = j * n
      for k in 0..<n {
        if inv_eigs[k] != 0.0 {
          sum = sum + v[ri + k] * inv_eigs[k] * v[rj + k]
        }
      }
      pinv[i * n + j] = sum
      pinv[j * n + i] = sum
    }
  }
  Ok({ n, pinv, rank, min_nonzero_eig: min_nz, max_abs_eig: max_abs, })
}

///|
/// Apply a pre-computed `SymmetricPseudoInv` to RHS vector `b`: `x = A^+ * b`.
pub fn pinv_solve(
  pinv : SymmetricPseudoInv,
  b : Array[Double],
) -> Result[Array[Double], KrigingError] {
  let n = pinv.n
  if b.length() != n {
    return Err(InvalidInput("RHS vector length mismatch in pinv_solve"))
  }
  let out : Array[Double] = Array::make(n, 0.0)
  for i in 0..<n {
    let mut sum = 0.0
    let row = i * n
    for j in 0..<n {
      sum = sum + pinv.pinv[row + j] * b[j]
    }
    if !is_finite(sum) {
      return Err(NumericalFailure("Non-finite output in pinv_solve"))
    }
    out[i] = sum
  }
  Ok(out)
}

///|
/// Deterministically select indices of the `k` smallest entries in `dists_sq`
/// (breaking exact ties by smaller sample index for bit-identical 3-backend behavior).
pub fn select_k_nearest(dists_sq : Array[Double], k : Int32) -> Array[Int32] {
  let n = dists_sq.length()
  let take = if k < n { k } else { n }
  let indices : Array[Int32] = Array::makei(n, fn(i) { i })
  // Partial selection sort for top-k (deterministic and O(n * k) with zero allocations)
  for i in 0..<take {
    let mut best = i
    let mut best_d = dists_sq[indices[i]]
    let mut best_idx = indices[i]
    for j in (i + 1)..<n {
      let cur_idx = indices[j]
      let cur_d = dists_sq[cur_idx]
      if cur_d < best_d || (cur_d == best_d && cur_idx < best_idx) {
        best = j
        best_d = cur_d
        best_idx = cur_idx
      }
    }
    if best != i {
      let tmp = indices[i]
      indices[i] = indices[best]
      indices[best] = tmp
    }
  }
  let res : Array[Int32] = Array::makei(take, fn(i) { indices[i] })
  res
}

///|
/// FIPS 180-4 SHA-256 round constants `K[0..64]`.
let sha256_k : FixedArray[UInt32] = [
  0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U,
  0xab1c5ed5U, 0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU,
  0x9bdc06a7U, 0xc19bf174U, 0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU,
  0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU, 0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
  0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U, 0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU,
  0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U, 0xa2bfe8a1U, 0xa81a664bU,
  0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U, 0x19a4c116U,
  0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
  0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U,
  0xc67178f2U,
]

///|
fn rotr32(x : UInt32, n : Int32) -> UInt32 {
  (x >> n) | (x << (32 - n))
}

///|
fn write_u64_be(buf : FixedArray[Byte], offset : Int32, value : UInt64) -> Unit {
  buf[offset] = ((value >> 56) & 0xFFUL).to_byte()
  buf[offset + 1] = ((value >> 48) & 0xFFUL).to_byte()
  buf[offset + 2] = ((value >> 40) & 0xFFUL).to_byte()
  buf[offset + 3] = ((value >> 32) & 0xFFUL).to_byte()
  buf[offset + 4] = ((value >> 24) & 0xFFUL).to_byte()
  buf[offset + 5] = ((value >> 16) & 0xFFUL).to_byte()
  buf[offset + 6] = ((value >> 8) & 0xFFUL).to_byte()
  buf[offset + 7] = (value & 0xFFUL).to_byte()
}

///|
let hex_digits : FixedArray[Char] = [
  '0', '1', '2', '3', '4', '5', '6', '7', '8', '9', 'a', 'b', 'c', 'd', 'e', 'f',
]

///|
/// Compute the lowercase hexadecimal FIPS 180-4 SHA-256 digest of a byte sequence.
pub fn sha256_hex(data : Bytes) -> String {
  let msg_len = data.length()
  let bit_len = msg_len.to_uint64() * 8UL
  let rem = (msg_len + 9) % 64
  let pad_zeros = if rem == 0 { 0 } else { 64 - rem }
  let total_len = msg_len + 1 + pad_zeros + 8
  let padded : FixedArray[Byte] = FixedArray::make(total_len, b'\x00')
  for i in 0..<msg_len {
    padded[i] = data[i]
  }
  padded[msg_len] = b'\x80'
  write_u64_be(padded, total_len - 8, bit_len)

  let mut h0 : UInt32 = 0x6a09e667U
  let mut h1 : UInt32 = 0xbb67ae85U
  let mut h2 : UInt32 = 0x3c6ef372U
  let mut h3 : UInt32 = 0xa54ff53aU
  let mut h4 : UInt32 = 0x510e527fU
  let mut h5 : UInt32 = 0x9b05688cU
  let mut h6 : UInt32 = 0x1f83d9abU
  let mut h7 : UInt32 = 0x5be0cd19U

  let w : FixedArray[UInt32] = FixedArray::make(64, 0U)
  let mut block = 0
  while block < total_len {
    for i in 0..<16 {
      let j = block + i * 4
      w[i] = (padded[j].to_int().reinterpret_as_uint() << 24) |
        (padded[j + 1].to_int().reinterpret_as_uint() << 16) |
        (padded[j + 2].to_int().reinterpret_as_uint() << 8) |
        padded[j + 3].to_int().reinterpret_as_uint()
    }
    for i in 16..<64 {
      let s0 = rotr32(w[i - 15], 7) ^ rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3)
      let s1 = rotr32(w[i - 2], 17) ^ rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10)
      w[i] = w[i - 16] + s0 + w[i - 7] + s1
    }

    let mut a = h0
    let mut b = h1
    let mut c = h2
    let mut d = h3
    let mut e = h4
    let mut f = h5
    let mut g = h6
    let mut h = h7

    for i in 0..<64 {
      let s1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25)
      let ch = (e & f) ^ (e.lnot() & g)
      let temp1 = h + s1 + ch + sha256_k[i] + w[i]
      let s0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22)
      let maj = (a & b) ^ (a & c) ^ (b & c)
      let temp2 = s0 + maj

      h = g
      g = f
      f = e
      e = d + temp1
      d = c
      c = b
      b = a
      a = temp1 + temp2
    }

    h0 = h0 + a
    h1 = h1 + b
    h2 = h2 + c
    h3 = h3 + d
    h4 = h4 + e
    h5 = h5 + f
    h6 = h6 + g
    h7 = h7 + h
    block = block + 64
  }

  let words : FixedArray[UInt32] = [h0, h1, h2, h3, h4, h5, h6, h7]
  let sb = StringBuilder(capacity=64)
  for word in words {
    let mut shift = 28
    while shift >= 0 {
      let nibble = ((word >> shift) & 0xFU).reinterpret_as_int()
      sb.write_char(hex_digits[nibble])
      shift = shift - 4
    }
  }
  sb.to_string()
}

///|
/// Compute deterministic SHA-256 fingerprint of an array of `Point2D` observations
/// using IEEE-754 big-endian 64-bit bit patterns (100% cross-backend identical).
pub fn sha256_points_2d_hex(points : Array[Point2D]) -> String {
  let buf : FixedArray[Byte] = FixedArray::make(points.length() * 24, b'\x00')
  for i in 0..<points.length() {
    let off = i * 24
    write_u64_be(buf, off, points[i].x.reinterpret_as_uint64())
    write_u64_be(buf, off + 8, points[i].y.reinterpret_as_uint64())
    write_u64_be(buf, off + 16, points[i].value.reinterpret_as_uint64())
  }
  sha256_hex(Bytes::from_array(buf))
}

///|
/// Compute deterministic SHA-256 fingerprint of an array of `Point3D` observations
/// using IEEE-754 big-endian 64-bit bit patterns (100% cross-backend identical).
pub fn sha256_points_3d_hex(points : Array[Point3D]) -> String {
  let buf : FixedArray[Byte] = FixedArray::make(points.length() * 32, b'\x00')
  for i in 0..<points.length() {
    let off = i * 32
    write_u64_be(buf, off, points[i].x.reinterpret_as_uint64())
    write_u64_be(buf, off + 8, points[i].y.reinterpret_as_uint64())
    write_u64_be(buf, off + 16, points[i].z.reinterpret_as_uint64())
    write_u64_be(buf, off + 24, points[i].value.reinterpret_as_uint64())
  }
  sha256_hex(Bytes::from_array(buf))
}
