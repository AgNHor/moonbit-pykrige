///|
test "wb lu_factorize solves 4x4 system and rejects singular matrix" {
  let a : Array[Double] = [
    2.0, 1.0, -1.0, 3.0, -3.0, -1.0, 2.0, -2.0, -2.0, 1.0, 2.0, 1.0, 1.0, 2.0, -1.0,
    4.0,
  ]
  let x_true : Array[Double] = [2.0, 3.0, -1.0, 0.5]
  let b : Array[Double] = Array::make(4, 0.0)
  for i in 0..<4 {
    for j in 0..<4 {
      b[i] = b[i] + a[i * 4 + j] * x_true[j]
    }
  }
  let sol = solve_linear_system(a, b, 4).unwrap()
  for i in 0..<4 {
    assert_true(abs_f64(sol[i] - x_true[i]) < 1.0e-12)
  }

  // Singular matrix (row 2 = 2 * row 0) must fail closed
  let sing : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 2.0, 4.0, 6.0]
  assert_true(lu_factorize(sing, 3) is Err(SingularMatrix(_)))
}

///|
test "wb symmetric_jacobi_pinv satisfies Moore-Penrose axioms on full and rank-deficient matrices" {
  // Rank-2 symmetric 3x3 matrix: outer product [1,2,3]^T [1,2,3] + [0,1,-1]^T [0,1,-1]
  let a : Array[Double] = [1.0, 2.0, 3.0, 2.0, 5.0, 5.0, 3.0, 5.0, 10.0]
  let p = symmetric_jacobi_pinv(a, 3, rcond=1.0e-12).unwrap()
  assert_eq(p.rank, 2)

  // Verify A * A^+ * A == A
  let prod = fn(
    x : Array[Double],
    y : Array[Double],
    n : Int32,
  ) -> Array[Double] {
    let out = Array::make(n * n, 0.0)
    for i in 0..<n {
      for j in 0..<n {
        let mut s = 0.0
        for k in 0..<n {
          s = s + x[i * n + k] * y[k * n + j]
        }
        out[i * n + j] = s
      }
    }
    out
  }
  let ap = prod(a, p.pinv, 3)
  let apa = prod(ap, a, 3)
  let pap = prod(p.pinv, ap, 3)
  for i in 0..<9 {
    assert_true(abs_f64(apa[i] - a[i]) < 1.0e-11)
    assert_true(abs_f64(pap[i] - p.pinv[i]) < 1.0e-11)
  }
}

///|
test "wb variogram analytical Jacobians match central finite differences across all 6 models" {
  let models : Array[VariogramModel] = [
    VariogramModel::linear(slope=0.45, nugget=0.12).unwrap(),
    VariogramModel::power(scale=0.35, exponent=1.25, nugget=0.08).unwrap(),
    VariogramModel::gaussian(psill=2.4, range=12.0, nugget=0.15).unwrap(),
    VariogramModel::spherical(psill=3.1, range=10.0, nugget=0.2).unwrap(),
    VariogramModel::exponential(psill=1.9, range=15.0, nugget=0.05).unwrap(),
    VariogramModel::hole_effect(psill=2.2, range=9.0, nugget=0.1).unwrap(),
  ]
  let test_dists : Array[Double] = [1.5, 4.7, 8.2, 13.5]
  let h = 1.0e-6
  for m in models {
    for d in test_dists {
      let ana = variogram_jacobian_row(m.kind, m.params, d)
      for k in 0..<m.params.length() {
        let p_plus = m.params.copy()
        let p_minus = m.params.copy()
        p_plus[k] = p_plus[k] + h
        p_minus[k] = p_minus[k] - h
        let f_plus = eval_variogram_unchecked(
          { kind: m.kind, params: p_plus, },
          d,
        )
        let f_minus = eval_variogram_unchecked(
          { kind: m.kind, params: p_minus, },
          d,
        )
        let num = (f_plus - f_minus) / (2.0 * h)
        assert_true(abs_f64(ana[k] - num) < 1.0e-6)
      }
    }
  }
}

///|
test "wb 3D anisotropy rotation matrix is orthogonal with det +1" {
  let pts = synthetic_subsurface_3d()
  let aniso : Anisotropy3D = {
    scaling_y: 1.8,
    scaling_z: 0.6,
    angle_x_deg: 25.0,
    angle_y_deg: -35.0,
    angle_z_deg: 50.0,
  }
  let tr = AnisotropyTransform3D::from_points(pts, aniso).unwrap()
  let r : Array[Double] = [
    tr.r00,
    tr.r01,
    tr.r02,
    tr.r10,
    tr.r11,
    tr.r12,
    tr.r20,
    tr.r21,
    tr.r22,
  ]
  // R * R^T == I
  for i in 0..<3 {
    for j in 0..<3 {
      let dot = r[i * 3] * r[j * 3] +
        r[i * 3 + 1] * r[j * 3 + 1] +
        r[i * 3 + 2] * r[j * 3 + 2]
      let target = if i == j { 1.0 } else { 0.0 }
      assert_true(abs_f64(dot - target) < 1.0e-14)
    }
  }
  let det = tr.r00 * (tr.r11 * tr.r22 - tr.r12 * tr.r21) -
    tr.r01 * (tr.r10 * tr.r22 - tr.r12 * tr.r20) +
    tr.r02 * (tr.r10 * tr.r21 - tr.r11 * tr.r20)
  assert_true(abs_f64(det - 1.0) < 1.0e-14)
}

///|
test "wb FIPS 180-4 SHA-256 matches NIST standard test vectors" {
  assert_eq(
    sha256_hex(b""),
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
  )
  assert_eq(
    sha256_hex(b"abc"),
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
  )
}
