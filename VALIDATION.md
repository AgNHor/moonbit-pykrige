# Validation & Independent Oracle Evidence (`VALIDATION.md`)

All measurements below were recorded directly from `moonport/pykrige@0.1.0` compiled with **`moonc v1.0.0-rc3+59b6157b9`** (`moon 0.1.20261218`) on Python 3.13.9 (NumPy 2.5.1, SciPy 1.18.1) and Node.js v24.18.0.

## 1. Compiler, Formatting, Interface & 3-Backend Test Suite

| Gate | Command | Result |
| --- | --- | --- |
| Minimum compiler floor | `python3 tools/check-moonc-version.py` | **PASS** (`moonc 1.0.0-rc3 >= 1.0.0-rc1`) |
| Formatting | `moon fmt --check` | **PASS** (0 diffs) |
| Frozen `.mbti` interface | `moon info --target wasm-gc` + `git diff --exit-code -- '*.mbti'` | **PASS** |
| All-target typecheck | `moon check --target all --deny-warn` | **PASS** (0 warnings, 0 errors) |
| JS test suite + doc-tests | `moon test --target js --deny-warn` | **35 / 35 PASS** (incl. 5 white-box + 5 `README.mbt.md` doc-tests) |
| Wasm-GC test suite + doc-tests | `moon test --target wasm-gc --deny-warn` | **35 / 35 PASS** |
| Native test suite + doc-tests | `moon test --target native --deny-warn` | **35 / 35 PASS** |
| Release builds | `moon build --target {js,wasm-gc,native} --release --deny-warn` | **PASS** (all 3 targets) |

## 2. Independent Python + NumPy/SciPy Oracle (`verification/verify_oracle.py`)

`verification/verify_oracle.py` independently re-implements all 6 PyKrige variogram models, Matheron & Cressie-Hawkins experimental variograms, 2D & 3D geometric anisotropy, 2D & 3D Ordinary and Universal Kriging (global LU, Moore-Penrose `numpy.linalg.pinv`, k-NN moving neighborhood, `exact_values=True/False`), and Leave-One-Out Cross-Validation using `numpy` and `scipy.spatial.distance.cdist`, and cross-checks all 12 scenarios emitted by `cmd/audit_suite` across all 3 MoonBit release backends:

| Scenario (`cmd/audit_suite`) | Verification Scope | Max Abs Error vs NumPy/SciPy |
| --- | --- | --- |
| `ok2d_linear` | 2D OK Linear + LOOCV (pred, var, RMSE, MAE, ME, $R^2$, MSDR) | **`2.220e-16`** |
| `ok2d_power` | 2D OK Power + LOOCV | **`2.220e-16`** |
| `ok2d_gaussian` | 2D OK Gaussian (`4/7 * range`) + LOOCV | **`9.021e-17`** |
| `ok2d_spherical` | 2D OK Spherical + LOOCV | **`2.220e-16`** |
| `ok2d_exponential` | 2D OK Exponential (`range / 3`) + LOOCV | **`4.441e-16`** |
| `ok2d_hole_effect` | 2D OK Hole-Effect + LOOCV | **`2.220e-16`** |
| `ok2d_spherical_non_exact` | `exact_values=false` nugget filtering (`nugget=0.15`) | **`2.220e-16`** |
| `ok2d_anisotropic` | 2D anisotropy (`scaling=2.2`, `angle_deg=35.0`) | **`4.441e-16`** |
| `ok2d_elevation_knn8_and_pinv` | 25-pt DEM k-NN (`k=8`) + 26×26 Jacobi pinv vs `np.linalg.pinv` | **`5.798e-12`** |
| `uk2d_linear_and_quadratic` | 2D UK `RegionalLinear` & `RegionalQuadratic` + LOOCV | **`1.918e-13`** |
| `kriging_3d_ok_uk` | 3D OK (aniso global + k-NN `k=10` + LOOCV) & 3D UK (lin/quad) | **`3.020e-13`** |
| `variogram_and_unit_invariance` | Matheron + Cressie-Hawkins bins (`2.274e-13`); `M`/`KM`/`FT` drift | **`2.274e-13`** (unit drift **`2.842e-14`**) |

- **Overall maximum error vs independent NumPy/SciPy oracle**: **`5.798e-12`** (`< 1e-11` tolerance across all 12 scenarios).
- **Maximum 3-backend cross-parity drift (`js` vs `wasm-gc` vs `native`)**: **`4.441e-16`** (2 IEEE-754 ULPs).
- **Direct upstream PyKrige verification**: [`verification/verify_pykrige.py`](verification/verify_pykrige.py) cross-verifies all 6 variogram models, `exact_values=True/False`, 2D/3D anisotropy, k-NN, `pseudo_inv`, `UniversalKriging`, `OrdinaryKriging3D`, and `UniversalKriging3D` directly against `GeoStat-Framework/PyKrige` installed in `.github/workflows/ci.yml` (`pip install pykrige`).

## 3. Release Performance Benchmarks (`python3 tools/bench_perf.py`, 5-Run Median)

Executing the full 12-scenario `cmd/audit_suite` workload under **`moonc v1.0.0-rc3+59b6157b9`** (including 2D/3D LOOCV loops, 6 variogram models, 26×26 cyclic Jacobi eigendecomposition pseudo-inverse, k-NN, 2D/3D Universal Kriging, and CSV unit-invariance round-trips):

| Backend (Release) | Median Wall Time (5 runs) | Min Wall Time | Max Numerical Drift vs JS |
| --- | --- | --- | --- |
| **Native** (`audit_suite.exe`) | **`28.95 ms`** | `27.63 ms` | **`4.441e-16`** |
| **Wasm-GC** (`moonrun audit_suite.wasm`) | **`93.14 ms`** | `78.24 ms` | **`4.441e-16`** |
| **JavaScript** (`node audit_suite.js`) | **`277.19 ms`** | `247.61 ms` | `0.0` (baseline) |

## 4. Packaging, CLI Contracts, External Consumer & License Integrity

| Gate | Script | Verified Result |
| --- | --- | --- |
| OSI Apache-2.0 `LICENSE` integrity | `tools/verify-package.py` + `verification/verify_oracle.py` | **PASS** (11,358 B, LF, `SHA-256 cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`) |
| Upstream BSD-3-Clause attribution | `tools/verify-package.py` + `verification/verify_oracle.py` | **PASS** (`NOTICE` contains verbatim `PyKrige Developers` BSD-3-Clause notice) |
| Mooncakes archive & mutant gate | `moon package --list` + `tools/ci-package.py` | **PASS** (real archive verified; **9 / 9** adversarial mutants rejected) |
| Node.js CLI subprocess contracts | `tools/ci-consumers.py` | **28 / 28 PASS** (`0`/`2`/`3` exit codes, `--stdin`, BOM/CRLF, strict UTF-8, `--exclusive`, non-ASCII/space paths, cross-CWD, SVG/HTML) |
| Standalone external consumer | `tools/ci-public-consumer.py` | **PASS** on `js`, `wasm-gc`, and `native` (`uk2d_loocv_rmse=0.5220`, `svg=49,624 B`, `html=60,838 B`) |
