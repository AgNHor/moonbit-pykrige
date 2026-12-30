# MoonBit PyKrige (`AgNHor/pykrige`)

Clean-room pure **MoonBit 1.0** (`moonc >= 1.0.0-rc3`) port of **`GeoStat-Framework/PyKrige`** (BSD-3-Clause) for geostatistics, experimental & theoretical variogram modeling, and **2D / 3D Ordinary & Universal Kriging** spatial interpolation — with **zero third-party runtime dependencies** (`moonbitlang/core` only), **zero C/Python FFI**, full **JS / Wasm-GC / Native** cross-backend parity (`4.441e-16` max drift), independent **Audit Certificates**, and zero-dependency **SVG & offline HTML5** visualization.

> **Published on Mooncakes**: [`AgNHor/pykrige@0.2.2`](https://mooncakes.io/docs/AgNHor/pykrige) is live on `mooncakes.io` (`moon add AgNHor/pykrige@0.2.2`), verified green on GitHub Actions CI ([Run `52773048034`](https://github.com/AgNHor/moonbit-pykrige/actions/runs/52773048034), `moonc >= 1.0.0-rc3`, 3-backend debug + `--release` tests).

## Installation

```bash
moon add AgNHor/pykrige
```

Import `@pykrige` in your package's `moon.pkg`:

```moonbit
import {
  "AgNHor/pykrige",
}
```

## Feature Matrix

| Capability | MoonBit API (`AgNHor/pykrige`) | Backends (`js` / `wasm-gc` / `native`) | Independent Verification |
| --- | --- | --- | --- |
| Experimental semivariograms (2D/3D omnidirectional & directional) | `experimental_variogram_2d`, `experimental_variogram_3d` (`Matheron`, `CressieHawkins`) | All 3 (`--deny-warn`) | NumPy/SciPy (`2.274e-13`) |
| All 6 PyKrige variogram models + LM auto-fitting | `Linear`, `Power`, `Gaussian` (`4/7`), `Spherical`, `Exponential` (`1/3`), `HoleEffect`, `fit_variogram*` | All 3 (`--deny-warn`) | NumPy/SciPy & upstream PyKrige (`9.02e-17`–`4.44e-16`) |
| 2D & 3D geometric anisotropy | `Anisotropy2D`, `Anisotropy3D`, `adjust_points_2d`, `adjust_points_3d` | All 3 (`--deny-warn`) | Rotational equivariance + upstream PyKrige (`4.441e-16`) |
| 2D & 3D Ordinary Kriging (global LU, Jacobi pinv, k-NN, exact/non-exact) | `OrdinaryKriging2D`, `OrdinaryKriging3D` (`predict_*`, `execute_grid`) | All 3 (`--deny-warn`) | NumPy/SciPy & upstream PyKrige (`<= 5.798e-12`) |
| 2D & 3D Universal Kriging + Custom & External Drift (KED) | `UniversalKriging2D`, `UniversalKriging3D` (`Constant`, `RegionalLinear`, `RegionalQuadratic`, `new_with_custom_drift`, `new_with_external_drift`, `*_external`) | All 3 (`--deny-warn`) | NumPy/SciPy & upstream PyKrige `specified` (`1.563e-13`) |
| Fail-closed UTF-8 / UTF-16 LE/BE BOM + unit-normalized CSV parser | `decode_strict_text_bytes`, `parse_table_{2d,3d}_{csv,bytes}` (`M`/`KM`/`CM`/`FT`, RFC-4180 quotes, geographic CRS rejection) | All 3 (`--deny-warn`) | Unit invariance (`2.842e-14`) + 32 CLI checks |
| LOOCV, Audit Certificates & Snapshot Diff | `loocv_{ok,uk}{2d,3d}`, `audit_{ok,uk}{2d,3d}`, `diff_kriging_results`, `diff_grid_{2d,3d}` | All 3 (`--deny-warn`) | Native OK/UK/KED LOOCV vs NumPy/SciPy |
| Zero-dependency SVG & offline HTML5 visualization | `render_variogram_svg`, `render_kriging_2d_svg` (Marching Squares), `render_html_report` | All 3 (`--deny-warn`) | XML-escaped, zero external URLs |

## Core Capabilities

1. **Experimental Semivariograms (`variogram.mbt`)**:
   - Omnidirectional and directional (2D azimuth + tolerance; 3D azimuth + dip + tolerance) lag binning.
   - Both classical **Matheron** and outlier-robust **Cressie-Hawkins** fourth-root estimators.
2. **All 6 Standard PyKrige Variogram Models + Automatic Fitting (`variogram.mbt`)**:
   - `Linear`, `Power`, `Gaussian` (effective range factor `4/7`), `Spherical`, `Exponential` (effective range factor `1/3`), and `HoleEffect`.
   - Multi-start damped **Levenberg-Marquardt** weighted nonlinear least squares with analytical Jacobians and geostatistical positivity bounds.
3. **2D & 3D Geometric Anisotropy (`anisotropy.mbt`)**:
   - 2D CCW coordinate rotation (`angle_deg`) + secondary-axis stretching (`scaling`).
   - 3D sequential X → Y → Z CCW rotations + Y/Z stretching (`scaling_y`, `scaling_z`).
4. **2D & 3D Ordinary & Universal Kriging Solvers (`kriging2d.mbt`, `kriging3d.mbt`)**:
   - `OrdinaryKriging2D`, `OrdinaryKriging3D`: pre-factored global pivoted **LU** (`O(N^2)` per target), symmetric Jacobi **Moore-Penrose pseudo-inverse** (`pseudo_inv=true`), and deterministic moving-neighborhood **k-NN** (`n_closest_points`).
   - `UniversalKriging2D`, `UniversalKriging3D`: `Constant`, `RegionalLinear`, `RegionalQuadratic`, custom functional drift callbacks, and complete external drift (KED: `predict_point_external`, `predict_points_external`, `execute_grid_external`), with affine-invariant coordinate conditioning for large UTM domains.
   - `exact_values=true` exact interpolation at sample nodes vs `exact_values=false` nugget measurement-noise filtering.
5. **Fail-Closed Parser (UTF-8 / UTF-16 LE/BE BOM), LOOCV, Audit Certificates & Snapshot Diff (`parser.mbt`, `audit.mbt`)**:
   - Pure MoonBit strict byte-stream decoder (`decode_strict_text_bytes`, `parse_table_2d_bytes`, `parse_table_3d_bytes`) supporting UTF-8 (with/without BOM) and **UTF-16 LE/BE BOM**, RFC-4180 double-quoted Excel/QGIS CSV fields, CRLF/LF, Fortran `D`-exponents, `# UNIT: M|KM|CM|FT` physical unit normalization, and 1-based line diagnostics rejecting malformed bytes, NaN/Inf, unknown units, mid-file/conflicting `# UNIT:` changes, unprojected geographic `# CRS: EPSG:4326`/`WGS84`, unknown semantic directives, and coincident duplicates (`DuplicatePolicy::Reject` or `Average`).
   - True Leave-One-Out Cross-Validation (`loocv_ok2d`, `loocv_uk2d`, `loocv_ok3d`, `loocv_uk3d`) — natively supporting polynomial, custom, and external-drift (KED) models — returning RMSE, MAE, ME, $R^2$, and MSDR.
   - Independent `KrigingAuditCertificate` (`audit_ok2d`, `audit_uk2d`, `audit_ok3d`, `audit_uk3d`) verifying unbiasedness ($\sum \lambda_i = 1$), Universal/KED drift reproduction, exact sample interpolation, non-negative variance, and LOOCV quality gates, plus `diff_kriging_results` / `diff_grid_2d` / `diff_grid_3d`.
6. **Zero-Dependency SVG & Offline HTML5 Visualization (`viz.mbt`)**:
   - `render_variogram_svg`: experimental scatter (pair-count scaled) + smooth fitted curve + sill/range guides.
   - `render_kriging_2d_svg`: dual-panel Viridis prediction heatmap with **marching-squares iso-contours** + Magma uncertainty $\sigma(x, y)$ heatmap + station pins + certification badge.
   - `render_html_report`: single-file offline HTML5 audit dashboard embedding both SVGs, KPI cards, and complete LOOCV residual table.

## Executable Public API Examples

See [`README.mbt.md`](README.mbt.md) for 6 executable `mbt check` documentation tests compiled and executed by `moon test` across JS, Wasm-GC, and Native.

## Runnable MoonBit Examples

```bash
moon run cmd/main --target js
moon run cmd/main --target wasm-gc
moon run cmd/audit_suite --target native
moon run cmd/render_svg --target wasm-gc > map.svg
moon run cmd/render_html --target wasm-gc > report.html
```

## Node.js CLI (`tools/pykrige.cjs`)

After building the JS foreign-library bundle (`moon build --target js --release`):

```bash
node tools/pykrige.cjs --help
node tools/pykrige.cjs variogram --dataset elevation_2d --model spherical --estimator cressie-hawkins
node tools/pykrige.cjs krige2d --model spherical --nx 20 --ny 20 examples/elevation_2d.csv --out grid.json --exclusive
node tools/pykrige.cjs krige3d --method uk --drift regional_linear examples/borehole_3d.csv
node tools/pykrige.cjs loocv --dataset linear_trend_2d --method uk --drift regional_linear
node tools/pykrige.cjs audit --dataset linear_trend_2d --method uk --max-rmse 2.0 --min-r2 0.9
node tools/pykrige.cjs diff --tol 1e-9 baseline.json candidate.json
node tools/pykrige.cjs render-svg --dataset elevation_2d --svg-mode map --out elevation.svg
node tools/pykrige.cjs render-html --dataset linear_trend_2d --method uk --out report.html
```

All JSON outputs include `"schema": "moonbit.pykrige.v1"` with deterministic exit codes (`0` pass/certified, `2` input/IO/validation error, `3` audit or diff gate failure).

## Build, Test & Verification

```bash
python3 tools/check-moonc-version.py
moon fmt --check
moon info --target wasm-gc
moon check --target all --deny-warn
moon test --target js --deny-warn
moon test --target wasm-gc --deny-warn
moon test --target native --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn
moon build --target js --release --deny-warn
moon build --target wasm-gc --release --deny-warn
moon build --target native --release --deny-warn
python3 tools/bench_perf.py
moon package --list
python3 tools/ci-package.py
python3 tools/ci-consumers.py
python3 tools/ci-public-consumer.py
python3 verification/verify_oracle.py
python3 verification/verify_pykrige.py
```

## Documentation & Compliance

- [`README.mbt.md`](README.mbt.md) — Executable MoonBit API doc-tests
- [`VALIDATION.md`](VALIDATION.md) — Oracle error bounds, 3-backend parity & performance measurements
- [`SOURCES.md`](SOURCES.md) — Mathematical references, upstream attribution & 3-tier fixture provenance
- [`PROPOSAL.md`](PROPOSAL.md) — Complete 8-section hackathon technical proposal
- [`LICENSE`](LICENSE) — Verbatim OSI Apache License 2.0 (`SHA-256 cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`)
- [`NOTICE`](NOTICE) — Project Apache-2.0 notice, BSD-3-Clause Condition 3 non-endorsement notice, and verbatim upstream `GeoStat-Framework/PyKrige` BSD-3-Clause `LICENSE`

> **Independence & Non-Endorsement Notice**: `AgNHor/pykrige` (`moonbit-pykrige`) is an independent, unofficial clean-room MoonBit implementation and is not affiliated with, sponsored by, or endorsed by GeoStat-Framework or the PyKrige Developers.
