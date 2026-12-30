# References, Upstream Attribution & Provenance (`SOURCES.md`)

`AgNHor/pykrige` (`moonbit-pykrige`) is a clean-room, pure MoonBit (`moonc >= 1.0.0-rc1`) port of **`GeoStat-Framework/PyKrige`** for geostatistics, variogram modeling, and 2D/3D Ordinary & Universal Kriging spatial interpolation, licensed under the **Apache License, Version 2.0** (`LICENSE`), accompanied by [`NOTICE`](NOTICE), with **zero third-party runtime dependencies** (`moonbitlang/core` only) and zero C/Python FFI.

## License Integrity

- Root [`LICENSE`](LICENSE) is the **verbatim, unmodified official OSI Apache License 2.0 text** (`https://www.apache.org/licenses/LICENSE-2.0.txt`, 11,358 bytes, 202 lines, LF line endings pinned in `.gitattributes`, SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`), continuously verified on every CI run by `tools/verify-package.py` and `verification/verify_oracle.py`.
- Upstream `GeoStat-Framework/PyKrige` BSD-3-Clause copyright (`Copyright (c) 2015-2024, PyKrige Developers`) and exact verbatim license text are preserved in [`NOTICE`](NOTICE) per Apache-2.0 Section 4(d) and BSD-3-Clause conditions, accompanied by an explicit non-endorsement disclaimer under BSD-3-Clause Condition 3.

## Upstream Project & Mathematical References

1. **GeoStat-Framework/PyKrige (`BSD-3-Clause`)**
   - Upstream Repository: `https://github.com/GeoStat-Framework/PyKrige`
   - Documentation: `https://geostat-framework.readthedocs.io/projects/pykrige/`
   - Upstream License: BSD-3-Clause (`Copyright (c) 2015-2024, PyKrige Developers`, verbatim `main/LICENSE` reproduced in [`NOTICE`](NOTICE))
   - Independence / Non-Endorsement: `AgNHor/pykrige` (`moonbit-pykrige`) is an independent, unofficial clean-room MoonBit implementation and is not affiliated with, sponsored by, or endorsed by GeoStat-Framework or the PyKrige Developers.
   - Clean-Room Ported Mathematical Formulations:
     - Theoretical variogram models: `Linear`, `Power`, `Gaussian` (effective range scaling `4/7 * range`), `Spherical`, `Exponential` (effective range scaling `range / 3`), and `HoleEffect` (`1 - (1 - d/(r/3)) * exp(-d/(r/3))`).
     - 2D geometric anisotropy (CCW axis rotation by `anisotropy_angle` + y-axis `anisotropy_scaling`) and 3D geometric anisotropy (sequential X, Y, Z CCW axis rotations + Y/Z scaling).
     - Global and moving-neighborhood k-NN (`n_closest_points`) Ordinary Kriging (`OrdinaryKriging2D`, `OrdinaryKriging3D`) and Universal Kriging (`UniversalKriging2D`, `UniversalKriging3D` with constant, regional linear, regional quadratic, custom functional, and external drift terms).
     - Exact interpolation (`exact_values=true`) vs measurement-noise filtering (`exact_values=false`) and Moore-Penrose pseudo-inverse regularization (`pseudo_inv=true`).

2. **Classical Geostatistics Literature (Public Mathematical Theory)**
   - G. Matheron (1963), *"Principles of Geostatistics"*, Economic Geology, 58(8), 1246–1266 (classical semivariogram estimator and Ordinary Kriging equations).
   - N. Cressie & D. M. Hawkins (1980), *"Robust Estimation of the Variogram: I"*, Mathematical Geology, 12(2), 115–125 (fourth-root robust semivariogram estimator and weighted nonlinear least squares).
   - P. K. Kitanidis (1997), *"Introduction to Geostatistics: Applications in Hydrogeology"*, Cambridge University Press (Universal Kriging augmented KKT system and cross-validation MSDR diagnostics).
   - J.-P. Chilès & P. Delfiner (2012), *"Geostatistics: Modeling Spatial Uncertainty"* (2nd ed.), Wiley (exact vs nugget-filtered kriging and positive-definite covariance conditions).

3. **SHA-256 Digest (NIST FIPS PUB 180-4, Public Domain)**
   - Public-domain U.S. Federal specification (17 U.S.C. § 105) implemented from scratch in pure MoonBit in `linalg.mbt` for deterministic input fingerprinting inside `KrigingAuditCertificate`.

4. **Perceptually Uniform Colormap Ramps (`viz.mbt`, CC0 1.0 Public Domain Reference)**
   - `viridis_color` and `uncertainty_color` in `viz.mbt` are original 5-stop piecewise-linear RGB approximations inspired by Matplotlib's Viridis and Magma colormaps (created by Nathaniel Smith and Stéfan van der Walt and dedicated to the Public Domain under **CC0 1.0 Universal**).

## Three-Tier Provenance Table for Datasets & Fixtures

All built-in datasets in `datasets.mbt` and CSV files under `examples/` are either 100% original analytical fields created for `AgNHor/pykrige` or minimal factual coordinate tuples re-encoded for cross-verification. **No proprietary survey files or third-party copyrighted datasets are bundled.**

| Asset / Dataset | File / Function | Provenance Tier | License / Legal Basis | Description |
| --- | --- | --- | --- | --- |
| `synthetic_elevation_2d` | `datasets.mbt` / `examples/elevation_2d.csv` | Tier 1: Original Synthetic | Apache-2.0 | 25-point analytical smooth ridge + Gaussian topographic surface (meters) |
| `synthetic_anisotropic_vein_2d` | `datasets.mbt` | Tier 1: Original Synthetic | Apache-2.0 | 24-point 45°-oriented anisotropic ore-grade field with 2.5× range ratio |
| `synthetic_linear_trend_2d` | `datasets.mbt` | Tier 1: Original Synthetic | Apache-2.0 | 20-point regional hydraulic gradient + correlated stationary residual (UK2D benchmark) |
| `synthetic_subsurface_3d` | `datasets.mbt` / `examples/borehole_3d.csv` | Tier 1: Original Synthetic | Apache-2.0 | 24-point 3D layered subsurface borehole sampling network (OK3D/UK3D benchmark) |
| `pykrige_doc_example_2d` | `datasets.mbt` | Tier 3: Factual Numeric Re-Encoding | Uncopyrightable 5-point numeric tuple; exact source `GeoStat-Framework/PyKrige` `examples/00_ordinary.py` (BSD-3-Clause notice preserved verbatim in `NOTICE`) | Canonical 5-point `(x, y, z)` test fixture from PyKrige `examples/00_ordinary.py` for direct 1:1 numerical parity verification |

## Offline Independent Reference Verification (Strictly Isolated)

- [`verification/verify_oracle.py`](verification/verify_oracle.py): Independent Python 3 + NumPy/SciPy geostatistics oracle written from first principles (comparing all 6 variogram models, Matheron & Cressie-Hawkins estimators, 2D/3D directional variograms, 2D/3D OK, UK & KED, anisotropy, UTF-8/UTF-16 unit invariance, LOOCV, and 3-backend MoonBit parity). Strictly excluded from the published Mooncakes archive via `.moonignore` and enforced by `tools/verify-package.py` + `tools/ci-package.py`.
- [`verification/verify_pykrige.py`](verification/verify_pykrige.py): Optional offline direct cross-check against upstream `GeoStat-Framework/PyKrige` installed in CI via `pip install pykrige`. Strictly excluded from the published Mooncakes archive via `.moonignore`; never copied into, linked by, or redistributed inside the MoonBit package archive.
