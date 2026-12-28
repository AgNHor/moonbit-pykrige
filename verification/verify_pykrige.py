#!/usr/bin/env python3
"""Optional direct cross-verification against upstream `GeoStat-Framework/PyKrige` (BSD-3-Clause).

Runs automatically in `.github/workflows/ci.yml` after `pip install pykrige`.
Strictly isolated offline verification script — PyKrige is never bundled or linked by MoonBit.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

try:
    from pykrige.ok import OrdinaryKriging
    from pykrige.ok3d import OrdinaryKriging3D
    from pykrige.uk import UniversalKriging
    from pykrige.uk3d import UniversalKriging3D
except ImportError:
    print("SKIP upstream pykrige not installed locally (run `pip install pykrige` or verify in GitHub CI)")
    raise SystemExit(0)

from verify_oracle import datasets, max_arr_diff, run_suite_on_backend


def params_dict(kind: str, params: list[float]) -> dict[str, float]:
    if kind == "Linear":
        return {"slope": params[0], "nugget": params[1]}
    if kind == "Power":
        return {"scale": params[0], "exponent": params[1], "nugget": params[2]}
    return {"psill": params[0], "range": params[1], "nugget": params[2]}


def pykrige_model_name(kind: str) -> str:
    return {
        "Linear": "linear",
        "Power": "power",
        "Gaussian": "gaussian",
        "Spherical": "spherical",
        "Exponential": "exponential",
        "HoleEffect": "hole-effect",
    }[kind]


def main() -> int:
    (doc5_c, doc5_v), (elev_c, elev_v), (trend_c, trend_v), (sub3_c, sub3_v) = datasets()
    q2_doc = np.array([[0.3, 1.2], [1.5, 1.8], [2.7, 2.9], [4.1, 4.2]])
    q2_elev = np.array([[25.0, 25.0], [50.0, 50.0], [75.0, 75.0]])
    q3 = np.array([[10.0, 12.0, 5.0], [35.0, 40.0, 20.0], [65.0, 60.0, 32.0]])

    recs, _ = run_suite_on_backend("native")
    max_err = 0.0

    # 1..6: All 6 standard variogram models directly against PyKrige OrdinaryKriging
    for cname in (
        "ok2d_linear", "ok2d_power", "ok2d_gaussian",
        "ok2d_spherical", "ok2d_exponential", "ok2d_hole_effect",
    ):
        r = recs[cname]
        kind = r["model"]["kind"]
        ok = OrdinaryKriging(
            doc5_c[:, 0], doc5_c[:, 1], doc5_v,
            variogram_model=pykrige_model_name(kind),
            variogram_parameters=params_dict(kind, r["model"]["params"]),
            exact_values=True,
        )
        z, ss = ok.execute("points", q2_doc[:, 0], q2_doc[:, 1])
        err = max(max_arr_diff(r["predictions"], np.asarray(z)), max_arr_diff(r["variances"], np.asarray(ss)))
        assert err < 1e-10, f"Upstream PyKrige mismatch on {cname}: {err}"
        max_err = max(max_err, err)
        print(f"  PASS vs upstream PyKrige {cname:26s} | max err = {err:.3e}")

    # 7: Non-exact mode (exact_values=False)
    r = recs["ok2d_spherical_non_exact"]
    ok_ne = OrdinaryKriging(
        doc5_c[:, 0], doc5_c[:, 1], doc5_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        exact_values=False,
    )
    z, ss = ok_ne.execute("points", q2_doc[:, 0], q2_doc[:, 1])
    err = max(max_arr_diff(r["predictions"], np.asarray(z)), max_arr_diff(r["variances"], np.asarray(ss)))
    assert err < 1e-10, f"Upstream PyKrige mismatch on non_exact: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'ok2d_spherical_non_exact':26s} | max err = {err:.3e}")

    # 8: 2D Anisotropy
    r = recs["ok2d_anisotropic"]
    ok_an = OrdinaryKriging(
        doc5_c[:, 0], doc5_c[:, 1], doc5_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        anisotropy_scaling=r["anisotropy"]["scaling"],
        anisotropy_angle=r["anisotropy"]["angle_deg"],
        exact_values=True,
    )
    z, ss = ok_an.execute("points", q2_doc[:, 0], q2_doc[:, 1])
    err = max(max_arr_diff(r["predictions"], np.asarray(z)), max_arr_diff(r["variances"], np.asarray(ss)))
    assert err < 1e-10, f"Upstream PyKrige mismatch on 2D anisotropy: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'ok2d_anisotropic':26s} | max err = {err:.3e}")

    # 9: 2D k-NN & pseudo_inv
    r = recs["ok2d_elevation_knn8_and_pinv"]
    ok_knn = OrdinaryKriging(
        elev_c[:, 0], elev_c[:, 1], elev_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        exact_values=True,
    )
    zk, ssk = ok_knn.execute("points", q2_elev[:, 0], q2_elev[:, 1], n_closest_points=8, backend="loop")
    ok_pi = OrdinaryKriging(
        elev_c[:, 0], elev_c[:, 1], elev_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        exact_values=True,
        pseudo_inv=True,
    )
    zp, ssp = ok_pi.execute("points", q2_elev[:, 0], q2_elev[:, 1])
    err = max(
        max_arr_diff(r["knn_predictions"], np.asarray(zk)),
        max_arr_diff(r["knn_variances"], np.asarray(ssk)),
        max_arr_diff(r["pinv_predictions"], np.asarray(zp)),
        max_arr_diff(r["pinv_variances"], np.asarray(ssp)),
    )
    assert err < 1e-9, f"Upstream PyKrige mismatch on k-NN/pinv: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'ok2d_knn8_and_pinv':26s} | max err = {err:.3e}")

    # 10: 2D Universal Kriging (regional_linear)
    r = recs["uk2d_linear_and_quadratic"]
    uk = UniversalKriging(
        trend_c[:, 0], trend_c[:, 1], trend_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        drift_terms=["regional_linear"],
        exact_values=True,
    )
    z, ss = uk.execute("points", q2_elev[:, 0], q2_elev[:, 1])
    err = max(max_arr_diff(r["lin_predictions"], np.asarray(z)), max_arr_diff(r["lin_variances"], np.asarray(ss)))
    assert err < 1e-10, f"Upstream PyKrige mismatch on UK2D linear: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'uk2d_regional_linear':26s} | max err = {err:.3e}")

    # 11: 3D Ordinary Kriging (anisotropic) + 3D Universal Kriging (regional_linear)
    r = recs["kriging_3d_ok_uk"]
    an = r["anisotropy"]
    ok3 = OrdinaryKriging3D(
        sub3_c[:, 0], sub3_c[:, 1], sub3_c[:, 2], sub3_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        anisotropy_scaling_y=an["scaling_y"],
        anisotropy_scaling_z=an["scaling_z"],
        anisotropy_angle_x=an["angle_x_deg"],
        anisotropy_angle_y=an["angle_y_deg"],
        anisotropy_angle_z=an["angle_z_deg"],
        exact_values=True,
    )
    z3, ss3 = ok3.execute("points", q3[:, 0], q3[:, 1], q3[:, 2])
    z3k, ss3k = ok3.execute("points", q3[:, 0], q3[:, 1], q3[:, 2], n_closest_points=10, backend="loop")
    uk3 = UniversalKriging3D(
        sub3_c[:, 0], sub3_c[:, 1], sub3_c[:, 2], sub3_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model"]["params"]),
        drift_terms=["regional_linear"],
        exact_values=True,
    )
    zu3, ssu3 = uk3.execute("points", q3[:, 0], q3[:, 1], q3[:, 2])
    err = max(
        max_arr_diff(r["ok3_predictions"], np.asarray(z3)),
        max_arr_diff(r["ok3_variances"], np.asarray(ss3)),
        max_arr_diff(r["ok3_knn_predictions"], np.asarray(z3k)),
        max_arr_diff(r["ok3_knn_variances"], np.asarray(ss3k)),
        max_arr_diff(r["uk3_lin_predictions"], np.asarray(zu3)),
        max_arr_diff(r["uk3_lin_variances"], np.asarray(ssu3)),
    )
    assert err < 1e-10, f"Upstream PyKrige mismatch on 3D OK/UK: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'kriging_3d_ok_uk_knn':26s} | max err = {err:.3e}")

    # 12: 2D & 3D Kriging with External Drift (KED via PyKrige drift_terms=["specified"])
    r = recs["ked_2d_and_3d"]
    ext2_s = 0.04 * elev_c[:, 0] - 0.02 * elev_c[:, 1]
    ext2_q = 0.04 * q2_elev[:, 0] - 0.02 * q2_elev[:, 1]
    ked2 = UniversalKriging(
        elev_c[:, 0], elev_c[:, 1], elev_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model2"]["params"]),
        drift_terms=["specified"],
        specified_drift=[ext2_s],
        exact_values=True,
    )
    zk2, ssk2 = ked2.execute("points", q2_elev[:, 0], q2_elev[:, 1], specified_drift_arrays=[ext2_q])
    ext3_s = 0.05 * sub3_c[:, 0] + 0.12 * sub3_c[:, 2]
    ext3_q = 0.05 * q3[:, 0] + 0.12 * q3[:, 2]
    ked3 = UniversalKriging3D(
        sub3_c[:, 0], sub3_c[:, 1], sub3_c[:, 2], sub3_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model3"]["params"]),
        drift_terms=["specified"],
        specified_drift=[ext3_s],
        exact_values=True,
    )
    zk3, ssk3 = ked3.execute("points", q3[:, 0], q3[:, 1], q3[:, 2], specified_drift_arrays=[ext3_q])
    err = max(
        max_arr_diff(r["ked2_predictions"], np.asarray(zk2)),
        max_arr_diff(r["ked2_variances"], np.asarray(ssk2)),
        max_arr_diff(r["ked3_predictions"], np.asarray(zk3)),
        max_arr_diff(r["ked3_variances"], np.asarray(ssk3)),
    )
    assert err < 1e-10, f"Upstream PyKrige mismatch on 2D/3D KED: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'ked_2d_and_3d':26s} | max err = {err:.3e}")

    # 13: 3D exact_values=False & 3D pseudo_inv=True
    r = recs["krige3d_non_exact_pinv_utf16_dir3d"]
    ok3_ne = OrdinaryKriging3D(
        sub3_c[:, 0], sub3_c[:, 1], sub3_c[:, 2], sub3_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model3_nug"]["params"]),
        exact_values=False,
    )
    z3ne, ss3ne = ok3_ne.execute("points", q3[:, 0], q3[:, 1], q3[:, 2])
    ok3_pi = OrdinaryKriging3D(
        sub3_c[:, 0], sub3_c[:, 1], sub3_c[:, 2], sub3_v,
        variogram_model="spherical",
        variogram_parameters=params_dict("Spherical", r["model3"]["params"]),
        exact_values=True,
        pseudo_inv=True,
    )
    z3pi, ss3pi = ok3_pi.execute("points", q3[:, 0], q3[:, 1], q3[:, 2])
    err = max(
        max_arr_diff(r["ok3_ne_predictions"], np.asarray(z3ne)),
        max_arr_diff(r["ok3_ne_variances"], np.asarray(ss3ne)),
        max_arr_diff(r["ok3_pi_predictions"], np.asarray(z3pi)),
        max_arr_diff(r["ok3_pi_variances"], np.asarray(ss3pi)),
    )
    assert err < 1e-9, f"Upstream PyKrige mismatch on 3D non-exact/pinv: {err}"
    max_err = max(max_err, err)
    print(f"  PASS vs upstream PyKrige {'ok3_non_exact_and_pinv':26s} | max err = {err:.3e}")

    print(f"PASS Upstream GeoStat-Framework/PyKrige direct verification passed! max_err={max_err:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
