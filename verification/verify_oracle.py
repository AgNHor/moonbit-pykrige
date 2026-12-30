#!/usr/bin/env python3
"""Independent Python 3 + NumPy/SciPy geostatistics oracle & 3-backend MoonBit parity verifier.

Independently re-implements:
  - All 6 PyKrige theoretical variogram models (Linear, Power, Gaussian, Spherical, Exponential, Hole-Effect)
  - Matheron & Cressie-Hawkins experimental semivariograms
  - 2D & 3D geometric anisotropy transforms
  - 2D & 3D Ordinary and Universal Kriging (global LU, Moore-Penrose pinv, moving-neighborhood k-NN,
    exact_values=True/False, regional linear & regional quadratic drift)
  - True Leave-One-Out Cross-Validation (LOOCV)
  - Cross-backend parity across JS, Wasm-GC, and Native MoonBit release builds
  - Exact OSI Apache-2.0 LICENSE SHA-256 and upstream PyKrige BSD-3-Clause NOTICE check
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import statistics
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]
OFFICIAL_APACHE_2_0_SHA256 = (
    "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
)
EPS = 1.0e-10


def eval_variogram(kind: str, params: list[float], d: np.ndarray) -> np.ndarray:
    d = np.asarray(d, dtype=np.float64)
    if kind == "Linear":
        return params[0] * d + params[1]
    if kind == "Power":
        return np.where(d == 0.0, params[2], params[0] * np.power(d, params[1]) + params[2])
    if kind == "Gaussian":
        eff = params[1] * (4.0 / 7.0)
        return params[0] * (1.0 - np.exp(-((d / eff) ** 2))) + params[2]
    if kind == "Spherical":
        psill, rng, nug = params
        r = np.minimum(d / rng, 1.0)
        return np.where(d <= rng, psill * (1.5 * r - 0.5 * (r ** 3)) + nug, psill + nug)
    if kind == "Exponential":
        eff = params[1] / 3.0
        return params[0] * (1.0 - np.exp(-d / eff)) + params[2]
    if kind == "HoleEffect":
        eff = params[1] / 3.0
        u = d / eff
        return params[0] * (1.0 - (1.0 - u) * np.exp(-u)) + params[2]
    raise ValueError(f"Unknown variogram kind: {kind}")


def adjust_anisotropy_2d(pts: np.ndarray, center: np.ndarray, scaling: float, angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c, s = math.cos(rad), math.sin(rad)
    rot = np.array([[c, s], [-s, c]], dtype=np.float64)
    stretch = np.diag([1.0, scaling])
    return ((pts - center) @ rot.T) @ stretch.T + center


def adjust_anisotropy_3d(
    pts: np.ndarray,
    center: np.ndarray,
    sy: float,
    sz: float,
    ax: float,
    ay: float,
    az: float,
) -> np.ndarray:
    rx_a, ry_a, rz_a = math.radians(ax), math.radians(ay), math.radians(az)
    cx, sx = math.cos(rx_a), math.sin(rx_a)
    cy, sy_s = math.cos(ry_a), math.sin(ry_a)
    cz, sz_s = math.cos(rz_a), math.sin(rz_a)
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, sx], [0.0, -sx, cx]])
    Ry = np.array([[cy, 0.0, -sy_s], [0.0, 1.0, 0.0], [sy_s, 0.0, cy]])
    Rz = np.array([[cz, sz_s, 0.0], [-sz_s, cz, 0.0], [0.0, 0.0, 1.0]])
    R = Rz @ Ry @ Rx
    S = np.diag([1.0, sy, sz])
    return ((pts - center) @ R.T) @ S.T + center


def drift_basis_2d(coords: np.ndarray, drift: str) -> np.ndarray:
    n = coords.shape[0]
    x, y = coords[:, 0], coords[:, 1]
    if drift == "constant":
        return np.ones((n, 1), dtype=np.float64)
    if drift == "linear":
        return np.column_stack([np.ones(n), x, y])
    if drift == "quadratic":
        return np.column_stack([np.ones(n), x, y, x * x, x * y, y * y])
    raise ValueError(drift)


def drift_basis_3d(coords: np.ndarray, drift: str) -> np.ndarray:
    n = coords.shape[0]
    x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
    if drift == "constant":
        return np.ones((n, 1), dtype=np.float64)
    if drift == "linear":
        return np.column_stack([np.ones(n), x, y, z])
    if drift == "quadratic":
        return np.column_stack([np.ones(n), x, y, z, x * x, y * y, z * z, x * y, x * z, y * z])
    raise ValueError(drift)


def oracle_krige(
    coords: np.ndarray,
    values: np.ndarray,
    queries: np.ndarray,
    kind: str,
    params: list[float],
    *,
    drift: str = "constant",
    external_samples: np.ndarray | None = None,
    external_queries: np.ndarray | None = None,
    exact_values: bool = True,
    pseudo_inv: bool = False,
    n_closest: int | None = None,
    aniso_2d: tuple[float, float] | None = None,
    aniso_3d: tuple[float, float, float, float, float] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    dim_sp = coords.shape[1]
    center = np.mean(coords, axis=0)
    if dim_sp == 2 and aniso_2d is not None:
        adj_c = adjust_anisotropy_2d(coords, center, aniso_2d[0], aniso_2d[1])
        adj_q = adjust_anisotropy_2d(queries, center, aniso_2d[0], aniso_2d[1])
    elif dim_sp == 3 and aniso_3d is not None:
        adj_c = adjust_anisotropy_3d(coords, center, *aniso_3d)
        adj_q = adjust_anisotropy_3d(queries, center, *aniso_3d)
    else:
        adj_c = coords.copy()
        adj_q = queries.copy()

    if external_samples is not None and external_queries is not None:
        X_all = np.column_stack([np.ones(coords.shape[0]), external_samples])
        X_q = np.column_stack([np.ones(queries.shape[0]), external_queries])
    else:
        basis_fn = drift_basis_2d if dim_sp == 2 else drift_basis_3d
        X_all = basis_fn(coords, drift)
        X_q = basis_fn(queries, drift)
    m = X_all.shape[1]
    n = coords.shape[0]

    preds = np.zeros(queries.shape[0], dtype=np.float64)
    variances = np.zeros(queries.shape[0], dtype=np.float64)

    if n_closest is None or n_closest >= n:
        D = cdist(adj_c, adj_c)
        A = np.zeros((n + m, n + m), dtype=np.float64)
        A[:n, :n] = -eval_variogram(kind, params, D)
        np.fill_diagonal(A[:n, :n], 0.0)
        A[:n, n:] = X_all
        A[n:, :n] = X_all.T
        A_pinv = np.linalg.pinv(A, rcond=1e-12) if pseudo_inv else None

        Dq = cdist(adj_q, adj_c)
        for qi in range(queries.shape[0]):
            b = np.zeros(n + m, dtype=np.float64)
            dq = Dq[qi]
            b[:n] = -eval_variogram(kind, params, dq)
            if exact_values:
                b[:n] = np.where(dq <= EPS, 0.0, b[:n])
            b[n:] = X_q[qi]
            w = A_pinv @ b if pseudo_inv else np.linalg.solve(A, b)
            preds[qi] = float(np.dot(w[:n], values))
            variances[qi] = float(-np.dot(w, b))
    else:
        k = n_closest
        Dq = cdist(adj_q, adj_c)
        for qi in range(queries.shape[0]):
            dq = Dq[qi]
            nbrs = np.argsort(dq, kind="mergesort")[:k]
            sub_c = adj_c[nbrs]
            sub_v = values[nbrs]
            sub_X = X_all[nbrs]
            D = cdist(sub_c, sub_c)
            A = np.zeros((k + m, k + m), dtype=np.float64)
            A[:k, :k] = -eval_variogram(kind, params, D)
            np.fill_diagonal(A[:k, :k], 0.0)
            A[:k, k:] = sub_X
            A[k:, :k] = sub_X.T
            b = np.zeros(k + m, dtype=np.float64)
            dq_sub = dq[nbrs]
            b[:k] = -eval_variogram(kind, params, dq_sub)
            if exact_values:
                b[:k] = np.where(dq_sub <= EPS, 0.0, b[:k])
            b[k:] = X_q[qi]
            w = np.linalg.pinv(A, rcond=1e-12) @ b if pseudo_inv else np.linalg.solve(A, b)
            preds[qi] = float(np.dot(w[:k], sub_v))
            variances[qi] = float(-np.dot(w, b))
    return preds, variances


def oracle_loocv(coords, values, kind, params, external_samples=None, **kwargs):
    n = coords.shape[0]
    preds = np.zeros(n)
    variances = np.zeros(n)
    for i in range(n):
        mask = np.arange(n) != i
        if external_samples is not None:
            p, v = oracle_krige(
                coords[mask],
                values[mask],
                coords[i : i + 1],
                kind,
                params,
                external_samples=external_samples[mask],
                external_queries=external_samples[i : i + 1],
                **kwargs,
            )
        else:
            p, v = oracle_krige(coords[mask], values[mask], coords[i : i + 1], kind, params, **kwargs)
        preds[i] = p[0]
        variances[i] = v[0]
    err = preds - values
    rmse = float(np.sqrt(np.mean(err ** 2)))
    mae = float(np.mean(np.abs(err)))
    me = float(np.mean(err))
    sst = float(np.sum((values - np.mean(values)) ** 2))
    r2 = 1.0 - float(np.sum(err ** 2)) / sst
    msdr = float(np.mean((err ** 2) / variances))
    return {"rmse": rmse, "mae": mae, "me": me, "r_squared": r2, "msdr": msdr}


def oracle_experimental_3d_dir(
    coords: np.ndarray, values: np.ndarray, nlags: int, az_deg: float, dip_deg: float, tol_deg: float
):
    az_r, dip_r = math.radians(az_deg), math.radians(dip_deg)
    u = np.array([math.cos(dip_r) * math.cos(az_r), math.cos(dip_r) * math.sin(az_r), math.sin(dip_r)])
    cos_tol = math.cos(math.radians(tol_deg))
    n = coords.shape[0]
    dists, dzs = [], []
    for i in range(n):
        for j in range(i + 1, n):
            vec = coords[j] - coords[i]
            d = float(np.linalg.norm(vec))
            if d > 0.0 and abs(float(np.dot(vec, u)) / d) >= cos_tol:
                dists.append(d)
                dzs.append(abs(float(values[j] - values[i])))
    dists = np.array(dists)
    dzs = np.array(dzs)
    dmax = float(np.max(dists))
    bw = dmax / nlags
    lags, gam, cnts = [], [], []
    for b in range(nlags):
        bins = np.minimum(nlags - 1, np.floor(dists / bw).astype(int))
        idx = np.where((dists > 0.0) & (bins == b))[0]
        if len(idx) == 0:
            continue
        lags.append(float(np.mean(dists[idx])))
        cnts.append(int(len(idx)))
        gam.append(float(0.5 * np.mean(dzs[idx] ** 2)))
    return np.array(lags), np.array(gam), cnts


def oracle_experimental_2d(coords: np.ndarray, values: np.ndarray, nlags: int, estimator: str):
    n = coords.shape[0]
    dists = []
    dzs = []
    for i in range(n):
        for j in range(i + 1, n):
            dists.append(float(np.linalg.norm(coords[j] - coords[i])))
            dzs.append(abs(float(values[j] - values[i])))
    dists = np.array(dists)
    dzs = np.array(dzs)
    dmax = float(np.max(dists))
    bw = dmax / nlags
    lags, gam, cnts = [], [], []
    for b in range(nlags):
        bins = np.minimum(nlags - 1, np.floor(dists / bw).astype(int))
        idx = np.where((dists > 0.0) & (bins == b))[0]
        if len(idx) == 0:
            continue
        lags.append(float(np.mean(dists[idx])))
        cnts.append(int(len(idx)))
        if estimator == "matheron":
            gam.append(float(0.5 * np.mean(dzs[idx] ** 2)))
        else:
            nf = float(len(idx))
            ms = float(np.mean(np.sqrt(dzs[idx])))
            gam.append((ms ** 4) / (2.0 * (0.457 + 0.494 / nf + 0.045 / (nf * nf))))
    return np.array(lags), np.array(gam), cnts


def datasets():
    doc5_c = np.array([[0.3, 1.2], [1.9, 0.6], [1.1, 3.2], [3.3, 4.4], [4.7, 3.8]])
    doc5_v = np.array([0.47, 0.56, 0.74, 1.47, 1.74])

    elev_c = np.array([
        [5, 8], [22, 12], [45, 6], [68, 14], [92, 9],
        [11, 31], [34, 27], [53, 33], [77, 29], [95, 36],
        [7, 54], [28, 49], [51, 52], [72, 56], [91, 51],
        [14, 74], [36, 71], [58, 76], [80, 72], [96, 78],
        [9, 93], [31, 91], [54, 95], [76, 92], [93, 94],
    ], dtype=np.float64)
    elev_v = np.array([
        120.0
        + 48.0 * math.exp(-(((x - 35.0) / 30.0) ** 2 + ((y - 42.0) / 26.0) ** 2))
        + 36.0 * math.exp(-(((x - 76.0) / 24.0) ** 2 + ((y - 72.0) / 28.0) ** 2))
        + 0.08 * x - 0.05 * y
        for x, y in elev_c
    ])

    trend_c = np.array([
        [4, 7], [26, 11], [52, 8], [78, 15], [96, 6],
        [12, 32], [38, 29], [61, 35], [85, 31],
        [18, 56], [44, 52], [67, 58], [91, 54],
        [9, 77], [33, 74], [57, 79], [82, 76],
        [21, 94], [54, 92], [89, 95],
    ], dtype=np.float64)
    trend_v = np.array([
        50.0 + 0.18 * x - 0.12 * y + 4.5 * math.exp(-(((x - 50.0) / 28.0) ** 2 + ((y - 48.0) / 28.0) ** 2))
        for x, y in trend_c
    ])

    sub3_c = np.array([
        [10, 12, 5], [10, 12, 25], [10, 12, 48],
        [48, 14, 6], [48, 14, 27], [48, 14, 46],
        [88, 16, 8], [88, 16, 26], [88, 16, 49],
        [18, 52, 7], [18, 52, 24], [18, 52, 45],
        [54, 49, 9], [54, 49, 28], [54, 49, 47],
        [86, 55, 5], [86, 55, 25], [86, 55, 48],
        [22, 88, 6], [22, 88, 29], [22, 88, 46],
        [74, 86, 8], [74, 86, 26], [74, 86, 47],
    ], dtype=np.float64)
    sub3_v = np.array([
        15.0
        + 28.0 * math.exp(-(((x - 52.0) / 34.0) ** 2 + ((y - 48.0) / 34.0) ** 2 + ((z - 26.0) / 15.0) ** 2))
        + 0.06 * x - 0.04 * y + 0.15 * z
        for x, y, z in sub3_c
    ])
    return (doc5_c, doc5_v), (elev_c, elev_v), (trend_c, trend_v), (sub3_c, sub3_v)


def run_suite_on_backend(target: str) -> tuple[dict[str, dict], float]:
    js_path = ROOT / "_build" / "js" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.js"
    wasm_path = ROOT / "_build" / "wasm-gc" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.wasm"
    exe_name = "audit_suite.exe" if os.name == "nt" else "audit_suite.exe"
    native_path = ROOT / "_build" / "native" / "release" / "build" / "cmd" / "audit_suite" / exe_name
    if not native_path.is_file():
        native_path = ROOT / "_build" / "native" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite"

    if target == "js" and js_path.is_file():
        cmd = ["node", str(js_path)]
    elif target == "native" and native_path.is_file():
        cmd = [str(native_path)]
    elif target == "wasm-gc" and wasm_path.is_file():
        cmd = ["moonrun", str(wasm_path)]
    else:
        cmd = ["moon", "run", "cmd/audit_suite", "--target", target, "--release"]

    times = []
    out_text = ""
    for _ in range(5):
        t0 = time.perf_counter()
        cp = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", check=True)
        times.append((time.perf_counter() - t0) * 1000.0)
        out_text = cp.stdout
    records = {}
    for ln in out_text.splitlines():
        ln = ln.strip()
        if ln.startswith("{"):
            obj = json.loads(ln)
            records[obj["case"]] = obj
    return records, statistics.median(times)


def verify_license_and_notice() -> None:
    lic_bytes = (ROOT / "LICENSE").read_bytes()
    sha = hashlib.sha256(lic_bytes).hexdigest()
    assert sha == OFFICIAL_APACHE_2_0_SHA256, f"LICENSE SHA-256 mismatch: {sha}"
    notice = (ROOT / "NOTICE").read_text(encoding="utf-8")
    assert (
        "Copyright (c) 2015-2024, PyKrige Developers" in notice
        and "BSD 3-Clause" in notice
        and "not affiliated with" in notice
    ), "NOTICE missing verbatim 2015-2024 PyKrige Developers attribution or non-endorsement disclaimer"
    print(f"PASS LICENSE verbatim OSI Apache-2.0 (sha256={sha[:16]}...) + verbatim PyKrige (2015-2024) BSD-3-Clause NOTICE")


def max_arr_diff(a, b) -> float:
    return float(np.max(np.abs(np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64))))


def main() -> int:
    verify_license_and_notice()

    (doc5_c, doc5_v), (elev_c, elev_v), (trend_c, trend_v), (sub3_c, sub3_v) = datasets()
    q2_doc = np.array([[0.3, 1.2], [1.5, 1.8], [2.7, 2.9], [4.1, 4.2]])
    q2_elev = np.array([[25.0, 25.0], [50.0, 50.0], [75.0, 75.0]])
    q3 = np.array([[10.0, 12.0, 5.0], [35.0, 40.0, 20.0], [65.0, 60.0, 32.0]])

    backend_records = {}
    timings = {}
    for target in ("js", "wasm-gc", "native"):
        recs, med_ms = run_suite_on_backend(target)
        backend_records[target] = recs
        timings[target] = med_ms
        print(f"  Ran cmd/audit_suite [{target:7s}] -> {len(recs)} scenarios | median {med_ms:.2f} ms")

    # 1. Cross-backend numerical parity (js vs wasm-gc vs native)
    max_backend_drift = 0.0
    base = backend_records["js"]
    for t in ("wasm-gc", "native"):
        cur = backend_records[t]
        assert set(cur.keys()) == set(base.keys())
        for cname, rec in base.items():
            other = cur[cname]
            for k, val in rec.items():
                if isinstance(val, list) and val and isinstance(val[0], (int, float)):
                    d = max_arr_diff(val, other[k])
                    max_backend_drift = max(max_backend_drift, d)
                elif isinstance(val, dict):
                    for sk, sv in val.items():
                        if isinstance(sv, (int, float)) and not isinstance(sv, bool):
                            max_backend_drift = max(max_backend_drift, abs(sv - other[k][sk]))
                        elif isinstance(sv, list) and sv and isinstance(sv[0], (int, float)):
                            max_backend_drift = max(max_backend_drift, max_arr_diff(sv, other[k][sk]))
    assert max_backend_drift < 1e-12, f"Cross-backend drift too large: {max_backend_drift}"
    print(f"PASS 3-backend cross-parity (js / wasm-gc / native): max drift = {max_backend_drift:.3e}")

    # 2. Compare every scenario against independent Python + NumPy/SciPy oracle
    max_oracle_err = 0.0
    recs = backend_records["native"]

    # Cases 1..6: All 6 variogram models
    for cname in (
        "ok2d_linear", "ok2d_power", "ok2d_gaussian",
        "ok2d_spherical", "ok2d_exponential", "ok2d_hole_effect",
    ):
        r = recs[cname]
        kind = r["model"]["kind"]
        params = r["model"]["params"]
        p_ref, v_ref = oracle_krige(doc5_c, doc5_v, q2_doc, kind, params, exact_values=True)
        cv_ref = oracle_loocv(doc5_c, doc5_v, kind, params, exact_values=True)
        e_p = max_arr_diff(r["predictions"], p_ref)
        e_v = max_arr_diff(r["variances"], v_ref)
        e_cv = max(abs(r["loocv"][k] - cv_ref[k]) for k in ("rmse", "mae", "me", "r_squared", "msdr"))
        err = max(e_p, e_v, e_cv)
        assert err < 1e-11, f"{cname} oracle error {err}"
        max_oracle_err = max(max_oracle_err, err)
        print(f"  PASS {cname:28s} | max oracle err = {err:.3e}")

    # Case 7: Non-exact nugget filtering
    r = recs["ok2d_spherical_non_exact"]
    p_ref, v_ref = oracle_krige(doc5_c, doc5_v, q2_doc, "Spherical", r["model"]["params"], exact_values=False)
    err = max(max_arr_diff(r["predictions"], p_ref), max_arr_diff(r["variances"], v_ref))
    assert err < 1e-11, err
    max_oracle_err = max(max_oracle_err, err)
    print(f"  PASS {'ok2d_spherical_non_exact':28s} | max oracle err = {err:.3e}")

    # Case 8: 2D Anisotropy
    r = recs["ok2d_anisotropic"]
    p_ref, v_ref = oracle_krige(
        doc5_c, doc5_v, q2_doc, "Spherical", r["model"]["params"],
        aniso_2d=(r["anisotropy"]["scaling"], r["anisotropy"]["angle_deg"]),
    )
    err = max(max_arr_diff(r["predictions"], p_ref), max_arr_diff(r["variances"], v_ref))
    assert err < 1e-11, err
    max_oracle_err = max(max_oracle_err, err)
    print(f"  PASS {'ok2d_anisotropic':28s} | max oracle err = {err:.3e}")

    # Case 9: 2D k-NN (k=8) + Jacobi pinv vs NumPy pinv
    r = recs["ok2d_elevation_knn8_and_pinv"]
    p_knn, v_knn = oracle_krige(elev_c, elev_v, q2_elev, "Spherical", r["model"]["params"], n_closest=8)
    p_pin, v_pin = oracle_krige(elev_c, elev_v, q2_elev, "Spherical", r["model"]["params"], pseudo_inv=True)
    err = max(
        max_arr_diff(r["knn_predictions"], p_knn),
        max_arr_diff(r["knn_variances"], v_knn),
        max_arr_diff(r["pinv_predictions"], p_pin),
        max_arr_diff(r["pinv_variances"], v_pin),
    )
    assert err < 1e-11, err
    max_oracle_err = max(max_oracle_err, err)
    print(f"  PASS {'ok2d_elevation_knn8_and_pinv':28s} | max oracle err = {err:.3e}")

    # Case 10: 2D UK linear & quadratic + LOOCV
    r = recs["uk2d_linear_and_quadratic"]
    p_l, v_l = oracle_krige(trend_c, trend_v, q2_elev, "Spherical", r["model"]["params"], drift="linear")
    p_q, v_q = oracle_krige(trend_c, trend_v, q2_elev, "Spherical", r["model"]["params"], drift="quadratic")
    cv_l = oracle_loocv(trend_c, trend_v, "Spherical", r["model"]["params"], drift="linear")
    err = max(
        max_arr_diff(r["lin_predictions"], p_l),
        max_arr_diff(r["lin_variances"], v_l),
        max_arr_diff(r["quad_predictions"], p_q),
        max_arr_diff(r["quad_variances"], v_q),
        max(abs(r["loocv"][k] - cv_l[k]) for k in ("rmse", "mae", "me", "r_squared", "msdr")),
    )
    assert err < 1e-11, err
    max_oracle_err = max(max_oracle_err, err)
    print(f"  PASS {'uk2d_linear_and_quadratic':28s} | max oracle err = {err:.3e}")

    # Case 11: 3D OK (aniso global + k-NN) & UK (linear + quadratic) + LOOCV
    r = recs["kriging_3d_ok_uk"]
    an3 = (
        r["anisotropy"]["scaling_y"],
        r["anisotropy"]["scaling_z"],
        r["anisotropy"]["angle_x_deg"],
        r["anisotropy"]["angle_y_deg"],
        r["anisotropy"]["angle_z_deg"],
    )
    p3, v3 = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model"]["params"], aniso_3d=an3)
    p3k, v3k = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model"]["params"], aniso_3d=an3, n_closest=10)
    p3l, v3l = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model"]["params"], drift="linear")
    p3q, v3q = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model"]["params"], drift="quadratic")
    cv3 = oracle_loocv(sub3_c, sub3_v, "Spherical", r["model"]["params"], aniso_3d=an3)
    err = max(
        max_arr_diff(r["ok3_predictions"], p3),
        max_arr_diff(r["ok3_variances"], v3),
        max_arr_diff(r["ok3_knn_predictions"], p3k),
        max_arr_diff(r["ok3_knn_variances"], v3k),
        max_arr_diff(r["uk3_lin_predictions"], p3l),
        max_arr_diff(r["uk3_lin_variances"], v3l),
        max_arr_diff(r["uk3_quad_predictions"], p3q),
        max_arr_diff(r["uk3_quad_variances"], v3q),
        max(abs(r["ok3_loocv"][k] - cv3[k]) for k in ("rmse", "mae", "me", "r_squared", "msdr")),
    )
    assert err < 1e-11, err
    max_oracle_err = max(max_oracle_err, err)
    print(f"  PASS {'kriging_3d_ok_uk':28s} | max oracle err = {err:.3e}")

    # Case 12: Matheron & Cressie-Hawkins experimental variograms + M/KM/FT unit invariance
    r = recs["variogram_and_unit_invariance"]
    lm, gm, cm = oracle_experimental_2d(elev_c, elev_v, 6, "matheron")
    lc, gc, cc = oracle_experimental_2d(elev_c, elev_v, 6, "cressie-hawkins")
    assert r["matheron"]["pair_counts"] == cm
    assert r["cressie_hawkins"]["pair_counts"] == cc
    err_v = max(
        max_arr_diff(r["matheron"]["lags"], lm),
        max_arr_diff(r["matheron"]["semivariance"], gm),
        max_arr_diff(r["cressie_hawkins"]["lags"], lc),
        max_arr_diff(r["cressie_hawkins"]["semivariance"], gc),
    )
    err_u = max(
        max_arr_diff(r["unit_m"], r["unit_km"]),
        max_arr_diff(r["unit_m"], r["unit_ft"]),
    )
    assert err_v < 1e-12 and err_u < 1e-11, (err_v, err_u)
    max_oracle_err = max(max_oracle_err, err_v, err_u)
    print(f"  PASS {'variogram_and_unit_invariance':28s} | vario={err_v:.3e}, unit_drift={err_u:.3e}")

    # Case 13: 2D & 3D Kriging with External Drift (KED) + native LOOCV
    r = recs["ked_2d_and_3d"]
    assert r["ked2_certified"] is True and r["ked3_certified"] is True
    ext2_s = (0.04 * elev_c[:, 0] - 0.02 * elev_c[:, 1])[:, None]
    ext2_q = (0.04 * q2_elev[:, 0] - 0.02 * q2_elev[:, 1])[:, None]
    pk2, vk2 = oracle_krige(
        elev_c, elev_v, q2_elev, "Spherical", r["model2"]["params"],
        external_samples=ext2_s, external_queries=ext2_q,
    )
    cv_k2 = oracle_loocv(elev_c, elev_v, "Spherical", r["model2"]["params"], external_samples=ext2_s)
    ext3_s = (0.05 * sub3_c[:, 0] + 0.12 * sub3_c[:, 2])[:, None]
    ext3_q = (0.05 * q3[:, 0] + 0.12 * q3[:, 2])[:, None]
    pk3, vk3 = oracle_krige(
        sub3_c, sub3_v, q3, "Spherical", r["model3"]["params"],
        external_samples=ext3_s, external_queries=ext3_q,
    )
    cv_k3 = oracle_loocv(sub3_c, sub3_v, "Spherical", r["model3"]["params"], external_samples=ext3_s)
    err_ked = max(
        max_arr_diff(r["ked2_predictions"], pk2),
        max_arr_diff(r["ked2_variances"], vk2),
        max(abs(r["ked2_loocv"][k] - cv_k2[k]) for k in ("rmse", "mae", "me", "r_squared", "msdr")),
        max_arr_diff(r["ked3_predictions"], pk3),
        max_arr_diff(r["ked3_variances"], vk3),
        max(abs(r["ked3_loocv"][k] - cv_k3[k]) for k in ("rmse", "mae", "me", "r_squared", "msdr")),
    )
    assert err_ked < 1e-11, f"KED oracle mismatch: {err_ked}"
    max_oracle_err = max(max_oracle_err, err_ked)
    print(f"  PASS {'ked_2d_and_3d':28s} | max oracle err = {err_ked:.3e}")

    # Case 14: 3D non-exact + 3D pinv + UTF-16 LE BOM invariance + 3D directional variogram
    r = recs["krige3d_non_exact_pinv_utf16_dir3d"]
    p3_ne, v3_ne = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model3_nug"]["params"], exact_values=False)
    p3_pi, v3_pi = oracle_krige(sub3_c, sub3_v, q3, "Spherical", r["model3"]["params"], pseudo_inv=True)
    l3d, g3d, c3d = oracle_experimental_3d_dir(sub3_c, sub3_v, 4, 0.0, 90.0, 25.0)
    assert r["exp3_vertical"]["pair_counts"] == c3d
    err_3x = max(
        max_arr_diff(r["ok3_ne_predictions"], p3_ne),
        max_arr_diff(r["ok3_ne_variances"], v3_ne),
        max_arr_diff(r["ok3_pi_predictions"], p3_pi),
        max_arr_diff(r["ok3_pi_variances"], v3_pi),
        max_arr_diff(r["unit_m"], r["unit_utf16le_km"]),
        max_arr_diff(r["exp3_vertical"]["lags"], l3d),
        max_arr_diff(r["exp3_vertical"]["semivariance"], g3d),
    )
    assert err_3x < 1e-10, f"3D extra oracle mismatch: {err_3x}"
    max_oracle_err = max(max_oracle_err, err_3x)
    print(f"  PASS {'krige3d_non_exact_pinv_utf16':28s} | max oracle err = {err_3x:.3e}")

    print(
        f"PASS Independent NumPy/SciPy oracle verified ALL scenarios! "
        f"max_oracle_err={max_oracle_err:.3e}, max_3backend_drift={max_backend_drift:.3e} | "
        f"Timings: native={timings['native']:.2f}ms, wasm-gc={timings['wasm-gc']:.2f}ms, js={timings['js']:.2f}ms"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
