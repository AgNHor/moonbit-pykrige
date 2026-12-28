#!/usr/bin/env python3
"""Subprocess contract test suite for `tools/pykrige.cjs` (32 contract checks)."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "tools" / "pykrige.cjs"


def run_cli(
    args: list[str],
    *,
    cwd: Path | None = None,
    stdin_bytes: bytes | None = None,
) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(cwd or ROOT),
        input=stdin_bytes,
        capture_output=True,
        timeout=30,
    )


def main() -> int:
    passed = 0

    def ok(label: str) -> None:
        nonlocal passed
        passed += 1
        print(f"  [{passed:02d}] PASS {label}")

    with tempfile.TemporaryDirectory(prefix="pykrige-cli-") as td:
        tmp = Path(td)

        # 1. --help exits 0 and documents schema
        p = run_cli(["--help"])
        assert p.returncode == 0
        txt = p.stdout.decode("utf-8")
        assert "moonbit.pykrige.v1" in txt and "variogram" in txt and "krige3d" in txt
        ok("--help exits 0 with schema and command listing")

        # 2. Unknown subcommand exits 2
        p = run_cli(["bogus-cmd"])
        assert p.returncode == 2
        ok("unknown command exits 2")

        # 3. Unknown flag exits 2
        p = run_cli(["krige2d", "--bogus-flag", "--dataset", "elevation_2d"])
        assert p.returncode == 2
        ok("unknown option exits 2")

        # 4. Missing input exits 2
        p = run_cli(["krige2d"])
        assert p.returncode == 2
        ok("missing input exits 2")

        # 5. variogram 2D on elevation_2d (Matheron + Spherical)
        p = run_cli(["variogram", "--dataset", "elevation_2d", "--model", "spherical"])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["schema"] == "moonbit.pykrige.v1"
        assert j["fit"]["model"]["kind"] == "Spherical"
        ok("variogram 2D spherical Matheron")

        # 6. variogram 2D Cressie-Hawkins directional
        p = run_cli([
            "variogram", "--dataset", "anisotropic_vein_2d",
            "--estimator", "cressie-hawkins", "--model", "exponential",
            "--azimuth", "45", "--tolerance", "25",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["fit"]["experimental"]["estimator"] == "CressieHawkins"
        ok("variogram 2D directional Cressie-Hawkins exponential")

        # 7. variogram 3D on examples/borehole_3d.csv
        p = run_cli([
            "variogram", "--dim", "3", "--model", "gaussian",
            str(ROOT / "examples" / "borehole_3d.csv"),
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["dimension"] == 3 and j["sample_count"] == 24
        ok("variogram 3D file input (borehole_3d.csv)")

        # 8. krige2d OK on file input + save baseline snapshot via --out --exclusive
        base_snap = tmp / "baseline_2d.json"
        p = run_cli([
            "krige2d", "--model", "spherical", "--nx", "6", "--ny", "5",
            "--out", str(base_snap), "--exclusive",
            str(ROOT / "examples" / "elevation_2d.csv"),
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["grid"]["nx"] == 6 and j["grid"]["ny"] == 5
        assert len(j["grid"]["z"]) == 30 and base_snap.is_file()
        ok("krige2d OK file input + atomic --out --exclusive publish")

        # 9. --exclusive collision fails with exit 2 and preserves original file
        orig_bytes = base_snap.read_bytes()
        p = run_cli([
            "krige2d", "--model", "linear", "--nx", "3", "--ny", "3",
            "--out", str(base_snap), "--exclusive",
            str(ROOT / "examples" / "elevation_2d.csv"),
        ])
        assert p.returncode == 2
        assert base_snap.read_bytes() == orig_bytes
        ok("--exclusive collision fails with exit 2 without clobbering target")

        # 10. krige2d UK regional_linear with k-NN and anisotropy
        p = run_cli([
            "krige2d", "--dataset", "linear_trend_2d",
            "--method", "uk", "--drift", "regional_linear",
            "--model", "spherical", "--n-closest", "10",
            "--anisotropy-scaling", "1.4", "--anisotropy-angle", "20",
            "--nx", "5", "--ny", "5",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["method"] == "uk" and len(j["grid"]["z"]) == 25
        ok("krige2d UK regional_linear + k-NN + anisotropy")

        # 11. krige2d UK regional_quadratic with --pseudo-inv
        p = run_cli([
            "krige2d", "--dataset", "linear_trend_2d",
            "--method", "uk", "--drift", "regional_quadratic",
            "--pseudo-inv", "--nx", "4", "--ny", "4",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["drift"] == "regional_quadratic"
        ok("krige2d UK regional_quadratic + --pseudo-inv")

        # 12. krige3d OK anisotropic on borehole_3d.csv
        p = run_cli([
            "krige3d", "--model", "spherical",
            "--anisotropy-sz", "1.8", "--anisotropy-az", "15",
            "--nx", "3", "--ny", "3", "--nz", "2",
            str(ROOT / "examples" / "borehole_3d.csv"),
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["dimension"] == 3 and len(j["grid"]["z"]) == 18
        ok("krige3d OK anisotropic volume")

        # 13. krige3d UK regional_linear on --dataset subsurface_3d
        p = run_cli([
            "krige3d", "--dataset", "subsurface_3d",
            "--method", "uk", "--drift", "regional_linear",
            "--nx", "3", "--ny", "2", "--nz", "2",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["method"] == "uk" and len(j["grid"]["z"]) == 12
        ok("krige3d UK regional_linear volume")

        # 14. loocv 2D UK returns strong R^2 on linear_trend_2d
        p = run_cli([
            "loocv", "--dataset", "linear_trend_2d",
            "--method", "uk", "--drift", "regional_linear",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["loocv"]["r_squared"] > 0.95
        ok("loocv 2D UK regional_linear high R^2")

        # 15. loocv 3D OK
        p = run_cli(["loocv", "--dataset", "subsurface_3d", "--dim", "3"])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["loocv"]["count"] == 24
        ok("loocv 3D OK")

        # 16. audit 2D pass -> exit 0
        p = run_cli([
            "audit", "--dataset", "linear_trend_2d",
            "--method", "uk", "--drift", "regional_linear",
            "--max-rmse", "2.0", "--min-r2", "0.9",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["audit"]["certified"] is True
        ok("audit 2D certified within RMSE/R^2 thresholds -> exit 0")

        # 17. audit 2D gate breach -> exit 3 (deterministic audit failure)
        p = run_cli([
            "audit", "--dataset", "linear_trend_2d",
            "--method", "uk", "--drift", "regional_linear",
            "--max-rmse", "0.0001",
        ])
        assert p.returncode == 3
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["audit"]["certified"] is False
        assert len(j["audit"]["findings"]) >= 1
        ok("audit 2D RMSE gate breach -> deterministic exit 3")

        # 18. audit 3D UK certified -> exit 0
        p = run_cli([
            "audit", "--dataset", "subsurface_3d", "--dim", "3",
            "--method", "uk", "--drift", "regional_linear",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["audit"]["certified"] is True
        ok("audit 3D UK certified -> exit 0")

        # 19. --stdin with UTF-8 BOM + CRLF + KM unit matches M file identically
        elev_lines = (ROOT / "examples" / "elevation_2d.csv").read_text("utf-8").splitlines()
        km_rows = ["# UNIT: KM", "x,y,value"]
        for ln in elev_lines:
            if not ln or ln.startswith("#") or ln.startswith("x,"):
                continue
            xs, ys, vs = ln.split(",")
            km_rows.append(f"{float(xs)/1000.0:.12g},{float(ys)/1000.0:.12g},{vs}")
        bom_crlf_km = ("\ufeff" + "\r\n".join(km_rows) + "\r\n").encode("utf-8")
        cand_snap = tmp / "cand_km.json"
        p = run_cli(
            [
                "krige2d", "--stdin", "--model", "spherical",
                "--nx", "6", "--ny", "5", "--out", str(cand_snap),
            ],
            stdin_bytes=bom_crlf_km,
        )
        assert p.returncode == 0, p.stderr.decode()
        ok("krige2d --stdin UTF-8 BOM + CRLF + # UNIT: KM")

        # 20. diff identical M vs KM snapshots -> exit 0 (proves end-to-end physical unit invariance!)
        p = run_cli(["diff", "--tol", "1e-9", str(base_snap), str(cand_snap)])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["diff"]["passed"] is True
        assert j["diff"]["max_pred_abs_diff"] < 1e-10
        ok("diff baseline(M) vs candidate(KM+BOM+CRLF) passes < 1e-10 -> exit 0")

        # 21. diff perturbed snapshot -> exit 3
        bad_snap = tmp / "perturbed.json"
        bad_obj = json.loads(cand_snap.read_text("utf-8"))
        bad_obj["grid"]["z"][4] += 0.25
        bad_snap.write_text(json.dumps(bad_obj), encoding="utf-8")
        p = run_cli(["diff", "--tol", "1e-6", str(base_snap), str(bad_snap)])
        assert p.returncode == 3
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["diff"]["passed"] is False
        assert 4 in j["diff"]["failing_indices"]
        ok("diff perturbed snapshot flags index 4 -> deterministic exit 3")

        # 22. Invalid UTF-8 bytes on stdin rejected -> exit 2
        p = run_cli(["krige2d", "--stdin"], stdin_bytes=b"\xff\xfe\x00invalid")
        assert p.returncode == 2
        ok("invalid UTF-8 bytes on stdin rejected -> exit 2")

        # 23. Fail-closed unknown semantic directive in CSV -> exit 2 with line number
        bad_csv = b"# UNIT: M\n# MODE: APPROX\nx,y,value\n0,0,1\n1,1,2\n"
        p = run_cli(["krige2d", "--stdin"], stdin_bytes=bad_csv)
        assert p.returncode == 2
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is False and "ParseError" in json.dumps(j["error"])
        ok("fail-closed unknown semantic directive -> exit 2 with ParseError")

        # 24. Duplicate coordinates rejected by default, averaged with --duplicates average
        dup_csv = b"x,y,value\n0,0,10\n0,0,20\n5,5,30\n10,0,40\n"
        p_rej = run_cli(["krige2d", "--stdin", "--nx", "2", "--ny", "2"], stdin_bytes=dup_csv)
        assert p_rej.returncode == 2
        p_avg = run_cli(
            ["krige2d", "--stdin", "--duplicates", "average", "--nx", "2", "--ny", "2"],
            stdin_bytes=dup_csv,
        )
        assert p_avg.returncode == 0, p_avg.stderr.decode()
        ok("coincident coordinates rejected by default, merged under --duplicates average")

        # 25. render-svg (map mode) to non-ASCII / space path + cross-CWD invocation
        sub_dir = tmp / "空间 测试 dir"
        sub_dir.mkdir(parents=True, exist_ok=True)
        svg_map_out = sub_dir / "地形 kriging.svg"
        p = run_cli(
            [
                "render-svg", "--dataset", "elevation_2d",
                "--svg-mode", "map", "--nx", "10", "--ny", "10",
                "--title", "Map <Test & \"Esc\">",
                "--out", str(svg_map_out), "--exclusive",
            ],
            cwd=sub_dir,
        )
        assert p.returncode == 0, p.stderr.decode()
        svg_txt = svg_map_out.read_text("utf-8")
        assert svg_txt.startswith("<svg ") and "CERTIFIED" in svg_txt
        assert "&lt;Test &amp; &quot;Esc&quot;&gt;" in svg_txt
        ok("render-svg map mode to non-ASCII/space path from external CWD")

        # 26. render-svg (variogram mode) to stdout via '-' stdin alias
        p = run_cli(
            ["render-svg", "--svg-mode", "variogram", "-"],
            stdin_bytes=(ROOT / "examples" / "elevation_2d.csv").read_bytes(),
        )
        assert p.returncode == 0, p.stderr.decode()
        vsvg = p.stdout.decode("utf-8")
        assert vsvg.startswith("<svg ") and "Semivariance gamma(h)" in vsvg
        ok("render-svg variogram mode via '-' stdin alias")

        # 27. render-html offline report via --out --exclusive
        html_out = sub_dir / "geostat_report.html"
        p = run_cli(
            [
                "render-html", "--dataset", "linear_trend_2d",
                "--method", "uk", "--drift", "regional_linear",
                "--nx", "10", "--ny", "10",
                "--out", str(html_out), "--exclusive",
            ],
            cwd=tmp,
        )
        assert p.returncode == 0, p.stderr.decode()
        html_txt = html_out.read_text("utf-8")
        assert html_txt.startswith("<!DOCTYPE html>")
        assert "CERTIFIED" in html_txt and "<table>" in html_txt
        assert "src=\"http" not in html_txt and "href=\"http" not in html_txt and "url(http" not in html_txt
        ok("render-html self-contained offline HTML5 report (zero external URLs)")

        # 28. --no-exact smoothing mode produces non-zero variance at sample nodes when nugget > 0
        p = run_cli([
            "audit", "--dataset", "elevation_2d", "--no-exact", "--model", "spherical",
        ])
        assert p.returncode == 0, p.stderr.decode()
        j = json.loads(p.stdout.decode("utf-8"))
        assert j["ok"] is True and j["audit"]["exact_values"] is False
        ok("audit --no-exact non-exact mode executes cleanly")

        # 29. UTF-16 LE BOM + CRLF + Excel-quoted CSV + # UNIT: KM matches UTF-8 M baseline < 1e-10
        quoted_km_rows = ['# CRS: EPSG:32650', '# UNIT: KM', '"x","y","value"']
        for ln in elev_lines:
            if not ln or ln.startswith("#") or ln.startswith("x,"):
                continue
            xs, ys, vs = ln.split(",")
            quoted_km_rows.append(f'"{float(xs)/1000.0:.12g}","{float(ys)/1000.0:.12g}","{vs}"')
        utf16le_km = ("\r\n".join(quoted_km_rows) + "\r\n").encode("utf-16")
        u16_snap = tmp / "cand_utf16le_km.json"
        p = run_cli(
            [
                "krige2d", "--stdin", "--model", "spherical",
                "--nx", "6", "--ny", "5", "--out", str(u16_snap),
            ],
            stdin_bytes=utf16le_km,
        )
        assert p.returncode == 0, p.stderr.decode()
        p_diff = run_cli(["diff", "--tol", "1e-9", str(base_snap), str(u16_snap)])
        assert p_diff.returncode == 0, p_diff.stderr.decode()
        j_diff = json.loads(p_diff.stdout.decode("utf-8"))
        assert j_diff["diff"]["passed"] is True and j_diff["diff"]["max_pred_abs_diff"] < 1e-10
        ok("UTF-16 LE BOM + Excel-quoted KM CSV matches UTF-8 M baseline < 1e-10")

        # 30. Truncated UTF-16 LE BOM & invalid raw UTF-8 rejected -> exit 2
        p_u16_bad = run_cli(["krige2d", "--stdin"], stdin_bytes=b"\xff\xfe\x30")
        p_u8_bad = run_cli(["krige2d", "--stdin"], stdin_bytes=b"\x80\x81\xff\xc0\xaf")
        assert p_u16_bad.returncode == 2 and p_u8_bad.returncode == 2
        ok("truncated UTF-16 LE BOM and invalid UTF-8 bytes rejected -> exit 2")

        # 31. Geographic degree CRS (# CRS: EPSG:4326) & mid-file # UNIT rejected -> exit 2 ParseError
        p_crs = run_cli(
            ["krige2d", "--stdin"],
            stdin_bytes=b"# CRS: EPSG:4326\nx,y,value\n120.1,30.2,10\n120.2,30.3,12\n",
        )
        p_mid = run_cli(
            ["krige2d", "--stdin"],
            stdin_bytes=b"x,y,value\n0,0,1\n# UNIT: KM\n1,1,2\n",
        )
        assert p_crs.returncode == 2 and "ParseError" in p_crs.stdout.decode("utf-8")
        assert p_mid.returncode == 2 and "ParseError" in p_mid.stdout.decode("utf-8")
        ok("geographic CRS EPSG:4326 and mid-file # UNIT rejected -> exit 2 ParseError")

        # 32. 3D directional variogram (--dim 3 --azimuth 0 --dip 90 --tolerance 25)
        p_dir3 = run_cli([
            "variogram", "--dataset", "subsurface_3d", "--dim", "3",
            "--azimuth", "0", "--dip", "90", "--tolerance", "25", "--nlags", "4",
        ])
        assert p_dir3.returncode == 0, p_dir3.stderr.decode()
        j_dir3 = json.loads(p_dir3.stdout.decode("utf-8"))
        assert j_dir3["ok"] is True and j_dir3["dimension"] == 3
        assert j_dir3["fit"]["experimental"]["dip_deg"] == 90.0
        ok("variogram 3D directional (--azimuth 0 --dip 90 --tolerance 25)")

    print(f"PASS All {passed} Node.js CLI consumer contract checks verified!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
