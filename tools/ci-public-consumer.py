#!/usr/bin/env python3
"""Build and run the standalone external public-package consumer (`examples/public_consumer`)
inside an isolated `moon work` workspace across JS, Wasm-GC, and Native backends."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP = {"_build", ".git", ".mooncakes", "__pycache__", "node_modules"}


def copy_tree(src: Path, dst: Path) -> None:
    def ignore(directory, names):
        return [n for n in names if n in SKIP]

    shutil.copytree(src, dst, ignore=ignore)


def run_cmd(cmd, cwd: Path, env: dict) -> str:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command {cmd} failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc.stdout


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="pykrige-pub-consumer-") as td:
        ws = Path(td)
        product = ws / "product"
        receiver = ws / "receiver"
        copy_tree(ROOT, product)
        shutil.copytree(ROOT / "examples" / "public_consumer", receiver)
        nested = product / "examples" / "public_consumer"
        if nested.exists():
            shutil.rmtree(nested)

        env = os.environ.copy()
        run_cmd(["moon", "work", "init", "./product", "./receiver"], ws, env)
        env["MOON_WORK"] = str((ws / "moon.work").resolve())

        results = {}
        for target in ("js", "wasm-gc", "native"):
            run_cmd(
                ["moon", "-C", str(receiver), "check", "--target", target, "--deny-warn"],
                ws,
                env,
            )
            out = run_cmd(
                ["moon", "-C", str(receiver), "run", ".", "--target", target],
                ws,
                env,
            )
            lines = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("{")]
            assert lines, f"No JSON output from public_consumer on {target}:\n{out}"
            payload = json.loads(lines[-1])
            assert payload["ok"] is True, f"public_consumer ok=False on {target}: {payload}"
            assert payload["ok2d_certified"] is True
            assert payload["uk2d_certified"] is True
            assert payload["ok3d_certified"] is True
            assert payload["ked2d_certified"] is True
            assert payload["grid_cells"] == 144
            assert payload["svg_bytes"] > 2000
            assert payload["html_bytes"] > 5000
            results[target] = payload
            print(
                f"  PASS public_consumer [{target:7s}] | sha256={payload['ok2d_sha256'][:16]} "
                f"| uk2d_rmse={payload['uk2d_loocv_rmse']:.4f} | svg={payload['svg_bytes']}B "
                f"| html={payload['html_bytes']}B"
            )

        base = results["js"]
        for t in ("wasm-gc", "native"):
            cur = results[t]
            for k in (
                "ok2d_certified",
                "uk2d_certified",
                "ok3d_certified",
                "ked2d_certified",
                "ok2d_sha256",
                "grid_cells",
            ):
                assert cur[k] == base[k], (
                    f"Cross-backend mismatch on {k}: js={base[k]} vs {t}={cur[k]}"
                )
            for k in ("ok2d_loocv_rmse", "uk2d_loocv_rmse", "ok3d_loocv_rmse"):
                assert abs(cur[k] - base[k]) < 1e-11, (
                    f"Cross-backend float mismatch on {k}: js={base[k]} vs {t}={cur[k]}"
                )

    print("PASS Standalone public-package consumer verified across JS, Wasm-GC, and Native!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
