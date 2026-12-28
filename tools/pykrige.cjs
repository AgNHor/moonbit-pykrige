#!/usr/bin/env node
"use strict";

const crypto = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");

const HELP_TEXT = `moonbit-pykrige CLI (Pure MoonBit Geostatistics, Variogram & 2D/3D Kriging Suite)

Usage:
  node tools/pykrige.cjs --help
  node tools/pykrige.cjs variogram [options] [<input.csv | -> | --stdin | --dataset <name>]
  node tools/pykrige.cjs krige2d   [options] [<input.csv | -> | --stdin | --dataset <name>]
  node tools/pykrige.cjs krige3d   [options] [<input.csv | -> | --stdin | --dataset <name>]
  node tools/pykrige.cjs loocv     [options] [<input.csv | -> | --stdin | --dataset <name>]
  node tools/pykrige.cjs audit     [options] [<input.csv | -> | --stdin | --dataset <name>]
  node tools/pykrige.cjs diff      [--tol <eps>] [--out <file> [--exclusive]] <baseline.json> <candidate.json>
  node tools/pykrige.cjs render-svg  [options] [<input.csv | -> | --stdin | --dataset <name>] [output.svg]
  node tools/pykrige.cjs render-html [options] [<input.csv | -> | --stdin | --dataset <name>] [output.html]

Options:
  --stdin                    Read CSV table from standard input (strict UTF-8 or UTF-16 LE/BE BOM; CRLF supported)
  --dataset <name>           Built-in benchmark (elevation_2d, anisotropic_vein_2d, linear_trend_2d,
                             pykrige_doc_2d, subsurface_3d)
  --dim <2|3>                Spatial dimension for variogram/loocv/audit (default: 2; auto 3 for subsurface_3d)
  --method <ok|uk>           Kriging method: Ordinary (ok) or Universal (uk) (default: ok)
  --drift <kind>             UK drift: constant, regional_linear, regional_quadratic (default: regional_linear)
  --model <kind>             Variogram model: linear, power, gaussian, spherical, exponential, hole-effect
  --estimator <kind>         Variogram estimator: matheron or cressie-hawkins (default: matheron)
  --nlags <n>                Number of experimental variogram lag bins (default: 6)
  --weight / --no-weight     Enable/disable short-lag weighting during variogram fit (default: --weight)
  --azimuth <deg>            Directional 2D/3D variogram azimuth in degrees CCW from +X
  --dip <deg>                Directional 3D variogram dip angle in degrees (-90..90)
  --tolerance <deg>          Directional variogram half-angle tolerance in degrees (default: 22.5)
  --anisotropy-scaling <s>   2D anisotropy y-scaling factor (default: 1.0)
  --anisotropy-angle <deg>   2D anisotropy CCW rotation angle in degrees (default: 0.0)
  --anisotropy-sy <sy>       3D anisotropy y-scaling factor (default: 1.0)
  --anisotropy-sz <sz>       3D anisotropy z-scaling factor (default: 1.0)
  --anisotropy-ax <deg>      3D anisotropy X rotation angle in degrees (default: 0.0)
  --anisotropy-ay <deg>      3D anisotropy Y rotation angle in degrees (default: 0.0)
  --anisotropy-az <deg>      3D anisotropy Z rotation angle in degrees (default: 0.0)
  --exact / --no-exact       Exact interpolation at sample nodes vs nugget filtering (default: --exact)
  --pseudo-inv               Use symmetric Jacobi Moore-Penrose pseudo-inverse solver
  --n-closest <k>            Moving-neighborhood k-NN sample count (default: global)
  --duplicates <policy>      Coincident points policy: reject (default) or average
  --nx <n> --ny <n> --nz <n> Regular grid resolution (defaults: nx=12, ny=12, nz=4)
  --max-rmse <val>           Audit gate maximum allowed LOOCV RMSE (exit 3 on breach)
  --min-r2 <val>             Audit gate minimum allowed LOOCV R^2 (exit 3 on breach)
  --tol <val>                Snapshot diff absolute tolerance (default: 1e-9; exit 3 on breach)
  --svg-mode <map|variogram> SVG visualization mode for render-svg (default: map)
  --title <text>             Chart/report title for render-svg / render-html
  --out <file>               Write primary output to <file>
  --exclusive                Atomic publish via sibling temp file + fsync + hard link; fail if target exists

JSON Schema:
  All JSON responses include "schema": "moonbit.pykrige.v1".

Exit codes:
  0  Success / audit certified / diff passed
  2  Usage, file I/O, UTF-8 decoding, exclusive collision, or CSV/parameter validation error
  3  Audit certification failed or snapshot diff exceeded tolerance
`;

function loadCore() {
  const root = path.resolve(__dirname, "..");
  const candidates = [
    path.join(root, "_build", "js", "release", "build", "js", "js.js"),
    path.join(root, "_build", "js", "debug", "build", "js", "js.js"),
  ];
  for (const p of candidates) {
    if (fs.existsSync(p)) {
      return require(p);
    }
  }
  console.error(
    "Compiled MoonBit JS bundle not found. Run: moon build --target js --release"
  );
  process.exit(2);
}

function decodeStrictText(buf, label) {
  if (buf.length >= 2 && buf[0] === 0xff && buf[1] === 0xfe) {
    if ((buf.length - 2) % 2 !== 0) {
      console.error(`Invalid UTF-16 LE encoding in ${label}: odd byte length`);
      process.exit(2);
    }
    const dec = new TextDecoder("utf-16le", { fatal: true, ignoreBOM: false });
    try {
      const txt = dec.decode(buf);
      if (txt.includes("\u0000")) {
        console.error(`Unexpected NUL code unit in UTF-16 LE input ${label}`);
        process.exit(2);
      }
      return txt;
    } catch (err) {
      console.error(`Invalid UTF-16 LE encoding in ${label}: ${err.message}`);
      process.exit(2);
    }
  }
  if (buf.length >= 2 && buf[0] === 0xfe && buf[1] === 0xff) {
    if ((buf.length - 2) % 2 !== 0) {
      console.error(`Invalid UTF-16 BE encoding in ${label}: odd byte length`);
      process.exit(2);
    }
    const dec = new TextDecoder("utf-16be", { fatal: true, ignoreBOM: false });
    try {
      const txt = dec.decode(buf);
      if (txt.includes("\u0000")) {
        console.error(`Unexpected NUL code unit in UTF-16 BE input ${label}`);
        process.exit(2);
      }
      return txt;
    } catch (err) {
      console.error(`Invalid UTF-16 BE encoding in ${label}: ${err.message}`);
      process.exit(2);
    }
  }
  const dec = new TextDecoder("utf-8", { fatal: true, ignoreBOM: false });
  try {
    const txt = dec.decode(buf);
    if (txt.includes("\u0000")) {
      console.error(`Unexpected NUL byte in UTF-8 input ${label}`);
      process.exit(2);
    }
    return txt;
  } catch (err) {
    console.error(`Invalid UTF-8 encoding in ${label}: ${err.message}`);
    process.exit(2);
  }
}

function decodeStrictUtf8(buf, label) {
  return decodeStrictText(buf, label);
}

function readCsvInput(opts, core) {
  if (opts.dataset !== null) {
    const res = JSON.parse(core.dataset_csv_json(opts.dataset));
    if (!res.ok) {
      writeStdoutAndExit(JSON.stringify(res) + "\n", 2);
      process.exit(2);
    }
    return { csv: res.csv, autoDim: res.dimension, label: opts.dataset };
  }
  let raw;
  let label;
  if (opts.useStdin || (opts.positional.length >= 1 && opts.positional[0] === "-")) {
    label = "stdin";
    try {
      raw = fs.readFileSync(0);
    } catch (err) {
      console.error(`Failed to read stdin: ${err.message}`);
      process.exit(2);
    }
    if (raw.length === 0) {
      console.error("Empty stdin CSV input");
      process.exit(2);
    }
  } else if (opts.positional.length >= 1) {
    label = opts.positional[0];
    try {
      raw = fs.readFileSync(label);
    } catch (err) {
      console.error(`Failed to read file '${label}': ${err.message}`);
      process.exit(2);
    }
  } else {
    console.error("Missing CSV input path, --stdin, or --dataset <name>. Use --help.");
    process.exit(2);
  }
  return { csv: decodeStrictUtf8(raw, label), autoDim: null, label };
}

function readJsonFileStrict(filePath) {
  let raw;
  try {
    raw = fs.readFileSync(filePath);
  } catch (err) {
    console.error(`Failed to read JSON file '${filePath}': ${err.message}`);
    process.exit(2);
  }
  const text = decodeStrictUtf8(raw, filePath);
  try {
    return JSON.parse(text);
  } catch (err) {
    console.error(`Invalid JSON in '${filePath}': ${err.message}`);
    process.exit(2);
  }
}

function extractPredVarArrays(obj, label) {
  if (obj && obj.grid && Array.isArray(obj.grid.z) && Array.isArray(obj.grid.ss)) {
    return { preds: obj.grid.z, vars: obj.grid.ss };
  }
  if (obj && Array.isArray(obj.predictions) && Array.isArray(obj.variances)) {
    return { preds: obj.predictions, vars: obj.variances };
  }
  if (obj && obj.loocv && Array.isArray(obj.loocv.predicted) && Array.isArray(obj.loocv.variances)) {
    return { preds: obj.loocv.predicted, vars: obj.loocv.variances };
  }
  console.error(
    `Snapshot '${label}' must contain grid.{z,ss}, {predictions,variances}, or loocv.{predicted,variances}`
  );
  process.exit(2);
}

function writeFileOutput(destPath, content, exclusive) {
  const resolved = path.resolve(destPath);
  const parent = path.dirname(resolved);
  const buf = Buffer.isBuffer(content) ? content : Buffer.from(content, "utf8");
  if (!exclusive) {
    try {
      fs.writeFileSync(resolved, buf);
      return;
    } catch (err) {
      console.error(`Failed to write '${destPath}': ${err.message}`);
      process.exit(2);
    }
  }
  const tmpName = `.pykrige-tmp-${process.pid}-${crypto.randomBytes(6).toString("hex")}`;
  const tmpPath = path.join(parent, tmpName);
  let fd = null;
  let linked = false;
  try {
    fd = fs.openSync(tmpPath, "wx", 0o644);
    fs.writeFileSync(fd, buf);
    fs.fsyncSync(fd);
    fs.closeSync(fd);
    fd = null;
    fs.linkSync(tmpPath, resolved);
    linked = true;
  } catch (err) {
    if (fd !== null) {
      try {
        fs.closeSync(fd);
      } catch (_) {}
    }
    try {
      if (fs.existsSync(tmpPath)) {
        fs.unlinkSync(tmpPath);
      }
    } catch (_) {}
    console.error(`Failed exclusive publish to '${destPath}': ${err.message}`);
    process.exit(2);
  }
  try {
    fs.unlinkSync(tmpPath);
  } catch (err) {
    console.error(
      `Published '${destPath}' but failed cleaning temp '${tmpPath}': ${err.message}`
    );
    process.exit(2);
  }
  if (!linked) {
    process.exit(2);
  }
}

function writeStdoutAndExit(text, exitCode) {
  process.stdout.on("error", (err) => {
    console.error(`stdout: ${err.message}`);
    process.exit(2);
  });
  process.stdout.write(text, () => {
    process.exit(exitCode);
  });
}

function parseIntOpt(name, raw) {
  if (!/^-?\d+$/.test(raw)) {
    console.error(`${name} must be an integer, got '${raw}'`);
    process.exit(2);
  }
  const n = Number(raw);
  if (!Number.isSafeInteger(n)) {
    console.error(`${name} out of integer range: '${raw}'`);
    process.exit(2);
  }
  return n;
}

function parseFloatOpt(name, raw) {
  const n = Number(raw);
  if (!Number.isFinite(n)) {
    console.error(`${name} must be a finite number, got '${raw}'`);
    process.exit(2);
  }
  return n;
}

function parseFlags(args) {
  const opts = {
    useStdin: false,
    dataset: null,
    dim: null,
    method: "ok",
    drift: null,
    model: "spherical",
    estimator: "matheron",
    nlags: 6,
    weight: true,
    useAzimuth: false,
    azimuth: 0.0,
    useDip: false,
    dip: 0.0,
    tolerance: 22.5,
    anisoScaling: 1.0,
    anisoAngle: 0.0,
    anisoSy: 1.0,
    anisoSz: 1.0,
    anisoAx: 0.0,
    anisoAy: 0.0,
    anisoAz: 0.0,
    exact: true,
    pseudoInv: false,
    nClosest: 0,
    duplicates: "reject",
    nx: 12,
    ny: 12,
    nz: 4,
    maxRmse: -1.0,
    minR2: -1.0e120,
    tol: 1.0e-9,
    svgMode: "map",
    title: null,
    outPath: null,
    exclusive: false,
    positional: [],
  };

  for (let i = 0; i < args.length; i++) {
    const tok = args[i];
    const needVal = (name) => {
      if (i + 1 >= args.length) {
        console.error(`${name} requires a value`);
        process.exit(2);
      }
      return args[++i];
    };
    if (tok === "--stdin") opts.useStdin = true;
    else if (tok === "--exclusive") opts.exclusive = true;
    else if (tok === "--weight") opts.weight = true;
    else if (tok === "--no-weight") opts.weight = false;
    else if (tok === "--exact") opts.exact = true;
    else if (tok === "--no-exact") opts.exact = false;
    else if (tok === "--pseudo-inv") opts.pseudoInv = true;
    else if (tok === "--dataset") opts.dataset = needVal(tok);
    else if (tok === "--dim") opts.dim = parseIntOpt(tok, needVal(tok));
    else if (tok === "--method") opts.method = needVal(tok);
    else if (tok === "--drift") opts.drift = needVal(tok);
    else if (tok === "--model") opts.model = needVal(tok);
    else if (tok === "--estimator") opts.estimator = needVal(tok);
    else if (tok === "--nlags") opts.nlags = parseIntOpt(tok, needVal(tok));
    else if (tok === "--azimuth") {
      opts.useAzimuth = true;
      opts.azimuth = parseFloatOpt(tok, needVal(tok));
    } else if (tok === "--dip") {
      opts.useDip = true;
      opts.dip = parseFloatOpt(tok, needVal(tok));
    } else if (tok === "--tolerance") opts.tolerance = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-scaling") opts.anisoScaling = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-angle") opts.anisoAngle = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-sy") opts.anisoSy = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-sz") opts.anisoSz = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-ax") opts.anisoAx = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-ay") opts.anisoAy = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--anisotropy-az") opts.anisoAz = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--n-closest") opts.nClosest = parseIntOpt(tok, needVal(tok));
    else if (tok === "--duplicates") opts.duplicates = needVal(tok);
    else if (tok === "--nx") opts.nx = parseIntOpt(tok, needVal(tok));
    else if (tok === "--ny") opts.ny = parseIntOpt(tok, needVal(tok));
    else if (tok === "--nz") opts.nz = parseIntOpt(tok, needVal(tok));
    else if (tok === "--max-rmse") opts.maxRmse = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--min-r2") opts.minR2 = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--tol") opts.tol = parseFloatOpt(tok, needVal(tok));
    else if (tok === "--svg-mode") opts.svgMode = needVal(tok);
    else if (tok === "--title") opts.title = needVal(tok);
    else if (tok === "--out") opts.outPath = needVal(tok);
    else if (tok.startsWith("--")) {
      console.error(`Unknown option '${tok}'. Use --help.`);
      process.exit(2);
    } else {
      opts.positional.push(tok);
    }
  }
  if (opts.drift === null) {
    opts.drift = opts.method.toLowerCase() === "uk" || opts.method.toLowerCase() === "universal"
      ? "regional_linear"
      : "constant";
  }
  return opts;
}

function main() {
  const argv = process.argv.slice(2);
  if (
    argv.length === 0 ||
    (argv.length === 1 && (argv[0] === "--help" || argv[0] === "-h"))
  ) {
    writeStdoutAndExit(HELP_TEXT, 0);
    return;
  }

  const cmd = argv[0];
  const opts = parseFlags(argv.slice(1));
  const core = loadCore();

  if (cmd === "variogram") {
    const src = readCsvInput(opts, core);
    const dim = opts.dim !== null ? opts.dim : src.autoDim || 2;
    let resStr;
    if (dim === 2) {
      resStr = core.variogram_2d_json(
        src.csv,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoScaling,
        opts.anisoAngle,
        opts.weight,
        opts.azimuth,
        opts.useAzimuth,
        opts.tolerance,
        opts.duplicates
      );
    } else if (dim === 3) {
      resStr = core.variogram_3d_json(
        src.csv,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoSy,
        opts.anisoSz,
        opts.anisoAx,
        opts.anisoAy,
        opts.anisoAz,
        opts.weight,
        opts.azimuth,
        opts.useAzimuth,
        opts.dip,
        opts.useDip,
        opts.tolerance,
        opts.duplicates
      );
    } else {
      console.error(`--dim must be 2 or 3, got ${dim}`);
      process.exit(2);
    }
    const parsed = JSON.parse(resStr);
    const code = parsed.ok ? 0 : 2;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "krige2d") {
    const src = readCsvInput(opts, core);
    const resStr = core.krige_2d_json(
      src.csv,
      opts.method,
      opts.drift,
      opts.model,
      opts.nlags,
      opts.estimator,
      opts.anisoScaling,
      opts.anisoAngle,
      opts.exact,
      opts.pseudoInv,
      opts.nClosest,
      opts.nx,
      opts.ny,
      opts.duplicates
    );
    const parsed = JSON.parse(resStr);
    const code = parsed.ok ? 0 : 2;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "krige3d") {
    const src = readCsvInput(opts, core);
    const resStr = core.krige_3d_json(
      src.csv,
      opts.method,
      opts.drift,
      opts.model,
      opts.nlags,
      opts.estimator,
      opts.anisoSy,
      opts.anisoSz,
      opts.anisoAx,
      opts.anisoAy,
      opts.anisoAz,
      opts.exact,
      opts.pseudoInv,
      opts.nClosest,
      opts.nx,
      opts.ny,
      opts.nz,
      opts.duplicates
    );
    const parsed = JSON.parse(resStr);
    const code = parsed.ok ? 0 : 2;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "loocv") {
    const src = readCsvInput(opts, core);
    const dim = opts.dim !== null ? opts.dim : src.autoDim || 2;
    let resStr;
    if (dim === 2) {
      resStr = core.loocv_2d_json(
        src.csv,
        opts.method,
        opts.drift,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoScaling,
        opts.anisoAngle,
        opts.exact,
        opts.pseudoInv,
        opts.nClosest,
        opts.duplicates
      );
    } else if (dim === 3) {
      resStr = core.loocv_3d_json(
        src.csv,
        opts.method,
        opts.drift,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoSy,
        opts.anisoSz,
        opts.anisoAx,
        opts.anisoAy,
        opts.anisoAz,
        opts.exact,
        opts.pseudoInv,
        opts.nClosest,
        opts.duplicates
      );
    } else {
      console.error(`--dim must be 2 or 3, got ${dim}`);
      process.exit(2);
    }
    const parsed = JSON.parse(resStr);
    const code = parsed.ok ? 0 : 2;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "audit") {
    const src = readCsvInput(opts, core);
    const dim = opts.dim !== null ? opts.dim : src.autoDim || 2;
    let resStr;
    if (dim === 2) {
      resStr = core.audit_2d_json(
        src.csv,
        opts.method,
        opts.drift,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoScaling,
        opts.anisoAngle,
        opts.exact,
        opts.pseudoInv,
        opts.nClosest,
        opts.maxRmse,
        opts.minR2,
        opts.duplicates
      );
    } else if (dim === 3) {
      resStr = core.audit_3d_json(
        src.csv,
        opts.method,
        opts.drift,
        opts.model,
        opts.nlags,
        opts.estimator,
        opts.anisoSy,
        opts.anisoSz,
        opts.anisoAx,
        opts.anisoAy,
        opts.anisoAz,
        opts.exact,
        opts.pseudoInv,
        opts.nClosest,
        opts.maxRmse,
        opts.minR2,
        opts.duplicates
      );
    } else {
      console.error(`--dim must be 2 or 3, got ${dim}`);
      process.exit(2);
    }
    const parsed = JSON.parse(resStr);
    const code = !parsed.ok ? 2 : parsed.audit.certified ? 0 : 3;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "diff") {
    if (opts.positional.length < 2) {
      console.error("Usage: diff [--tol <eps>] <baseline.json> <candidate.json>");
      process.exit(2);
    }
    const baseObj = readJsonFileStrict(opts.positional[0]);
    const candObj = readJsonFileStrict(opts.positional[1]);
    const b = extractPredVarArrays(baseObj, opts.positional[0]);
    const c = extractPredVarArrays(candObj, opts.positional[1]);
    const resStr = core.diff_arrays_json(
      b.preds.join(","),
      b.vars.join(","),
      c.preds.join(","),
      c.vars.join(","),
      opts.tol
    );
    const parsed = JSON.parse(resStr);
    const code = !parsed.ok ? 2 : parsed.diff.passed ? 0 : 3;
    if (opts.outPath && parsed.ok) {
      writeFileOutput(opts.outPath, resStr + "\n", opts.exclusive);
    }
    writeStdoutAndExit(resStr + "\n", code);
  } else if (cmd === "render-svg") {
    const src = readCsvInput(opts, core);
    const title = opts.title || `MoonBit PyKrige — ${path.basename(src.label)}`;
    const out = core.render_svg_2d(
      src.csv,
      opts.svgMode,
      opts.method,
      opts.drift,
      opts.model,
      opts.nlags,
      opts.estimator,
      opts.nx,
      opts.ny,
      title,
      opts.duplicates
    );
    if (!out.startsWith("<svg")) {
      writeStdoutAndExit(out + "\n", 2);
      return;
    }
    const dest =
      opts.outPath ||
      (opts.dataset !== null || opts.useStdin
        ? opts.positional[0] || null
        : opts.positional[1] || null);
    if (dest) {
      writeFileOutput(dest, out, opts.exclusive);
      process.exit(0);
    } else {
      writeStdoutAndExit(out, 0);
    }
  } else if (cmd === "render-html") {
    const src = readCsvInput(opts, core);
    const title = opts.title || `MoonBit PyKrige Report — ${path.basename(src.label)}`;
    const out = core.render_html_2d(
      src.csv,
      opts.method,
      opts.drift,
      opts.model,
      opts.nlags,
      opts.estimator,
      opts.nx,
      opts.ny,
      title,
      opts.duplicates
    );
    if (!out.startsWith("<!DOCTYPE html>")) {
      writeStdoutAndExit(out + "\n", 2);
      return;
    }
    const dest =
      opts.outPath ||
      (opts.dataset !== null || opts.useStdin
        ? opts.positional[0] || null
        : opts.positional[1] || null);
    if (dest) {
      writeFileOutput(dest, out, opts.exclusive);
      process.exit(0);
    } else {
      writeStdoutAndExit(out, 0);
    }
  } else {
    console.error(`Unknown command '${cmd}'. Use --help.`);
    process.exit(2);
  }
}

main();
