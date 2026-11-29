"""app.py -- Flask web interface (wrapper) for the Dfhipp FHI98PP package.

Run with:  python3 app.py [--port 8765] [--host 127.0.0.1]
Nothing in the Fortran package is modified; this server only writes the
Fortran unit files, invokes src/fhipp.x / src/pslp.x, and parses the output.
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

from flask import Flask, abort, jsonify, request, send_from_directory

import element_db
import engine
import xc_catalog

app = Flask(__name__, static_folder="static")
app.json.sort_keys = False


@app.after_request
def _static_no_cache(resp):
    """Revalidate JS/CSS on every load: browsers otherwise apply heuristic
    caching to Flask dev-server static files and can serve stale scripts
    after an app update (index.html itself is a navigation, so it is fresh)."""
    if request.path.startswith("/static/"):
        resp.headers["Cache-Control"] = "no-cache"
    return resp


# ---------------------------------------------------------------------------
# Pages
# ---------------------------------------------------------------------------

@app.get("/")
def index():
    return app.send_static_file("index.html")


# ---------------------------------------------------------------------------
# Reference data
# ---------------------------------------------------------------------------

@app.get("/api/elements")
def api_elements():
    return jsonify(element_db.list_elements())


@app.get("/api/element")
def api_element():
    path = request.args.get("path", "")
    cfg = element_db.load_element(path)
    if cfg is None:
        abort(404, "element input not found")
    return jsonify(cfg)


@app.get("/api/xc")
def api_xc():
    return jsonify({"builtin": xc_catalog.BUILTIN,
                    "libxc_presets": xc_catalog.LIBXC_PRESETS,
                    "notes": xc_catalog.NOTES,
                    "sic_help": xc_catalog.SIC_HELP})


@app.get("/api/libxc")
def api_libxc():
    path = Path(__file__).resolve().parent / "static" / "libxc_functionals.json"
    if not path.exists():
        abort(501, "libxc catalog missing - run webapp/build_libxc_catalog.py")
    return jsonify(json.loads(path.read_text()))


# ---------------------------------------------------------------------------
# Validation, run
# ---------------------------------------------------------------------------

def validate(cfg: dict) -> list[str]:
    errs = []
    try:
        z = float(cfg.get("z", 0))
        if z <= 0 or z > 120:
            errs.append("nuclear charge Z must be in (0, 120]")
    except (TypeError, ValueError):
        errs.append("Z must be a number")
    nc, nv = int(cfg.get("nc", -1)), int(cfg.get("nv", -1))
    states = cfg.get("states") or []
    if nc < 0 or nv < 0 or nc + nv == 0:
        errs.append("nc and nv must be non-negative with nc+nv >= 1")
    if len(states) != nc + nv:
        errs.append(f"states list has {len(states)} entries but nc+nv = {nc + nv}")
    for s in states:
        try:
            n, l, f = int(s["n"]), int(s["l"]), float(s["f"])
            if l < 0 or l > 4 or n <= l:
                errs.append(f"invalid state n={n} l={l} (need 0<=l<n<=...)")
            if f < 0 or f > 2 * (2 * n + 1):
                errs.append(f"occupation {f} out of range for n={n}")
        except (KeyError, TypeError, ValueError):
            errs.append("malformed state entry")
    if not str(cfg.get("iexc", "")).strip():
        errs.append("xc functional (iexc) must not be empty")
    if str(cfg.get("iexc", "")).strip().isdigit() and not (
            0 <= int(cfg["iexc"]) <= 11):
        errs.append("built-in iexc must be between 1 and 11 "
                    "(use the LibXC field for LibXC names/ids)")
    lmax = int(cfg.get("lmax", 0))
    if lmax < 0 or lmax > 4:
        errs.append("lmax must be 0..4")
    if cfg.get("s_pp_def") not in ("h", "t"):
        errs.append("default pseudopotential type must be h or t")
    for c in cfg.get("channels") or []:
        try:
            l = int(c["l"])
            rct = float(c["rct"])
            if l < 0 or l > 4 or rct <= 0 or rct > 30:
                errs.append(f"channel override l={l} rc={rct} out of sensible range")
            if c["type"] not in ("h", "t"):
                errs.append(f"channel type for l={l} must be h or t")
        except (KeyError, TypeError, ValueError):
            errs.append("malformed channel override")
    sic = cfg.get("sic") or {}
    if sic.get("enabled"):
        vs = str(sic.get("vshift", "auto")).strip()
        if vs.lower() != "auto":
            try:
                float(vs)
            except ValueError:
                errs.append("SIC shift must be 'auto' or a number (eV)")
    return errs


@app.post("/api/preview")
def api_preview():
    cfg = request.get_json(force=True)
    errs = validate(cfg)
    if errs:
        return jsonify({"errors": errs}), 400
    return jsonify(engine.preview(cfg))


@app.post("/api/run")
def api_run():
    cfg = request.get_json(force=True)
    errs = validate(cfg)
    if errs:
        return jsonify({"errors": errs}), 400
    cfg["name"] = engine.sanitize_name(cfg.get("name", ""))
    run_id = time.strftime("%Y%m%d-%H%M%S") + "-" + cfg["name"]
    if (engine.RUNS_DIR / run_id).exists():
        run_id += f"-{int(time.time() * 1000) % 1000}"
    results = engine.execute(cfg, run_id)
    results = engine.clean_json(results)
    code = 200 if results["status"] == "ok" else 500
    return jsonify(results), code


@app.get("/api/runs")
def api_runs():
    return jsonify(engine.list_runs())


@app.get("/api/runs/<run_id>")
def api_run_get(run_id):
    res = engine.load_run(run_id)
    if res is None:
        abort(404)
    return jsonify(engine.clean_json(res))


@app.get("/api/runs/<run_id>/file/<path:fname>")
def api_run_file(run_id, fname):
    rdir = engine.run_dir_path(run_id).resolve()
    fpath = (rdir / fname).resolve()
    if not str(fpath).startswith(str(rdir)) or not fpath.is_file():
        abort(404)
    return send_from_directory(fpath.parent, fpath.name, as_attachment=True)


def main():
    ap = argparse.ArgumentParser(description="Dfhipp FHI98PP web interface")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--debug", action="store_true")
    args = ap.parse_args()
    engine.RUNS_DIR.mkdir(parents=True, exist_ok=True)
    print(f"FHI98PP web interface on http://{args.host}:{args.port}")
    app.run(host=args.host, port=args.port, debug=args.debug, threaded=True)


if __name__ == "__main__":
    main()
