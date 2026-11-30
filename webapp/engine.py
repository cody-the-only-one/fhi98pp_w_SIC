"""
engine.py -- Python wrapper for the FHI98PP (Dfhipp) Fortran executables.

This module is a pure *external* wrapper: it generates the Fortran logical-unit
input files (fort.20, fort.21, fort.22, fort.31, ...), runs ``src/fhipp.x`` and
``src/pslp.x`` in isolated run directories, assembles the ``.cpi``
pseudopotential file exactly like the original ``work/psgen`` csh script, and
parses every log / radial output file into JSON-friendly Python structures.

None of the Fortran source code is modified or required to change.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import time
from pathlib import Path

# ----------------------------------------------------------------------------
# Locations & constants
# ----------------------------------------------------------------------------

WEBAPP_DIR = Path(__file__).resolve().parent
ROOT = WEBAPP_DIR.parent                      # the Dfhipp package directory
SRC_DIR = ROOT / "src"
FHIPP = SRC_DIR / "fhipp.x"
PSLP = SRC_DIR / "pslp.x"
MCSCF = SRC_DIR / "mcscf.x"
ELEMENTS_DIR = ROOT / "bin" / "Elements"
RUNS_DIR = WEBAPP_DIR / "runs"

HA2EV = 27.211386
RY2EV = 13.605693

# Fortran unit files copied from fhipp runs (name -> (artifact suffix, role))
FHIPP_ARTIFACTS = {
    "fort.19": "core density (true core, .fc)",
    "fort.23": "main fhipp summary log (.dat)",
    "fort.25": "pseudo-valence radial density",
    "fort.27": "NLCC model-core density",
    "fort.28": "unscreening potentials",
    "fort.37": "all-electron effective potential (.aep)",
    "fort.38": "all-electron radial wavefunctions",
    "fort.39": "pseudo vs all-electron wavefunctions",
    "fort.40": "ionic pseudopotential & pseudo-wavefunction, l=0",
    "fort.41": "ionic pseudopotential & pseudo-wavefunction, l=1",
    "fort.42": "ionic pseudopotential & pseudo-wavefunction, l=2",
    "fort.43": "ionic pseudopotential & pseudo-wavefunction, l=3",
    "fort.44": "ionic pseudopotential & pseudo-wavefunction, l=4",
    "fort.45": "screened pseudopotential, l=0",
    "fort.46": "screened pseudopotential, l=1",
    "fort.47": "screened pseudopotential, l=2",
    "fort.48": "screened pseudopotential, l=3",
    "fort.49": "screened pseudopotential, l=4",
}
PSLP_ARTIFACTS = {
    f"fort.{50 + l}": f"all-electron logarithmic derivative, l={l}" for l in range(5)
} | {
    f"fort.{60 + l}": f"semilocal logarithmic derivative, l={l}" for l in range(5)
} | {
    f"fort.{70 + l}": f"Kleinman-Bylander logarithmic derivative, l={l}" for l in range(5)
}

LNUM = {True: ".t.", False: ".f."}


# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------

def _f(tok: str):
    """Safe float conversion (Fortran D exponents tolerated)."""
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def read_float_rows(path: Path, start_line: int = 0):
    """Read whitespace-separated numeric rows, skipping non-numeric lines."""
    rows = []
    if not path.exists():
        return rows
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i < start_line:
                continue
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            vals = [_f(p) for p in parts]
            if any(v is None for v in vals):
                continue
            rows.append(vals)
    return rows


FLOAT_RE = r"[-+]?\d+(?:\.\d*)?(?:[eEdD][-+]?\d+)?"


# ----------------------------------------------------------------------------
# .ini (fort.22) parsing / building
# ----------------------------------------------------------------------------

def parse_ini(text: str) -> dict:
    """Parse a generic fhi98PP initialization file (fort.22 format)."""
    cfg = {"symbol": "", "z": 0.0, "nc": 0, "nv": 0, "iexc": "8", "rnlc": 0.0,
           "lmax": 0, "s_pp_def": "h", "states": [], "channels": []}
    lines = []
    for raw in text.splitlines():
        if not raw.strip():
            continue
        data = raw.split(":", 1)[0].strip()
        lines.append(data.split() if data else [])
    if not lines:
        raise ValueError("empty .ini file")
    hdr = lines[0]
    cfg["z"] = _f(hdr[0]) or 0.0
    cfg["nc"] = int(float(hdr[1]))
    cfg["nv"] = int(float(hdr[2]))
    cfg["iexc"] = str(hdr[3])
    cfg["rnlc"] = _f(hdr[4]) if len(hdr) > 4 else 0.0
    for row in lines[1:1 + cfg["nc"] + cfg["nv"]]:
        cfg["states"].append({"n": int(float(row[0])), "l": int(float(row[1])),
                              "f": _f(row[2])})
    rest = lines[1 + cfg["nc"] + cfg["nv"]:]
    if rest:
        cfg["lmax"] = int(float(rest[0][0]))
        cfg["s_pp_def"] = rest[0][1] if len(rest[0]) > 1 else "h"
        for row in rest[1:]:
            if len(row) >= 4:
                cfg["channels"].append({"l": int(float(row[0])), "rct": _f(row[1]),
                                        "et": _f(row[2]), "type": row[3]})
    return cfg


def build_ini(cfg: dict) -> str:
    z = float(cfg["z"])
    nc, nv = int(cfg["nc"]), int(cfg["nv"])
    iexc = str(cfg["iexc"]).strip()
    rnlc = float(cfg.get("rnlc", 0.0) or 0.0)
    states = cfg["states"]
    if len(states) != nc + nv:
        raise ValueError(f"number of states ({len(states)}) != nc+nv ({nc + nv})")
    out = [f"{z:8.2f}  {nc:2d}  {nv:2d}  {iexc}  {rnlc:6.2f}  : z nc nv iexc rnlc"]
    for k, s in enumerate(states):
        ln = f"{int(s['n']):5d}  {int(s['l']):2d}  {float(s['f']):7.2f}"
        if k == 0:
            ln += "      : n l f"
        out.append(ln)
    out.append(f"{int(cfg['lmax'])}  {cfg['s_pp_def']}            : lmax s_pp_def")
    for k, c in enumerate(cfg.get("channels") or []):
        ln = (f"{int(c['l'])}  {float(c['rct']):8.4f}  "
              f"{float(c.get('et', 0.0) or 0.0):8.4f}  {c['type']}")
        if k == 0:
            ln += "     : lt rct et s_pp_type"
        out.append(ln)
    return "\n".join(out) + "\n"


def build_fort20(cfg: dict) -> str:
    """fort.20: 'tdopsp tnrl [tsic] [tmcscf] [tsicref]' + optional SIC parameter line."""
    tdopsp = not cfg.get("all_electron_only", False)   # .f. = all-electron only
    tnrl = bool(cfg.get("tnrl", False))                # .t. = non-relativistic
    sic = cfg.get("sic") or {}
    line1 = f"{LNUM[tdopsp]} {LNUM[tnrl]}"
    if sic.get("enabled"):
        vshift = str(sic.get("vshift", "auto")).strip()
        rcuts = [str(x) for x in (sic.get("rcuts") or []) if str(x).strip() != ""]
        if sic.get("mode") == "sicps":
            # tsicps is the 6th token; exclusive with tsic/tsicref. V_shift is
            # fixed 0; optional line 2 keyword 'avg' selects the
            # spherical-average inversion potential.
            line1 += " .f. .f. .f. .t."
            return line1 + "\n" + ("avg\n" if sic.get("psavg") else "\n")
        if sic.get("mode") == "sicref":
            # tsicref is the 5th token and exclusive with tsic; earlier tokens must be explicit
            line1 += " .f. .f. .t."
        else:
            line1 += " .t."
        line2 = vshift + (" " + " ".join(rcuts) if rcuts else "")
        return line1 + "\n" + line2 + "\n"
    return line1 + "\n"


def build_fort21(cfg: dict) -> str:
    """fort.21 control lines for pslp.x (the .ini content follows as fort.22)."""
    chk = cfg.get("pslp") or {}
    lloc = int(chk.get("lloc", cfg["lmax"]))
    lbeg, lend = int(chk.get("lbeg", 0)), int(chk.get("lend", cfg["lmax"]))
    rld = float(chk.get("rld", 0.0) or 0.0)
    l1 = f"{lloc} {lbeg} {lend} {int(cfg['lmax'])} {rld} : LLOC LBEG LEND LMAX RLD"
    toks = [LNUM[bool(chk.get("tlgd", True))], LNUM[bool(chk.get("tkb", True))],
            LNUM[bool(chk.get("tiwf", True))], LNUM[bool(chk.get("tnrl", False))]]
    if chk.get("tsic"):
        toks.append(".t.")
    l2 = " ".join(toks) + " : TLGD TKB TIWF TNRL" + (" TSIC" if chk.get("tsic") else "")
    return l1 + "\n" + l2 + "\n"


# ----------------------------------------------------------------------------
# Running the Fortran codes
# ----------------------------------------------------------------------------

def _run(exe: Path, cwd: Path, timeout: int = 1500):
    if not exe.exists():
        raise FileNotFoundError(
            f"executable not found: {exe}  (build it first: cd src && make all)")
    proc = subprocess.run([str(exe)], cwd=str(cwd), capture_output=True,
                          text=True, timeout=timeout)
    return proc.returncode, proc.stdout, proc.stderr


def assemble_cpi(workdir: Path, out_path: Path) -> tuple[bool, str]:
    """Assemble the fhi98md-style .cpi file exactly like work/psgen."""
    pots = [workdir / f"fort.{40 + l}" for l in range(5)]
    pots = [p for p in pots if p.exists() and p.stat().st_size > 0]
    if not pots:
        return False, "no fort.40-44 ionic pseudopotential files produced"
    with open(pots[0]) as fh:
        cval = fh.readline().split()[-1]
    lines = [f"{cval}  {len(pots)}"]
    lines.append("  0.0000    0.0000    0.0000   0.0000")
    lines += ["  0.0000    .00e+00   .00e+00"] * 9
    for p in pots:
        with open(p) as fh:
            content = fh.read()
        head, _, tail = content.partition("\n")
        cols = head.split()
        lines.append(f"{cols[1]}  {cols[2]}")
        lines.append(tail.rstrip("\n"))
    mc = workdir / "fort.27"
    if mc.exists() and mc.stat().st_size > 0:
        with open(mc) as fh:
            lines.append(fh.read().rstrip("\n"))
    out_path.write_text("\n".join(lines) + "\n")
    return True, ""


# ----------------------------------------------------------------------------
# Log parsing
# ----------------------------------------------------------------------------

EIG_RE = re.compile(
    rf"^<\s+(\d+)\s+(\d+)\s+(\d+)\s+({FLOAT_RE})\s+({FLOAT_RE})(?:\s+({FLOAT_RE}))?")
PPCH_RE = re.compile(
    rf"^\s*(\d)\s+([ht])\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s*$")
RADIUS_RE = re.compile(rf"^x\s+(\d)\s+(\d)\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s*$")
KBSPEC_RE = re.compile(rf"^(semilocal|nonlocal)\s+(\d)\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})")
KBWAV_RE = re.compile(r"analysis of kb potentials:\s+(\w+)\s+waves")
GHOST_RE = re.compile(r"^\s*[*!]\s*(.*)")
CK_RE = re.compile(rf"^ck\s+(\d)\s+({FLOAT_RE})\s+(\d+)\s+({FLOAT_RE})\s+({FLOAT_RE})")
CX_RE = re.compile(rf"^cx\s+(\d)\s+(\d+)\s+({FLOAT_RE})\s+({FLOAT_RE})")
SIC_STATE_RE = re.compile(
    rf"^\s*(\d[a-z])\s+(\d)\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s*$")
SIC_RCUT_RE = re.compile(rf"^\s*(\d)\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s*$")
INFO_RE = re.compile(r"^\s{2,}([a-zA-Z][a-zA-Z0-9 ()\-/]*?)\s{2,}"
                     rf"(-?{FLOAT_RE})\s*$")


def grab(text: str, label: str):
    """Find '<label> <float>' anywhere in the log; return float or None."""
    m = re.search(re.escape(label) + r"\s+(-?" + FLOAT_RE + r")", text)
    return _f(m.group(1)) if m else None


def grab_line(text: str, label: str):
    for line in text.splitlines():
        if label in line:
            return line.strip()
    return None


def parse_common_log(text: str) -> dict:
    """Parse header info + '<'-eigenvalue lines + label/value energy lines."""
    out = {"states": [], "energies": {}, "info": {}}
    for line in text.splitlines():
        m = EIG_RE.match(line)
        if m:
            out["states"].append({
                "idx": int(m.group(1)), "n": int(m.group(2)), "l": int(m.group(3)),
                "occ": _f(m.group(4)), "eV": _f(m.group(5)),
                "pot_energy_Ha": _f(m.group(6)) if m.group(6) else None,
            })
            continue
        m = INFO_RE.match(line)
        if m and "convergence" not in line:
            label = m.group(1).strip()
            val = _f(m.group(2))
            if val is not None:
                out["energies"].setdefault(label, val)
    for key, label in (("symbol", "chemical symbol"), ("z", "nuclear charge"),
                       ("xc_model", "exchange-correlation model"),
                       ("valence_electrons", "number of valence electrons"),
                       ("valence_states", "number of valence states"),
                       ("valence_states", "number of valence states")):
        line = grab_line(text, label)
        if line:
            tail = line.split(label, 1)[1].strip()
            out["info"][key] = tail.split(maxsplit=1)[0] if key != "xc_model" else tail
    for flag in ("self-interaction correction", "self-interaction corrected",
                 "non-relativistic mode", "scalar-relativistic mode",
                 "frozen-core mode"):
        if flag in text:
            out["info"].setdefault("modes", []).append(flag)
    m = re.search(r"iterations\s+(\d+)\s+convergence\s+(\S+)", text)
    if m:
        out["energies"]["number of iterations"] = int(m.group(1))
        out["energies"]["convergence"] = _f(m.group(2))
    return out


SICREF_STATE_RE = re.compile(
    r"^\s*(\d[a-z])\s+(\d)\s+(-?\d+\.\d+)\s+(-?[\d.]+)\s*$")
SICREF_CHAN_RE = re.compile(
    r"^\s*(\d)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")


def parse_sicref_block(text: str) -> dict | None:
    """SIC-reference-state mode (tsicref): AE atom solved with PZ-SIC; the PP
    inversion references the AE-SIC eigenvalues, with the SIC term cut off at
    rcut_l (bisection to 1e-2 Ry). Returns None unless the sicref blocks exist."""
    if "SIC all-electron reference atom" not in text and "SIC reference state: inversion" not in text:
        return None
    d = {"e_sic_corr_Ha": grab(text, "SIC energy correction"),
         "vshift_eV": grab(text, "SIC V_shift (eV)"),
         "states": [], "channels": []}
    seg = text.split("SIC reference state: inversion")[0]
    seg = seg.split("SIC all-electron reference atom")[-1]
    for line in seg.splitlines():
        m = SICREF_STATE_RE.match(line)
        if m:
            d["states"].append({"state": m.group(1), "l": int(m.group(2)),
                                "e_sic_eV": _f(m.group(3)), "e_sic_orb_Ha": _f(m.group(4))})
    if "SIC reference state: inversion" in text:
        seg = text.split("SIC reference state: inversion", 1)[1]
        for line in seg.splitlines():
            m = SICREF_CHAN_RE.match(line)
            if m:
                d["channels"].append({"l": int(m.group(1)), "rcut_bohr": _f(m.group(2)),
                                      "e_sic_ae_eV": _f(m.group(3)), "e_match_eV": _f(m.group(4)),
                                      "diff_mRy": _f(m.group(5)), "target_vshift_eV": _f(m.group(6))})
    return d


SICPS_ROW_RE = re.compile(
    r"^\s*(\d[a-z])\s+(\d)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")


def parse_sicps_block(text: str) -> dict | None:
    """Bare-PP SIC mode (tsicps): SIC reference atom AND SIC pseudoatom; the
    ionic PP carries no SIC. Returns None unless the verification block exists."""
    if "SIC pseudoatom vs AE-SIC reference" not in text:
        return None
    seg = text.split("=== SIC pseudoatom vs AE-SIC reference", 1)[1]
    seg = seg.split("SIC pseudoatom:", 1)[0]
    rows = []
    for line in seg.splitlines():
        m = SICPS_ROW_RE.match(line)
        if m:
            rows.append({"state": m.group(1), "l": int(m.group(2)),
                         "e_ae_sic_eV": _f(m.group(3)), "e_ps_plain_eV": _f(m.group(4)),
                         "e_ps_sic_eV": _f(m.group(5)), "diff_eV": _f(m.group(6))})
    d = {"rows": rows,
         "iterations": grab(text, "SIC pseudoatom iterations"),
         "inversion": "avg" if "occupation-weighted" in text else "per-orbital",
         "e_sic_corr_Ha": grab(text, "SIC energy correction")}
    return d


def parse_fhipp_log(text: str) -> dict:
    d = parse_common_log(text)
    d["pp_mode"] = None
    m = re.search(r"===\s*(HAMANN|TROULLIER-MARTINS)\s*mode\s*===\s*(\w)", text)
    if m:
        d["pp_mode"] = "Hamann" if m.group(1) == "HAMANN" else "Troullier-Martins"
        d["pp_type_default"] = m.group(2)
    d["radius_table"] = []
    for line in text.splitlines():
        m = RADIUS_RE.match(line)
        if m:
            d["radius_table"].append({
                "l": int(m.group(1)), "n": int(m.group(2)), "r_node": _f(m.group(3)),
                "r_peak": _f(m.group(4)), "r_default_core": _f(m.group(5)),
            })
    d["channels"] = []
    for line in text.splitlines():
        m = PPCH_RE.match(line)
        if m:
            d["channels"].append({
                "l": int(m.group(1)), "type": m.group(2), "rcore": _f(m.group(3)),
                "rmatch": _f(m.group(4)), "e_ae_eV": _f(m.group(5)),
                "e_ps_eV": _f(m.group(6)), "norm_test": _f(m.group(7)),
                "slope_test": _f(m.group(8)),
            })
    d["sic"] = parse_sic_block(text)
    d["sicref"] = parse_sicref_block(text)
    d["sicps"] = parse_sicps_block(text)
    return d


def parse_pslp_log(text: str) -> dict:
    d = parse_common_log(text)
    d["kb_spectrum"] = []
    for line in text.splitlines():
        m = KBSPEC_RE.match(line)
        if m:
            d["kb_spectrum"].append({
                "kind": m.group(1), "l": int(m.group(2)),
                "e0": _f(m.group(3)), "e1": _f(m.group(4)), "e2": _f(m.group(5)),
            })
    d["kb_analysis"] = []
    cur = None
    for line in text.splitlines():
        m = KBWAV_RE.search(line)
        if m:
            cur = {"waves": m.group(1), "l": "spdfgh".index(m.group(1)[0]),
                   "ghost": None, "ekb_eV": None, "eloc0_eV": None,
                   "eloc1_eV": None, "eref_eV": None, "cosine": None,
                   "notes": []}
            d["kb_analysis"].append(cur)
            continue
        if cur is None:
            continue
        m = GHOST_RE.match(line)
        if m and "ghost" in m.group(1):
            cur["ghost"] = m.group(1).strip()
        for key, label in (("cosine", "kb cosine"), ("ekb_eV", "kb energy"),
                           ("eloc0_eV", "local potential groundstate"),
                           ("eloc1_eV", "dto. 1st excited state"),
                           ("eref_eV", "reference energy")):
            mm = re.search(re.escape(label) + r"\s+(-?" + FLOAT_RE + r")", line)
            if mm:
                cur[key] = _f(mm.group(1))
        if line.strip().startswith("!"):
            cur["notes"].append(line.strip())
    m = re.search(r"logarithmic derivatives:\s*at radius\s*=\s*(\S+)", text)
    d["lder_radius"] = _f(m.group(1)) if m else None
    d["kinkon"] = []
    for line in text.splitlines():
        m = CK_RE.match(line)
        if m:
            d["kinkon"].append({"l": int(m.group(1)), "bracket": _f(m.group(2)),
                                "cutoff_Ry": int(m.group(3)), "norm": _f(m.group(4)),
                                "kinet_Ha": _f(m.group(5)), "final": False})
            continue
        m = CX_RE.match(line)
        if m:
            d["kinkon"].append({"l": int(m.group(1)), "bracket": None,
                                "cutoff_Ry": None, "norm": _f(m.group(3)),
                                "kinet_Ha": _f(m.group(4)), "final": True})
    d["sic"] = parse_sic_block(text)
    return d


def parse_sic_block(text: str) -> dict | None:
    if "SIC pseudoatom" not in text:
        return None
    d = {"states": [], "etot_lda_Ha": grab(text, "total energy (std)"),
         "etot_sic_Ha": grab(text, "total energy (SIC)"),
         "vshift_eV": grab(text, "SIC shift V_shift (eV)"), "rcuts": []}
    lines = text.splitlines()
    in_rcut_table = False
    for i, line in enumerate(lines):
        m = SIC_STATE_RE.match(line)
        if m and i > 0 and "eps_LDA" in "\n".join(lines[max(0, i - 3):i]):
            d["states"].append({"state": m.group(1), "l": int(m.group(2)),
                                "e_lda_eV": _f(m.group(3)), "e_sic_eV": _f(m.group(4)),
                                "delta_eV": _f(m.group(5)), "e_sic_orb_Ha": _f(m.group(6))})
        if "rcut_SIC(Bohr)" in line:
            in_rcut_table = True
            continue
        if in_rcut_table:
            m = SIC_RCUT_RE.match(line)
            if m:
                d["rcuts"].append({"l": int(m.group(1)), "rcut_bohr": _f(m.group(2)),
                                   "eps_target_eV": _f(m.group(3)),
                                   "eps_cutoff_eV": _f(m.group(4)),
                                   "diff_Ry": _f(m.group(5))})
            elif line.strip() and not line.strip().startswith("l"):
                in_rcut_table = False
    return d


MCSCF_STATE_RE = re.compile(
    r"^\s{3}(\d{1,2})([spdfg])\s+([\d.]+)\s+([\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(---|-?[\d.]+)\s*$",
    re.M)


def parse_mcscf(text: str) -> dict:
    """mcscf.x verification block (stdout): term/HF/MCSCF/corr energies +
    per-shell HF, EKT and Delta_MCSCF levels."""
    d = {"term": None, "ml": None, "ndet": None, "e_hf_Ha": None,
         "e_mcscf_Ha": None, "e_corr_Ha": None, "iterations": None, "states": []}
    m = re.search(r"target LS term\s+(\S+)\s+ML =\s*(-?\d+)\s+ndet =\s*(\d+)", text)
    if m:
        d["term"], d["ml"], d["ndet"] = m.group(1), int(m.group(2)), int(m.group(3))
    d["e_hf_Ha"] = grab(text, "HF total energy (Ha)")
    d["e_mcscf_Ha"] = grab(text, "MCSCF total energy (Ha)")
    d["e_corr_Ha"] = grab(text, "correlation energy (Ha)")
    m = re.search(r"MCSCF macro iterations\s+(\d+)", text)
    if m:
        d["iterations"] = int(m.group(1))
    for m in MCSCF_STATE_RE.finditer(text):
        d["states"].append({
            "state": m.group(1) + m.group(2), "n": int(m.group(1)),
            "l": "spdfg".index(m.group(2)),
            "occ": _f(m.group(3)), "nat_occ": _f(m.group(4)),
            "e_hf_eV": _f(m.group(5)), "e_ekt_eV": _f(m.group(6)),
            "e_delta_eV": None if m.group(7) == "---" else _f(m.group(7))})
    return d


# ----------------------------------------------------------------------------
# Radial data-file readers (for plots)
# ----------------------------------------------------------------------------

def read_pp_channel(path: Path) -> dict | None:
    """fort.40-44: header '# mmax amesh l rc cval', rows: i r u_ps v_ionic."""
    if not path.exists():
        return None
    header = None
    pts = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                cols = s.split()
                header = {"mmax": int(cols[1]), "amesh": _f(cols[2]),
                          "l": int(cols[3]), "rc": _f(cols[4]), "cval": _f(cols[5])}
                continue
            vals = [_f(p) for p in s.split()]
            if len(vals) >= 4 and None not in vals:
                pts.append((vals[1], vals[2], vals[3]))
    if header is None or not pts:
        return None
    header["r"] = [p[0] for p in pts]
    header["u"] = [p[1] for p in pts]
    header["v"] = [p[2] for p in pts]
    return header


def read_two_col(path: Path) -> dict | None:
    if not path.exists():
        return None
    rows = read_float_rows(path)
    if not rows:
        return None
    return {"x": [r[0] for r in rows], "y": [r[1] for r in rows]}


def read_wf_blocks(path: Path) -> list[dict]:
    """fort.38 / fort.39: blocks of 'r u' lines separated by '#' / '##' markers."""
    if not path.exists():
        return []
    blocks, cur = [], None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                cols = s.split()
                label = cols[1] if len(cols) > 1 else ""
                is_ps = s.startswith("##")
                extra = cols[-1] if len(cols) > 2 else ""
                cur = {"label": label, "is_ps": is_ps, "extra": extra,
                       "x": [], "y": []}
                blocks.append(cur)
                continue
            vals = [_f(p) for p in s.split()]
            if len(vals) >= 2 and None not in vals and cur is not None:
                cur["x"].append(vals[0])
                cur["y"].append(vals[1])
    return [b for b in blocks if b["x"]]


def read_density(path: Path, start_line: int = 0) -> dict | None:
    """fort.25 / fort.27 / fort.19: rows r rho ...; plot 4*pi*r^2*n = r^2*rho_fhi."""
    if not path.exists():
        return None
    rows = read_float_rows(path, start_line=start_line)
    if not rows:
        return None
    return {"x": [r[0] for r in rows],
            "y": [r[0] * r[0] * r[1] for r in rows]}


def read_unscreening(path: Path) -> dict | None:
    """fort.28: rows r dc sgrad ves vxc (ncpp.f:423)."""
    if not path.exists():
        return None
    rows = read_float_rows(path)
    if not rows:
        return None
    out = {"r": [r[0] for r in rows]}
    names = ["dc", "sgrad", "ves", "vxc"]
    for k, nm in enumerate(names, start=1):
        if all(len(r) > k for r in rows):
            out[nm] = [r[k] for r in rows]
    return out


def read_lders(pslp_dir: Path) -> list[dict]:
    """fort.50-54 (AE), 60-64 (semilocal), 70-74 (KB): rows E(Ha) D(E)."""
    out = []
    for l in range(5):
        entry = {"l": l, "ae": None, "sl": None, "kb": None}
        got = False
        for kind, base in (("ae", 50), ("sl", 60), ("kb", 70)):
            p = pslp_dir / f"fort.{base + l}"
            if p.exists():
                rows = read_float_rows(p)
                if rows:
                    entry[kind] = {"x": [r[0] * HA2EV for r in rows],
                                   "y": [r[1] for r in rows]}
                    got = True
        if got:
            out.append(entry)
    return out


# ----------------------------------------------------------------------------
# Job execution
# ----------------------------------------------------------------------------

def sanitize_name(name: str) -> str:
    name = re.sub(r"[^A-Za-z0-9_-]", "", (name or "").strip())
    return name or "ps"


def preview(cfg: dict) -> dict:
    """Return the generated input-file texts without running anything."""
    ini = build_ini(cfg)
    return {"ini": ini, "fort20": build_fort20(cfg),
            "fort21": build_fort21(cfg) if (cfg.get("pslp") or {}).get("enabled") else None}


def execute(cfg: dict, run_id: str) -> dict:
    """Full pipeline: write inputs -> run fhipp.x -> assemble .cpi -> run pslp.x
    -> parse everything -> write results.json. Returns the results dict."""
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    run_dir = RUNS_DIR / run_id
    work = run_dir / "fhipp"
    work.mkdir(parents=True, exist_ok=True)
    name = sanitize_name(cfg.get("name", ""))
    t0 = time.time()

    results = {"run_id": run_id, "name": name, "created": time.strftime("%Y-%m-%d %H:%M:%S"),
               "config": cfg, "status": "running", "files": [], "plots": {},
               "fhipp": None, "pslp": None, "mcscf": None}

    def register(fname, desc):
        results["files"].append({"name": fname, "desc": desc})

    # ---- input files -------------------------------------------------------
    ini_text = build_ini(cfg)
    fort20 = build_fort20(cfg)
    (work / "fort.22").write_text(ini_text)
    (work / f"{name}.ini").write_text(ini_text)
    (work / "fort.20").write_text(fort20)
    results["ini_text"] = ini_text
    results["fort20_text"] = fort20
    register(f"{name}.ini", "generated .ini file (fort.22)")
    register("fort20.txt", "generated fort.20 control file")
    (run_dir / "fort20.txt").write_text(fort20)

    # ---- run fhipp.x -------------------------------------------------------
    try:
        rc, out, err = _run(FHIPP, work)
    except subprocess.TimeoutExpired:
        results["status"] = "error"
        results["error"] = "fhipp.x timed out"
        _finish(run_dir, results)
        return results
    except FileNotFoundError as e:
        results["status"] = "error"
        results["error"] = str(e)
        _finish(run_dir, results)
        return results

    log = ""
    if (work / "fort.23").exists():
        log = (work / "fort.23").read_text()
    (run_dir / f"{name}.dat").write_text(log)
    (run_dir / "fhipp_stdout.txt").write_text((out or "") + ("\n" + err if err else ""))
    register(f"{name}.dat", "fhipp.x summary log (fort.23)")
    register("fhipp_stdout.txt", "fhipp.x stdout/stderr")

    fh_log = parse_fhipp_log(log or out or "")
    combined = (out or "") + "\n" + (err or "")
    stop_m = re.search(r"(?m)^(?:STOP .*|.*Fortran runtime error.*)$", combined)
    results["fhipp"] = {"rc": rc, "log": fh_log, "raw": (log or out or "")[:80000],
                        "stop_detected": bool(stop_m)}
    if rc != 0 or stop_m:
        tail = "\n".join(combined.strip().splitlines()[-8:])
        results["status"] = "error"
        results["error"] = (stop_m.group(0).strip() if stop_m and stop_m.group(0) else
                            "fhipp.x exited with an error")
        results["fhipp"]["error_tail"] = tail
        results["fhipp"]["stdout"] = combined[-4000:]
        _finish(run_dir, results)
        return results

    # ---- archive fhipp artifacts BEFORE pslp.x reuses fort.* units ---------
    arc = run_dir / "fhipp_out"
    arc.mkdir(exist_ok=True)
    for unit, desc in FHIPP_ARTIFACTS.items():
        src = work / unit
        if src.exists() and src.stat().st_size > 0:
            shutil.copy(src, arc / f"{name}.{unit}")
            register(f"fhipp_out/{name}.{unit}", desc)

    # ---- assemble .cpi -----------------------------------------------------
    cpi_path = run_dir / f"{name}.cpi"
    tdopsp = not cfg.get("all_electron_only", False)
    cpi_ok = False
    if tdopsp:
        cpi_ok, why = assemble_cpi(work, cpi_path)
        if cpi_ok:
            register(f"{name}.cpi", "assembled pseudopotential file (fhi94md/fhi98md format)")
        else:
            results["cpi_error"] = why

    if (work / "fort.37").exists():
        shutil.copy(work / "fort.37", run_dir / f"{name}.aep")
        register(f"{name}.aep", "all-electron effective potential")

    # ---- collect fhipp plot data -------------------------------------------
    plots = results["plots"]
    ionic = []
    for l in range(5):
        ch = read_pp_channel(arc / f"{name}.fort.{40 + l}")
        if ch:
            ionic.append(ch)
    if ionic:
        plots["ionic_pp"] = ionic
    scr = []
    for l in range(5):
        ch = read_two_col(arc / f"{name}.fort.{45 + l}")
        if ch:
            ch["l"] = l
            scr.append(ch)
    if scr:
        plots["screened_pp"] = scr
    ae_wf = read_wf_blocks(arc / f"{name}.fort.38")
    if ae_wf:
        plots["ae_wavefunctions"] = ae_wf
    psae = read_wf_blocks(arc / f"{name}.fort.39")
    if psae:
        plots["ps_ae_wavefunctions"] = psae
    dens = {}
    pv = read_density(arc / f"{name}.fort.25")
    if pv:
        dens["pseudo_valence"] = pv
    tc = read_density(arc / f"{name}.fort.19", start_line=1)
    if tc:
        dens["true_core"] = tc
    mc = read_density(arc / f"{name}.fort.27")
    if mc:
        dens["model_core"] = mc
    if dens:
        plots["densities"] = dens
    uns = read_unscreening(arc / f"{name}.fort.28")
    if uns:
        plots["unscreening"] = uns

    # ---- run mcscf.x (independent all-electron correlated verification) ----
    if (cfg.get("mcscf") or {}).get("enabled"):
        try:
            mrc, mout, merr = _run(MCSCF, work)
        except subprocess.TimeoutExpired:
            results["mcscf"] = {"status": "error", "error": "mcscf.x timed out"}
        except FileNotFoundError as e:
            results["mcscf"] = {"status": "error", "error": str(e)}
        else:
            mtxt = mout or ""
            (run_dir / "mcscf_stdout.txt").write_text(
                mtxt + ("\n" + merr if merr else ""))
            register("mcscf_stdout.txt", "mcscf.x all-electron MCSCF verification log")
            mcomb = mtxt + "\n" + (merr or "")
            mstop = re.search(r"(?m)^(?:STOP .*|.*Fortran runtime error.*)$", mcomb)
            if mrc != 0 or mstop or "MCSCF verification failed" in mtxt:
                results["mcscf"] = {
                    "status": "error",
                    "error": (mstop.group(0).strip() if mstop else
                              "mcscf.x reported a verification failure"),
                    "raw": mtxt[:40000]}
            else:
                results["mcscf"] = dict(parse_mcscf(mtxt), status="ok", raw=mtxt[:40000])

    # ---- run pslp.x --------------------------------------------------------
    chk = cfg.get("pslp") or {}
    if chk.get("enabled") and cpi_ok and tdopsp:
        pdir = run_dir / "pslp"
        pdir.mkdir(exist_ok=True)
        fort21 = build_fort21(cfg)
        results["fort21_text"] = fort21
        (pdir / "fort.21").write_text(fort21)
        register("fort21.txt", "generated fort.21 control file (pslp.x)")
        (run_dir / "fort21.txt").write_text(fort21)
        (pdir / "fort.22").write_text(ini_text)
        cpi_lines = cpi_path.read_text().splitlines(keepends=True)
        (pdir / "fort.31").write_text("".join(cpi_lines[11:]))
        aep = run_dir / f"{name}.aep"
        if aep.exists():
            shutil.copy(aep, pdir / "fort.37")
        try:
            prc, pout, perr = _run(PSLP, pdir)
        except subprocess.TimeoutExpired:
            results["pslp"] = {"rc": None, "error": "pslp.x timed out"}
            _finish(run_dir, results)
            return results
        plog = pout or ""
        (run_dir / f"{name}.test").write_text(plog)
        (run_dir / "pslp_stdout.txt").write_text((pout or "") + ("\n" + perr if perr else ""))
        register(f"{name}.test", "pslp.x verification log")
        register("pslp_stdout.txt", "pslp.x stdout/stderr")
        pl = parse_pslp_log(plog)
        pcomb = (pout or "") + (perr or "")
        pstop = re.search(r"(?m)^(?:STOP .*|.*Fortran runtime error.*)$", pcomb)
        results["pslp"] = {"rc": prc, "log": pl, "raw": plog[:80000],
                           "stop_detected": bool(pstop),
                           "error": pstop.group(0).strip() if pstop else
                                    (f"pslp.x exited with code {prc}" if prc != 0 else None),
                           "stderr": (perr or "")[-2000:] if prc != 0 else None}
        for unit, desc in PSLP_ARTIFACTS.items():
            src = pdir / unit
            if src.exists() and src.stat().st_size > 0:
                register(f"pslp/{unit}", desc)
        lder = read_lders(pdir)
        if lder:
            plots["lder"] = lder
            # reference energy markers from pseudoatom eigenvalues
            for entry in lder:
                refs = [s["eV"] for s in pl["states"] if s["l"] == entry["l"]]
                entry["eref_eV"] = refs[0] if refs else None

    results["status"] = "ok" if rc == 0 else "error"
    results["elapsed_s"] = round(time.time() - t0, 1)
    _finish(run_dir, results)
    return results


def clean_json(obj):
    """Recursively replace NaN/Inf floats with None so the JSON is standards-valid."""
    if isinstance(obj, float):
        return obj if (obj == obj and abs(obj) != float("inf")) else None
    if isinstance(obj, dict):
        return {k: clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    return obj


_clean = clean_json


def _finish(run_dir: Path, results: dict):
    (run_dir / "results.json").write_text(json.dumps(clean_json(results), indent=1))


def list_runs(limit: int = 60) -> list[dict]:
    if not RUNS_DIR.exists():
        return []
    out = []
    for d in sorted(RUNS_DIR.iterdir(), reverse=True):
        rj = d / "results.json"
        if not rj.exists():
            continue
        try:
            r = json.loads(rj.read_text())
        except Exception:
            continue
        out.append({"run_id": r.get("run_id", d.name), "name": r.get("name"),
                    "created": r.get("created"), "status": r.get("status"),
                    "symbol": (r.get("fhipp") or {}).get("log", {}).get("info", {}).get("symbol"),
                    "iexc": (r.get("config") or {}).get("iexc")})
        if len(out) >= limit:
            break
    return out


def load_run(run_id: str):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "", run_id)
    rj = RUNS_DIR / safe / "results.json"
    if not rj.exists():
        return None
    return json.loads(rj.read_text())


def run_dir_path(run_id: str) -> Path:
    return RUNS_DIR / re.sub(r"[^A-Za-z0-9_.-]", "", run_id)
