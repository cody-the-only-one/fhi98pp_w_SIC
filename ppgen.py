#!/usr/bin/env python3
"""ppgen.py - one-shot Troullier-Martins pseudopotential generator (with/without SIC).

Designed for minimal-input CLI use (e.g. by agents):

    python3 ppgen.py C                      # TM, LDA-PZ, scalar-relativistic, no SIC
    python3 ppgen.py C --sic                # also runs the SIC pass, V_shift = 0 (non-periodic default)
    python3 ppgen.py C --sicref             # SIC as all-electron reference state (AE-SIC inversion)
    python3 ppgen.py C --sicps              # SIC ref atom + SIC pseudoatom, BARE (SIC-free) PP
    python3 ppgen.py C --sicpsavg           # sicps with spherical-average inversion potential
    python3 ppgen.py Si --sic --vshift 3.2  # solid-state shift (periodic SiC-style setups)
    python3 ppgen.py C --sicref --sicrc 4.0 4.5   # explicit SIC-term cutoff radii (Bohr, per l)
    python3 ppgen.py C --xc GGA_X_PBE+GGA_C_PBE --rc 1.5
    python3 ppgen.py C --compare input_files/c_pp.dat   # verify against a reference pp.dat

For each pass (standard, plus SIC if --sic, plus SIC-reference if --sicref,
plus bare-PP SIC if --sicps/--sicpsavg)
it writes fort.22/fort.20 into an
isolated directory, runs fhipp.x, assembles the .cpi (psgen format), runs
pslp.x (pseudoatom + ghost check), and writes a dft_code_book-format potential
file <symbol>_pp.dat / sic_<symbol>_pp.dat / sicref_<symbol>_pp.dat /
sicps_<symbol>_pp.dat:
    units **eV and Angstrom**, uniform grid r = 0 .. 10 A, step 0.01 A,
    layout: header (npoints step MaxL Zval), core-radius row,
    V_l(r) block (l = 0..MaxL), u_l(r) pseudo-wavefunction block.

Defaults reproduce the reference files in
dft_code_simple_gs_solver/input_files/*_pp.dat: Troullier-Martins,
iexc=3 (LDA Ceperley/Alder + Perdew-Zunger), scalar-relativistic,
code-default cutoff radii.

IMPORTANT: for NON-PERIODIC systems (atoms, molecules, clusters, boxes with
vacuum) keep V_shift = 0 (the default). A nonzero common shift is only
appropriate for periodic solids referenced to the highest valence state.

Exit code 0 on success. Prints one SUMMARY line per pass, COMPARE stats if
requested, and dies with "ERROR: ..." on any Fortran STOP / runtime error.
"""
import argparse
import glob
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE / "src"
ELEMENTS = HERE / "bin" / "Elements"
HA2EV = 27.211386
BOHR2A = 0.52917721

STOP_RE = re.compile(r"(?m)^(?:STOP .*|.*Fortran runtime error.*)$")


def die(msg):
    print(f"ERROR: {msg}")
    sys.exit(1)


def run_exe(exe, cwd):
    try:
        p = subprocess.run([str(exe)], cwd=str(cwd), capture_output=True,
                           text=True, timeout=1800)
    except FileNotFoundError:
        die(f"{exe} not found (build: cd src && make all)")
    except subprocess.TimeoutExpired:
        die(f"{exe.name} timed out")
    combined = (p.stdout or "") + "\n" + (p.stderr or "")
    m = STOP_RE.search(combined)
    if p.returncode != 0 or m:
        die(f"{exe.name} failed (rc={p.returncode}): "
            f"{(m.group(0) if m else combined.strip()[-300:])}")
    return p


def find_preset(symbol):
    sym = symbol.capitalize()
    for sub in ("TM", "Ham"):
        hits = sorted(glob.glob(str(ELEMENTS / sub / f"*-{sym}:*ini")))
        if hits:
            return Path(hits[0])
    die(f"no preset for '{symbol}' under {ELEMENTS}/(TM|Ham); supply an .ini manually")


def parse_ini(path):
    """minimal .ini parse: header, state lines, optional lmax/s_pp_def line."""
    lines = [l for l in path.read_text().splitlines()
             if l.strip() and not l.strip().startswith("#") and ":" not in l.split("#")[0][:0] + ""
             ]
    # keep only data lines: strip trailing comments first
    clean = []
    for l in path.read_text().splitlines():
        body = l.split(":")[0] if (":" in l and not l.strip().startswith("#")) else l
        body = body.split("#")[0].strip()
        if body and not body.startswith("#"):
            clean.append(body)
    h = clean[0].split()
    z, nc, nv, iexc, rnlc = float(h[0]), abs(int(h[1])), abs(int(h[2])), h[3], float(h[4])
    states, lmax = [], None
    for t in (ln.split() for ln in clean[1:]):
        if len(t) == 3 and t[0].isdigit() and t[1].isdigit():
            states.append((int(t[0]), int(t[1]), float(t[2])))
        elif len(t) == 2 and t[0].isdigit() and t[1] in "htHT":
            lmax, _sdef = int(t[0]), t[1].lower()
    if lmax is None:
        lmax = max((s[1] for s in states[nc:nc + nv]), default=0)
    return z, nc, nv, iexc, rnlc, states, lmax


def build_ini(z, nc, nv, iexc, rnlc, states, lmax, scheme, rc):
    out = [f"{z:6.2f} {nc:3d} {nv:3d}  {iexc}  {rnlc:5.2f} : z  nc  nv iexc rnlc"]
    for (n, l, f) in states:
        out.append(f"{n:4d} {l:3d}  {f:7.2f}")
    out.append(f"{lmax} {scheme}            : lmax  s_pp_def")
    if rc is not None:
        for l in range(lmax + 1):
            out.append(f"{l}  {rc:.2f}  0.00  {scheme}")
    return "\n".join(out) + "\n"


def assemble_cpi(work, out_path):
    pots = [work / f"fort.{40 + l}" for l in range(5)]
    pots = [p for p in pots if p.exists() and p.stat().st_size > 0]
    if not pots:
        die("fhipp produced no fort.40-44 ionic PP files")
    cval = pots[0].open().readline().split()[-1]
    lines = [f"{cval}  {len(pots)}", "  0.0000    0.0000    0.0000   0.0000"]
    lines += ["  0.0000    .00e+00   .00e+00"] * 9
    for p in pots:
        head, _, tail = p.read_text().partition("\n")
        c = head.split()
        lines.append(f"{c[1]}  {c[2]}")
        lines.append(tail.rstrip("\n"))
    mc = work / "fort.27"
    if mc.exists() and mc.stat().st_size > 0:
        lines.append(mc.read_text().rstrip("\n"))
    out_path.write_text("\n".join(lines) + "\n")
    return len(pots)


def read_channels(work):
    """fort.40+ cols: i r u_ps v_ionic(Ha); header '# mmax amesh l rc cval'.
    Returns (channels[(r_bohr,u,v_ha)], max_rc_bohr, zval)."""
    chans, max_rc, zval = [], 0.0, None
    for l in range(5):
        p = work / f"fort.{40 + l}"
        if not (p.exists() and p.stat().st_size > 0):
            continue
        hdr = p.open().readline().split()
        max_rc = max(max_rc, float(hdr[4]))
        zval = float(hdr[5])
        a = np.array([[float(t) for t in ln.split()] for ln in p.read_text().splitlines()
                      if ln.strip() and not ln.strip().startswith("#")])
        chans.append((a[:, 1], a[:, 2], a[:, 3]))
    return chans, max_rc, zval


def dnum(v):
    """Fortran E17.8-style number: 0.ddddddddD+xx with signed mantissa field."""
    if v == 0 or v != v:
        return "0.00000000D+00"
    e = math.ceil(math.log10(abs(v)))
    m = abs(v) / 10 ** e
    if m >= 1.0:
        m, e = m / 10.0, e + 1
    return f"{'-' if v < 0 else ' '}{m:.8f}D{e:+03d}"


def write_dftcode_pp(chans, path, zval, core_radius_bohr):
    """dft_code_book <sym>_pp.dat in eV / Angstrom (see module docstring)."""
    N, step = 1000, 0.01
    maxl = len(chans) - 1
    rA = np.arange(N + 1) * step
    blocks = []
    for pick in (2, 1):  # V block (v_ionic) first, then u block
        cols = []
        for (rb, u, vh) in chans:
            rg = rb * BOHR2A
            vals = (np.interp(rA, rg, vh * HA2EV, left=vh[0] * HA2EV, right=vh[-1] * HA2EV)
                    if pick == 2 else np.interp(rA, rg, u, left=0.0, right=0.0))
            cols.append(vals)
        blocks.append(cols)
    core = core_radius_bohr * BOHR2A
    with open(path, "w") as fh:
        fh.write(f"{N:9d}  {step:.15E}  {maxl:11d}  {zval:.14f}     \n")
        fh.write("   " + "  ".join(dnum(core) for _ in range(maxl + 1)) + "\n")
        for cols in blocks:
            for i in range(N + 1):
                fh.write("   " + dnum(rA[i]))
                fh.write("".join(" " + dnum(cols[l][i]) for l in range(maxl + 1)))
                fh.write("\n")


def pslp_check(base, name, ini_path, cpi_path, aep_path, npot):
    pdir = base / f"pslp_{name}"
    pdir.mkdir(exist_ok=True)
    lmax = npot - 1                       # LMAX must match channels in the .cpi
    (pdir / "fort.21").write_text(f"{lmax} 0 {lmax} {lmax} 0\n.t. .t. .t. .f.\n")
    (pdir / "fort.22").write_text(ini_path.read_text())
    (pdir / "fort.31").write_text("".join(cpi_path.read_text().splitlines(keepends=True)[11:]))
    shutil.copy(aep_path, pdir / "fort.37")
    txt = run_exe(SRC / "pslp.x", pdir).stdout or ""
    (base / f"{name}.test").write_text(txt)
    m = re.search(r"=== pseudo atom.*?total energy\s+(-?[\d.]+)", txt, re.S)
    good = len(re.findall(r"(?m)^\s*\*\s*no ghost", txt))
    bad = len(re.findall(r"(?m)^\s*!\s", txt))
    return (float(m.group(1)) if m else None), good, bad


def sic_summary(work):
    log = (work / "fort.23").read_text()
    m = re.search(r"total energy \(SIC\)\s+(-?[\d.]+)", log)
    rows = re.findall(r"^\s*(\d[a-z])\s+(\d)\s+(-?[\d.]+)\s+(-?[\d.]+)", log, re.M)
    return (m.group(1) if m else None), rows


def sicref_summary(work):
    """Parse the sicref (SIC-as-reference-state) blocks of fort.23.

    Returns (E_SIC_correction_Ha, [(l, label, eps_SIC_eV, rcut_bohr,
             eps_match_eV, diff_mRy)] for occupied valence channels).
    """
    log = (work / "fort.23").read_text()
    m = re.search(r"SIC energy correction\s+(-?[\d.]+)", log)
    labels = {int(r[1]): r[0] for r in re.findall(
        r"^\s*(\d[a-z])\s+(\d)\s+(-?[\d.]+)\s+(-?[\d.]+)", log, re.M)}
    rc = re.findall(r"(?m)^\s*(\d)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+"
                    r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$",
                    log.split("SIC reference state: inversion")[-1])
    out = [(int(c[0]), labels.get(int(c[0]), f"l{c[0]}"), c[2], c[1], c[3], c[4])
           for c in rc]
    return (m.group(1) if m else None), out


def sicps_summary(work):
    """Parse the sicps (SIC ref atom + SIC pseudoatom, bare PP) block.

    Returns (E_SIC_correction_Ha, [(label, l, eps_AE_SIC_eV, eps_ps_plain_eV,
              eps_ps_SIC_eV, diff_eV)] for occupied valence channels).
    """
    log = (work / "fort.23").read_text()
    m = re.search(r"SIC energy correction\s+(-?[\d.]+)", log)
    rows = re.findall(r"(?m)^\s*(\d[a-z])\s+(\d)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+"
                      r"(-?[\d.]+)\s+(-?[\d.]+)\s*$",
                      log.split("SIC pseudoatom vs AE-SIC reference")[-1])
    return (m.group(1) if m else None), rows


def main():
    ap = argparse.ArgumentParser(
        description="Minimal-input Troullier-Martins PP generation (see examples in --help)")
    ap.add_argument("symbol", help="element symbol, e.g. C, Si (uses bin/Elements presets)")
    ap.add_argument("--xc", default="3", help="iexc token; default 3 = LDA-PZ "
                                              "(also 8=PW91, 6=PBE, or any LibXC name/pair)")
    ap.add_argument("--sic", action="store_true", help="also run the SIC pass")
    ap.add_argument("--sicref", action="store_true",
                    help="also run the SIC-reference pass: all-electron atom solved with "
                         "Perdew-Zunger SIC and used as the PP reference state")
    ap.add_argument("--sicrc", nargs="*", type=float, default=[],
                    help="up to 4 SIC-term cutoff radii (Bohr) for --sicref, one per l "
                         "(0 or omitted = automatic bisection to 1e-2 Ry eigenvalue match)")
    ap.add_argument("--sicps", action="store_true",
                    help="also run the sicps pass: AE atom with PZ-SIC as reference, PP "
                         "inverted in the SIC channel potential but kept BARE (no SIC "
                         "operator, no cutoff, V_shift=0); verified with a self-consistent "
                         "SIC pseudoatom in the fhipp log")
    ap.add_argument("--sicpsavg", action="store_true",
                    help="sicps variant that inverts against the occupation-weighted "
                         "spherical average of the SIC self-repulsion potential")
    ap.add_argument("--vshift", default="0", help="SIC V_shift in eV, or 'auto' "
                                                  "(default 0 — correct for non-periodic systems)")
    ap.add_argument("--rc", type=float, default=None,
                    help="uniform cutoff radius (Bohr) for all channels (default: code defaults)")
    ap.add_argument("--hamann", action="store_true", help="Hamann instead of Troullier-Martins")
    ap.add_argument("--nonrel", action="store_true", help="non-relativistic (default: scalar-relativistic)")
    ap.add_argument("--outdir", default=None, help="default: ./ppgen_<symbol>")
    ap.add_argument("--compare", default=None,
                    help="compare generated <sym>_pp.dat against a reference file (eV/A)")
    args = ap.parse_args()

    sym = args.symbol.lower()
    preset = find_preset(sym)
    z, nc, nv, _iexc0, rnlc, states, lmax = parse_ini(preset)
    ini_text = build_ini(z, nc, nv, args.xc, rnlc, states, lmax,
                         "h" if args.hamann else "t", args.rc)

    base = Path(args.outdir) if args.outdir else Path.cwd() / f"ppgen_{sym}"
    base.mkdir(parents=True, exist_ok=True)

    passes = [("std", False, False, None)]
    if args.sic:
        passes.append(("sic", True, False, None))
    if args.sicref:
        passes.append(("sicref", False, True, None))
    if args.sicps:
        passes.append(("sicps", False, False, "perorb"))
    if args.sicpsavg:
        passes.append(("sicpsavg", False, False, "avg"))
    for tag, sic, sicref, sicps in passes:
        wd = base / tag
        wd.mkdir(exist_ok=True)
        (wd / "fort.22").write_text(ini_text)
        (wd / f"{sym}.ini").write_text(ini_text)
        if sicref:
            nrl = ".t." if args.nonrel else ".f."
            radii = (args.sicrc + [0.0] * 4)[:4]
            (wd / "fort.20").write_text(
                f".t. {nrl} .f. .f. .t.\n{args.vshift} " +
                " ".join(f"{r:.2f}" for r in radii) + "\n")
        elif sicps:
            nrl = ".t." if args.nonrel else ".f."
            (wd / "fort.20").write_text(
                f".t. {nrl} .f. .f. .f. .t.\n" +
                ("avg\n" if sicps == "avg" else "\n"))
        else:
            tokens = [".t.", ".t." if args.nonrel else ".f."] + ([" .t."] if sic else [])
            (wd / "fort.20").write_text(" ".join(tokens) + "\n"
                                        + (f"{args.vshift}\n" if sic else ""))
        run_exe(SRC / "fhipp.x", wd)
        log = (wd / "fort.23").read_text()
        ae = re.search(r"=== all-electron atom ===.*?total energy\s+(-?[\d.]+)", log, re.S)
        chans, max_rc, zval = read_channels(wd)
        stem = (f"{sym}_sicps" if sicps == "perorb"
                else f"{sym}_sicpsavg" if sicps == "avg"
                else f"{sym}_sicref" if sicref
                else (f"{sym}_sic" if sic else sym))
        ppname = (f"sicps_{sym}_pp.dat" if sicps == "perorb"
                  else f"sicpsavg_{sym}_pp.dat" if sicps == "avg"
                  else f"sicref_{sym}_pp.dat" if sicref
                  else (f"sic_{sym}_pp.dat" if sic else f"{sym}_pp.dat"))
        cpi = base / f"{stem}.cpi"
        npot = assemble_cpi(wd, cpi)
        aep = base / f"{stem}.aep"
        shutil.copy(wd / "fort.37", aep)
        write_dftcode_pp(chans, base / ppname, zval, max_rc)
        pa_e, ngood, nbad = pslp_check(base, stem, wd / "fort.22", cpi, aep, npot)
        line = (f"SUMMARY[{tag}] xc={args.xc} AE_Etot={ae.group(1) if ae else '?'} Ha "
                f"pseudoatom={pa_e} Ha channels={npot} ghost_ok={ngood} ghost_bad={nbad}")
        if sic:
            sE, rows = sic_summary(wd)
            line += (f" E_SIC={sE} Ha [" +
                     " ".join(f"{r[0]}:LDA{r[2]}/SIC{r[3]}eV" for r in rows) + "]")
        if sicref:
            sE, chans_sic = sicref_summary(wd)
            line += (f" E_SIC_corr={sE} Ha [" +
                     " ".join(f"{c[1]}:eps{c[2]}/match{c[4]}/rc{c[3]}"
                              for c in chans_sic) + "]")
        if sicps:
            sE, rows = sicps_summary(wd)
            line += (f" E_SIC_corr={sE} Ha [" +
                     " ".join(f"{r[0]}:AE{r[2]}/psSIC{r[4]}/d{r[5]}eV"
                              for r in rows) + "]")
        print(line)
        print(f"  files: {(base / ppname).name}, "
              f"{stem}.cpi, {stem}.aep, {stem}.test (in {base})")

    if args.compare:
        def load(p):
            return np.array([[float(t.replace("D", "E")) for t in ln.split()]
                             for ln in Path(p).read_text().splitlines()[2:1003]])
        ref, gen = load(args.compare), load(base / f"{sym}_pp.dat")
        ncols = min(gen.shape[1], ref.shape[1]) - 1     # minus r column
        for l in range(ncols):
            d = float(np.max(np.abs(gen[:, l + 1] - ref[:, l + 1])))
            rms = float(np.sqrt(np.mean((gen[:, l + 1] - ref[:, l + 1]) ** 2)))
            print(f"COMPARE l={l}: maxdiff={d:.3f} eV  rmsdiff={rms:.4f} eV")


if __name__ == "__main__":
    main()
