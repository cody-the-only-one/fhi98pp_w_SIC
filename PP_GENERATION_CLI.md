# Command-line pseudopotential generation (Troullier–Martins, with/without SIC)

> **Fast path:** `python3 ppgen.py C [--sic] [--vshift 0]` does everything
> below automatically (see §9). Read on for the underlying unit-file format.

Audience note: for an agent/script. All interaction is via Fortran unit files —
no stdin prompts, no arguments (except `mcscf.x`). Exit codes are **not**
reliable: a Fortran `STOP 'msg'` exits 0, so check the log for
`STOP ` / `Fortran runtime error` lines.

Binaries: `src/fhipp.x` (all-electron atom + PP generation),
`src/pslp.x` (transferability check), `src/mcscf.x` (optional correlated
benchmark). Full theory: `fhi98pp_libxc_sic.pdf`. Programmatic reference
implementation: `webapp/engine.py`.

## 1. Pipeline (one element)

```
fort.22 (.ini input) ─┬─▶ fhipp.x ──▶ fort.23 (log) + fort.40-44 (ionic PPs)
fort.20 (options)  ───┘                fort.37 (.aep) + fort.38/39 (wfct)
                    └─▶ assemble NAME.cpi (see §5) ──▶ pslp.x ──▶ test log
```

Run each program in its **own directory**: `pslp.x` reuses units `fort.40+`
and would overwrite generation outputs.

## 2. `fort.22` — atomic input (.ini format)

```
14.00  3  2  8  0.00 : z  nc  nv iexc rnlc
    1  0   2.00      : n  l   f   (nc+nv lines; first nc = core)
    2  0   2.00
    2  1   6.00
    3  0   2.00
    3  1   2.00
2  t                 : lmax  s_pp_def      <- optional, TR-OOILER default scheme
```

* `iexc`: built-in `1`–`11` (`3` = LDA-PZ, `8` = LDA PW91, `6` = PBE) or any
  LibXC token: `GGA_X_PBE+GGA_C_PBE`, `LDA_XC_TETER93`, `GGA_XC_HCTH_93`, ...
  (meta-GGA/hybrids are rejected at runtime).
* `rnlc > 0` enables the NLCC model core (writes `fort.27`).
* `lmax s_pp_def` line selects the **default PP scheme for all channels**:
  `t` = Troullier–Martins, `h` = Hamann. Omit → code default.
* Optional per-channel overrides after that line (one line per channel):
  `lt rct et s_pp_type` — cutoff radius `rct` in Bohr (`0` = code default),
  matching energy `et` in eV (`0` = automatic), scheme `t`/`h`.
  Example forcing TM on p with a fixed radius, TM on s:
  ```
  2  t
  0  1.60  0.00  t
  1  1.80  0.00  t
  ```
Ready-made inputs: `bin/Elements/TM/*.ini` (TM) and `bin/Elements/Ham/*.ini`.

## 3. `fort.20` — run options

Line 1: `tdopsp  tnrl  [tsic]  [tmcscf]  [tsicref]  [tsicps]`
`tdopsp=.t.` generate PPs (`.f.` = all-electron atom only); `tnrl=.t.`
non-relativistic; `tsic` / `tmcscf` / `tsicref` / `tsicps` optional extras.

**Troullier–Martins, no SIC:**

```bash
mkdir run && cd run
printf ".t. .f.\n" > fort.20
cp ../bin/Elements/TM/14-Si:tm.ini fort.22
../src/fhipp.x        # log -> fort.23, ionic PPs -> fort.40-44, .aep -> fort.37
```

**Troullier–Martins + SIC** (Baumeier–Krüger–Pollmann, PRB 73, 195205):
add `tsic` on line 1 **and** a line 2 — `vshift` in eV or `auto`, then
optional fixed cutoff radii (Bohr, `0` = automatic bisection per l):

```bash
printf ".t. .f. .t.\n3.2\n"          > fort.20   # shift 3.2 eV, auto radii
printf ".t. .f. .t.\nauto\n"         > fort.20   # auto shift (isolated atoms)
printf ".t. .f. .t.\n3.2 4.19 4.65\n" > fort.20  # explicit rc_s rc_p
```

Notes:
* **`V_shift` for non-periodic systems:** for atoms, molecules, clusters —
  anything with vacuum boundary conditions — **set `V_shift = 0.0`**. With
  vacuum the absolute energy zero is physical (Janak/Koopmans:
  −ε_HOMO ≈ ionization potential), and a nonzero common shift (including
  `auto`) destroys it. `V_shift = 3.2`-style values are only for *periodic*
  solids, referenced to the highest valence state of the compound (e.g.
  Si 3p in SiC; see `fhi98pp_libxc_sic.pdf`, molecular-vs-solid section).
* The SIC shift is applied to the **pseudoatom/PP**, never to the all-electron
  reference (the AE block in `fort.23` stays standard DFT by design; the
  matching condition ε_LDA = ε_SIC + V_shift defines the cutoff radii).
* SIC runs are slower (bisection over cutoff radii; up to a few minutes).
* The `fort.40-44` / `.cpi` written in SIC mode are the **SIC-modified**
  potentials (SIC term + V_shift, truncated by exp(−(r/rc)⁷)) — usable by
  downstream codes with zero extra cost. For isolated molecules the natural
  start is `V_shift = 0.0` (vacuum-anchored eigenvalues).
* `fort.23` gains a `=== SIC pseudoatom (PRB 73, 195205) ===` block:
  per-state `eps_LDA/eps_SIC/delta` and the fitted `rcut_SIC` table.

**SIC as the all-electron reference state (`tsicref`):** put `tsicref` as the
5th token on line 1 (after `tsic tmcscf`). The all-electron atom is then solved
self-consistently with Perdew–Zunger SIC (per-orbital potentials
`v_eff − v_H[n_i] − v_xc[n_i]`, all occupied orbitals), and the PP inversion
uses the SIC orbitals/eigenvalues as reference:

```bash
printf ".t. .f. .f. .f. .t.\n0.0\n"          > fort.20  # auto radii, V_shift = 0
printf ".t. .f. .f. .f. .t.\n0.0 4.5 5.0\n"  > fort.20  # explicit rcut_s rc_p (Bohr)
printf ".t. .f. .f. .f. .t.\n3.2\n"          > fort.20  # uniform +3.2 eV shift on all channels
```

* Line 2: `vshift` (eV; a uniform constant added to **all** ionic channels, so
  every downstream eigenvalue moves by `vshift`) followed by up to four
  per-channel SIC-term cutoff radii `rcut_l` (Bohr; `0`/omitted = automatic).
  `auto` is not defined here (it references an LDA level) → treated as 0.
* Automatic radii: per occupied channel, `rcut_l` is bisected (10⁻² Ry
  criterion) to the **smallest** radius for which the channel orbital in
  `v_AE − v_sic,ref(r)·exp(−(r/rcut_l)⁷)` still reproduces the pure AE-SIC
  eigenvalue. The SIC term is therefore short-ranged; ionic tails stay
  `−Z_val/r` (no raw `−1/r` SIC tail). `tsicref` gives radii ≈ 3.9/4.4 (Bohr,
  C 2s/2p) and ≈ 4.7/5.9 (Si 3s/3p), close to the BKP auto values.
* `tsic` and `tsicref` are **exclusive** (fhipp stops if both are set); run
  them in separate directories to compare.
* `fort.23` gains two blocks: `=== SIC all-electron reference atom (PZ-SIC) ===`
  (per-state `eps_SIC`, `E_SIC_orb`, `SIC energy correction`) and
  `=== SIC reference state: inversion vs AE-SIC ===`
  (per-channel `rcut_SIC`, `eps_SIC_AE` vs `eps_match`, `V_shift`).
* The `=== pseudo atom ===` table then reproduces the SIC eigenvalues
  (all-electron column = SIC reference), norm/slope tests = 1.000.

**SIC reference atom AND SIC pseudoatom, bare PP (`tsicps`):** put `tsicps` as
the 6th token on line 1 (after `tsicref`). The AE atom is again solved with
PZ-SIC, but the PP is kept **bare** — no SIC anywhere inside it:

```bash
printf ".t. .f. .f. .f. .f. .t.\n"     > fort.20  # per-orbital (Janak) inversion potential
printf ".t. .f. .f. .f. .f. .t.\navg\n" > fort.20  # spherical-average inversion potential
```

* Each occupied channel is inverted in `v_AE − (v_H+v_xc)[n_ref]` (per-orbital)
  or `v_AE − Σ_i f_i (v_H+v_xc)[n_i] / Σ_i f_i` (`avg` keyword on line 2), with
  **no cutoff envelope**; after unscreening the same self-repulsion term is
  **added back**, so the ionic PP is a plain norm-conserving PP: tail
  `−Z_val/r`, no SIC operator, `V_shift` fixed 0 (line 2 carries only the
  optional `avg` keyword).
* `tsicps` is **exclusive** with `tsic` and `tsicref` (fhipp stops if combined).
* `fort.23` gains `=== SIC pseudoatom vs AE-SIC reference (bare PP) ===`: per
  occupied state `eps_AE-SIC`, `eps_ps-plain` (self-consistent pseudoatom
  without SIC), `eps_ps-SIC` (full-range per-orbital SIC pseudoatom) and
  `diff` (eV). The plain column reproduces `pslp.x` exactly; the SIC column
  reproduces the AE-SIC levels to ≈0.1 eV (per-orbital) or ≈0.4 eV (`avg`).
* Use this mode when the downstream solver applies its own SIC per valence
  orbital: the self-repulsion then enters exactly once. An SIC-in-the-PP mode
  (`tsic` or `tsicref`) combined with downstream SIC double-counts it.
* **`full_sic` pairing:** the grid-based DFT code's `full_sic` mode applies the
  SIC operator itself, so it **must** be used with bare-PP (`tsicps`)
  pseudopotentials. Never feed `full_sic` a `tsic`- or `tsicref`-generated PP —
  the self-repulsion is then counted twice and orbitals are grossly over-bound
  (demonstrated on C: 2s/2p at −24.7/−16.0 eV with a sicref PP + downstream SIC,
  versus the correct AE-SIC −19.0/−10.7 eV).

## 4. Optional MCSCF benchmark (same fort.22)

```bash
../src/mcscf.x fort.22        # or copy of the .ini; ~seconds
printf ".t. .f. .f. .t.\n" > fort.20   # or TMCSCF inside fhipp.x
```

## 5. Assemble `.cpi` (fhi94md format, exactly as `work/psgen`)

```bash
cval=$(head -1 fort.40 | awk '{print $NF}')
npot=$(ls fort.4[0-4] 2>/dev/null | wc -l)
{ echo "$cval  $npot"
  echo "  0.0000    0.0000    0.0000   0.0000"
  for i in $(seq 9); do echo "  0.0000    .00e+00   .00e+00"; done
  for f in fort.40 fort.41 fort.42 fort.43 fort.44; do
    [ -s "$f" ] && { head -1 $f | awk '{print $2," "$3}'; tail -n +2 $f; }; done
  [ -s fort.27 ] && cat fort.27          # NLCC pseudocore, if any
} > si_tm.cpi
cp fort.37 si_tm.aep
```

## 6. `pslp.x` transferability check (separate directory!)

`fort.21` — two lines:

```
LLOC LBEG LEND LMAX RLD      # local channel; lder l-range; lmax IN THE .cpi
                             # (= number of pots - 1, e.g. 2 if fort.40-42); r_lder (0=auto)
TLGD TKB TIWF TNRL [TSIC]    # log derivatives; KB ghost test; use input wfct;
                             # nonrel; [evaluate SIC pseudoatom on this .cpi]
```

```bash
mkdir check && cd check
printf "2 0 2 2 0\n.t. .t. .t. .f.\n" > fort.21
tail -n +12 ../run/si_tm.cpi > fort.31     # .cpi WITHOUT its 11 header lines
cp ../run/si_tm.aep fort.37                # AE reference potential
cp ../run/fort.22 fort.22                  # same .ini (xc must match the .aep)
../src/pslp.x > si_tm.test                 # stdout is the test log
```

Check in `si_tm.test`: pseudoatom eigenvalues ≈ AE valence eigenvalues,
norm-conservation badges (`nnel`, slope = 1.000), `no ghost states` per
channel, log derivatives AE vs semilocal vs KB, `ck` cutoff energies.
`TSIC=.t.` on a *standard* .cpi reports the self-consistent SIC pseudoatom
(ε_SIC, `sic energy correction`); it does **not** modify any potential.

## 7. Quick sanity values (LDA, iexc 8/3, TM)

| system | check | expected |
|---|---|---|
| Si TM (`14-Si:tm.ini`, no SIC) | fhipp AE E_tot | −288.82 Ha (−288.82159 with iexc 8) |
| Si TM pseudoatom (pslp) | pseudo-atom E_tot | ≈ −3.75 Ha, 2 channels, no ghosts |
| C, SIC, V_shift = 3.2 eV | fort.23 SIC block | rcut_s ≈ 4.13, rcut_p ≈ 4.72 Bohr; ε_SIC ≈ −19.55/−10.23 eV (Hamann ini) |
| C, pslp TSIC on standard .cpi | sic energy correction | E_sic = −5.36067 Ha, ε = −19.256/−10.207 eV |
| C, `tsicref` (TM, V_shift 0) | fort.23 AE-SIC atom | ε_SIC ≈ −18.98 (2s) / −10.66 (2p) eV, E_corr ≈ −0.466 Ha; rcut ≈ 3.88/4.42 Bohr |
| Si, `tsicref` (V_shift 3.2 eV) | fort.23 inversion block | rcut ≈ 4.75/5.92 Bohr; pseudoatom matches ε_SIC + shift, no ghosts |
| C, `tsicps` (TM) | fort.23 SIC pseudoatom block | ps-SIC ε ≈ −18.90/−10.68 vs AE-SIC −18.98/−10.66 eV (Δ ≈ 0.08/0.02); ps-plain ≈ −13.34/−5.52 (= pslp.x); no ghosts |
| Si, `tsicps` (TM) | fort.23 SIC pseudoatom block | ps-SIC ε ≈ −14.84/−7.28 vs AE-SIC −14.87/−7.29 eV (Δ ≈ 0.04/0.02); no ghosts |

## 8. Failure handling for scripts

* Treat as failure: exit ≠ 0 **or** a line matching `^STOP ` /
  `Fortran runtime error` / `& fhipp - stop` / `& pslp - stop` in
  stdout/stderr/log.
* `bad pseudopotential file fort.31` → header-line offset (must be
  `tail -n +12`) or `LMAX` in `fort.21` larger than the channels present.
* xc mismatch: `pslp.x` compares the functional in `fort.22` with `fort.37`.
* Unit conventions: `fort.40–44` `v_ionic` column is Hartree-based
  (multiply by 27.2114 for eV; its tail is −Z_val/r). Log eigenvalues are
  labeled `eV`, energies `Ha`. NaN never appears in `fort.*` data files, but
  a diverging SCF may print `*****` — treat as failure.

## 9. `ppgen.py` — one-command generation (recommended for scripts)

```bash
python3 ppgen.py C                      # TM + LDA-PZ (iexc 3), scalar-relativistic
python3 ppgen.py C --sic                # also SIC pass; V_shift = 0 (non-periodic default)
python3 ppgen.py C --sicref             # also SIC-reference pass (AE-SIC inversion)
python3 ppgen.py C --sicref --sicrc 4.5 5.0   # explicit SIC-term cutoff radii
python3 ppgen.py C --sicps              # bare-PP SIC (SIC ref atom + SIC pseudoatom)
python3 ppgen.py C --sicpsavg           # bare-PP SIC, spherical-average inversion potential
python3 ppgen.py Si --sic --vshift 3.2  # periodic-solid shift
python3 ppgen.py C --xc GGA_X_PBE+GGA_C_PBE --rc 1.5   # any xc token, fixed radii
python3 ppgen.py C --compare input_files/c_pp.dat      # verify vs a reference file
```

Uses `bin/Elements` presets (TM preferred), writes `fort.22/fort.20` in
`./ppgen_<sym>/{std,sic,sicref,sicps,sicpsavg}/`, runs fhipp.x, assembles `.cpi`, runs the
pslp.x ghost check, and additionally writes **dft_code_book-format** potential
files `<sym>_pp.dat` / `sic_<sym>_pp.dat` / `sicref_<sym>_pp.dat` /
`sicps_<sym>_pp.dat` / `sicpsavg_<sym>_pp.dat` (units **eV and Angstrom**, 1000 points,
0.01 Å step; blocks: header, core-radius row, V_l(r) for l=0..MaxL, u_l(r)).
This reproduces the reference `dft_code_simple_gs_solver/input_files/*_pp.dat`
(TM, LDA-PZ, scalar-relativistic, default radii) to ≤0.06 eV max deviation
(0.006 eV rms) — the residual is grid-interpolation noise from the log grid.
Prints one `SUMMARY[...]` line per pass (AE/pseudoatom energies, ghost counts,
SIC table) and exits nonzero on any Fortran STOP.
