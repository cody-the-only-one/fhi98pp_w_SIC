# Generating pseudopotentials with `ppgen.py`

One command generates a Troullier–Martins (TM) pseudopotential for an element,
optionally with the self-interaction correction (SIC). Run from the repo root:

```bash
python3 ppgen.py C                          # TM, LDA-PZ, scalar-relativistic, no SIC
python3 ppgen.py C --sic                    # also run SIC pass (V_shift = 0)
python3 ppgen.py C --sicref                 # SIC as all-electron reference state
python3 ppgen.py C --sicps                  # SIC ref atom + SIC pseudoatom, BARE (SIC-free) PP
python3 ppgen.py C --sicpsavg               # sicps with spherical-average inversion potential
python3 ppgen.py C --sic --sicref           # both SIC variants, side by side
python3 ppgen.py Si --sic --vshift 3.2      # SIC with a solid-state common shift
python3 ppgen.py C --xc GGA_X_PBE+GGA_C_PBE # other functionals (built-in ids or LibXC names)
python3 ppgen.py C --rc 1.5                 # fixed cutoff radius (Bohr) for all channels
python3 ppgen.py C --hamann                 # Hamann scheme instead of TM
python3 ppgen.py C --nonrel                 # non-relativistic (default: scalar-relativistic)
python3 ppgen.py C --compare ref_c_pp.dat   # verify output against a reference pp.dat file
```

Useful options: `--xc` (default `3` = LDA-PZ; `8` = LDA-PW91, `6` = PBE, or any
LibXC token like `LDA_XC_TETER93`), `--vshift` (SIC shift, eV or `auto`,
default `0`), `--sicrc R0 R1 ...` (explicit SIC-term cutoff radii in Bohr for
`--sicref`, one per l; default automatic), `--outdir DIR` (default `./ppgen_<symbol>`).

**Rule: use `--vshift 0` (the default) for atoms/molecules/clusters.** A
nonzero shift is only correct for periodic solids.

## `--sic` vs `--sicref` vs `--sicps`

* `--sic` (Baumeier–Krüger–Pollmann, PRB 73, 195205): the all-electron
  reference is standard (LDA/GGA) DFT; the SIC term is computed from
  self-consistent SIC *pseudoatom* orbitals and added on top of the standard
  PP, with fitted cutoff radii matching `eps_LDA = eps_SIC + V_shift`.
* `--sicref` (SIC **as the reference state**): the all-electron atom itself is
  solved self-consistently with Perdew–Zunger SIC (per-orbital potentials
  `v_eff − v_H[n_i] − v_xc[n_i]`), and the Troullier–Martins/Hamann inversion
  is performed *against the SIC orbitals and eigenvalues*. The SIC term of
  each occupied channel is included in the reference potential multiplied by
  `exp(−(r/rcut_l)^7)`, with `rcut_l` bisected down to the smallest radius
  that still reproduces the pure AE-SIC eigenvalue within 1e-2 Ry — so the
  ionic PP keeps a clean `−Z_val/r` tail and the pseudoatom reproduces the
  SIC level by construction. `--vshift` adds a uniform shift to all channels.
* `--sicps` / `--sicpsavg` (SIC **at both ends**, **bare** PP): the AE atom is
  again solved with PZ-SIC, but the PP construction differs from `--sicref`:
  each occupied channel is inverted in the SIC channel potential
  `v_AE − (v_H+v_xc)[n_i]` (per-orbital Janak potential; `--sicpsavg` instead
  uses the occupation-weighted spherical average of the occupied-state
  potentials), with **no cutoff envelope and no shift**, and the same
  self-repulsion term is then **added back after unscreening**. The result is a
  plain norm-conserving PP containing no SIC anywhere: tail `−Z_val/r`,
  `V_shift` fixed 0. Matching is verified inside `fhipp.x` (fort.23) with a
  self-consistent full-range SIC pseudoatom built from the bare PP: its SIC
  eigenvalues reproduce the AE-SIC reference (C: 2s −18.90 vs −18.98 eV,
  2p −10.68 vs −10.66 eV; Si: within 0.04 eV), while its plain (no-SIC)
  eigenvalues sit near the LDA values. Use this mode when the **downstream**
  code applies its own SIC per valence orbital — the self-repulsion then enters
  exactly once; adding SIC on top of a BKP-style (`--sic`) or SIC-in-the-
  reference (`--sicref`) PP would double-count it.
  **In particular, `--sicps` is the correct method for the grid-based DFT code's
  `full_sic` mode**, which applies the orbital-dependent SIC operator itself:
  feed it the bare potential (`sicps_<sym>_pp.dat` / `<sym>_sicps.cpi`). Feeding
  it a `--sic` or `--sicref` PP counts the self-repulsion twice and grossly
  over-binds (C 2s/2p come out at −24.7/−16.0 eV instead of −19.0/−10.7 eV).

**Mutually exclusive per run.** A single `fhipp.x` invocation cannot do both
(`fort.20` with `tsic` *and* `tsicref` stops; `tsicps` is likewise exclusive
with both): `--sic` presupposes a standard
LDA reference for its matching condition, while `--sicref` replaces that
reference with the SIC atom — combining them would also double-count the SIC
term. `ppgen.py` handles this automatically: `--sic --sicref` runs them as
two separate passes in separate working directories (`sic/` and `sicref/`)
and prints one `SUMMARY[...]` line each, so the two flavors are directly
comparable (`--sicps`/`--sicpsavg` similarly use `sicps/`/`sicpsavg/`).

## Output

Everything lands in `./ppgen_<symbol>/`:

| file | meaning |
|---|---|
| `<sym>_pp.dat` | pseudopotential in dft_code_book format — **eV and Å**, 1000 pts, 0.01 Å step, columns l = 0..MaxL (V_l block, then pseudo-wavefunction u_l block) |
| `sic_<sym>_pp.dat` | same, but SIC-modified potential (SIC term + shift baked in, smoothly cut off) — created with `--sic` |
| `sicref_<sym>_pp.dat` | SIC-reference-state PP: generated by inversion against self-consistent AE-SIC orbitals/eigenvalues — created with `--sicref` |
| `sicps_<sym>_pp.dat` / `sicpsavg_<sym>_pp.dat` | bare PP from the SIC-at-both-ends mode (no SIC in the PP; per-orbital / spherical-average inversion) — created with `--sicps` / `--sicpsavg` |
| `<sym>.cpi` / `<sym>_sic.cpi` / `<sym>_sicref.cpi` / `<sym>_sicps.cpi` | fhi98md-format PP files (standard / SIC / SIC-reference / bare-PP SIC) |
| `<sym>.aep` / `<sym>_sicref.aep` | all-electron reference potential (standard LDA/GGA atom / SIC atom) |
| `<sym>.test` | pslp.x transferability log (ghost states, log derivatives) |
| `std/`, `sic/`, `sicref/`, `sicps/`, `sicpsavg/` | per-pass working dirs (fort.20/22 inputs, fort.23 log) |

## Reading the result

Each pass prints one line, e.g.

```
SUMMARY[sic] xc=3 AE_Etot=-37.44082 Ha pseudoatom=-6.19587 Ha channels=3 ghost_ok=2 ghost_bad=0 E_SIC=-5.42066 Ha [1s:LDA-13.6447/SIC-19.2885eV 2p:LDA-5.4206/SIC-10.5483eV]
SUMMARY[sicref] xc=3 AE_Etot=-37.90314 Ha pseudoatom=-6.2435 Ha channels=3 ghost_ok=2 ghost_bad=0 E_SIC_corr=-0.46587 Ha [2s:eps-18.9791/match-18.8430/rc3.8834 2p:eps-10.6587/match-10.5226/rc4.4233]
SUMMARY[sicps] xc=3 AE_Etot=-37.90314 Ha pseudoatom=-5.31393 Ha channels=3 ghost_ok=2 ghost_bad=0 E_SIC_corr=-0.46587 Ha [2s:AE-18.9791/psSIC-18.8977/d0.0814eV 2p:AE-10.6587/psSIC-10.6783/d-0.0196eV]
```

* `ghost_bad=0` — the PP is free of ghost states (required for use).
* `pseudoatom` — self-consistent pseudoatom total energy (SIC run: standard xc
  on the SIC PP; `E_SIC` — SIC pseudoatom correction energy).
* SIC passes list per-state `LDA`/`SIC` eigenvalues in eV; SIC levels are
  deeper (that is the point of the correction).
* `sicref` passes report `AE_Etot` = total energy of the SIC reference atom,
  `E_SIC_corr` = SIC energy correction, and per occupied channel
  `eps` (pure AE-SIC eigenvalue, eV), `match` (eigenvalue reproduced by the
  cutoff-SIC channel / PP, within 10 mRy of `eps`), `rc` (SIC-term cutoff
  radius, Bohr). Note the `pslp` AE-vs-pseudo eigenvalue comparison in
  `<sym>_sicref.test` is against the LDA reference in `fort.37`; the ghost
  and norm-conservation checks are the meaningful ones here.
* `sicps` passes report `AE_Etot` = energy of the SIC reference atom and, per
  occupied state, `AE` (AE-SIC eigenvalue), `psSIC` (self-consistent SIC
  pseudoatom eigenvalue of the bare PP) and `d` (their difference, eV); the
  fort.23 log additionally lists the plain (no-SIC) pseudoatom eigenvalues,
  which should sit near the LDA values.
* `--compare` prints per-channel `maxdiff/rmsdiff` vs the reference
  (agreement ≈0.05 eV max is exact up to grid-interpolation noise).

A run takes ~2 s (up to a few minutes for SIC with `--vshift auto`; a few
seconds for `--sicref` — its eigenvalue bisection is cheap).
Success = exit code 0 and a `SUMMARY` line; failure = a line starting
`ERROR:` (e.g. unknown element, functional rejected by the code, or a
ghost-state/Fortran problem).

**If something goes wrong:** see `PP_GENERATION_CLI.md` for the underlying
Fortran unit-file workflow, format details, and troubleshooting.
