# Generating pseudopotentials with `ppgen.py`

One command generates a Troullier–Martins (TM) pseudopotential for an element,
optionally with the self-interaction correction (SIC). Run from the repo root:

```bash
python3 ppgen.py C                          # TM, LDA-PZ, scalar-relativistic, no SIC
python3 ppgen.py C --sic                    # also run SIC pass (V_shift = 0)
python3 ppgen.py Si --sic --vshift 3.2      # SIC with a solid-state common shift
python3 ppgen.py C --xc GGA_X_PBE+GGA_C_PBE # other functionals (built-in ids or LibXC names)
python3 ppgen.py C --rc 1.5                 # fixed cutoff radius (Bohr) for all channels
python3 ppgen.py C --hamann                 # Hamann scheme instead of TM
python3 ppgen.py C --nonrel                 # non-relativistic (default: scalar-relativistic)
python3 ppgen.py C --compare ref_c_pp.dat   # verify output against a reference pp.dat file
```

Useful options: `--xc` (default `3` = LDA-PZ; `8` = LDA-PW91, `6` = PBE, or any
LibXC token like `LDA_XC_TETER93`), `--vshift` (SIC shift, eV or `auto`,
default `0`), `--outdir DIR` (default `./ppgen_<symbol>`).

**Rule: use `--vshift 0` (the default) for atoms/molecules/clusters.** A
nonzero shift is only correct for periodic solids.

## Output

Everything lands in `./ppgen_<symbol>/`:

| file | meaning |
|---|---|
| `<sym>_pp.dat` | pseudopotential in dft_code_book format — **eV and Å**, 1000 pts, 0.01 Å step, columns l = 0..MaxL (V_l block, then pseudo-wavefunction u_l block) |
| `sic_<sym>_pp.dat` | same, but SIC-modified potential (SIC term + shift baked in, smoothly cut off) — created with `--sic` |
| `<sym>.cpi` / `<sym>_sic.cpi` | fhi98md-format PP files (standard / SIC) |
| `<sym>.aep` | all-electron reference potential |
| `<sym>.test` | pslp.x transferability log (ghost states, log derivatives) |
| `std/`, `sic/` | per-pass working dirs (fort.20/22 inputs, fort.23 log) |

## Reading the result

Each pass prints one line, e.g.

```
SUMMARY[sic] xc=3 AE_Etot=-37.44082 Ha pseudoatom=-6.19587 Ha channels=3 ghost_ok=2 ghost_bad=0 E_SIC=-5.42066 Ha [1s:LDA-13.6447/SIC-19.2885eV 2p:LDA-5.4206/SIC-10.5483eV]
```

* `ghost_bad=0` — the PP is free of ghost states (required for use).
* `pseudoatom` — self-consistent pseudoatom total energy (SIC run: standard xc
  on the SIC PP; `E_SIC` — SIC pseudoatom correction energy).
* SIC passes list per-state `LDA`/`SIC` eigenvalues in eV; SIC levels are
  deeper (that is the point of the correction).
* `--compare` prints per-channel `maxdiff/rmsdiff` vs the reference
  (agreement ≈0.05 eV max is exact up to grid-interpolation noise).

A run takes ~2 s (up to a few minutes for SIC with `--vshift auto`).
Success = exit code 0 and a `SUMMARY` line; failure = a line starting
`ERROR:` (e.g. unknown element, functional rejected by the code, or a
ghost-state/Fortran problem).

**If something goes wrong:** see `PP_GENERATION_CLI.md` for the underlying
Fortran unit-file workflow, format details, and troubleshooting.
