# FHI98PP Web Workshop

A Python/Flask **wrapper** around the FHI98PP (Dfhipp) pseudopotential
package. It provides a browser UI to:

1. pick an element setup (from the bundled `bin/Elements` database or by hand),
2. choose the exchange–correlation functional — built-in FHI98PP ids **1–11**,
   LibXC quick-pick chips, free-form LibXC tokens, **or the LibXC functional
   browser**: searchable pick-lists (HTML datalists) for any LibXC exchange,
   correlation, or combined X+C LDA/GGA functional; a pair is combined into
   `GGA_X_RPBE+GGA_C_PBE`-style tokens (the catalog comes from
   https://libxc.gitlab.io/functionals/, LDA/GGA only, filtered to the
   locally installed LibXC — regenerate with
   `python3 build_libxc_catalog.py`),
3. configure pseudopotential generation (Hamann / Troullier–Martins, cutoff
   radii, NLCC, scalar-relativistic vs non-relativistic),
4. optionally enable the **self-interaction correction** (Baumeier, Krüger &
   Pollmann, PRB **73**, 195205) with `auto`/explicit `V_shift` and cutoff radii,
5. run `src/fhipp.x` (generation) and `src/pslp.x` (transferability check), and
   optionally the independent all-electron **MCSCF verification** `src/mcscf.x`
   (Hartree–Fock + orbital-optimized CI with EKT and ΔMCSCF removal energies),
6. explore the results: ionic/screened pseudopotentials, pseudo vs all-electron
   wavefunctions, densities, logarithmic derivatives, Kleinman–Bylander ghost
   analysis, plane-wave cutoff energies, SIC energies, atomic energy-level
   diagrams, and the MCSCF comparison of DFT vs HF / EKT / ΔMCSCF valence
   levels — all as interactive graphs with explanations, plus downloadable
   `.cpi` / `.ini` / logs.

**No Fortran source is modified.** The wrapper only writes the Fortran logical
unit files (`fort.20`, `fort.21`, `fort.22`, `fort.31`, …) into an isolated
run directory, executes the binaries, assembles the `.cpi` exactly like the
original `work/psgen` script, and parses the output files.

## Requirements

* The compiled binaries `src/fhipp.x`, `src/pslp.x` and (for the MCSCF
  verification) `src/mcscf.x` (see the package README / `fhi98pp_libxc_sic.pdf`
  for the LibXC-enabled build; all three are produced by `make all`).
* Python 3 with Flask (`python3 -m pip install flask`) — matplotlib not needed;
  all charts are rendered client-side with a dependency-free SVG library.

## Run

```bash
cd webapp
python3 app.py                 # http://127.0.0.1:8765
python3 app.py --port 9000 --host 0.0.0.0
```

## Layout

```
webapp/
  app.py            Flask server + API (/api/run, /api/elements, /api/xc, ...)
  engine.py         input generation, subprocess orchestration, output parsing
  element_db.py     parser/loader for bin/Elements database
  xc_catalog.py     built-in + LibXC functional catalog & help texts
  build_libxc_catalog.py  regenerates static/libxc_functionals.json from libxc.gitlab.io
  static/index.html single-page UI (Builder / Help / Past runs)
  static/app.js     UI logic + results rendering
  static/charts.js  small dependency-free SVG chart library
  runs/<id>/        per-run directory (inputs, fort.* outputs, .cpi, logs, results.json)
```

## Notes

* Each run gets its own directory under `webapp/runs/`; the Fortran unit files
  of `fhipp.x` and `pslp.x` are kept in separate subdirectories so `pslp.x`
  cannot overwrite the generation outputs.
* To allow other machines on your network to connect, use `--host 0.0.0.0`
  (the server has no authentication — use on trusted networks only).
* Frozen-core input (fort.18) and initial-potential input (fort.36) are not
  exposed in the UI; run the binaries directly for those expert options.
