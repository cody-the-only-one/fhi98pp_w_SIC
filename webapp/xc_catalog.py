"""xc_catalog.py -- exchange-correlation functional catalog and explanations.

The fourth field of an fhi98PP .ini file (fort.22 line 1) accepts:
  * built-in ids 1..11 (0 is mapped to 8), unchanged legacy routines in vexcor.f,
  * any LibXC 7.0.0 LDA/GGA functional name or id, or an exchange+correlation
    pair joined with '+', ',' or '/' (parsed by src/xclibxc.f + src/libxc_wrap.c).
"""

BUILTIN = [
    {"id": 1, "name": "LDA Wigner", "family": "LDA",
     "desc": "Wigner r_s interpolation of the homogeneous-electron-gas correlation."},
    {"id": 2, "name": "LDA Hedin/Lundqvist", "family": "LDA",
     "desc": "Classic Hedin-Lundqvist LDA exchange-correlation parametrization."},
    {"id": 3, "name": "LDA Ceperley/Alder - Perdew/Zunger", "family": "LDA",
     "desc": "Ceperley-Alder QMC gas energies with the Perdew-Zunger interpolation; "
             "the standard LDA used in most fhi98PP examples and in the SIC tests."},
    {"id": 4, "name": "GGA Perdew/Wang 1991", "family": "GGA",
     "desc": "Full Perdew-Wang 1991 GGA."},
    {"id": 5, "name": "GGA Becke 1988 X + Perdew 1986 C", "family": "GGA",
     "desc": "B88 exchange with Perdew 1986 correlation (BP)."},
    {"id": 6, "name": "GGA PBE", "family": "GGA",
     "desc": "Perdew-Burke-Ernzerhof 1996. Equivalent to LibXC 101+130 "
             "(GGA_X_PBE+GGA_C_PBE), verified bit-for-bit identical in this port."},
    {"id": 7, "name": "LDA PW91 + relativistic X", "family": "LDA",
     "desc": "Option 8 plus the MacDonald/Vosko relativistic correction."},
    {"id": 8, "name": "LDA CA Perdew/Wang 1991", "family": "LDA",
     "desc": "Perdew-Wang 1991 parametrization of the Ceperley-Alder LDA gas; "
             "the default of most database files (iexc = 8)."},
    {"id": 9, "name": "GGA BLYP", "family": "GGA",
     "desc": "Becke 1988 exchange + Lee-Yang-Parr 1988 correlation; "
             "equivalent to LibXC 106+131."},
    {"id": 10, "name": "GGA PW91 X + LYP C", "family": "GGA",
     "desc": "PW91 exchange with LYP correlation."},
    {"id": 11, "name": "LDA exchange only", "family": "LDA", "desc": "Slater exchange, no correlation."},
]

LIBXC_PRESETS = [
    {"token": "LDA_X+LDA_C_PZ", "label": "LDA (PZ)", "desc":
     "LibXC exchange 1 + correlation 3 (Perdew-Zunger); numerically equivalent to built-in 3."},
    {"token": "LDA_X+LDA_C_PW", "label": "LDA (PW92)", "desc":
     "LibXC 1 + 2; equivalent to built-in 8 (1 Ha total energies agree to ~1e-6 eV)."},
    {"token": "LDA_XC_TETER93", "label": "Teter 1993", "desc":
     "LibXC id 20 - DMol LDA parametrization."},
    {"token": "GGA_X_PBE+GGA_C_PBE", "label": "PBE", "desc":
     "LibXC 101 + 130; bit-for-bit identical to built-in 6."},
    {"token": "GGA_X_RPBE+GGA_C_PBE", "label": "RPBE", "desc":
     "Revised PBE exchange (117) + PBE correlation - popular in surface/adsorption work."},
    {"token": "GGA_X_PBE_SOL+GGA_C_PBE_SOL", "label": "PBEsol", "desc":
     "PBE revision optimized for solids (116 + 133)."},
    {"token": "GGA_X_B88+GGA_C_LYP", "label": "BLYP", "desc":
     "LibXC 106 + 131; bit-for-bit identical to built-in 9."},
    {"token": "GGA_X_PW91+GGA_C_PW91", "label": "PW91 GGA", "desc":
     "LibXC ids 9 + 11 - full Perdew-Wang 1991 GGA via the LibXC bridge."},
    {"token": "GGA_XC_HCTH_93", "label": "HCTH/93", "desc":
     "LibXC id 161 - Handycoupled density functional, single id."},
    {"token": "LDA_XC_CA_RKR", "label": "LDA CA (Rappe RKR)", "desc":
     "LibXC id 8 - Ceperley-Alder as used by Rappe et al."},
]

SIC_HELP = """
<p><b>Self-interaction correction (SIC)</b> implements the Perdew-Zunger
orbital-dependent correction as adapted to norm-conserving pseudopotentials by
Baumeier, Kr&uuml;ger &amp; Pollmann, <i>Phys. Rev. B</i> <b>73</b>, 195205 (2006)
(<code>src/sic.f</code>: <code>psatom_sic</code> + <code>ncpp_sic</code>).</p>
<p>Each occupied orbital &alpha; feels an extra potential
V<sub>&alpha;</sub><sup>SIC</sup>(r) = &minus;V<sub>H</sub>[n<sub>&alpha;</sub>](r)
&minus; V<sub>xc</sub><sup>&uarr;</sub>[n<sub>&alpha;</sub>, 0](r), evaluated in the
fully spin-polarized limit. Because this correction tends to &minus;1/r at large r,
it is (i) shifted by a constant <b>V_shift</b> (eV; choose <code>auto</code> =
&epsilon;<sup>ps,LDA</sup><sub>highest</sub> &minus; &epsilon;<sup>ps,SIC</sup><sub>highest</sub>,
or a value such as 3.2 eV referred to the highest state of the counter-atom in a
compound, or 0 for isolated atoms) and (ii) multiplied by a smooth cutoff
exp[&minus;(r/r<sub>l</sub>)<sup>7</sup>]. Cutoff radii r<sub>l</sub> are found
automatically by bisection unless explicit values (in Bohr) are given.</p>
<p>The resulting transferable SIC pseudopotentials are written to the normal
output (fort.40-44 &rarr; .cpi), so downstream DFT codes use them with zero extra cost.</p>
<p><b>Three modes:</b> <i>additive</i> (default, BKP 2006) - the all-electron reference stays
standard DFT and the SIC term is added on top in the pseudoatom (fort.20 third logical
<code>.t.</code>). <i>SIC reference state</i> (<code>tsicref</code>, fifth logical) - the
all-electron atom itself is solved with Perdew&ndash;Zunger SIC and the PP is inverted against
V<sub>AE</sub><sup>SIC</sup>&minus;V<sub>SIC,ref</sub>&middot;exp[&minus;(r/r<sub>cut,l</sub>)<sup>7</sup>],
so the pseudoatom reproduces the <b>AE-SIC eigenvalues</b> directly; r<sub>cut,l</sub> is
bisected to a 10<sup>&minus;2</sup> Ry match and an <code>auto</code> shift is ignored
(V_shift = 0). <i>Bare-PP SIC</i> (<code>tsicps</code>, sixth logical) - the all-electron
reference is again PZ-SIC, but the SIC is <b>not</b> baked into the PP: each occupied channel
is inverted in the AE-SIC channel potential (per-orbital Janak potential, or the
occupation-weighted spherical average with the <code>avg</code> keyword) and the
self-repulsion term is added back after unscreening, leaving a plain norm-conserving PP
(tail &minus;Z<sub>val</sub>/r, no cutoff envelope, V_shift fixed 0). fhipp verifies the
construction with a self-consistent SIC pseudoatom of the bare PP, which reproduces the
AE-SIC levels. The three modes are exclusive.</p>
<p><b>Bare-PP SIC is the correct mode to use with the grid-based DFT code's
<code>full_sic</code> mode.</b> <code>full_sic</code> applies the orbital-dependent
self-repulsion itself, so the pseudopotential must contain <b>no</b> SIC &mdash; using an
additive- or sicref-generated PP there counts the self-repulsion twice and grossly
over-binds (e.g. C 2s/2p at &minus;24.7/&minus;16.0 eV instead of &minus;19.0/&minus;10.7 eV).
The <i>additive</i> and <i>sicref</i> modes bake SIC into the PP and are meant for
downstream codes that run plain (no-SIC) DFT.</p>
"""

NOTES = {
    "xc": """
<p>The fourth field on line 1 of the .ini file selects the xc model:</p>
<ul>
<li><b>Built-in FHI98PP ids 1-11</b> - the original <code>vexcor.f</code> routines,
unchanged; use these to reproduce the 1998 reference runs.</li>
<li><b>Any LibXC 7.0.0 LDA or GGA functional</b> by name or id:
<code>LDA_XC_TETER93</code>, <code>20</code>, <code>libxc:161</code>, <code>-161</code>.</li>
<li><b>Custom X+C pairs</b> joined with <code>+</code>, <code>,</code> or <code>/</code>:
<code>GGA_X_RPBE+GGA_C_PBE</code>, <code>101+130</code>.</li>
</ul>
<p>Meta-GGAs, hybrids and kinetic-energy functionals are rejected with an explicit
diagnostic: the radial solver <code>dftseq.f</code> uses a local multiplicative
potential without &tau; or exact exchange.</p>
""",
    "units": """
<p>All energies in the tables/logs are Hartree atomic units unless labeled eV
(1 Ha = 27.2114 eV; 1 Ry = 13.6057 eV); radii are Bohr
(1 Bohr = 0.529177 &Aring;). Logarithmic derivatives are plotted vs energy in eV
(the files themselves store Hartree).</p>
""",
}
