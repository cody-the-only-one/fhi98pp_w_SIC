#!/usr/bin/env python3
"""build_libxc_catalog.py -- generate webapp/static/libxc_functionals.json

Downloads the LibXC functional list (https://libxc.gitlab.io/functionals/),
extracts every LDA and GGA functional (exchange / correlation / xc; hybrids,
meta-GGAs and kinetic functionals are excluded because fhi98PP's radial
solver cannot use them), cross-checks the names against the locally
installed xc_funcs.h so only functionals actually usable by the compiled
fhipp.x/pslp.x are offered, and writes the JSON catalog used by the web UI.

Usage:  python3 build_libxc_catalog.py [--html cached.html] [--out FILE]
"""
from __future__ import annotations

import argparse
import html as htmllib
import json
import re
from pathlib import Path

WEBAPP = Path(__file__).resolve().parent
SITE = "https://libxc.gitlab.io/functionals/"
XC_FUNCS_H = Path("/home/cody/install/libxc/libxc-7.0.0/build/include/xc_funcs.h")

HEAD_RE = re.compile(r'<h([24])[^>]*>([^<]+)</h\1>')
ENTRY_RE = re.compile(
    r'<li><strong>([A-Za-z0-9_\-]+)</strong>\s*\(id=(\d+)\):?\s*(.*?)</li>',
    re.S)
KINDS = {
    "LDA exchange": ("LDA", "x"), "LDA correlation": ("LDA", "c"),
    "LDA exchange-correlation": ("LDA", "xc"),
    "GGA exchange": ("GGA", "x"), "GGA correlation": ("GGA", "c"),
    "GGA exchange-correlation": ("GGA", "xc"),
}


def local_names() -> set[str]:
    if not XC_FUNCS_H.exists():
        return set()
    return set(re.findall(r'\bXC_([A-Za-z0-9_]+)\s*=?', XC_FUNCS_H.read_text()))


def clean(text: str, limit: int = 200) -> str:
    text = htmllib.unescape(re.sub(r"<[^>]+>", " ", text))
    text = re.sub(r"\s+", " ", text).strip()
    text = re.sub(r"\s*\(doi:.*$", "", text)          # drop trailing doi/URL noise
    text = text.strip().strip("(),; ")
    return text[:limit].rsplit(" ", 1)[0] + ("…" if len(text) > limit else "")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--html", help="use a cached HTML page instead of downloading")
    ap.add_argument("--out", default=str(WEBAPP / "static" / "libxc_functionals.json"))
    args = ap.parse_args()

    if args.html:
        page = Path(args.html).read_text(errors="replace")
    else:
        import urllib.request
        with urllib.request.urlopen(SITE, timeout=60) as r:
            page = r.read().decode("utf-8", "replace")

    known = local_names()
    out, skipped_unknown, family, kind = [], 0, None, None
    pos = 0
    heads = [(m.start(), m.group(1), m.group(2).strip()) for m in HEAD_RE.finditer(page)]
    entries = [(m.start(), m) for m in ENTRY_RE.finditer(page)]
    hi = 0
    for epos, m in entries:
        while hi < len(heads) and heads[hi][0] < epos:
            level, title = heads[hi][1], heads[hi][2]
            if level == "4":
                kind = KINDS.get(title)
            else:
                family, kind = title, None
            hi += 1
        if not kind:
            continue
        fam, k = kind
        name, fid, desc = m.group(1), int(m.group(2)), clean(m.group(3))
        if known and name not in known:
            skipped_unknown += 1
            continue
        out.append({"id": fid, "name": name, "family": fam, "kind": k, "desc": desc})

    out.sort(key=lambda e: e["id"])
    Path(args.out).write_text(json.dumps(out))
    nx = sum(1 for e in out if e["kind"] == "x")
    nc = sum(1 for e in out if e["kind"] == "c")
    nxc = sum(1 for e in out if e["kind"] == "xc")
    print(f"wrote {args.out}: {len(out)} functionals "
          f"({nx} exchange, {nc} correlation, {nxc} xc; "
          f"{skipped_unknown} skipped: not in local LibXC)")


if __name__ == "__main__":
    main()
