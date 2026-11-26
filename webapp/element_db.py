"""element_db.py -- loader for the FHI98PP element input database (bin/Elements)."""

from __future__ import annotations

import re
from pathlib import Path

from engine import ELEMENTS_DIR, parse_ini

NAME_RE = re.compile(r"^(\d+)-([A-Za-z]+)([_:](\w+))?\.ini$")


def list_elements() -> list[dict]:
    entries = []
    for scheme_dir in ("Ham", "TM"):
        d = ELEMENTS_DIR / scheme_dir
        if not d.exists():
            continue
        for f in sorted(d.glob("*.ini")):
            m = NAME_RE.match(f.name)
            if not m:
                continue
            entries.append({
                "z": int(m.group(1)),
                "symbol": m.group(2),
                "tag": (m.group(4) or scheme_dir.lower()),
                "scheme": "Hamann" if scheme_dir == "Ham" else "Troullier-Martins",
                "path": f"{scheme_dir}/{f.name}",
            })
    entries.sort(key=lambda e: (e["z"], e["tag"]))
    return entries


def load_element(rel_path: str) -> dict | None:
    """Load and parse one database entry; rel_path like 'Ham/13-Al:h.ini'."""
    safe = re.sub(r"[^A-Za-z0-9_:./-]", "", rel_path)
    p = (ELEMENTS_DIR / safe).resolve()
    if not str(p).startswith(str(ELEMENTS_DIR.resolve())) or not p.exists():
        return None
    cfg = parse_ini(p.read_text())
    m = NAME_RE.match(p.name)
    if m:
        cfg["symbol"] = m.group(2)
        cfg["name"] = f"{cfg['symbol'].lower()}-{m.group(4) or 'gen'}"
    else:
        cfg["name"] = p.stem
    cfg["source"] = safe
    return cfg
