/*
 * charts.js -- minimal dependency-free SVG line-chart library for the
 * FHI98PP web interface. Supports log/linear axes, legend toggling,
 * vertical/horizontal reference lines and hover tooltips.
 */
"use strict";

const PALETTE = ["#0b6e99", "#d1611d", "#2c8a3c", "#c0392b", "#7d3c98",
                 "#8a6d3b", "#c2185b", "#546e7a", "#00838f", "#9e9d24"];

function fmtNum(v, prec) {
  if (v === null || v === undefined || isNaN(v)) return "NaN";
  const a = Math.abs(v);
  if (a !== 0 && (a >= 1e5 || a < 1e-3)) return v.toExponential(2);
  return parseFloat(v.toPrecision(prec || 4)).toString();
}

function niceLinearTicks(lo, hi, n) {
  if (lo === hi) { lo -= 0.5; hi += 0.5; }
  const span = hi - lo;
  const raw = span / Math.max(2, n);
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  let step = mag;
  for (const m of [1, 2, 2.5, 5, 10]) {
    if (raw <= m * mag) { step = m * mag; break; }
  }
  const ticks = [];
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9 * step; t += step)
    ticks.push(t);
  return ticks;
}

function logTicks(lo, hi) {
  const ticks = [];
  const e0 = Math.floor(Math.log10(lo)), e1 = Math.ceil(Math.log10(hi));
  for (let e = e0; e <= e1; e++) {
    const base = Math.pow(10, e);
    for (const m of [1, 2, 5]) {
      const t = m * base;
      if (t >= lo * 0.999 && t <= hi * 1.001) ticks.push(t);
    }
  }
  if (ticks.length < 2) {
    for (let e = e0; e <= e1; e++) {
      const t = Math.pow(10, e);
      if (t >= lo && t <= hi) ticks.push(t);
    }
  }
  return ticks;
}

/**
 * FLevels — atomic energy-level diagram.
 * spec = {
 *   title, height, log:true (log |ε| binding-energy scale),
 *   columns: [{name, color, levels:[{label, eV}]}],
 *   pairs: [[i0, i1], ...] connect level index i of column 0 to that of column 1
 * }
 */
class FLevels {
  constructor(el, spec) {
    this.el = el;
    this.spec = spec;
    this.log = spec.log !== false;
    this.render();
  }

  render() {
    const sp = this.spec;
    const cols = (sp.columns || []).filter(c => c.levels && c.levels.length);
    if (!cols.length) { this.el.innerHTML = `<p class="muted">no level data</p>`; return; }
    const W = 820;
    const nlev = Math.max(...cols.map(c => c.levels.length));
    const H = sp.height || Math.min(600, 210 + 34 * nlev);
    const M = { l: 64, r: 16, t: sp.title ? 44 : 20, b: 16 };
    const iw = W - M.l - M.r, ih = H - M.t - M.b;
    const es = cols.flatMap(c => c.levels.map(l => l.eV))
      .filter(v => typeof v === "number" && !isNaN(v));
    const t = v => Math.log10(Math.max(Math.abs(v), 1e-4));
    const tmax = Math.max(0, ...es.map(t));
    const tmin = Math.min(...es.map(t));

    let yOf, ticks, zeroY;
    if (this.log) {
      const top = tmax + 0.7, bot = Math.max(tmin - 0.5, -0.6);
      yOf = v => M.t + ih * (top - t(v)) / (top - bot);
      zeroY = M.t + ih * top / (top - bot);
      ticks = [];
      for (let e = 0; e <= Math.ceil(tmax); e++) {
        const val = Math.pow(10, e);
        const y = M.t + ih * (top - e) / (top - bot);
        if (y < M.t - 2 || y > M.t + ih + 2) continue;
        ticks.push({ y, lab: fmtNum(val) });
      }
      ticks.push({ y: zeroY, lab: "0" });
    } else {
      const eMin = Math.min(0, ...es) * 1.06;
      yOf = v => M.t + ih * (0 - v) / (0 - eMin);
      zeroY = M.t;
      ticks = niceLinearTicks(eMin, 0, 8).map(tk => ({ y: yOf(tk), lab: fmtNum(tk) }));
    }

    let s = `<svg viewBox="0 0 ${W} ${H}" class="chart" preserveAspectRatio="xMidYMid meet">`;
    if (sp.title) s += `<text x="${W / 2}" y="18" class="ctitle">${sp.title}</text>`;
    for (const tk of ticks) {
      s += `<line x1="${M.l}" y1="${tk.y}" x2="${M.l + iw}" y2="${tk.y}" class="grid"/>`;
      s += `<text x="${M.l - 6}" y="${tk.y + 4}" class="tick" text-anchor="end">${tk.lab}</text>`;
    }
    s += `<line x1="${M.l}" y1="${zeroY}" x2="${M.l + iw}" y2="${zeroY}" class="axis0"/>`;
    s += `<text x="${W - M.r}" y="${zeroY - 5}" class="reflab" text-anchor="end">E = 0 (vacuum)</text>`;
    s += `<text x="14" y="${M.t + ih / 2}" class="alab" text-anchor="middle" transform="rotate(-90 14 ${M.t + ih / 2})">binding energy ε (eV)${this.log ? ", log |ε|" : ""}</text>`;

    const cw = iw / cols.length, seg = Math.min(74, cw * 0.34);
    cols.forEach((c, ci) => {
      const cx = M.l + (ci + 0.5) * cw;
      s += `<text x="${cx}" y="${M.t - 8}" class="ctitle" text-anchor="middle" fill="${c.color}">${c.name}</text>`;
      c.levels.forEach((lv, li) => {
        if (typeof lv.eV !== "number" || isNaN(lv.eV)) return;
        const y = yOf(lv.eV);
        s += `<line x1="${cx - seg}" y1="${y}" x2="${cx + seg}" y2="${y}" stroke="${c.color}" stroke-width="2.2"/>`;
        s += `<text x="${cx + seg + 5}" y="${y + 4}" class="tick" style="font-size:11px">${lv.label}&nbsp;${fmtNum(lv.eV, 4)}</text>`;
      });
    });
    if (sp.pairs && cols.length >= 2) {
      const [c0, c1] = cols;
      const x0 = M.l + 0.5 * cw + Math.min(74, cw * 0.34);
      const x1 = M.l + 1.5 * cw - Math.min(74, cw * 0.34);
      for (const [i0, i1] of sp.pairs) {
        if (!c0.levels[i0] || !c1.levels[i1]) continue;
        const v0 = c0.levels[i0].eV, v1 = c1.levels[i1].eV;
        if (v0 == null || v1 == null || isNaN(v0) || isNaN(v1)) continue;
        s += `<line x1="${x0}" y1="${yOf(v0)}" x2="${x1}" y2="${yOf(v1)}" stroke="#9aa8b4" stroke-dasharray="3 3"/>`;
      }
    }
    s += `</svg>`;
    this.el.innerHTML = s;
  }
}

class FChart {
  /**
   * spec = {
   *   title, xlab, ylab, xlog:false, ylog:false,
   *   series: [{name, pts:[[x,y],...], color, dash, width, hidden}],
   *   vlines: [{x, label}], hlines: [{y, label}],
   *   height: 340, xzero: true (include y axis at x=0 if linear)
   * }
   */
  constructor(el, spec) {
    this.el = el;
    this.spec = spec;
    this.hidden = new Set((spec.series || [])
      .map((s, i) => s.hidden ? i : -1).filter(i => i >= 0));
    this.render();
  }

  visible() {
    return (this.spec.series || []).filter((s, i) => !this.hidden.has(i));
  }

  bounds() {
    const sp = this.spec;
    let xlo = Infinity, xhi = -Infinity, ylo = Infinity, yhi = -Infinity;
    for (const s of this.visible()) {
      for (const [x, y] of s.pts) {
        if (y === null || y === undefined || isNaN(x) || isNaN(y)) continue;
        if (sp.xlog && x <= 0) continue;
        if (sp.ylog && y <= 0) continue;
        if (x < xlo) xlo = x; if (x > xhi) xhi = x;
        if (y < ylo) ylo = y; if (y > yhi) yhi = y;
      }
    }
    for (const v of sp.vlines || []) {
      if (!isNaN(v.x)) { xlo = Math.min(xlo, v.x); xhi = Math.max(xhi, v.x); }
    }
    if (!isFinite(xlo)) { xlo = 0; xhi = 1; ylo = -1; yhi = 1; }
    if (xlo === xhi) { xlo -= 1; xhi += 1; }
    if (sp.xlog) { if (xlo <= 0) xlo = 1e-4; }
    if (sp.ylog) { if (ylo <= 0) ylo = 1e-8; }
    else {
      const pad = (yhi - ylo) * 0.06 || 0.5;
      ylo -= pad; yhi += pad;
    }
    return { xlo, xhi, ylo, yhi };
  }

  render() {
    const sp = this.spec, W = 820, H = sp.height || 340;
    const M = { l: 66, r: 18, t: sp.title ? 34 : 14, b: 46 };
    const iw = W - M.l - M.r, ih = H - M.t - M.b;
    const b = this.bounds();
    const sx = sp.xlog
      ? (x => M.l + iw * (Math.log10(x) - Math.log10(b.xlo)) / (Math.log10(b.xhi) - Math.log10(b.xlo)))
      : (x => M.l + iw * (x - b.xlo) / (b.xhi - b.xlo));
    const sy = sp.ylog
      ? (y => M.t + ih - ih * (Math.log10(y) - Math.log10(b.ylo)) / (Math.log10(b.yhi) - Math.log10(b.ylo)))
      : (y => M.t + ih - ih * (y - b.ylo) / (b.yhi - b.ylo));
    const invx = sp.xlog
      ? (p => Math.pow(10, (p - M.l) / iw * (Math.log10(b.xhi) - Math.log10(b.xlo)) + Math.log10(b.xlo)))
      : (p => b.xlo + (p - M.l) / iw * (b.xhi - b.xlo));

    let s = `<svg viewBox="0 0 ${W} ${H}" class="chart" preserveAspectRatio="xMidYMid meet">`;
    s += `<defs><clipPath id="clip-${this.el.id}"><rect x="${M.l}" y="${M.t}" width="${iw}" height="${ih}"/></clipPath></defs>`;
    if (sp.title) s += `<text x="${W / 2}" y="18" class="ctitle">${sp.title}</text>`;

    // grid + ticks
    const xt = sp.xlog ? logTicks(b.xlo, b.xhi) : niceLinearTicks(b.xlo, b.xhi, 8);
    const yt = sp.ylog ? logTicks(b.ylo, b.yhi) : niceLinearTicks(b.ylo, b.yhi, 6);
    for (const t of xt) {
      const X = sx(t);
      if (X < M.l - 1 || X > W - M.r + 1) continue;
      s += `<line x1="${X}" y1="${M.t}" x2="${X}" y2="${M.t + ih}" class="grid"/>`;
      s += `<text x="${X}" y="${M.t + ih + 16}" class="tick" text-anchor="middle">${fmtNum(t)}</text>`;
    }
    for (const t of yt) {
      const Y = sy(t);
      if (Y < M.t - 1 || Y > M.t + ih + 1) continue;
      s += `<line x1="${M.l}" y1="${Y}" x2="${M.l + iw}" y2="${Y}" class="grid"/>`;
      s += `<text x="${M.l - 6}" y="${Y + 4}" class="tick" text-anchor="end">${fmtNum(t)}</text>`;
    }
    // zero axes
    if (!sp.xlog && b.ylo < 0 && b.yhi > 0)
      s += `<line x1="${M.l}" y1="${sy(0)}" x2="${M.l + iw}" y2="${sy(0)}" class="axis0"/>`;
    if (!sp.ylog && b.xlo < 0 && b.xhi > 0)
      s += `<line x1="${sx(0)}" y1="${M.t}" x2="${sx(0)}" y2="${M.t + ih}" class="axis0"/>`;
    s += `<rect x="${M.l}" y="${M.t}" width="${iw}" height="${ih}" class="frame"/>`;
    if (sp.xlab) s += `<text x="${M.l + iw / 2}" y="${H - 8}" class="alab" text-anchor="middle">${sp.xlab}</text>`;
    if (sp.ylab) s += `<text x="14" y="${M.t + ih / 2}" class="alab" text-anchor="middle" transform="rotate(-90 14 ${M.t + ih / 2})">${sp.ylab}</text>`;

    // reference lines
    for (const v of sp.vlines || []) {
      if (isNaN(v.x)) continue;
      const X = sx(v.x);
      if (X < M.l || X > M.l + iw) continue;
      s += `<line x1="${X}" y1="${M.t}" x2="${X}" y2="${M.t + ih}" class="refline" clip-path="url(#clip-${this.el.id})"/>`;
      if (v.label) s += `<text x="${X + 3}" y="${M.t + 12}" class="reflab">${v.label}</text>`;
    }
    for (const h of sp.hlines || []) {
      if (isNaN(h.y)) continue;
      const Y = sy(h.y);
      if (Y < M.t || Y > M.t + ih) continue;
      s += `<line x1="${M.l}" y1="${Y}" x2="${M.l + iw}" y2="${Y}" class="refline"/>`;
      if (h.label) s += `<text x="${M.l + iw - 4}" y="${Y - 4}" class="reflab" text-anchor="end">${h.label}</text>`;
    }

    // series
    const vis = this.visible();
    s += `<g clip-path="url(#clip-${this.el.id})">`;
    for (const srs of vis) {
      const pts = srs.pts;
      const stride = Math.max(1, Math.floor(pts.length / 3000));
      let d = "", pen = false;
      for (let i = 0; i < pts.length; i += stride) {
        const [x, y] = pts[i];
        if (y === null || y === undefined || isNaN(x) || isNaN(y) ||
            (sp.xlog && x <= 0) || (sp.ylog && y <= 0)) { pen = false; continue; }
        d += (pen ? "L" : "M") + sx(x).toFixed(1) + "," + sy(y).toFixed(1);
        pen = true;
      }
      s += `<path d="${d}" fill="none" stroke="${srs.color}" stroke-width="${srs.width || 1.7}" ${srs.dash ? 'stroke-dasharray="6 4"' : ""}/>`;
    }
    s += `</g>`;
    s += `<rect x="${M.l}" y="${M.t}" width="${iw}" height="${ih}" fill="transparent" id="ov-${this.el.id}"/>`;
    s += `</svg>`;

    // legend
    let leg = `<div class="legend">`;
    (sp.series || []).forEach((srs, i) => {
      const off = this.hidden.has(i);
      leg += `<span class="leg-item${off ? " off" : ""}" data-i="${i}">` +
             `<span class="leg-key" style="background:${srs.color};${srs.dash ? "opacity:.55" : ""}"></span>${srs.name}</span>`;
    });
    leg += `</div>`;
    this.el.innerHTML = s + leg;

    // interactions
    const self = this;
    this.el.querySelectorAll(".leg-item").forEach(elx => {
      elx.addEventListener("click", () => {
        const i = +elx.dataset.i;
        self.hidden.has(i) ? self.hidden.delete(i) : self.hidden.add(i);
        self.render();
      });
    });

    const svg = this.el.querySelector("svg");
    let tip = this.el.querySelector(".tip");
    if (!tip) {
      tip = document.createElement("div");
      tip.className = "tip";
      this.el.appendChild(tip);
    }
    svg.addEventListener("mousemove", ev => {
      const r = svg.getBoundingClientRect();
      const px = (ev.clientX - r.left) * (W / r.width);
      const x = invx(px);
      let best = null;
      for (const srs of self.visible()) {
        const pts = srs.pts;
        if (!pts.length) continue;
        // binary search on sorted x
        let lo = 0, hi = pts.length - 1;
        while (hi - lo > 1) {
          const mid = (lo + hi) >> 1;
          if (pts[mid][0] < x) lo = mid; else hi = mid;
        }
        for (const j of [lo, hi]) {
          const [xx, yy] = pts[j];
          if (yy === null || isNaN(xx) || isNaN(yy)) continue;
          const dx = Math.abs(sx(xx) - px);
          if (!best || dx < best.dx) best = { dx, srs, x: xx, y: yy };
        }
      }
      if (best && best.dx < 30) {
        tip.style.display = "block";
        tip.style.left = Math.min(r.width - 150, Math.max(0, ev.clientX - r.left + 12)) + "px";
        tip.style.top = Math.max(0, ev.clientY - r.top - 10) + "px";
        tip.innerHTML = `<b style="color:${best.srs.color}">${best.srs.name}</b><br>` +
          `x = ${fmtNum(best.x, 5)}<br>y = ${fmtNum(best.y, 5)}`;
      } else tip.style.display = "none";
    });
    svg.addEventListener("mouseleave", () => tip.style.display = "none");
  }
}
