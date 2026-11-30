/* app.js -- FHI98PP web interface logic */
"use strict";

const $ = sel => document.querySelector(sel);
const esc = s => String(s ?? "").replace(/[&<>"']/g,
  c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const HA2EV = 27.211386;
const fmt = (v, p = 4) => {
  const n = Number(v);
  return (v === null || v === undefined || isNaN(n)) ? "—" : parseFloat(n.toPrecision(p)) + "";
};

async function api(path, opts) {
  const r = await fetch(path, opts);
  const data = await r.json().catch(() => ({}));
  if (!r.ok) throw Object.assign(new Error(data.error || r.statusText), { data });
  return data;
}

function flash(msg) {
  $("#status").innerHTML = `<div class="errbox">${esc(msg)}</div>`;
}

/* ---------------- tabs ---------------- */
document.querySelectorAll("nav button").forEach(b =>
  b.addEventListener("click", () => {
    document.querySelectorAll("nav button").forEach(x => x.classList.toggle("active", x === b));
    document.querySelectorAll("section.tab").forEach(s =>
      s.classList.toggle("active", s.id === "tab-" + b.dataset.tab));
    if (b.dataset.tab === "runs") renderRuns();
  }));

/* ---------------- element database ---------------- */
let XCINFO = null;
async function initForm() {
  const els = await api("/api/elements");
  const sel = $("#f_preset");
  for (const e of els) {
    const o = document.createElement("option");
    o.value = e.path;
    o.textContent = `${String(e.z).padStart(2, "0")} ${e.symbol} — ${e.scheme}` +
      (e.tag !== e.scheme.slice(0, 1).toLowerCase() ? ` (${e.tag})` : "");
    sel.appendChild(o);
  }
  sel.addEventListener("change", async () => {
    if (!sel.value) return;
    const cfg = await api("/api/element?path=" + encodeURIComponent(sel.value));
    populate(cfg);
  });

  XCINFO = await api("/api/xc");
  const bs = $("#f_builtin");
  for (const b of XCINFO.builtin) {
    const o = document.createElement("option");
    o.value = b.id; o.textContent = `${b.id} — ${b.name} (${b.family})`;
    o.title = b.desc;
    bs.appendChild(o);
  }
  bs.addEventListener("change", () => { if (bs.value) $("#f_iexc").value = bs.value; });
  const chips = $("#xc_presets");
  for (const p of XCINFO.libxc_presets) {
    const b = document.createElement("button");
    b.type = "button"; b.textContent = p.label; b.title = p.token + " — " + p.desc;
    b.addEventListener("click", () => {
      $("#f_iexc").value = p.token; $("#f_builtin").value = "";
    });
    chips.appendChild(b);
  }
  $("#f_iexc").addEventListener("input", () => {
    const v = $("#f_iexc").value.trim();
    $("#f_builtin").value = /^\d+$/.test(v) && +v <= 11 ? v : "";
  });
  $("#xc_notes").innerHTML = XCINFO.notes.xc;
  $("#sic_notes").innerHTML = XCINFO.sic_help;
  $("#help_xc").innerHTML = XCINFO.notes.xc + builtinTableHtml();
  $("#help_sic").innerHTML = XCINFO.sic_help;
  $("#help_units").innerHTML = XCINFO.notes.units;

  /* LibXC functional browser (catalog from libxc.gitlab.io, LDA/GGA only,
     filtered to the locally installed LibXC) */
  try {
    const lx = await api("/api/libxc");
    const byName = new Map(lx.map(e => [e.name.toLowerCase(), e]));
    const kindName = k => k === "x" ? "exchange" : k === "c" ? "correlation" : "exchange-correlation";
    const fill = (id, arr) => {
      document.getElementById(id).innerHTML = arr.map(e =>
        `<option value="${esc(e.name)}" label="${e.id} · ${e.family} ${kindName(e.kind)} — ${esc(e.desc)}"></option>`).join("");
    };
    fill("dl_x", lx.filter(e => e.kind === "x"));
    fill("dl_c", lx.filter(e => e.kind === "c"));
    fill("dl_one", lx.filter(e => e.kind === "xc"));
    $("#libxc_count").textContent = `— ${lx.length} LDA/GGA functionals loaded from libxc.gitlab.io`;
    const pick = inp => {
      const e = byName.get(inp.value.trim().toLowerCase());
      inp.classList.toggle("badinput", !e);
      return e;
    };
    $("#btn_xcpair").addEventListener("click", () => {
      const x = pick($("#f_xc_x")), c = pick($("#f_xc_c"));
      if (!x || !c) { flash("Pick a valid exchange and correlation functional from the LibXC dropdowns (select the entry — the exact name is required)."); return; }
      $("#f_iexc").value = `${x.name}+${c.name}`;
      $("#f_builtin").value = "";
    });
    $("#btn_xcone").addEventListener("click", () => {
      const e = pick($("#f_xc_one"));
      if (!e) { flash("Pick a valid combined X+C functional from the LibXC dropdown."); return; }
      $("#f_iexc").value = e.name;
      $("#f_builtin").value = "";
    });
  } catch (err) {
    $("#libxc_count").textContent = "— catalog unavailable (run webapp/build_libxc_catalog.py)";
  }
  $("#gen_notes").innerHTML = `
    <p><b>Hamann</b> PPs build the pseudo-wavefunction regionwise (flat deep
    inside r<sub>c</sub>); they are robust but need larger matching radii.
    <b>Troullier–Martins</b> builds one smooth polynomial inside r<sub>c</sub>;
    softer and great for plane-wave codes. If you leave the channel table empty the
    code uses its own defaults (troubled by nothing — they reproduce the
    dft_code_book H/C reference files, see the technical documentation).</p>
    <p><b>rnlc &gt; 0</b> switches on nonlinear core–valence exchange with a model
    core. <b>Non-relativistic</b> sets fort.20 TNRL=.true. (pure Schrödinger AE
    atom); the default is scalar-relativistic Koelling–Harmon — this also decides
    whether pslp.x assumes relativistic AE reference when comparing
    derivatives.</p>`;
  $("#f_vshiftmode").addEventListener("change", () =>
    $("#f_vshift").disabled = $("#f_vshiftmode").value === "auto");
  document.querySelectorAll("input[name=sic_mode]").forEach(rb =>
    rb.addEventListener("change", () => {
      $("#f_sic").checked = true;  // picking a mode implies enabling SIC
      const sicps = rb.value === "sicps";
      $("#sicref_hint").style.display = rb.value === "sicref" ? "" : "none";
      $("#sicps_hint").style.display = sicps ? "" : "none";
      $("#vshift_grid").style.display = sicps ? "none" : "";   // V_shift fixed 0 in bare-PP mode
      $("#rcut_block").style.display = sicps ? "none" : "";    // no cutoff radii in bare-PP mode
    }));
  $("#f_sppdef").addEventListener("change", () => renderChannels());
  $("#f_lmax").addEventListener("change", () => renderChannels());
  states = [{ n: 1, l: 0, f: 2 }, { n: 2, l: 0, f: 2 }, { n: 2, l: 1, f: 2 }];
  channels = [];
  renderStates(); renderChannels();
}

function builtinTableHtml() {
  let h = `<table><tr><th>id</th><th>functional</th><th>family</th><th>note</th></tr>`;
  for (const b of XCINFO.builtin)
    h += `<tr><td>${b.id}</td><td>${esc(b.name)}</td><td>${b.family}</td><td>${esc(b.desc)}</td></tr>`;
  return h + "</table>";
}

/* ---------------- states & channels tables ---------------- */
let states = [], channels = [];

function renderStates() {
  const nc = +$("#f_nc").value || 0, nv = +$("#f_nv").value || 0;
  const t = $("#states");
  let h = `<tr><th></th><th>n</th><th>l</th><th>occupation</th><th></th></tr>`;
  states.forEach((s, i) => {
    const kind = i < nc ? "core" : (i < nc + nv ? "valence" : "—");
    h += `<tr><td><span class="badge ${kind === "core" ? "warn" : kind === "valence" ? "ok" : "info"}">${kind}</span></td>
      <td><input type="number" min="1" value="${s.n}" data-k="n" data-i="${i}"></td>
      <td><select data-k="l" data-i="${i}">${[0, 1, 2, 3, 4].map(l =>
        `<option ${s.l === l ? "selected" : ""}>${l}</option>`).join("")}</select></td>
      <td><input type="number" step="0.5" min="0" value="${s.f}" data-k="f" data-i="${i}"></td>
      <td><button type="button" class="ghost" data-del="${i}" style="padding:2px 8px">×</button></td></tr>`;
  });
  t.innerHTML = h;
  t.querySelectorAll("[data-k]").forEach(inp => inp.addEventListener("change", e => {
    states[+e.target.dataset.i][e.target.dataset.k] = +e.target.value;
  }));
  t.querySelectorAll("[data-del]").forEach(btn => btn.addEventListener("click", e => {
    states.splice(+e.target.dataset.del, 1); renderStates();
  }));
}
$("#btn_addstate").addEventListener("click", () => {
  states.push({ n: states.length ? states[states.length - 1].n : 1, l: 0, f: 2 });
  renderStates();
});
$("#f_nc").addEventListener("change", renderStates);
$("#f_nv").addEventListener("change", renderStates);

function renderChannels() {
  const t = $("#channels");
  let h = `<tr><th>l</th><th>r<sub>c</sub> (Bohr)</th><th>ε<sub>t</sub> (Ha)</th><th>scheme</th><th></th></tr>`;
  channels.forEach((c, i) => {
    h += `<tr><td><select data-k="l" data-i="${i}">${[0, 1, 2, 3, 4].map(l =>
      `<option ${c.l === l ? "selected" : ""}>${l}</option>`).join("")}</select></td>
      <td><input type="number" step="0.05" min="0" value="${c.rct}" data-k="rct" data-i="${i}"></td>
      <td><input type="number" step="0.1" value="${c.et}" data-k="et" data-i="${i}"></td>
      <td><select data-k="type" data-i="${i}"><option ${c.type === "h" ? "selected" : ""}>h</option><option ${c.type === "t" ? "selected" : ""}>t</option></select></td>
      <td><button type="button" class="ghost" data-del="${i}" style="padding:2px 8px">×</button></td></tr>`;
  });
  if (!channels.length)
    h += `<tr><td colspan="5" class="muted" style="text-align:left">no overrides — code defaults used</td></tr>`;
  t.innerHTML = h;
  t.querySelectorAll("[data-k]").forEach(inp => inp.addEventListener("change", e => {
    const v = e.target.tagName === "SELECT" ? e.target.value : +e.target.value;
    channels[+e.target.dataset.i][e.target.dataset.k] = v;
  }));
  t.querySelectorAll("[data-del]").forEach(btn => btn.addEventListener("click", e => {
    channels.splice(+e.target.dataset.del, 1); renderChannels();
  }));
}
$("#btn_addchan").addEventListener("click", () => {
  channels.push({ l: 0, rct: 1.5, et: 0.0, type: $("#f_sppdef").value });
  renderChannels();
});

/* ---------------- form <-> cfg ---------------- */
let nameDirty = false;
document.getElementById("f_name").addEventListener("input", () => nameDirty = true);

function populate(cfg) {
  if (!nameDirty) $("#f_name").value = cfg.name || "ps";
  $("#f_symbol").value = cfg.symbol || "";
  $("#f_z").value = cfg.z;
  $("#f_nc").value = cfg.nc;
  $("#f_nv").value = cfg.nv;
  $("#f_iexc").value = cfg.iexc;
  $("#f_builtin").value = /^\d+$/.test(String(cfg.iexc)) && +cfg.iexc <= 11 ? cfg.iexc : "";
  $("#f_rnlc").value = cfg.rnlc || 0;
  $("#f_lmax").value = cfg.lmax ?? 2;
  $("#f_sppdef").value = cfg.s_pp_def || "h";
  states = (cfg.states || []).map(s => ({ n: s.n, l: s.l, f: s.f }));
  channels = (cfg.channels || []).map(c => ({ l: c.l, rct: c.rct, et: c.et ?? 0, type: c.type }));
  $("#f_chk").checked = true;
  $("#f_lloc").value = cfg.lmax ?? 2;
  $("#f_lend").value = cfg.lmax ?? 2;
  renderStates(); renderChannels();
}

function collect() {
  const sicOn = $("#f_sic").checked;
  const rcuts = [0, 1, 2, 3].map(i => $("#f_rcut" + i).value).filter(v => v !== "");
  return {
    name: $("#f_name").value || "ps",
    symbol: $("#f_symbol").value,
    z: +$("#f_z").value,
    nc: +$("#f_nc").value,
    nv: +$("#f_nv").value,
    iexc: $("#f_iexc").value.trim(),
    rnlc: +$("#f_rnlc").value || 0,
    lmax: +$("#f_lmax").value,
    s_pp_def: $("#f_sppdef").value,
    states: states.map(s => ({ n: +s.n, l: +s.l, f: +s.f })),
    channels: channels.map(c => ({ l: +c.l, rct: +c.rct, et: +c.et, type: c.type })),
    all_electron_only: !$("#f_gen").checked,
    tnrl: $("#f_tnrl").checked,
    sic: sicOn ? {
      enabled: true,
      mode: (document.querySelector("input[name=sic_mode]:checked") || { value: "additive" }).value,
      vshift: $("#f_vshiftmode").value === "auto" ? "auto" : String($("#f_vshift").value),
      rcuts,
      psavg: !!$("#f_sicpsavg") && $("#f_sicpsavg").checked,
    } : { enabled: false },
    pslp: {
      enabled: $("#f_chk").checked,
      lloc: +$("#f_lloc").value, lbeg: +$("#f_lbeg").value, lend: +$("#f_lend").value,
      rld: +$("#f_rld").value || 0,
      tlgd: $("#f_tlgd").checked, tkb: $("#f_tkb").checked, tiwf: $("#f_tiwf").checked,
      tnrl: $("#f_tnrl").checked, tsic: $("#f_tsic").checked,
    },
    mcscf: { enabled: $("#f_mcscf").checked },
  };
}

/* ---------------- preview / run ---------------- */
$("#btn_preview").addEventListener("click", async () => {
  const pv = $("#preview");
  try {
    const p = await api("/api/preview", {
      method: "POST", headers: { "Content-Type": "application/json" },
      body: JSON.stringify(collect()) });
    let txt = "# fort.22 (.ini file)\n" + p.ini + "\n# fort.20\n" + p.fort20;
    if (p.fort21) txt += "\n# fort.21 (pslp.x control)\n" + p.fort21;
    pv.textContent = txt; pv.style.display = "block";
  } catch (e) {
    pv.textContent = "Input errors:\n" + ((e.data && e.data.errors) || [e.message]).join("\n");
    pv.style.display = "block";
  }
});

$("#btn_run").addEventListener("click", async () => {
  const btn = $("#btn_run"), st = $("#status");
  btn.disabled = true;
  st.innerHTML = `<span class="spin" style="border-color:#0b6e99;border-top-color:transparent"></span>
    running fhipp.x${$("#f_chk").checked ? " + pslp.x" : ""} … (SIC runs can take a minute)`;
  $("#preview").style.display = "none";
  try {
    const res = await api("/api/run", {
      method: "POST", headers: { "Content-Type": "application/json" },
      body: JSON.stringify(collect()) });
    st.innerHTML = res.status === "ok"
      ? `<span class="badge ok">run complete</span> <span class="muted">${esc(res.run_id)} · ${res.elapsed_s}s</span>`
      : `<span class="badge bad">run failed</span> <span class="muted">${esc(res.run_id)}</span>`;
    renderResults(res);
  } catch (e) {
    const errs = e.data && e.data.errors;
    if (errs) {
      st.innerHTML = `<div class="errbox">${errs.map(esc).join("<br>")}</div>`;
    } else {
      st.innerHTML = `<div class="errbox">Run failed: ${esc(e.message)}</div>`;
      if (e.data && e.data.results) renderResults(e.data.results);
      else if (e.data) renderResults(e.data);
    }
  } finally { btn.disabled = false; }
});

/* ---------------- results rendering ---------------- */
let RES = null;
function renderResults(res) {
  RES = res;
  const host = $("#results");
  const tabs = [["summary", "Summary"], ["pot", "Potentials"], ["wf", "Wavefunctions"],
                ["dens", "Densities"]];
  if (res.pslp) tabs.push(["check", "Transferability check"]);
  const pslpSic = res.pslp && res.pslp.log &&
    (res.pslp.log.info.modes || []).some(m => m.startsWith("self-interaction"));
  if ((res.fhipp && (res.fhipp.log.sic || res.fhipp.log.sicref || res.fhipp.log.sicps)) ||
      (res.pslp && res.pslp.log && res.pslp.log.sic) || pslpSic)
    tabs.push(["sic", "SIC"]);
  tabs.push(["logs", "Logs & files"]);

  host.innerHTML = `
    <div class="rt">${tabs.map(([id, nm], i) =>
      `<button data-rt="${id}" class="${i === 0 ? "active" : ""}">${nm}</button>`).join("")}</div>` +
    tabs.map(([id]) => `<div class="rpanel" id="rp-${id}" style="display:${id === "summary" ? "block" : "none"}"></div>`).join("");
  host.querySelectorAll(".rt button").forEach(b => b.addEventListener("click", () => {
    host.querySelectorAll(".rt button").forEach(x => x.classList.toggle("active", x === b));
    host.querySelectorAll(".rpanel").forEach(p => p.style.display =
      p.id === "rp-" + b.dataset.rt ? "block" : "none");
  }));

  drawSummary($("#rp-summary"), res);
  drawPotentials($("#rp-pot"), res);
  drawWavefunctions($("#rp-wf"), res);
  drawDensities($("#rp-dens"), res);
  if (res.pslp) drawCheck($("#rp-check"), res);
  const sicPanel = $("#rp-sic");
  if (sicPanel) drawSic(sicPanel, res);
  drawLogs($("#rp-logs"), res);
}

function cards(el, items) {
  el.innerHTML = `<div class="cards">` + items.map(([k, v, s]) =>
    `<div class="card"><div class="k">${k}</div><div class="v">${v}${s ? ` <small>${s}</small>` : ""}</div></div>`).join("") + `</div>`;
}

function tableOf(rows, cols, headers) {
  if (!rows || !rows.length) return "";
  let h = `<table class="mini"><tr>` + headers.map(x => `<th>${x}</th>`).join("") + `</tr>`;
  for (const r of rows)
    h += `<tr>` + cols.map(c => `<td>${c(r)}</td>`).join("") + `</tr>`;
  return h + `</table>`;
}

function energyTable(energies, labels) {
  const rows = labels.filter(l => energies[l] !== undefined)
    .map(l => [l, energies[l]]);
  return `<table class="mini"><tr><th>quantity</th><th>Hartree</th><th>eV</th></tr>` +
    rows.map(([l, v]) => `<tr><td>${esc(l)}</td><td>${fmt(v, 6)}</td><td>${fmt(v * HA2EV, 6)}</td></tr>`).join("") +
    `</table>`;
}

function drawSummary(el, res) {
  const fl = res.fhipp && res.fhipp.log, info = (fl && fl.info) || {};
  const cfg = res.config || {};
  const errs = res.errors || (res.status === "error" ? [res.error] : []);
  let html = "";
  if (errs.length) html += `<div class="errbox">${errs.map(esc).join("<br>")}</div>`;
  const sic = fl && fl.sic;
  cards(el, [
    ["element", `${esc(info.symbol || cfg.symbol || "")}`, `Z = ${fmt(info.z || cfg.z)}`],
    ["xc functional", esc(info.xc_model || cfg.iexc || ""), ""],
    ["scheme", fl ? esc(fl.pp_mode || "") : "—", esc((info.modes || []).join(", "))],
    ["valence e⁻", fmt(info.valence_electrons || "—"), ""],
    ["AE total energy", fl && fl.energies["total energy"] !== undefined ? fmt(fl.energies["total energy"], 6) : "—", "Ha"],
  ]);
  if (fl) {
    let t = `<div class="grid2"><div><h4 style="margin:6px 0">All-electron states</h4>
      <table class="mini"><tr><th>#</th><th>n</th><th>l</th><th>occ</th><th>ε (eV)</th></tr>`;
    for (const s of fl.states)
      t += `<tr><td>${s.idx}</td><td>${s.n}</td><td>${s.l}</td><td>${fmt(s.occ)}</td><td>${fmt(s.eV, 6)}</td></tr>`;
    t += `</table></div><div><h4 style="margin:6px 0">AE total energy (Hartree a.u.)</h4>` +
      energyTable(fl.energies, ["total energy", "kinetic energy", "orbital energy",
        "coulomb energy", "hartree energy", "exchange-correlation energy",
        "xc potential energy", "integrated density"]) + `</div></div>`;
    html += t;
    if (fl.channels && fl.channels.length) {
      let c = `<h4 style="margin:10px 0 6px">Generated channels (norm/slope tests should be 1.000)</h4>
        <table class="mini"><tr><th>l</th><th>type</th><th>r<sub>core</sub></th><th>r<sub>match</sub></th>
        <th>ε<sub>AE</sub> (eV)</th><th>ε<sub>ps</sub> (eV)</th><th>norm test</th><th>slope test</th></tr>`;
      for (const s of fl.channels) {
        const okn = Math.abs(s.norm_test - 1) < 2e-5, oks = Math.abs(s.slope_test - 1) < 2e-5;
        c += `<tr><td>${s.l}</td><td>${s.type}</td><td>${fmt(s.rcore, 5)}</td><td>${fmt(s.rmatch, 5)}</td>
          <td>${fmt(s.e_ae_eV, 6)}</td><td>${fmt(s.e_ps_eV, 6)}</td>
          <td><span class="badge ${okn ? "ok" : "warn"}">${fmt(s.norm_test, 7)}</span></td>
          <td><span class="badge ${oks ? "ok" : "warn"}">${fmt(s.slope_test, 7)}</span></td></tr>`;
      }
      html += c + `</table>`;
    }
    html += `<h4 style="margin:10px 0 6px">Pseudoatom (ionic PP + valence density)</h4>` +
      energyTable(fl.energies, ["total energy", "kinetic energy", "potential energy",
        "hartree energy", "xc energy", "integrated valence density"]);
    if (res.pslp && res.pslp.log) {
      const pl = res.pslp.log;
      let p = `<h4 style="margin:10px 0 6px">pslp.x pseudoatom eigenvalues</h4>
        <table class="mini"><tr><th>#</th><th>n</th><th>l</th><th>occ</th><th>ε (eV)</th></tr>`;
      for (const s of pl.states)
        p += `<tr><td>${s.idx}</td><td>${s.n}</td><td>${s.l}</td><td>${fmt(s.occ)}</td><td>${fmt(s.eV, 6)}</td></tr>`;
      p += `</table>`;
      html += p;
      if (pl.kb_analysis && pl.kb_analysis.length) {
        html += `<h4 style="margin:10px 0 6px">Kleinman–Bylander ghost-state analysis</h4><div class="chips" style="gap:8px">`;
        for (const k of pl.kb_analysis)
          html += `<span class="badge ${(k.ghost || "").startsWith("no ghost") ? "ok" : "bad"}">l=${k.l} (${k.waves}): ${esc(k.ghost || "no verdict")}</span>`;
        html += `</div>`;
      }
    }
    html += `<h4 style="margin:12px 0 4px">Energy levels — all-electron atom vs pseudoatom</h4>
      <p class="muted" style="margin:0 0 6px">Norm conservation requires the (pseudo)atom valence
      eigenvalues (dotted connectors) to reproduce the all-electron valence eigenvalues. The
      pseudoatom has no core states — they are folded into the pseudopotential.
      On the log |ε| scale the binding energies of core and valence states fit in one plot.</p>
      <div class="rowline" style="margin-bottom:6px">
        <label style="margin:0"><input type="checkbox" id="lv_val"> valence states only</label>
        <label style="margin:0"><input type="checkbox" id="lv_log" checked> log |ε| scale</label>
      </div>
      <div class="chartwrap" id="ch_levels"></div>`;
  }
  if (res.mcscf && res.mcscf.status === "ok" && res.mcscf.states.length) {
    const mc = res.mcscf;
    const e4 = v => v == null ? "—" : v.toFixed(6);
    html += `<h4 style="margin:12px 0 4px">MCSCF all-electron verification (non-relativistic)</h4>
      <p class="muted" style="margin:0 0 6px">Independent correlated-wavefunction benchmark
      (Hartree–Fock + orbital-optimized CI, <code>mcscf.x</code>). Kohn–Sham eigenvalues are
      Lagrange multipliers, not removal energies — compare them with the Extended-Koopmans (EKT)
      and &Delta;MCSCF columns below. fhipp.x is scalar-relativistic, mcscf.x is not, so
      levels differ slightly even for HF-vs-DFT.</p>`;
    html += `<table class="mini"><tr><th>target LS term</th><th>determinants</th>
      <th>macro iterations</th><th>E<sub>ROHF</sub> (Ha)</th><th>E<sub>MCSCF</sub> (Ha)</th>
      <th>E<sub>corr</sub> (Ha)</th></tr>
      <tr><td>${esc(mc.term || "—")}</td><td>${mc.ndet ?? "—"}</td><td>${mc.iterations ?? "—"}</td>
      <td>${e4(mc.e_hf_Ha)}</td><td>${e4(mc.e_mcscf_Ha)}</td><td>${e4(mc.e_corr_Ha)}</td></tr></table>`;
    html += `<table class="mini" style="margin-top:6px"><tr><th>state</th><th>occ</th>
      <th>nat. occ</th><th>ε<sub>HF</sub> (eV)</th><th>ε<sub>EKT</sub> (eV)</th>
      <th>Δ<sub>MCSCF</sub> (eV)</th></tr>`;
    for (const s of mc.states)
      html += `<tr><td>${esc(s.state)}</td><td>${fmt(s.occ, 3)}</td><td>${fmt(s.nat_occ, 5)}</td>
        <td>${fmt(s.e_hf_eV, 6)}</td><td>${fmt(s.e_ekt_eV, 6)}</td>
        <td>${s.e_delta_eV == null ? "—" : fmt(s.e_delta_eV, 6)}</td></tr>`;
    html += `</table>`;
    html += `<h4 style="margin:10px 0 4px">Valence levels — DFT vs MCSCF comparison</h4>
      <div class="chartwrap" id="ch_mcscf"></div>`;
  } else if (res.mcscf && res.mcscf.status === "error") {
    html += `<h4 style="margin:12px 0 4px">MCSCF verification</h4>
      <div class="errbox">mcscf.x: ${esc(res.mcscf.error || "failed")}</div>`;
  }
  if (res.cpi_error) html += `<div class="errbox">.cpi assembly: ${esc(res.cpi_error)}</div>`;
  el.insertAdjacentHTML("beforeend", html);
  if (fl) wireLevels(el, res, fl);
  drawMcscfLevels(el, res);
}

function drawMcscfLevels(el, res) {
  const mc = res.mcscf;
  const box = el.querySelector("#ch_mcscf");
  if (!mc || mc.status !== "ok" || !box) return;
  const fl = res.fhipp && res.fhipp.log;
  const nv = +((res.config || {}).nv || 0);
  const lbl = s => `${s.n}${"spdf"[s.l]}`;
  const aeVal = (fl && fl.states && nv) ? fl.states.slice(Math.max(0, fl.states.length - nv)) : [];
  const val = mc.states.filter(s => s.e_delta_eV != null);
  const cols = [];
  if (aeVal.length)
    cols.push({ name: "DFT (AE)", color: "#546e7a", levels: aeVal.map(s => ({ label: lbl(s), eV: s.eV })) });
  cols.push({ name: "HF ε", color: "#7b5ea7", levels: val.map(s => ({ label: s.state, eV: s.e_hf_eV })) });
  cols.push({ name: "EKT ε", color: "#0b6e99", levels: val.map(s => ({ label: s.state, eV: s.e_ekt_eV })) });
  cols.push({ name: "ΔMCSCF", color: "#d1611d", levels: val.map(s => ({ label: s.state, eV: s.e_delta_eV })) });
  let pairs = null;
  if (aeVal.length) {
    pairs = [];
    aeVal.forEach((s, i) => {
      const j = val.findIndex(v => v.state === lbl(s));
      if (j >= 0) pairs.push([i, j]);
    });
    if (!pairs.length) pairs = null;
  }
  new FLevels(box, {
    title: "Valence ionization levels: DFT eigenvalues vs HF, EKT, and ΔMCSCF removal energies — eV",
    log: false, columns: cols, pairs });
}

function wireLevels(el, res, fl) {
  const lv = el.querySelector("#lv_val"), lg = el.querySelector("#lv_log");
  if (!lv || !lg) return;
  const nv = +((res.config || {}).nv || 0);
  const lbl = s => `${s.n}${"spdf"[s.l]}`;
  const aeAll = (fl.states || []).map(s => ({ label: lbl(s), eV: s.eV }));
  let pa = [];
  if (res.pslp && res.pslp.log && res.pslp.log.states && res.pslp.log.states.length)
    pa = res.pslp.log.states.map(s => ({ label: lbl(s), eV: s.eV }));
  else if (fl.channels && fl.channels.length)
    pa = fl.channels.map(c => ({ label: `l=${c.l}`, eV: c.e_ps_eV }));
  const draw = () => {
    const nV = pa.length || nv;
    const aeShow = lv.checked && nV ? aeAll.slice(Math.max(0, aeAll.length - nV)) : aeAll;
    let pairs = null;
    if (pa.length && aeShow.length >= pa.length) {
      const off = aeShow.length - pa.length;
      pairs = pa.map((_, i) => [off + i, i]);
    }
    new FLevels(el.querySelector("#ch_levels"), {
      log: lg.checked,
      columns: [
        { name: "all-electron atom", color: "#546e7a", levels: aeShow },
        ...(pa.length ? [{ name: "pseudoatom", color: "#0b6e99", levels: pa }] : []),
      ],
      pairs,
    });
  };
  lv.addEventListener("change", draw);
  lg.addEventListener("change", draw);
  draw();
}

function chartBox(el, id, spec) {
  el.insertAdjacentHTML("beforeend", `<div class="chartbox"><div class="chartwrap" id="${id}"></div></div>`);
  new FChart(document.getElementById(id), spec);
}

const SERIES_COLORS = ["#0b6e99", "#d1611d", "#2c8a3c", "#c0392b", "#7d3c98"];

function drawPotentials(el, res) {
  const pl = res.plots || {};
  const chans = (res.fhipp && res.fhipp.log.channels) || [];
  if (pl.ionic_pp) {
    const series = pl.ionic_pp.map((ch, i) => ({
      name: `l=${ch.l} (r_c=${fmt(ch.rc)})`, color: SERIES_COLORS[i % 5],
      pts: ch.r.map((r, j) => [r, ch.v[j]]),
    }));
    const vlines = [];
    pl.ionic_pp.forEach((ch, i) => {
      const m = chans.find(c => c.l === ch.l);
      if (ch.rc > 0) vlines.push({ x: ch.rc, label: `r_c(${ch.l})` });
      if (m && m.rmatch > 0) vlines.push({ x: m.rmatch, label: `r_match(${ch.l})` });
    });
    chartBox(el, "ch_ionic", {
      title: "Ionic pseudopotentials V_ion,l(r) — Hartree (dashed: r_c and r_match)",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true, ylog: false, series, vlines });
    el.insertAdjacentHTML("beforeend", `<p class="muted">Note the flat (finite) core region inside
      r<sub>c</sub> — a defining property of norm-conserving pseudopotentials. The curves approach
      the Coulomb tail &minus;Z<sub>val</sub>/r at large r.</p>`);
  }
  if (pl.screened_pp) {
    const ss = pl.screened_pp.map((ch, i) => ({
      name: `l=${ch.l}`, color: SERIES_COLORS[i % 5],
      pts: ch.x.map((x, j) => [x, ch.y[j]]) }));
    chartBox(el, "ch_screened", {
      title: "Screened pseudopotentials V_scr,l(r) — Hartree",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true, ylog: false, series: ss });
  }
  if (pl.unscreening) {
    const u = pl.unscreening;
    chartBox(el, "ch_unscr", {
      title: "Unscreening potentials applied to the AE potential (fort.28)",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true,
      series: [
        { name: "−V_es(r) (core electrostatic)", color: "#0b6e99", pts: u.r.map((r, i) => [r, -u.ves[i]]) },
        { name: "V_xc(r) (core xc)", color: "#d1611d", pts: u.r.map((r, i) => [r, u.vxc[i]]) },
        { name: "core density dc(r)", color: "#2c8a3c", pts: u.r.map((r, i) => [r, u.dc[i]]), hidden: true },
        { name: "sgrad", color: "#7d3c98", pts: u.r.map((r, i) => [r, u.sgrad[i]]), hidden: true },
      ] });
    el.insertAdjacentHTML("beforeend", `<p class="muted">The ionic PP is obtained from the
      all-electron effective potential by adding these core contributions and then
      unscreening the valence Hartree + xc potential (see psgen "unscreen" plot).</p>`);
  }
  if (!pl.ionic_pp) el.innerHTML = `<p class="muted">No potential data (all-electron-only run or failed run).</p>`;
}

function drawWavefunctions(el, res) {
  const pl = res.plots || {};
  if (pl.ae_wavefunctions) {
    const aws = pl.ae_wavefunctions.map((b, i) => ({
      name: b.label, color: SERIES_COLORS[i % 5], pts: b.x.map((x, j) => [x, b.y[j]]) }));
    chartBox(el, "ch_aewf", {
      title: "All-electron radial wavefunctions u_nl(r) (fort.38)",
      xlab: "r (Bohr)", ylab: "u(r)", xlog: true, series: aws });
  }
  if (pl.ps_ae_wavefunctions) {
    const blocks = pl.ps_ae_wavefunctions;
    const series = []; const vlines = [];
    let colorIdx = -1;
    for (const b of blocks) {
      if (b.is_ps) colorIdx++;
      const rc = b.is_ps ? parseFloat(b.extra) : null;
      series.push({
        name: `${b.label} ${b.is_ps ? "pseudo" : "all-electron"}`,
        color: SERIES_COLORS[colorIdx % 5], dash: !b.is_ps,
        pts: b.x.map((x, j) => [x, b.y[j]]) });
      if (rc > 0) vlines.push({ x: rc, label: `r_c(${b.label})` });
    }
    chartBox(el, "ch_psae", {
      title: "Pseudo vs all-electron wavefunctions (fort.39) — solid = pseudo, dashed = AE",
      xlab: "r (Bohr)", ylab: "u(r)", xlog: true, series,
      vlines: [...new Map(vlines.map(v => [v.label, v])).values()] });
    el.insertAdjacentHTML("beforeend", `<p class="muted">Norm conservation: inside r_c the
      pseudo-wavefunction is smooth and nodeless while matching u_AE (and its derivative)
      beyond r_match.</p>`);
  }
  if (!pl.ae_wavefunctions && !pl.ps_ae_wavefunctions)
    el.innerHTML = `<p class="muted">No wavefunction data for this run.</p>`;
}

function drawDensities(el, res) {
  const d = (res.plots || {}).densities;
  if (!d) { el.innerHTML = `<p class="muted">No density data.</p>`; return; }
  const series = [];
  if (d.pseudo_valence) series.push({ name: "pseudo-valence", color: "#0b6e99", pts: d.pseudo_valence.x.map((x, i) => [x, d.pseudo_valence.y[i]]) });
  if (d.true_core) series.push({ name: "true core", color: "#d1611d", pts: d.true_core.x.map((x, i) => [x, d.true_core.y[i]]) });
  if (d.model_core) series.push({ name: "NLCC model core", color: "#2c8a3c", pts: d.model_core.x.map((x, i) => [x, d.model_core.y[i]]) });
  chartBox(el, "ch_dens", {
    title: "Radial densities 4πr²n(r)", xlab: "r (Bohr)", ylab: "4πr²n(r)",
    xlog: true, ylog: true, series });
  el.insertAdjacentHTML("beforeend", `<p class="muted">The model-core density (if any)
    replaces the true core inside r_rnlc for the nonlinear core–valence xc treatment.</p>`);
}

function drawCheck(el, res) {
  const pl = res.pslp.log, info = pl.info || {};
  let html = "";
  if (res.pslp.rc !== 0 || res.pslp.error)
    html += `<div class="errbox">pslp.x failed${res.pslp.error ? ": " + esc(String(res.pslp.error).slice(0, 400)) : ""} — see logs</div>`;
  const sicCards = [];
  if ((info.modes || []).some(m => m.startsWith("self-interaction")))
    sicCards.push(["mode", "SIC pseudoatom", "TSIC=.t."]);
  if (pl.energies["sic energy correction"] !== undefined)
    sicCards.push(["SIC energy correction", fmt(pl.energies["sic energy correction"], 5), "Ha"]);
  cards(el, [
    ["pseudoatom E_tot", pl.energies["total energy"] !== undefined ? fmt(pl.energies["total energy"], 6) : "—", "Ha"],
    ["diagnostic radius", fmt(pl.lder_radius, 5), "Bohr"],
    ["xc model", esc(info.xc_model || "—"), ""],
    ...sicCards,
  ]);
  if (pl.kb_spectrum && pl.kb_spectrum.length) {
    html += `<h4 style="margin:8px 0">KB bound-state spectrum (eV) — semilocal vs nonlocal (KB)</h4>
      <table class="mini"><tr><th>kind</th><th>l</th><th>e0</th><th>e1</th><th>e2</th></tr>`;
    for (const k of pl.kb_spectrum)
      html += `<tr><td>${k.kind}</td><td>${k.l}</td><td>${fmt(k.e0, 5)}</td><td>${fmt(k.e1, 5)}</td><td>${fmt(k.e2, 5)}</td></tr>`;
    html += `</table>`;
  }
  if (pl.kb_analysis && pl.kb_analysis.length) {
    html += `<div class="gridcharts" style="margin-top:10px">`;
    for (const k of pl.kb_analysis) {
      const ok = (k.ghost || "").startsWith("no ghost");
      html += `<div class="panel" style="margin:0"><h3 style="color:${ok ? "var(--ok)" : "var(--bad)"}">l=${k.l} (${k.waves}) — ${esc(k.ghost || "no verdict")}</h3>
        <table class="mini"><tr><th>kb cosine</th><td>${fmt(k.cosine, 4)}</td></tr>
        <tr><th>E_KB (eV)</th><td>${fmt(k.ekb_eV, 6)}</td></tr>
        <tr><th>E_loc0 (eV)</th><td>${fmt(k.eloc0_eV, 6)}</td></tr>
        <tr><th>E_loc1 (eV)</th><td>${fmt(k.eloc1_eV, 6)}</td></tr>
        <tr><th>E_ref (eV)</th><td>${fmt(k.eref_eV, 6)}</td></tr></table>
        ${k.notes && k.notes.length ? `<p class="muted">${esc(k.notes.join(" "))}</p>` : ""}</div>`;
    }
    html += `</div>`;
  }
  el.insertAdjacentHTML("beforeend", html);
  if (res.plots && res.plots.lder) {
    for (const e of res.plots.lder) {
      const series = [];
      if (e.ae) series.push({ name: "all-electron", color: "#546e7a", pts: e.ae.x.map((x, i) => [x, e.ae.y[i]]) });
      if (e.sl) series.push({ name: "semilocal", color: "#0b6e99", pts: e.sl.x.map((x, i) => [x, e.sl.y[i]]) });
      if (e.kb) series.push({ name: "Kleinman–Bylander", color: "#d1611d", dash: true, pts: e.kb.x.map((x, i) => [x, e.kb.y[i]]) });
      const vl = e.eref_eV ? [{ x: e.eref_eV, label: "ε_ref" }] : [];
      chartBox(el, "ch_lder" + e.l, {
        title: `Logarithmic derivatives, l=${e.l} (r_d = ${fmt(res.pslp.log.lder_radius, 4)} Bohr)`,
        xlab: "scattering energy (eV)", ylab: "D(E)", series, vlines: vl, height: 300 });
    }
  }
  if (pl.kinkon && pl.kinkon.length) {
    const byL = {};
    for (const k of pl.kinkon) (byL[k.l] = byL[k.l] || []).push(k);
    el.insertAdjacentHTML("beforeend", `<h4 style="margin:12px 0 6px">Plane-wave kinetic-energy convergence (momentum space)</h4>`);
    for (const l of Object.keys(byL).map(Number).sort()) {
      const rows = byL[l];
      const ck = rows.filter(r => !r.final), cx = rows.find(r => r.final);
      let t = `<table class="mini"><tr><th>bracket (eV)</th><th>cutoff (Ry)</th><th>norm</th><th>kinetic (Ha)</th><th>kinetic (eV)</th></tr>`;
      for (const r of ck)
        t += `<tr><td>${fmt(r.bracket, 2)}</td><td>${r.cutoff_Ry}</td><td>${fmt(r.norm, 6)}</td><td>${fmt(r.kinet_Ha, 6)}</td><td>${fmt(r.kinet_Ha * HA2EV, 6)}</td></tr>`;
      if (cx)
        t += `<tr><td><b>exact</b></td><td>—</td><td>${fmt(cx.norm, 6)}</td><td>${fmt(cx.kinet_Ha, 6)}</td><td>${fmt(cx.kinet_Ha * HA2EV, 6)}</td></tr>`;
      t += `</table>`;
      el.insertAdjacentHTML("beforeend", `<h5 style="margin:8px 0 4px">l = ${l}</h5>${t}`);
      chartBox(el, "ch_kk" + l, {
        title: `Kinetic energy of occupied l=${l} pseudo-wavefunction vs E_cut`,
        xlab: "plane-wave cutoff (Ry)", ylab: "kinetic energy (eV)",
        series: [{ name: "kinet(E_cut)", color: "#0b6e99", pts: ck.map(r => [r.cutoff_Ry, r.kinet_Ha * HA2EV]) }],
        height: 260 });
    }
  }
}

function drawSic(el, res) {
  const sp = res.fhipp && res.fhipp.log && res.fhipp.log.sicps;
  if (sp) { drawSicPs(el, res, sp); return; }
  const sr = res.fhipp && res.fhipp.log && res.fhipp.log.sicref;
  if (sr) { drawSicRef(el, res, sr); return; }
  const sic = (res.fhipp && res.fhipp.log.sic) || (res.pslp && res.pslp.log && res.pslp.log.sic);
  if (!sic) {
    const pl = res.pslp && res.pslp.log;
    if (pl && (pl.info.modes || []).some(m => m.startsWith("self-interaction"))) {
      el.innerHTML = `<p>The pseudoatom section <i>is</i> the self-consistent SIC pseudoatom
        (pslp.x TSIC=.t., PRB 73, 195205): orbital-dependent SIC potentials, no shift or
        cutoff applied — eigenvalues below are SIC eigenvalues of the semilocal PP channels.</p>` +
        energyTable(pl.energies, ["total energy", "kinetic energy", "ionic pseudopotential energy",
          "hartree energy", "xc energy", "sic energy correction"]) +
        `<p class="muted">Note: for a standard (non-modified) .cpi pslp.x reports the total SIC
        energy of the pseudoatom; the transferable shifted/cutoff potentials are produced by
        fhipp.x with SIC enabled.</p>`;
    } else el.innerHTML = `<p class="muted">No SIC data.</p>`;
    return;
  }
  const inFhipp = !!(res.fhipp && res.fhipp.log.sic);  let html = `<p class="muted">${inFhipp
    ? "SIC energies from the fhipp.x run — the ionic potentials in the .cpi are already SIC-modified (transferable form, PRB 73, 195205)."
    : "SIC pseudoatom energies evaluated by pslp.x (TSIC=.t.) on the standard .cpi — no SIC potentials were written."}</p>`;
  cards(el, [
    ["E_tot standard (LDA/GGA)", fmt(sic.etot_lda_Ha, 6), "Ha"],
    ["E_tot with SIC", fmt(sic.etot_sic_Ha, 6), "Ha"],
    ["ΔE (SIC stabilization)", sic.etot_sic_Ha !== null && sic.etot_lda_Ha !== null ? fmt(sic.etot_sic_Ha - sic.etot_lda_Ha, 6) : "—", "Ha"],
    ["V_shift applied", fmt(sic.vshift_eV, 4), "eV"],
  ]);
  if (sic.states && sic.states.length) {
    html += `<h4 style="margin:8px 0">Orbital eigenvalues</h4>
      <table class="mini"><tr><th>state</th><th>l</th><th>ε_LDA (eV)</th><th>ε_SIC (eV)</th><th>Δ (eV)</th><th>E_SIC,orb (Ha)</th></tr>`;
    for (const s of sic.states)
      html += `<tr><td>${s.state}</td><td>${s.l}</td><td>${fmt(s.e_lda_eV, 6)}</td><td>${fmt(s.e_sic_eV, 6)}</td><td>${fmt(s.delta_eV, 6)}</td><td>${fmt(s.e_sic_orb_Ha, 6)}</td></tr>`;
    html += `</table>`;
  }
  if (sic.rcuts && sic.rcuts.length) {
    html += `<h4 style="margin:10px 0">SIC cutoff radii (exp[−(r/r_l)⁷] envelope)</h4>
      <table class="mini"><tr><th>l</th><th>r_cut (Bohr)</th><th>ε_target (eV)</th><th>ε reproduced (eV)</th><th>diff (Ry)</th></tr>`;
    for (const r of sic.rcuts)
      html += `<tr><td>${r.l}</td><td>${fmt(r.rcut_bohr, 5)}</td><td>${fmt(r.eps_target_eV, 6)}</td><td>${fmt(r.eps_cutoff_eV, 6)}</td><td>${fmt(r.diff_Ry, 4)}</td></tr>`;
    html += `</table>`;
  }
  if (inFhipp && res.plots && res.plots.ionic_pp) {
    const series = res.plots.ionic_pp.map((ch, i) => ({
      name: `l=${ch.l} (SIC)`, color: SERIES_COLORS[i % 5], pts: ch.r.map((r, j) => [r, ch.v[j]]) }));
    html += `<div class="chartwrap" id="ch_sicpp"></div>`;
  }
  if (sic.states && sic.states.length)
    html += `<h4 style="margin:10px 0">Level diagram: standard DFT vs SIC eigenvalues</h4>
      <div class="chartwrap" id="ch_siclv"></div>`;
  el.insertAdjacentHTML("beforeend", html);
  if (sic.states && sic.states.length) {
    new FLevels(document.getElementById("ch_siclv"), {
      title: "Valence orbital eigenvalues: standard (no SIC) vs SIC — eV",
      log: true,
      columns: [
        { name: "standard", color: "#546e7a",
          levels: sic.states.map(s => ({ label: s.state, eV: s.e_lda_eV })) },
        { name: "with SIC", color: "#d1611d",
          levels: sic.states.map(s => ({ label: s.state, eV: s.e_sic_eV })) },
      ],
      pairs: sic.states.map((_, i) => [i, i]),
    });
  }
  if (inFhipp && res.plots && res.plots.ionic_pp) {
    new FChart(document.getElementById("ch_sicpp"), {
      title: "SIC-modified ionic pseudopotentials V_l^ps,SIC(r) — Hartree",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true, ylog: true,
      series: res.plots.ionic_pp.map((ch, i) => ({
        name: `l=${ch.l}`, color: SERIES_COLORS[i % 5], pts: ch.r.map((r, j) => [r, ch.v[j]]) })) });
  }
}

function drawSicRef(el, res, sr) {
  const fl = res.fhipp.log, pl = res.pslp && res.pslp.log;
  let html = `<p class="muted"><b>SIC reference-state mode (tsicref):</b> the all-electron atom is
    solved self-consistently with Perdew&ndash;Zunger SIC (per-orbital
    &minus;V<sub>H</sub>[n<sub>i</sub>]&minus;V<sub>xc</sub>[n<sub>i</sub>] terms, ramped mixing).
    The pseudopotential is then inverted against
    V<sub>AE</sub><sup>SIC</sup>(r) = V<sub>AE</sub>(r) &minus; V<sub>SIC,ref</sub>(r)&middot;exp[&minus;(r/r<sub>cut</sub>)<sup>7</sup>],
    so the <b>SIC eigenvalues themselves become the norm-conservation matching targets</b> —
    the pseudoatom reproduces the AE-SIC levels (unlike additive-SIC mode, where the PP matches
    the standard LDA eigenvalues and the SIC term is added on top).</p>`;
  cards(el, [
    ["AE-SIC total energy", fmt(fl.energies["total energy"], 6), "Ha"],
    ["SIC energy correction", fmt(sr.e_sic_corr_Ha, 6), "Ha"],
    ["V_shift applied", fmt(sr.vshift_eV, 4), "eV"],
  ]);
  if (sr.states.length) {
    html += `<h4 style="margin:8px 0">All-electron SIC reference atom (PZ-SIC)</h4>
      <table class="mini"><tr><th>state</th><th>l</th><th>&epsilon;<sub>SIC</sub> (eV)</th>
      <th>E<sub>SIC,orb</sub> (Ha)</th></tr>`;
    for (const s of sr.states)
      html += `<tr><td>${s.state}</td><td>${s.l}</td><td>${fmt(s.e_sic_eV, 6)}</td>
        <td>${fmt(s.e_sic_orb_Ha, 6)}</td></tr>`;
    html += `</table>`;
  }
  if (sr.channels.length) {
    html += `<h4 style="margin:10px 0">Inversion vs AE-SIC: SIC-term cutoff radii</h4>
      <table class="mini"><tr><th>l</th><th>r<sub>cut,SIC</sub> (Bohr)</th>
      <th>&epsilon;<sub>SIC,AE</sub> (eV)</th><th>&epsilon;<sub>match</sub> (eV)</th>
      <th>diff (mRy)</th><th>target+V<sub>shift</sub> (eV)</th></tr>`;
    for (const c of sr.channels)
      html += `<tr><td>${c.l}</td><td>${fmt(c.rcut_bohr, 5)}</td><td>${fmt(c.e_sic_ae_eV, 6)}</td>
        <td>${fmt(c.e_match_eV, 6)}</td><td>${fmt(c.diff_mRy, 3)}</td>
        <td>${fmt(c.target_vshift_eV, 6)}</td></tr>`;
    html += `</table>`;
  }
  if (res.plots && res.plots.ionic_pp)
    html += `<h4 style="margin:10px 0">Ionic pseudopotentials (SIC-reference inversion)</h4>
      <div class="chartwrap" id="ch_sicrefpp"></div>`;
  if (pl && pl.states && pl.states.length && sr.states.length)
    html += `<h4 style="margin:10px 0">Level diagram: AE-SIC reference vs pseudoatom</h4>
      <div class="chartwrap" id="ch_sicreflv"></div>`;
  el.insertAdjacentHTML("beforeend", html);
  if (res.plots && res.plots.ionic_pp)
    new FChart(document.getElementById("ch_sicrefpp"), {
      title: "Ionic pseudopotentials from SIC-reference inversion V_l^ps(r) — Hartree",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true, ylog: false,
      series: res.plots.ionic_pp.map((ch, i) => ({
        name: `l=${ch.l}`, color: SERIES_COLORS[i % 5], pts: ch.r.map((r, j) => [r, ch.v[j]]) })) });
  if (pl && pl.states && pl.states.length && sr.states.length) {
    const lbl = s => `${s.n}${"spdf"[s.l]}`;
    const paVal = pl.states.map(s => ({ label: lbl(s), eV: s.eV, l: s.l }));
    const srVal = sr.states.filter(s => s.e_sic_eV != null);
    // pseudoatom labels restart at n=1 (pseudo-2s shows as "1s"), so pair by
    // same l and closest eigenvalue instead of by label
    const pairs = [];
    paVal.forEach((p, i) => {
      let bj = -1, bd = Infinity;
      srVal.forEach((s, j) => {
        if (s.l !== p.l) return;
        const d = Math.abs(s.e_sic_eV - p.eV);
        if (d < bd) { bd = d; bj = j; }
      });
      if (bj >= 0) pairs.push([bj, i]);
    });
    new FLevels(document.getElementById("ch_sicreflv"), {
      title: "AE-SIC reference eigenvalues vs pseudoatom eigenvalues — eV",
      log: true,
      columns: [
        { name: "AE-SIC atom", color: "#d1611d", levels: srVal.map(s => ({ label: s.state, eV: s.e_sic_eV })) },
        { name: "pseudoatom", color: "#0b6e99", levels: paVal },
      ], pairs });
  }
}

function drawSicPs(el, res, sp) {
  const fl = res.fhipp.log;
  const inv = sp.inversion === "avg"
    ? "v<sub>AE</sub> &minus; &langle;v<sub>H</sub>+v<sub>xc</sub>&rangle; (occupation-weighted spherical average)"
    : "v<sub>AE</sub> &minus; (v<sub>H</sub>+v<sub>xc</sub>)[n<sub>i</sub>] (per-orbital Janak potential)";
  let html = `<p class="muted"><b>Bare-PP SIC mode (tsicps):</b> the all-electron reference atom is
    solved with Perdew&ndash;Zunger SIC and each channel is inverted in ${inv}. The self-repulsion
    term is then <b>added back after unscreening</b>, so the ionic PP is a plain norm-conserving
    pseudopotential with <b>no SIC anywhere in it</b>: tail &minus;Z<sub>val</sub>/r, no cutoff
    envelope, V_shift&nbsp;=&nbsp;0. A self-consistent full-range SIC pseudoatom built from the bare
    PP verifies the construction: its SIC eigenvalues reproduce the AE-SIC reference (small residuals
    from pseudization / nonlinear core), while its plain (no-SIC) eigenvalues sit near the LDA values.
    A downstream SIC calculation then applies the self-repulsion exactly once &mdash; no double counting.
    <b>Bare-PP SIC is the correct PP choice for the grid-based DFT code's <code>full_sic</code> mode.</b></p>`;
  cards(el, [
    ["AE-SIC total energy", fmt(fl.energies["total energy"], 6), "Ha"],
    ["SIC energy correction", fmt(sp.e_sic_corr_Ha, 6), "Ha"],
    ["inversion potential", sp.inversion, ""],
    ["SIC pseudoatom iterations", sp.iterations, ""],
  ]);
  if (sp.rows && sp.rows.length) {
    html += `<h4 style="margin:8px 0">Verification: SIC pseudoatom vs AE-SIC reference (bare PP)</h4>
      <table class="mini"><tr><th>state</th><th>l</th><th>&epsilon;<sub>AE-SIC</sub> (eV)</th>
      <th>&epsilon;<sub>ps,plain</sub> (eV)</th><th>&epsilon;<sub>ps,SIC</sub> (eV)</th><th>diff (eV)</th></tr>`;
    for (const r of sp.rows)
      html += `<tr><td>${r.state}</td><td>${r.l}</td><td>${fmt(r.e_ae_sic_eV, 6)}</td>
        <td>${fmt(r.e_ps_plain_eV, 6)}</td><td>${fmt(r.e_ps_sic_eV, 6)}</td>
        <td>${fmt(r.diff_eV, 4)}</td></tr>`;
    html += `</table>`;
  }
  if (res.plots && res.plots.ionic_pp)
    html += `<h4 style="margin:10px 0">Bare ionic pseudopotentials (SIC-free)</h4>
      <div class="chartwrap" id="ch_sicpspp"></div>`;
  if (sp.rows && sp.rows.length)
    html += `<h4 style="margin:10px 0">Level diagram: AE-SIC reference vs pseudoatom (with / without SIC)</h4>
      <div class="chartwrap" id="ch_sicpslv"></div>`;
  el.insertAdjacentHTML("beforeend", html);
  if (res.plots && res.plots.ionic_pp)
    new FChart(document.getElementById("ch_sicpspp"), {
      title: "Bare ionic pseudopotentials V_l^ps(r) — Hartree (no SIC in the PP; tail −Z_val/r)",
      xlab: "r (Bohr)", ylab: "V (Ha)", xlog: true, ylog: false,
      series: res.plots.ionic_pp.map((ch, i) => ({
        name: `l=${ch.l}`, color: SERIES_COLORS[i % 5], pts: ch.r.map((r, j) => [r, ch.v[j]]) })) });
  if (sp.rows && sp.rows.length) {
    new FLevels(document.getElementById("ch_sicpslv"), {
      title: "AE-SIC reference vs bare-PP pseudoatom eigenvalues — eV",
      log: true,
      columns: [
        { name: "AE-SIC atom", color: "#d1611d",
          levels: sp.rows.map(r => ({ label: r.state, eV: r.e_ae_sic_eV })) },
        { name: "pseudoatom + SIC", color: "#0b6e99",
          levels: sp.rows.map(r => ({ label: r.state, eV: r.e_ps_sic_eV })) },
        { name: "pseudoatom plain", color: "#546e7a",
          levels: sp.rows.map(r => ({ label: r.state, eV: r.e_ps_plain_eV })) },
      ],
      pairs: sp.rows.map((_, i) => [i, i]),
    });
  }
}

function drawLogs(el, res) {
  const files = res.files || [];
  let html = "";
  if (res.ini_text) html += `<details><summary>generated .ini (fort.22) &amp; control files</summary>
    <pre class="code">${esc(res.ini_text)}${esc(res.fort20_text ? "\n# fort.20\n" + res.fort20_text : "")}${esc(res.fort21_text ? "# fort.21\n" + res.fort21_text : "")}</pre></details>`;
  if (res.fhipp) html += `<details ${res.status !== "ok" ? "open" : ""}><summary>fhipp.x log (fort.23)</summary>
    <pre class="log">${esc(res.fhipp.raw || "(empty)")}</pre></details>`;
  if (res.pslp) html += `<details><summary>pslp.x log (stdout)</summary>
    <pre class="log">${esc(res.pslp.raw || "(empty)")}</pre></details>`;
  html += `<h4 style="margin:12px 0 6px">Downloadable files (run ${esc(res.run_id)})</h4><ul>`;
  for (const f of files)
    html += `<li><a href="/api/runs/${encodeURIComponent(res.run_id)}/file/${encodeURIComponent(f.name)}" download>${esc(f.name)}</a> — ${esc(f.desc)}</li>`;
  html += `</ul>`;
  el.innerHTML = html;
}

/* ---------------- past runs ---------------- */
async function renderRuns() {
  const runs = await api("/api/runs");
  const t = $("#runs_table");
  let h = `<tr><th>run id</th><th>created</th><th>element</th><th>xc</th><th>status</th><th></th></tr>`;
  for (const r of runs) {
    h += `<tr><td>${esc(r.run_id)}</td><td>${esc(r.created)}</td><td>${esc(r.symbol || r.name || "")}</td>
      <td>${esc(r.iexc || "")}</td>
      <td><span class="badge ${r.status === "ok" ? "ok" : "bad"}">${esc(r.status)}</span></td>
      <td><button class="ghost" data-run="${esc(r.run_id)}" style="padding:2px 10px">load</button></td></tr>`;
  }
  t.innerHTML = runs.length ? h : `<tr><td class="muted">no runs yet</td></tr>`;
  t.querySelectorAll("[data-run]").forEach(b => b.addEventListener("click", async () => {
    const res = await api("/api/runs/" + encodeURIComponent(b.dataset.run));
    renderResults(res);
    document.querySelector('nav button[data-tab="builder"]').click();
    $("#status").innerHTML = `<span class="badge info">loaded past run</span> <span class="muted">${esc(res.run_id)}</span>`;
  }));
}

initForm();
