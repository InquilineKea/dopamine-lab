import * as E from "./engine.js";
import { publish } from "./bus.js";
import * as D from "./diagram.js";

/* ------------------------------------------------------------------ data */
const [CFG, THMS, VER] = await Promise.all(
  ["data/params.json", "data/theorems.json", "data/verification.json"]
    .map(u => fetch(u).then(r => r.json())));

const BY_NAME = {};
for (const t of THMS) (BY_NAME[t.name] ||= []).push(t);
const VER_BY_NAME = {};
for (const v of VER) for (const n of v.names) (VER_BY_NAME[n] ||= []).push(v);

const LEAN_SRC = {};   // filled lazily when a file is first shown

/* Statements the page claims but Lean does not prove. Kept here, in one
 * place, so nothing can silently drift into looking proved. */
const UNPROVED = [
  { id: "step-branch", claim: "The two integrator theorems cover every step the simulator takes.",
    why: "Dopa.Integrator.step_nonneg and step_fixed both assume rate > 0. For this model Lean proves only "
       + "rate ≥ 0 (Dopa.Rates.mkRates_physical), and when a compartment's rate is zero stepExp in "
       + "js/engine.js takes another branch, x + inflow·dt, which neither theorem mentions. "
       + "I ran this page's own engine to see whether that happens. No preset gets there, no firing pattern "
       + "does, and neither does any one slider at 99%. Two sliders at 100% do: full TH inhibition takes BH4's rate to "
       + "zero, and full neuron loss takes both BH4's and L-DOPA's. BH4 then only fills, toward the whole "
       + "pterin pool of 69.4 µM. L-DOPA stays frozen where it was, or, with a dose running, climbs with "
       + "nothing to stop it: 36 µM/h at a dose of 0.01 µM/s. "
       + "At a rate of exactly zero, x + inflow·dt is the exact solution, cannot go negative and leaves a "
       + "balanced compartment alone, so I think the simulator is right there. That is an argument on paper "
       + "plus a run of the code, not a proof in Lean. A negative rate, where the branch would be wrong, "
       + "never came up." },
  { id: "step-pterin", claim: "BH4 + BH2 stays constant as the simulator steps.",
    why: "Dopa.Integrator.pterin_conservation says the two derivatives cancel. The integrator updates each "
       + "compartment separately, and those updates do not cancel exactly, so the total creeps up. "
       + "Measured on this page's own engine: 4 parts in 10¹⁰ over ten minutes at the baseline, and "
       + "3 parts in 10⁶ after one press of Settle with TH fully inhibited. Too small to see here, but not zero, "
       + "and not something the theorem rules out." },
  { id: "inv-cont", claim: "The non-negative orthant is forward invariant under the continuous flow.",
    why: "Lean has the quasipositivity half (xᵢ = 0 ⟹ fᵢ(x) ≥ 0, proved for all twelve compartments) "
       + "but the step from that to invariance needs existence and uniqueness of solutions, which needs "
       + "ODE theory from Mathlib. The discrete statement, that one exponential-Euler step keeps a "
       + "compartment non-negative, is proved for a compartment whose rate is positive: "
       + "Dopa.Integrator.step_nonneg." },
  { id: "ss-full", claim: "The full twelve-compartment model has a unique positive steady state.",
    why: "Proved only for the one-compartment synthesis–degradation loop (Dopa.Steady.mm_ss_unique) and "
       + "for the feedback map (Dopa.Steady.fb_fixed_unique). The full system needs a fixed-point theorem." },
  { id: "contract", claim: "The autoreceptor feedback loop is a contraction at the operating point.",
    why: "Lean proves the exact gap identity and the bound gap ≤ (c/K)·d (Dopa.Steady.fb_lipschitz). "
       + "Whether c/K < 1 at the running parameters is arithmetic on concrete numbers, which this "
       + "development cannot do: ℝ is never instantiated, so no theorem here evaluates. "
       + "The page shows the bound against the live value instead." },
  { id: "reals", claim: "These theorems are theorems about real numbers.",
    why: "They are theorems about any linearly ordered field, stated with Dopa.LOField as a hypothesis. "
       + "ℝ is a model of those axioms, so each one does hold over ℝ, but Lean here never checks that, "
       + "because constructing ℝ needs Mathlib. Nothing on this page is a verified statement about a "
       + "specific number." },
  { id: "float", claim: "The proved inequalities hold in the running simulator.",
    why: "They hold in exact arithmetic. In float64 the strict Hill bound fails below a ligand/EC50 ratio "
       + "of about 6.1e-5 at n = 4, because S⁴ underflows against K⁴. Measured, not assumed; see the "
       + "verification table. The autoreceptor runs at ratios of 0.08 and up, well clear of it." },
];

/* Which declarations govern each compartment and each arrow. Hand-written;
 * every name is checked against the extracted sources at load. */
const GOVERNS = {
  tyr:     ["dTyr", "dTyr_nonneg_on_face", "quasipos", "step_nonneg", "pool_flux_balance"],
  tyrpool: ["dTyrpool", "dTyrpool_nonneg_on_face", "quasipos", "step_nonneg"],
  bh4:     ["dBh4", "dBh4_nonneg_on_face", "pterin_conservation", "th_stoichiometry", "satFrac_lt_one"],
  bh2:     ["dBh2", "dBh2_nonneg_on_face", "pterin_conservation", "mmRate_mul"],
  ldopa:   ["dLdopa", "dLdopa_nonneg_on_face", "step_nonneg"],
  cda:     ["dCda", "dCda_nonneg_on_face", "pool_flux_balance", "kTyrApp_pos", "step_fixed"],
  vda:     ["dVda", "dVda_nonneg_on_face", "step_nonneg", "step_fixed"],
  eda:     ["dEda", "dEda_nonneg_on_face", "ss", "mm_ss", "mm_ss_unique", "ss_strict_anti_vmax",
            "no_ss_of_saturated"],
  dopal:   ["dDopal", "dDopal_nonneg_on_face", "mmRate_mul"],
  dopac:   ["dDopac", "dDopac_nonneg_on_face", "pool_flux_balance"],
  mt3:     ["dMt3", "dMt3_nonneg_on_face", "pool_flux_balance"],
  hva:     ["dHva", "dHva_nonneg_on_face", "pool_flux_balance"],

  tyrIn:     ["dTyr", "quasipos"],
  tyrPool:   ["dTyr", "dTyrpool"],
  poolBack:  ["dTyr", "dTyrpool"],
  poolOut:   ["dTyrpool", "dTyrpool_nonneg_on_face"],
  tyrCat:    ["dTyr", "dTyr_nonneg_on_face"],
  TH:        ["thCore", "thCore_nonneg", "siVel", "siRate", "siRate_mul", "siVel_reflect",
              "siVel_not_injective", "siVel_eq_textbook", "siVel_pos", "kTyrApp", "kTyrApp_pos",
              "satFrac_lt_one", "th_stoichiometry"],
  DRR:       ["mmRate", "mmRate_mul", "pterin_conservation"],
  AADC:      ["mm", "mm_lt_vmax", "mm_strict_mono", "mmRate_mul"],
  ldopaLoad: ["dLdopa", "dLdopa_nonneg_on_face"],
  VMAT2:     ["mm", "mm_strict_mono", "mmRate_mul", "mm_as_drain"],
  vleak:     ["dVda", "dCda"],
  release:   ["d2Rel", "d2Factor", "d2Factor_nonneg", "hillInhib", "hillInhib_lt_one",
              "hillInhib_strict_anti"],
  DAT:       ["mm", "mm_lt_vmax", "mm_strict_mono", "mm_strict_mono_vmax", "mm_strict_anti_km",
              "ss", "mm_ss", "mm_ss_unique", "ss_strict_anti_vmax", "no_ss_of_saturated",
              "mm_eq_iff", "mm_as_drain"],
  revT:      ["dCda", "dEda", "mmRate"],
  MAO:       ["mm", "mmRate", "mmRate_mul", "mm_strict_mono"],
  ALDH:      ["mm", "mmRate_mul"],
  COMTe:     ["mm", "mmRate_mul", "mm_lt_vmax"],
  COMTd:     ["mm", "mmRate_mul"],
  MAOm:      ["mm", "mmRate_mul"],
  krem:      ["dEda", "dEda_nonneg_on_face"],
  doOut:     ["dDopac", "pool_flux_balance"],
  mtOut:     ["dMt3", "pool_flux_balance"],
  hvaOut:    ["dHva", "pool_flux_balance"],
  d2th:      ["d2TH", "d2Factor", "hillInhib", "hillInhib_pos", "hillInhib_lt_one",
              "hillInhib_strict_anti", "fb", "fb_strict_anti", "fb_gap", "fb_lipschitz",
              "fb_fixed_unique", "thCore"],
  d2rel:     ["d2Rel", "d2Factor", "hillInhib_strict_anti", "fb_strict_anti", "fb_lipschitz"],
};

/* live quantities a theorem can be watched against */
const WATCH = {
  /* This residual is built from derivs(), which the theorem never mentions. */
  pool_flux_balance:   (g) => ({ label: "sum of the seven pool derivatives + export − influx, relative",
                                 val: g.fluxResidual, ok: g.fluxResidual < 1e-9, fmt: "e",
                                 note: "taken from the live derivatives, which the theorem never "
                                   + "mentions; this residual is the check, not the theorem" }),
  pterin_conservation: (g) => ({ label: "dBH4 + dBH2, relative to the TH flux",
                                 val: g.pterinResidual, ok: g.pterinResidual < 1e-9, fmt: "e" }),
  th_stoichiometry:    (g) => ({ label: "BH4 consumed − tyrosine hydroxylated, relative",
                                 val: g.thResidual, ok: g.thResidual < 1e-9, fmt: "e" }),
  step_nonneg:         (g, s) => {
    const terms = E.terms(g.rates, s);
    const flat = E.STATE_KEYS.filter(k => terms[k].rate <= 0);
    return { label: "smallest compartment (µM): " + g.minStateKey,
             val: g.minState, ok: g.minState >= 0, fmt: "e",
             note: flat.length
               ? `hypothesis fails for ${flat.join(" and ")}: the rate is zero, so the theorem says `
                 + `nothing about ${flat.length > 1 ? "them" : "it"}`
               : "hypothesis holds: every rate is positive" };
  },
  mkRates_physical:    (g) => ({ label: "smallest rate (1/s): " + g.minRateKey,
                                 val: g.minRate, ok: g.minRate >= 0, fmt: "e" }),
  no_ss_of_saturated:  (g) => ({ label: `release ${g.release.toExponential(3)} vs DAT Vmax `
                                 + `${g.uptakeVmax.toExponential(3)} µM/s`,
                                 val: g.release / g.uptakeVmax, ok: g.ssExists,
                                 fmt: "f", note: g.ssExists
                                   ? "hypothesis holds: a steady state exists"
                                   : "hypothesis fails: demand exceeds uptake capacity, "
                                     + "so the theorem says nothing here" }),
  mm_ss:               (g, s) => ({ label: `closed form ${g.edaSS.toExponential(4)} vs simulated `
                                    + `${s.eda.toExponential(4)} µM`,
                                    val: Math.abs(g.edaSS - s.eda) / Math.max(1e-12, s.eda),
                                    ok: g.ssExists, fmt: "e",
                                    note: g.ssExists ? "" : "no steady state at these settings" }),
  mm_ss_unique:        (g, s) => WATCH.mm_ss(g, s),
  ss:                  (g, s) => WATCH.mm_ss(g, s),
  fb_lipschitz:        (g) => ({ label: `gap ${g.gapExact.toExponential(3)} vs bound `
                                 + `${g.gapBound.toExponential(3)}`,
                                 val: g.gapExact / Math.max(1e-300, g.gapBound),
                                 ok: g.gapOk, fmt: "f",
                                 note: `Lipschitz constant c/K = ${g.lipschitz.toExponential(3)}`
                                   + (g.lipschitz < 1 ? ", a contraction" : ", NOT a contraction") }),
  fb_gap:              (g) => WATCH.fb_lipschitz(g),
  siVel_reflect:       (g, s) => ({ label: `TH peaks at ${g.thPeak.toFixed(2)} µM; tyrosine is `
                                    + `${s.tyr.toFixed(2)} µM`,
                                    val: s.tyr / g.thPeak, ok: true, fmt: "f",
                                    note: g.thPastPeak
                                      ? `past the peak: the same velocity occurs at `
                                        + `${g.thMirror.toFixed(2)} µM`
                                      : "below the peak, so velocity still rises with tyrosine" }),
  siVel_not_injective: (g, s) => WATCH.siVel_reflect(g, s),
  ss_strict_anti_vmax: (g) => ({ label: "cleft steady state from the closed form (µM)",
                                 val: g.edaSS, ok: true, fmt: "e",
                                 note: "raise the DAT block and watch this rise" }),
};

/* ------------------------------------------------------- state and knobs */
const KNOBS = {
  fire: 4, ampt: 0, reserpine: 0, datBlock: 0, amph: 0,
  selegiline: 0, entacapone: 0, ldopaLoad: 0, neuronLoss: 0,
};
const FIRE_OPT = { tonicHz: 4, burstHz: 20, burstSpikes: 5, burstPeriod: 2.5, pauseLen: 1.0 };
let pattern = "tonic";
let running = true, t = 0, speed = 10;
let state = Object.fromEntries(E.STATE_KEYS.map(k => [k, CFG.initial[k]]));
let sel = { kind: "node", key: "eda" };
let showFlux = true;

const PRESETS = {
  best:      { lab: "Best 2009 baseline", pattern: "tonic", k: {} },
  burst:     { lab: "Phasic bursts",      pattern: "burst", k: {} },
  pause:     { lab: "Burst then pause",   pattern: "pause", k: {} },
  cocaine:   { lab: "DAT block",          pattern: "tonic", k: { datBlock: 0.8 } },
  amph:      { lab: "Amphetamine",        pattern: "tonic", k: { amph: 0.6 } },
  pd:        { lab: "Parkinson's, 70% loss", pattern: "tonic", k: { neuronLoss: 0.7 } },
  pdldopa:   { lab: "70% loss + L-DOPA",  pattern: "tonic", k: { neuronLoss: 0.7, ldopaLoad: 0.01 } },
  selegiline:{ lab: "MAO-B inhibition",   pattern: "tonic", k: { selegiline: 0.9 } },
  entacapone:{ lab: "COMT inhibition",    pattern: "tonic", k: { entacapone: 0.9 } },
  ampt:      { lab: "TH inhibition (AMPT)", pattern: "tonic", k: { ampt: 0.8 } },
  reserpine: { lab: "VMAT2 block",        pattern: "tonic", k: { reserpine: 0.95 } },
};

const SLIDERS = [
  ["ampt",       "TH inhibition (AMPT)",      "fraction of tyrosine hydroxylase blocked"],
  ["reserpine",  "VMAT2 block (reserpine)",   "fraction of vesicular transport blocked"],
  ["datBlock",   "DAT block (cocaine, MPH)",  "fraction of reuptake blocked"],
  ["amph",       "Amphetamine",               "reverses the transporter and empties vesicles"],
  ["selegiline", "MAO-B inhibition",          "fraction of MAO-B blocked"],
  ["entacapone", "COMT inhibition",           "fraction of COMT blocked"],
  ["neuronLoss", "Dopamine neuron loss",      "fraction of terminals gone"],
];

/* ------------------------------------------------------------------- DOM */
const $ = (s) => document.querySelector(s);
const svg = $("#diagram");
const els = D.build(svg, (kind, key) => { sel = { kind, key }; D.select(els, kind, key); renderSel(); });
D.select(els, sel.kind, sel.key);

function fmtN(x, d = 3) {
  if (!isFinite(x)) return "—";
  const a = Math.abs(x);
  if (x === 0) return "0";
  if (a >= 1e4 || a < 1e-3) return x.toExponential(d);
  return x.toPrecision(d + 2).replace(/\.?0+$/, "");
}

/* ------------------------------------------------------------- controls */
function buildControls() {
  const pr = $("#presets");
  for (const [k, p] of Object.entries(PRESETS)) {
    const b = document.createElement("button");
    b.textContent = p.lab;
    b.dataset.preset = k;
    b.onclick = () => applyPreset(k);
    pr.appendChild(b);
  }
  const fp = $("#firing");
  for (const [k, lab] of [["silent", "Silent"], ["tonic", "Tonic 4 Hz"],
                          ["burst", "Burst 20 Hz"], ["pause", "Burst + pause"]]) {
    const b = document.createElement("button");
    b.textContent = lab; b.dataset.fire = k;
    b.onclick = () => { pattern = k; syncButtons(); };
    fp.appendChild(b);
  }
  const box = $("#sliders");
  for (const [key, lab, hint] of SLIDERS) {
    const d = document.createElement("div");
    d.className = "ctl";
    d.innerHTML = `<label for="s_${key}">${lab}<b id="v_${key}">0%</b></label>`
      + `<input id="s_${key}" type="range" min="0" max="1" step="0.01" value="0">`
      + `<div class="hint">${hint}</div>`;
    box.appendChild(d);
    d.querySelector("input").addEventListener("input", (e) => {
      KNOBS[key] = +e.target.value; syncButtons();
    });
  }
  const d = document.createElement("div");
  d.className = "ctl";
  d.innerHTML = `<label for="s_ldopa">L-DOPA dose<b id="v_ldopa">0</b></label>`
    + `<input id="s_ldopa" type="range" min="0" max="0.03" step="0.0005" value="0">`
    + `<div class="hint">µM/s straight into the L-DOPA compartment</div>`;
  box.appendChild(d);
  d.querySelector("input").addEventListener("input", (e) => {
    KNOBS.ldopaLoad = +e.target.value; syncButtons();
  });
}

function applyPreset(name) {
  const p = PRESETS[name];
  for (const k of Object.keys(KNOBS)) if (k !== "fire") KNOBS[k] = 0;
  Object.assign(KNOBS, p.k);
  pattern = p.pattern;
  for (const [key] of SLIDERS) { const el = $("#s_" + key); if (el) el.value = KNOBS[key]; }
  $("#s_ldopa").value = KNOBS.ldopaLoad;
  syncButtons();
}

function syncButtons() {
  for (const b of document.querySelectorAll("[data-fire]"))
    b.classList.toggle("on", b.dataset.fire === pattern);
  for (const [key] of SLIDERS)
    $("#v_" + key).textContent = Math.round(KNOBS[key] * 100) + "%";
  $("#v_ldopa").textContent = KNOBS.ldopaLoad ? KNOBS.ldopaLoad.toFixed(4) : "0";
}

/* --------------------------------------------------------------- traces */
const TRACE = [
  { k: "eda",   c: "#58a6ff", lab: "DA cleft" },
  { k: "cda",   c: "#3fb950", lab: "DA cytosolic" },
  { k: "vda",   c: "#d29922", lab: "DA vesicular" },
  { k: "ldopa", c: "#bc8cff", lab: "L-DOPA" },
];
const HIST = TRACE.map(() => []);
const HMAX = 600;
let hT = [];

function drawTraces() {
  const c = $("#traces"), ctx = c.getContext("2d");
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  const w = c.clientWidth, h = c.clientHeight;
  if (c.width !== w * dpr) { c.width = w * dpr; c.height = h * dpr; }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  const pad = 4, n = HIST[0].length;
  if (n < 2) return;
  TRACE.forEach((tr, i) => {
    const d = HIST[i];
    let lo = Infinity, hi = -Infinity;
    for (const v of d) { if (v < lo) lo = v; if (v > hi) hi = v; }
    if (!(hi > lo)) { hi = lo + 1e-9; }
    const band = h / TRACE.length, y0 = i * band;
    ctx.strokeStyle = tr.c; ctx.lineWidth = 1.4; ctx.beginPath();
    for (let j = 0; j < n; j++) {
      const x = pad + (j / (n - 1)) * (w - 2 * pad);
      const y = y0 + band - pad - ((d[j] - lo) / (hi - lo)) * (band - 2 * pad);
      j ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
    }
    ctx.stroke();
    ctx.fillStyle = tr.c; ctx.font = "10px ui-monospace, monospace";
    ctx.fillText(`${tr.lab}  ${lo.toExponential(2)} – ${hi.toExponential(2)} µM`, pad + 2, y0 + 11);
  });
}

/* ------------------------------------------------------------- readouts */
function renderReadout(s, g) {
  const rows = D.NODES.map(d =>
    `<dt title="${d.n}">${d.t}</dt><dd>${fmtN(s[d.k])}</dd>`).join("");
  $("#readout").innerHTML = rows;
  $("#clock").textContent = `t = ${t.toFixed(1)} s   firing ${E.firingRate(pattern, t, FIRE_OPT)
    .toFixed(0)} Hz`;
  const dop = s.cda + s.vda + s.eda;
  $("#totals").innerHTML =
    `<dt>dopamine, all pools</dt><dd>${fmtN(dop)} µM</dd>`
  + `<dt>synthesis</dt><dd>${(g.fluxes.TH * 3600).toFixed(1)} µM/h</dd>`
  + `<dt>release</dt><dd>${(g.fluxes.release * 3600).toFixed(1)} µM/h</dd>`
  + `<dt>reuptake</dt><dd>${(g.fluxes.DAT * 3600).toFixed(1)} µM/h</dd>`
  + `<dt>MAO + COMT</dt><dd>${((g.fluxes.MAO + g.fluxes.COMTe) * 3600).toFixed(1)} µM/h</dd>`;
}

/* ------------------------------------------- the formal panel for a pick */
function statusOf(name) {
  if (BY_NAME[name]) return "lean";
  return "unproved";
}
function badge(kind) {
  const lab = { lean: "proved in Lean", numeric: "checked numerically", unproved: "unproved" }[kind];
  return `<span class="st st-${kind}">${lab}</span>`;
}

function hl(src) {
  return src
    .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
    .replace(/(--.*?)(\n|$)/g, '<span class="cm">$1</span>$2')
    .replace(/\b(theorem|def|structure|class|instance|example|private|protected|noncomputable|where|by|fun|have|show|exact|intro|intros|rw|simp|unfold|apply|refine|cases|rcases|constructor|let|match|with|if|then|else|do|return|open|import|namespace|end|variable|export|local|macro|notation|attribute)\b(?!=)/g,
      '<span class="kw">$1</span>')
    .replace(/\b(Prop|Type|Nat|α|LOField|State|Rates|Params|Bool)\b/g, '<span class="ty">$1</span>');
}

async function leanFile(f) {
  const base = f.replace(/^Dopa\//, "");
  if (!LEAN_SRC[base]) LEAN_SRC[base] = fetch("lean/Dopa/" + base).then(r => r.text());
  return LEAN_SRC[base];
}

function thmBlock(name, g, s) {
  const ds = BY_NAME[name];
  if (!ds) return "";
  const d = ds[0];
  const numeric = (VER_BY_NAME[name] || []);
  const w = WATCH[name] ? WATCH[name](g, s) : null;
  let live = "";
  if (w) {
    const v = w.fmt === "e" ? w.val.toExponential(3) : fmtN(w.val);
    live = `<div class="live"><div class="row"><span>${w.label}</span>`
      + `<span class="${w.ok ? "holds" : "fails"}">${v} ${w.ok ? "✓" : "✗"}</span></div>`
      + (w.note ? `<div class="row" style="color:var(--faint);margin-top:3px">${w.note}</div>` : "")
      + `</div>`;
  }
  const numLine = numeric.length
    ? `<div class="live" style="color:var(--dim)">numeric check: ${numeric.map(v =>
        `${v.claim} — ${v.pass ? "pass" : "FAIL"}, worst relative error ${v.worst.toExponential(2)}`)
        .join("; ")}</div>`
    : "";
  return `<details class="thm" data-name="${name}">`
    + `<summary><span class="nm">${name}</span>${badge("lean")}`
    + `<span class="fl">${d.file}:${d.line}</span></summary>`
    + (d.doc ? `<div class="doc">${d.doc.replace(/</g, "&lt;")}</div>` : "")
    + live + numLine
    + `<pre data-src="${d.file}" data-line="${d.line}">${hl(d.src)}</pre>`
    + `</details>`;
}

function renderSel() {
  const g = lastDiag, s = state;
  if (!g) return;
  const key = sel.key;
  const name = sel.kind === "node" ? (D.NODE_NAME[key] || key) : (D.FLUX_NAME[key] || key);
  const names = (GOVERNS[key] || []).filter(n => BY_NAME[n]);
  const missing = (GOVERNS[key] || []).filter(n => !BY_NAME[n]);
  let head = `<div class="bd"><b>${name}</b>`;
  if (sel.kind === "node") {
    head += `<div class="readout" style="margin-top:8px">`
      + `<dt>concentration</dt><dd>${fmtN(s[key])} µM</dd>`
      + `<dt>net change</dt><dd>${fmtN(lastDeriv[key] * 3600)} µM/h</dd></div>`;
  } else if (g.fluxes[key] !== undefined) {
    head += `<div class="readout" style="margin-top:8px">`
      + `<dt>flux</dt><dd>${fmtN(g.fluxes[key] * 3600)} µM/h</dd>`
      + `<dt></dt><dd>${fmtN(g.fluxes[key])} µM/s</dd></div>`;
  } else {
    head += `<div class="hint" style="margin-top:8px;color:var(--faint);font-size:12px">`
      + `Feedback, not mass flow: it scales a rate rather than moving material.</div>`;
  }
  head += `<div style="margin-top:10px;color:var(--faint);font-size:12px">`
    + `${names.length} formal statement${names.length === 1 ? "" : "s"} govern this`
    + (missing.length ? ` (${missing.length} named but not found — a bug)` : "") + `</div></div>`;
  $("#selhead").innerHTML = head;
  $("#selthms").innerHTML = names.map(n => thmBlock(n, g, s)).join("")
    || `<div class="bd" style="color:var(--faint)">Nothing in the formal layer speaks about this yet.</div>`;
  wirePre($("#selthms"));
}

/* show the surrounding lines of real source on demand */
function wirePre(root) {
  for (const det of root.querySelectorAll("details.thm")) {
    det.addEventListener("toggle", async () => {
      if (!det.open) return;
      const pre = det.querySelector("pre");
      if (!pre || pre.dataset.loaded) return;
      pre.dataset.loaded = "1";
      try {
        const txt = await leanFile(pre.dataset.src);
        const lines = txt.split("\n");
        const i = (+pre.dataset.line) - 1;
        let a = i;
        while (a > 0 && /^\s*(\/--|--|@\[)/.test(lines[a - 1])) a--;
        let b = i + 1;
        while (b < lines.length && !/^\s*$/.test(lines[b])) b++;
        pre.innerHTML = hl(lines.slice(a, b).join("\n"));
      } catch (e) { /* keep the extracted snippet */ }
    });
  }
}

/* ------------------------------------------------- invariant monitor */
const MONITOR = ["pool_flux_balance", "pterin_conservation", "th_stoichiometry",
  "step_nonneg", "mkRates_physical", "no_ss_of_saturated", "mm_ss", "fb_lipschitz",
  "siVel_reflect"];

function renderMonitor(g, s) {
  const rows = MONITOR.map(n => {
    const w = WATCH[n](g, s);
    const v = w.fmt === "e" ? w.val.toExponential(3) : fmtN(w.val);
    return `<tr><td><code>${n}</code></td><td>${w.label}</td>`
      + `<td class="num" style="color:${w.ok ? "var(--proved)" : "var(--bad)"}">${v}</td>`
      + `<td style="color:${w.ok ? "var(--proved)" : "var(--bad)"}">${w.ok ? "holds" : "fails"}</td>`
      + `<td class="footnote">${w.note || ""}</td></tr>`;
  }).join("");
  $("#monitor tbody").innerHTML = rows;
}

/* ------------------------------------------------------------ the loop */
let lastDiag = null, lastDeriv = {};
let acc = 0, lastTs = 0, frame = 0;

function tick(ts) {
  const dtReal = lastTs ? Math.min(0.1, (ts - lastTs) / 1000) : 0;
  lastTs = ts;
  const p0 = E.makeParams(CFG, KNOBS);
  if (running) {
    const dt = 0.002;
    const nsteps = Math.min(900, Math.round(dtReal * speed / dt));
    for (let i = 0; i < nsteps; i++) {
      const p = { ...p0, fire: E.firingRate(pattern, t, FIRE_OPT) };
      state = E.stepExp(p, state, dt);
      t += dt;
    }
  }
  const p = { ...p0, fire: E.firingRate(pattern, t, FIRE_OPT) };
  const g = E.diagnostics(p, state);
  lastDiag = g;
  lastDeriv = E.derivs(E.rates(p, state), state);
  publish(state, g, KNOBS, t);

  if (frame % 2 === 0) {
    D.update(els, state, g, showFlux);
    renderReadout(state, g);
  }
  if (frame % 6 === 0) { renderMonitor(g, state); renderSel(); }
  if (running && frame % 2 === 0) {
    TRACE.forEach((tr, i) => {
      HIST[i].push(state[tr.k]);
      if (HIST[i].length > HMAX) HIST[i].shift();
    });
    hT.push(t); if (hT.length > HMAX) hT.shift();
  }
  if (frame % 3 === 0) drawTraces();
  frame++;
  requestAnimationFrame(tick);
}

/* -------------------------------------------------- the static sections */
function renderProvenance() {
  const order = { measured: 0, derived: 1, model: 2, estimate: 3 };
  const ps = [...CFG.params].sort((a, b) =>
    (order[a.source] - order[b.source]) || a.key.localeCompare(b.key));
  const refs = CFG.refs || {};
  $("#prov tbody").innerHTML = ps.map(p => {
    const r = refs[p.ref];
    const cite = r
      ? `<a href="${r.doi}" target="_blank" rel="noopener">${r.short}</a>`
        + `<div class="footnote" title="${r.cite.replace(/"/g, "&quot;")}">PMID ${r.pmid}</div>`
      : "—";
    return `<tr><td><code>${p.key}</code><div class="footnote">${p.label}</div></td>`
      + `<td class="num">${fmtN(p.value, 4)}</td><td class="footnote">${p.unit}</td>`
      + `<td><span class="srcbadge src-${p.source}">${p.source}</span></td>`
      + `<td>${cite}</td><td class="footnote">${(p.note || "").replace(/</g, "&lt;")}</td></tr>`;
  }).join("");
  const counts = {};
  for (const p of CFG.params) counts[p.source] = (counts[p.source] || 0) + 1;
  const tot = CFG.params.length;
  $("#provcount").innerHTML =
    `<b>${counts.measured || 0} of ${tot}</b> parameters rest on a measurement reported in a paper. `
  + `${counts.derived || 0} are derived from a published steady state or flux, `
  + `${counts.model || 0} are values the modellers chose rather than measured, and `
  + `${counts.estimate || 0} are my own estimates with no source I could find. `
  + `Every rate was converted from per hour to per second by dividing by 3600; the original is in `
  + `<code>from_hr</code>.`;
}

function renderVerification() {
  $("#verif tbody").innerHTML = VER.map(v =>
    `<tr><td>${v.claim}</td><td>${badge(v.kind === "lean" ? "lean" : "numeric")}</td>`
    + `<td style="color:${v.pass ? "var(--proved)" : "var(--bad)"}">${v.pass ? "pass" : "FAIL"}</td>`
    + `<td class="num">${v.worst.toExponential(2)}</td>`
    + `<td class="footnote">${v.names.map(n => `<code>${n}</code>`).join(" ") || "—"}</td></tr>`
  ).join("");
  const np = VER.filter(v => v.pass).length;
  $("#verifcount").innerHTML = `<b>${np} of ${VER.length}</b> checks pass. `
    + `Each one re-states the claim in float64 and samples its hypotheses at random, `
    + `without reading the Lean proof. A check marked <em>proved in Lean</em> also has a machine-checked `
    + `proof; one marked <em>checked numerically</em> has only this evidence.`;
}

function renderUnproved() {
  $("#unproved").innerHTML = UNPROVED.map(u =>
    `<details class="thm"><summary><span class="nm">${u.claim}</span>`
    + `${badge("unproved")}</summary><div class="doc" style="padding:8px 12px 12px">${u.why}</div>`
    + `</details>`).join("");
}

function renderBrowser() {
  const files = [...new Set(THMS.map(t => t.file))];
  const on = new Set(files);
  const bar = $("#thmfilters");
  const q = document.createElement("input");
  q.type = "search";
  q.placeholder = `search ${THMS.length} declarations`;
  bar.appendChild(q);
  const redraw = () => {
    const needle = (q.value || "").toLowerCase();
    const list = THMS.filter(t => on.has(t.file)
      && (!needle || t.name.toLowerCase().includes(needle)
          || t.src.toLowerCase().includes(needle)
          || (t.doc || "").toLowerCase().includes(needle)));
    $("#thmcount").textContent = `${list.length} of ${THMS.length} shown`;
    $("#thmlist").innerHTML = list.map(t =>
      `<details class="thm"><summary><span class="nm">${t.name}</span>`
      + `<span class="st st-lean">${t.kind}</span>`
      + `<span class="fl">${t.file}:${t.line}</span></summary>`
      + (t.doc ? `<div class="doc">${t.doc.replace(/</g, "&lt;")}</div>` : "")
      + (VER_BY_NAME[t.name] ? `<div class="live" style="color:var(--dim)">numeric check: `
          + VER_BY_NAME[t.name].map(v => `${v.claim} \u2014 ${v.pass ? "pass" : "FAIL"}`).join("; ")
          + `</div>` : "")
      + `<pre data-src="${t.file}" data-line="${t.line}">${hl(t.src)}</pre></details>`).join("");
    wirePre($("#thmlist"));
  };
  for (const f of files) {
    const b = document.createElement("button");
    b.textContent = f.replace("Dopa/", "");
    b.className = "on";
    b.onclick = () => {
      on.has(f) ? on.delete(f) : on.add(f);
      b.classList.toggle("on", on.has(f));
      redraw();
    };
    bar.appendChild(b);
  }
  q.addEventListener("input", redraw);
  redraw();
}

/* ------------------------------------------------------------- wire up */
buildControls();
applyPreset("best");
renderProvenance();
renderVerification();
renderUnproved();
renderBrowser();

$("#run").onclick = (e) => { running = !running; e.target.textContent = running ? "Pause" : "Run"; };
$("#reset").onclick = () => {
  state = Object.fromEntries(E.STATE_KEYS.map(k => [k, CFG.initial[k]]));
  t = 0; HIST.forEach(h => h.length = 0); hT.length = 0;
};
$("#settle").onclick = () => {
  const p = { ...E.makeParams(CFG, KNOBS), fire: FIRE_OPT.tonicHz };
  state = E.relax(p, state, 20000, 0.05);
  HIST.forEach(h => h.length = 0); hT.length = 0;
};
$("#speed").oninput = (e) => { speed = +e.target.value; $("#speedv").textContent = speed + "×"; };
$("#fluxtoggle").onclick = (e) => {
  showFlux = !showFlux; e.target.classList.toggle("on", showFlux);
};
$("#fluxtoggle").classList.add("on");

/* a sanity check the page itself reports, rather than hiding */
const badNames = [...new Set(Object.values(GOVERNS).flat())].filter(n => !BY_NAME[n]);
if (badNames.length) {
  $("#selfcheck").innerHTML = `<b>Page bug:</b> these names are wired into the diagram but are not `
    + `in the extracted Lean sources: <code>${badNames.join("</code> <code>")}</code>.`;
  $("#selfcheck").style.display = "block";
}
$("#decls").textContent = THMS.length;
$("#thmtotal").textContent = THMS.length;

requestAnimationFrame(tick);
