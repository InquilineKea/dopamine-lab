/* oxui.js — the 2D oxidant layer's interface.
 *
 * Reads the running kinetic model through BUS and never writes to it. The
 * solver itself is in ox.js and is shared with src/ox_checks.mjs, so what runs
 * here is the same code the checks exercise.
 */
import * as OX from "./ox.js";
import { BUS } from "./bus.js";

const $ = s => document.querySelector(s);
const fmt = (x, n = 3) => {
  if (!Number.isFinite(x)) return "—";
  if (x === 0) return "0";
  const a = Math.abs(x);
  if (a >= 1e5 || a < 1e-3) return x.toExponential(n - 1);
  return x.toFixed(Math.max(0, n - 1 - Math.floor(Math.log10(a))));
};

let OXP = null, OXV = null;
let P = null;                 // live parameter values, slider-modified
let geo = null, raster = null, field = null, src = null, objects = null;
let dtS = 0, resid = 1, settled = false, stepsDone = 0;
let hx = 0.2, mode = "steady", burstT = 0;
let cellType = "terminal", pathway = "d1";
let dopSol = null;              // the solved dopamine field, per µM outside
let hSolver = null;             // resumable steady solver, for the 10 nm zoom
let prevH = null;               // scratch for the convergence test, reused
let pinned = null, lastDrive = { maoFlux: 0, cdaConc: 0 }, driveRev = -1;
let tool = "move", dragging = null;

/* ------------------------------------------------------------- controls */
const SLIDERS = [
  { k: "prx", label: "peroxiredoxin", min: 0, max: 60, step: 0.5, unit: "µM",
    hint: "Huang &amp; Sikes measured this as the dominant sink. Drop it and watch what happens." },
  { k: "gshTotal", label: "glutathione pool", min: 0, max: 6000, step: 50, unit: "µM",
    hint: "Astrocytes hold about 8 mM; neurons much less, and nobody I read gives a number." },
  { k: "catalase", label: "catalase", min: 0, max: 0.5, step: 0.005, unit: "µM",
    hint: "Neurons have very little. The default is 1/4470 of the peroxiredoxin capacity." },
  { k: "fePool", label: "iron in each labile pool", min: 0, max: 100, step: 1, unit: "µM",
    hint: "Calcein gives 2 to 3 µM averaged over the cell; these pools concentrate it." },
  { k: "nmRedoxFraction", label: "neuromelanin iron that cycles", min: 0, max: 0.05, step: 0.0005, unit: "",
    hint: "Pigment holds iron at millimolar density. This is the share free to run Fenton." },
  { k: "kAutox", label: "dopamine autoxidation", min: 0, max: 2.4e-3, step: 2e-5, unit: "s⁻¹",
    hint: "Herrera's pH 7.4 figure is 2.33e-3. The default is 100× lower; see the disagreements." },
  { k: "maoMitoFraction", label: "MAO held on the mitochondria", min: 0, max: 1, step: 0.02, unit: "",
    hint: "At 0 the same total flux is spread evenly, which is the well-mixed model." },
  { k: "pMembrane", label: "plasma membrane permeability", min: 0, max: 300, step: 2, unit: "µm/s",
    hint: "How fast peroxide leaks out of the cell altogether." },
];
/* Shown only on the medium spiny neuron and the spine zoom. Every one of these
 * is geometry, so moving it rebuilds the cell rather than a rate constant. */
const MSN_SLIDERS = [
  { k: "spineHeadDia", label: "spine head width", min: 0.2, max: 1.2, step: 0.02, unit: "µm",
    hint: "Jędrzejewska-Szmek's striatal model uses 0.5 µm. Wilson 1983 found head size varies "
        + "continuously, and I could not get his numbers out of the paper." },
  { k: "spineHeadLen", label: "spine head depth", min: 0.05, max: 1.2, step: 0.01, unit: "µm",
    hint: "The one that matters most. At 0.5 µm the head is 1.18 peroxide diffusion lengths deep, "
        + "so it attenuates itself about as hard as the neck attenuates it." },
  { k: "spineNeckDia", label: "neck width", min: 0.04, max: 0.8, step: 0.01, unit: "µm",
    hint: "0.12 µm in the same model. Widening it past the head's own width barely helps." },
  { k: "spineNeckLen", label: "neck length", min: 0.02, max: 1.5, step: 0.01, unit: "µm",
    hint: "0.5 µm. Shortening it alone never gets the head past about a fifth of the shaft." },
  { k: "msnSpineDensity", label: "spines per µm of dendrite", min: 0.1, max: 2, step: 0.02, unit: "/µm",
    hint: "Gagnon 2017 measured 6.4 per 10 µm on D1 cells and 6.6 on D2." },
  { k: "pUptake2", label: "uptake-2 permeability", min: 0, max: 0.5, step: 0.005, unit: "µm/s",
    hint: "The least certain number here. Because uptake-2 cannot saturate at these "
        + "concentrations it sets the level and nothing else: no shape, no ratio." },
  { k: "edaRest", label: "dopamine outside the cell", min: 0, max: 2, step: 0.01, unit: "µM",
    hint: "0.04 µM at rest. An MSN makes none of its own, so this is the only source there is." },
];
/* the sliders that change the iron map rather than only a rate constant */
const RERASTER = new Set(["fePool", "nmRedoxFraction"]);
const REGEOM = new Set(MSN_SLIDERS.filter(s => s.k !== "pUptake2" && s.k !== "edaRest").map(s => s.k));

/* D1 and D2 projection neurons, from Gagnon 2017. Only two of their numbers
 * are things a cross-section can carry; their big finding, that D1 cells have
 * half again the total dendritic length, is a whole-cell property. */
const PATHWAY = {
  d1: { somaDia: 14.3, spineDensity: 0.64 },
  d2: { somaDia: 15.0, spineDensity: 0.66 },
};

const usingUptake = () => cellType !== "terminal";

function buildOxControls() {
  const list = usingUptake() ? SLIDERS.concat(MSN_SLIDERS) : SLIDERS;
  $("#oxsliders").innerHTML = list.map(s =>
    `<div class="ctl"><label for="ox_${s.k}">${s.label}`
    + `<b id="oxv_${s.k}">${fmt(P[s.k])}${s.unit ? " " + s.unit : ""}</b></label>`
    + `<input id="ox_${s.k}" type="range" min="${s.min}" max="${s.max}" step="${s.step}" value="${P[s.k]}">`
    + `<div class="hint">${s.hint}</div></div>`).join("");
  for (const s of list) {
    const el = $("#ox_" + s.k);
    el.addEventListener("input", () => {
      // A range input cannot hand back anything but a number, but the model is
      // downstream of this and one NaN would silently blank every map, so the
      // old value stands if the new one is not finite.
      const v = +el.value;
      if (!Number.isFinite(v)) return;
      P[s.k] = v;
      $("#oxv_" + s.k).textContent = `${fmt(P[s.k])}${s.unit ? " " + s.unit : ""}`;
      if (REGEOM.has(s.k)) rebuild(true); else invalidate(RERASTER.has(s.k));
    });
  }
}

function resetParams() {
  P = Object.fromEntries(OXP.params.map(q => [q.key, q.value]));
}

/* -------------------------------------------------------------- solving */
/* Geometry options for whichever cell is on screen. Every spine dimension is a
 * live parameter, so the picture follows the sliders. */
function geomOpts() {
  if (cellType === "msn") return {
    hx, cellType, somaDia: PATHWAY[pathway].somaDia,
    spineDensity: P.msnSpineDensity, shaftDia: P.msnShaftDia,
    headDia: P.spineHeadDia, headLen: P.spineHeadLen,
    neckDia: P.spineNeckDia, neckLen: P.spineNeckLen,
  };
  if (cellType === "spine") return {
    // The zoom exists to resolve the neck, so the grid follows the neck rather
    // than the grid selector: a dozen voxels across it, and never so fine that
    // the window stops fitting in a browser.
    cellType, hx: Math.max(0.0025, Math.min(0.01, P.spineNeckDia / 12)), nSpines: 3, maxWidth: 4,
    spineDensity: P.msnSpineDensity, shaftDia: P.msnShaftDia,
    headDia: P.spineHeadDia, headLen: P.spineHeadLen,
    neckDia: P.spineNeckDia, neckLen: P.spineNeckLen,
  };
  return { hx };
}

/* Build the sources. A terminal makes its own dopamine, so its sources come
 * from the kinetic model's MAO flux. An MSN makes none: everything starts with
 * dopamine arriving from outside and being taken up, so the dopamine field is
 * solved first and the peroxide sources follow from it voxel by voxel. */
function buildSrc() {
  if (!usingUptake()) return OX.buildSources(geo, raster, P, lastDrive);
  const maoRate = lastDrive.cdaConc > 0 ? lastDrive.maoFlux / lastDrive.cdaConc : P.kMaoA;
  const u = OX.buildUptakeSources(geo, raster, P, { eda: P.edaRest, maoRate });
  /* Cytosolic dopamine is held well-mixed, which is sweeps: 0. Dopamine's own
   * diffusion length is 326 um against a 40 um cell, so the solved field
   * departs from uniform by 0.18% and holding it uniform is within 0.23% of
   * the solved one everywhere. Sweeping it instead costs 2.4 s per slider
   * move, for 0.04 percentage points. Check 22 is the measurement. */
  dopSol = OX.solveDopamine(geo, raster, P, u, { sweeps: 0, tol: 0 });
  OX.applyDopamine(field, geo, raster, dopSol, P.edaRest);
  return u;
}

function rebuild(regrid) {
  const want = geomOpts();
  if (regrid || !geo || geo.cellType !== cellType || Math.abs(geo.hx - want.hx) > 1e-9) {
    geo = OX.makeGeometry(want);
    field = null;
  }
  if (!objects || objects.cellType !== cellType) {
    objects = { ...OX.defaultObjects(cellType), cellType };
  }
  raster = OX.rasterize(geo, objects, P);
  if (!field || field.H.length !== geo.nx * geo.ny) {
    field = OX.makeField(geo, raster, P);
    OX.initField(field, geo, raster, P);
    if (mode === "burst") burstT = 0;
  }
  src = buildSrc();
  dtS = OX.stableDt(geo, P, { uptake: usingUptake() });
  hSolver = null;
  settled = false; resid = 1; stepsDone = 0;
}

/* a parameter moved: keep the current field as the starting guess and let it
 * relax again, so the map visibly moves instead of flashing. */
function invalidate(reraster) {
  if (reraster) raster = OX.rasterize(geo, objects, P);
  src = buildSrc();
  dtS = OX.stableDt(geo, P, { uptake: usingUptake() });
  hSolver = null;
  settled = false; resid = 1; stepsDone = 0;
}

/* Advance the field inside a frame's time budget. Never blocks the page: a
 * finer grid just takes more frames to settle, and the map shows it settling. */
function advance(budgetMs) {
  if (!field) return;
  const t0 = performance.now();
  let n = 0;
  /* The spine zoom runs on a 10 nm grid, where the stable explicit step is
   * about 30 ns and settling would take a hundred thousand of them. Solve the
   * steady state directly instead: one pass, and the map is right. Burst mode
   * is a time course by definition, so it still marches. */
  if (mode === "steady" && cellType === "spine") {
    if (settled) return;
    if (!hSolver) hSolver = OX.steadyHSolver(geo, raster, P, src);
    while (performance.now() - t0 < budgetMs) {
      resid = hSolver.sweep(25, 1e-10);
      if (resid < 1e-10 || hSolver.sweeps > 40000) { settled = true; break; }
    }
    field.H = hSolver.H;
    stepsDone = hSolver.sweeps;
    return;
  }
  if (mode === "burst") {
    while (performance.now() - t0 < budgetMs && burstT < 2.0) {
      OX.step(field, geo, raster, P, src, dtS); burstT += dtS; n++;
    }
    stepsDone += n;
    return;
  }
  /* The convergence test compares against the field 40 steps ago, so it needs
   * a copy of it. On the MSN that is a 256,000-voxel array: allocating a fresh
   * one every 40 steps meant two megabytes of garbage per batch and thousands
   * of batches per settle, which is enough to run a tab out of memory. Keep
   * one buffer and refill it. */
  if (!prevH || prevH.length !== field.H.length) prevH = new Float64Array(field.H.length);
  while (!settled && performance.now() - t0 < budgetMs) {
    prevH.set(field.H);
    for (let i = 0; i < 40; i++) OX.step(field, geo, raster, P, src, dtS);
    stepsDone += 40; n += 40;
    let num = 0, den = 1e-30;
    for (let k = 0; k < field.H.length; k++) {
      num = Math.max(num, Math.abs(field.H[k] - prevH[k]));
      den = Math.max(den, Math.abs(field.H[k]));
    }
    resid = num / den;
    if (resid < 1e-9) settled = true;
    if (stepsDone > 2e6) settled = true;
  }
}

/* --------------------------------------------------------------- colour */
/* Two ramps, both dark-background. Peroxide is cool, damage is hot, so the two
 * maps are never confused for each other at a glance. */
function rampH(u) {                       // 0..1 -> rgb
  const stops = [[8,14,26],[16,54,92],[22,108,140],[72,170,160],[186,224,200]];
  return lerpStops(stops, u);
}
function rampD(u) {
  const stops = [[14,10,14],[62,18,46],[124,28,52],[188,70,30],[240,170,60]];
  return lerpStops(stops, u);
}
function lerpStops(st, u) {
  // A flat map (the spine zoom makes no hydroxyl at all, having no iron in it)
  // gives a zero-width colour scale and a 0/0 above. Paint it as the floor
  // rather than letting NaN reach the pixels.
  if (!Number.isFinite(u)) u = 0;
  u = Math.max(0, Math.min(1, u));
  const x = u * (st.length - 1), i = Math.min(st.length - 2, Math.floor(x)), f = x - i;
  return [0, 1, 2].map(c => Math.round(st[i][c] + f * (st[i + 1][c] - st[i][c])));
}

function drawField(canvas, values, ramp, scale, logScale) {
  const cv = canvas, cx = cv.getContext("2d");
  const W = cv.width, H = cv.height;
  const img = cx.createImageData(geo.nx, geo.ny);
  const lo = logScale ? Math.log10(Math.max(1e-30, scale.lo)) : scale.lo;
  const hi = logScale ? Math.log10(Math.max(1e-29, scale.hi)) : scale.hi;
  for (let k = 0; k < geo.nx * geo.ny; k++) {
    const o = k * 4;
    if (raster.mask[k] === OX.OUTSIDE) { img.data[o + 3] = 0; continue; }
    let v = values[k];
    if (logScale) v = Math.log10(Math.max(1e-30, v));
    const u = hi > lo ? (v - lo) / (hi - lo) : 0;
    const c = ramp(u);
    img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
  }
  // nearest-neighbour upscale, so a voxel reads as a voxel and nobody mistakes
  // interpolation for resolution
  const off = document.createElement("canvas");
  off.width = geo.nx; off.height = geo.ny;
  off.getContext("2d").putImageData(img, 0, 0);
  cx.clearRect(0, 0, W, H);
  cx.imageSmoothingEnabled = false;
  cx.drawImage(off, 0, 0, W, H);
}

/* ------------------------------------------------------------- geometry */
function toPx(cv, x, y) { return [x / geo.w * cv.width, y / geo.h * cv.height]; }
function toUm(cv, px, py) { return [px / cv.width * geo.w, py / cv.height * geo.h]; }

function drawOverlay(cv) {
  const cx = cv.getContext("2d");
  const sx = cv.width / geo.w;
  cx.lineWidth = 1.25;
  // mitochondria
  for (const m of objects.mito) {
    const [px, py] = toPx(cv, m.x, m.y);
    cx.save();
    cx.translate(px, py); cx.rotate(m.rot || 0);
    cx.beginPath();
    const a = m.rx * sx, b = m.ry * sx;
    cx.ellipse(0, 0, a, b, 0, 0, Math.PI * 2);
    cx.strokeStyle = "rgba(255,210,120,0.95)"; cx.stroke();
    cx.fillStyle = "rgba(255,190,90,0.13)"; cx.fill();
    cx.restore();
  }
  // iron pools
  for (const f of objects.iron) {
    const [px, py] = toPx(cv, f.x, f.y);
    cx.beginPath(); cx.arc(px, py, Math.max(3, f.r * sx), 0, Math.PI * 2);
    cx.strokeStyle = f.kind === "nuclear" ? "rgba(255,120,160,0.95)" : "rgba(255,110,90,0.95)";
    cx.stroke();
    cx.fillStyle = "rgba(255,110,90,0.18)"; cx.fill();
  }
  // neuromelanin
  for (const g of objects.nm) {
    const [px, py] = toPx(cv, g.x, g.y);
    cx.beginPath(); cx.arc(px, py, Math.max(3, g.r * sx), 0, Math.PI * 2);
    cx.fillStyle = "rgba(40,30,30,0.72)"; cx.fill();
    cx.strokeStyle = "rgba(190,170,160,0.8)"; cx.stroke();
  }
  // a 2 um scale bar
  cx.strokeStyle = "rgba(235,238,245,0.85)"; cx.lineWidth = 2;
  cx.beginPath();
  cx.moveTo(cv.width - 12 - 2 * sx, cv.height - 12);
  cx.lineTo(cv.width - 12, cv.height - 12);
  cx.stroke();
  cx.fillStyle = "rgba(235,238,245,0.85)";
  cx.font = "11px ui-monospace, monospace";
  cx.fillText("2 µm", cv.width - 12 - 2 * sx, cv.height - 17);
}

/* The sentence in the note above the maps states both diffusion lengths and the
 * protein share of the scavenging. All three are computed, never typed in, so
 * they move if a constant is corrected. */
function fillHeadline() {
  const L = OX.lengths(P);
  const share = P.kOhProtein * P.proteinResidues / L.ohSink;
  $("#oxLh").textContent = `${L.h2o2Len.toFixed(2)} µm`;
  $("#oxLoh").textContent = `${(L.ohLen * 1000).toFixed(1)} nm, with a lifetime of `
    + `${(L.ohTau * 1e9).toFixed(2)} ns`;
  $("#oxProtShare").textContent = `${(100 * share).toFixed(1)}%`;
}

/* ------------------------------------------------- the to-scale picture */
function drawScalePanel() {
  const cv = $("#oxscale"); if (!cv) return;
  const cx = cv.getContext("2d"), W = cv.width, H = cv.height;
  const L = OX.lengths(P);
  cx.clearRect(0, 0, W, H);
  cx.font = "12px ui-monospace, monospace";

  // left half: 2 um across, at the map's own scale
  const halfW = W / 2 - 14;
  const span = 2.0;                                  // µm across the left panel
  const s = halfW / span;
  const cx0 = 8 + halfW / 2, cy0 = H / 2 + 6;
  cx.strokeStyle = "rgba(120,140,170,0.35)";
  cx.strokeRect(8, 20, halfW, H - 34);
  // H2O2 diffusion length as a disc
  cx.beginPath(); cx.arc(cx0, cy0, L.h2o2Len * s, 0, Math.PI * 2);
  cx.fillStyle = "rgba(72,170,160,0.30)"; cx.fill();
  cx.strokeStyle = "rgba(140,220,210,0.95)"; cx.lineWidth = 1.5; cx.stroke();
  // HO. diffusion length at the same scale
  const rOh = L.ohLen * s;
  cx.beginPath(); cx.arc(cx0, cy0, Math.max(rOh, 0.35), 0, Math.PI * 2);
  cx.fillStyle = "rgba(240,170,60,1)"; cx.fill();
  cx.fillStyle = "rgba(200,212,230,0.95)";
  cx.fillText("at the map's scale", 10, 14);
  cx.fillStyle = "rgba(140,220,210,0.95)";
  cx.fillText(`H₂O₂  ${L.h2o2Len.toFixed(2)} µm`, 12, H - 22);
  cx.fillStyle = "rgba(240,170,60,1)";
  cx.fillText(`HO·  ${(L.ohLen * 1000).toFixed(1)} nm  (${rOh.toFixed(3)} px)`, 12, H - 8);

  // right half: 20 nm across, the hydroxyl's own scale
  const x1 = W / 2 + 6;
  cx.strokeStyle = "rgba(120,140,170,0.35)"; cx.lineWidth = 1;
  cx.strokeRect(x1, 20, halfW, H - 34);
  const pr = OX.ohProfile(P, { rMaxNm: 20, nR: 240 });
  // reacted fraction against radius
  cx.beginPath();
  pr.points.forEach((q, i) => {
    const px = x1 + (q.r / 20) * halfW;
    const py = (H - 14) - q.cum * (H - 40);
    i ? cx.lineTo(px, py) : cx.moveTo(px, py);
  });
  cx.strokeStyle = "rgba(240,170,60,0.95)"; cx.lineWidth = 1.75; cx.stroke();
  // one voxel of the map, for comparison: 200 nm, ten times off the right edge
  cx.fillStyle = "rgba(200,212,230,0.95)";
  cx.fillText("the same radical, 20 nm across", x1 + 2, 14);
  cx.fillStyle = "rgba(160,175,200,0.9)";
  cx.fillText("fraction already reacted", x1 + 4, H - 22);
  const r999 = (pr.points.find(q => q.cum >= 0.999) || { r: 20 }).r;
  cx.fillStyle = "rgba(240,170,60,1)";
  cx.fillText(`99.9% by ${r999.toFixed(1)} nm`, x1 + 4, H - 8);
}

/* -------------------------------------------------------------- readout */
function renderOxReadout() {
  const s = OX.summarise(field, geo, raster, P, src);
  const b = OX.budget(field, geo, raster, P, src);
  const L = s.lengths;
  const pm = x => (x * 1e6);
  const rows = [
    ["mean cytosolic H₂O₂", `${fmt(pm(s.meanH))} pM`],
    ["peak H₂O₂, at the mitochondria", `${fmt(pm(s.maxH))} pM`],
    ["lowest H₂O₂, farthest from a source", `${fmt(pm(s.minH))} pM`],
    ["peroxide gradient across the cell", `${fmt(s.maxH / Math.max(1e-30, s.minH), 3)}×`],
    ["mean superoxide", `${fmt(pm(s.meanS))} pM`],
    ["hydroxyl radicals made", `${fmt(s.ohTotal)} per second in this slice`],
    ["→ hitting protein", `${fmt(s.ohTotal * s.branching.protein)} /s`],
    ["→ hitting lipid", `${fmt(s.ohTotal * s.branching.lipid)} /s`],
    ["→ hitting DNA", `${fmt(s.dnaHitsPerSecond)} /s, i.e. one every ${fmt(1 / Math.max(1e-30, s.dnaHitsPerSecond), 3)} s`],
    ["→ quenched by glutathione", `${fmt(s.ohTotal * s.branching.gsh)} /s`],
  ];
  $("#oxread").innerHTML = rows.map(r =>
    `<tr><td>${r[0]}</td><td class="num">${r[1]}</td></tr>`).join("");

  const pc = x => `${(100 * x / Math.max(1e-30, b.loss)).toFixed(2)}%`;
  $("#oxbudget").innerHTML =
    `<tr><td>MAO, on the mitochondrial surface</td><td class="num">${fmt(b.prod)} µM/s</td></tr>`
  + `<tr><td>superoxide dismutated to H₂O₂</td><td class="num">${fmt(b.sodIn)} µM/s</td></tr>`
  + `<tr><td>peroxiredoxin</td><td class="num">${fmt(b.prx)} µM/s</td><td class="footnote">${pc(b.prx)}</td></tr>`
  + `<tr><td>glutathione peroxidase</td><td class="num">${fmt(b.gpx)} µM/s</td><td class="footnote">${pc(b.gpx)}</td></tr>`
  + `<tr><td>catalase</td><td class="num">${fmt(b.cat)} µM/s</td><td class="footnote">${pc(b.cat)}</td></tr>`
  + `<tr><td>Fenton, consumed making HO·</td><td class="num">${fmt(b.fenton)} µM/s</td><td class="footnote">${pc(b.fenton)}</td></tr>`
  + `<tr><td>escaped across the plasma membrane</td><td class="num">${fmt(b.memb)} µM/s</td><td class="footnote">${pc(b.memb)}</td></tr>`
  + `<tr><td><b>in minus out</b></td><td class="num">${fmt(b.inTotal - b.loss)} µM/s</td>`
  + `<td class="footnote">${(100 * b.residual).toExponential(1)}% of the throughput</td></tr>`;

  $("#oxstate").innerHTML =
    (mode === "burst"
      ? `burst, t = ${burstT.toFixed(3)} s`
      : settled ? `settled, residual ${resid.toExponential(1)}`
                : `settling, residual ${resid.toExponential(1)}`)
    + ` · grid ${geo.nx}×${geo.ny} at ${geo.hx} µm · dt ${dtS.toExponential(2)} s`
    + ` · ${s.cytoVox} voxels inside the cell`
    + ` · L(H₂O₂) ${L.h2o2Len.toFixed(3)} µm, L(HO·) ${(L.ohLen * 1000).toFixed(2)} nm`;
}

/* ----------------------------------------------------------- the frame */
function hydroxylMap() {
  // the hydroxyl is not a field. What is mapped is the damage rate it causes
  // in each voxel, which is the Fenton rate there, because every radical
  // reacts within about a nanometre of where it is born.
  const n = geo.nx * geo.ny, out = new Float64Array(n);
  for (let k = 0; k < n; k++) out[k] = field.oh[k] * OX.MOL_PER_UM3 * (P.sliceThickness || 0.5) * geo.hx * geo.hx;
  return out;                              // radicals per second per voxel
}

function scaleFor(values) {
  if (pinned) return pinned;
  let lo = Infinity, hi = -Infinity;
  for (let k = 0; k < values.length; k++) {
    if (raster.mask[k] === OX.OUTSIDE) continue;
    const v = values[k];
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
  // Keep the span wide enough that a log scale can take its logarithm: a
  // decade, not an epsilon, since the damage map is drawn logarithmically.
  return { lo, hi: hi > lo ? hi : Math.max(lo * 10, lo + 1e-24) };
}

let frame = 0;
function oxTick() {
  // follow the kinetic model
  if (BUS.diag && BUS.rev !== driveRev) {
    driveRev = BUS.rev;
    const mao = BUS.diag.fluxes.MAO, cda = BUS.state.cda;
    if (Math.abs(mao - lastDrive.maoFlux) > 1e-9 * Math.max(1e-9, mao)
     || Math.abs(cda - lastDrive.cdaConc) > 1e-6 * Math.max(1e-6, cda)) {
      lastDrive = { maoFlux: mao, cdaConc: cda };
      if (geo) { src = buildSrc(); hSolver = null; settled = false; resid = 1; }
    }
  }
  if (geo) {
    advance(12);
    if (frame % 2 === 0) {
      const hs = scaleFor(field.H);
      drawField($("#oxmapH"), field.H, rampH, hs, false);
      drawOverlay($("#oxmapH"));
      const dm = hydroxylMap();
      drawField($("#oxmapD"), dm, rampD, scaleFor(dm), true);
      drawOverlay($("#oxmapD"));
      $("#oxscaleH").textContent =
        `${fmt(hs.lo * 1e6)} – ${fmt(hs.hi * 1e6)} pM`;
    }
    if (frame % 6 === 0) { renderOxReadout(); drawScalePanel(); }
  }
  frame++;
  requestAnimationFrame(oxTick);
}

/* ---------------------------------------------------------- interaction */
function hitTest(cv, px, py) {
  const [x, y] = toUm(cv, px, py);
  const sx = cv.width / geo.w;
  for (const list of [["nm", objects.nm], ["iron", objects.iron], ["mito", objects.mito]]) {
    for (const o of list[1]) {
      const r = list[0] === "mito" ? Math.max(o.rx, o.ry, 6 / sx) : Math.max(o.r, 6 / sx);
      if ((o.x - x) ** 2 + (o.y - y) ** 2 < r * r) return { kind: list[0], o };
    }
  }
  return null;
}

function wireCanvas(cv) {
  cv.addEventListener("pointerdown", ev => {
    const r = cv.getBoundingClientRect();
    const px = (ev.clientX - r.left) * cv.width / r.width;
    const py = (ev.clientY - r.top) * cv.height / r.height;
    const [x, y] = toUm(cv, px, py);
    if (tool === "move") {
      const h = hitTest(cv, px, py);
      if (h) { dragging = h; cv.setPointerCapture(ev.pointerId); }
      return;
    }
    if (geo.mask[Math.floor(y / geo.hx) * geo.nx + Math.floor(x / geo.hx)] === OX.OUTSIDE) return;
    if (tool === "addMito") objects.mito.push({ x, y, rx: 0.55, ry: 0.21, rot: 0 });
    if (tool === "addIron") objects.iron.push({ x, y, r: 0.35, kind: "labile" });
    if (tool === "addNM") objects.nm.push({ x, y, r: 0.55 });
    if (tool === "remove") {
      const h = hitTest(cv, px, py);
      if (h) {
        const arr = h.kind === "mito" ? objects.mito : h.kind === "iron" ? objects.iron : objects.nm;
        arr.splice(arr.indexOf(h.o), 1);
      }
    }
    invalidate(true);
  });
  cv.addEventListener("pointermove", ev => {
    if (!dragging) return;
    const r = cv.getBoundingClientRect();
    const px = (ev.clientX - r.left) * cv.width / r.width;
    const py = (ev.clientY - r.top) * cv.height / r.height;
    const [x, y] = toUm(cv, px, py);
    const i = Math.floor(x / geo.hx), j = Math.floor(y / geo.hx);
    if (i < 0 || j < 0 || i >= geo.nx || j >= geo.ny) return;
    if (geo.mask[j * geo.nx + i] === OX.OUTSIDE) return;
    dragging.o.x = x; dragging.o.y = y;
    invalidate(true);
  });
  const end = ev => { if (dragging) { dragging = null; invalidate(true); } };
  cv.addEventListener("pointerup", end);
  cv.addEventListener("pointercancel", end);
}

/* ------------------------------------------------------- static tables */
function renderOxProvenance() {
  const order = { measured: 0, derived: 1, model: 2, estimate: 3 };
  const ps = [...OXP.params].sort((a, b) =>
    (order[a.source] - order[b.source]) || a.key.localeCompare(b.key));
  const refs = OXP.refs || {};
  $("#oxprov tbody").innerHTML = ps.map(p => {
    const r = refs[p.ref];
    const cite = r
      ? `<a href="${r.doi}" target="_blank" rel="noopener">${r.short}</a>`
        + `<div class="footnote">${r.pmid ? "PMID " + r.pmid : r.cite.slice(0, 60)}</div>`
      : "—";
    const inM = p.from_M != null
      ? `<div class="footnote">as published: ${fmt(p.from_M, 3)}</div>` : "";
    return `<tr><td><code>${p.key}</code><div class="footnote">${p.label}</div></td>`
      + `<td class="num">${fmt(p.value, 4)}${inM}</td><td class="footnote">${p.unit}</td>`
      + `<td><span class="srcbadge src-${p.source}">${p.source}</span></td>`
      + `<td>${cite}</td><td class="footnote">${(p.note || "").replace(/</g, "&lt;")}</td></tr>`;
  }).join("");
  const counts = {};
  for (const p of OXP.params) counts[p.source] = (counts[p.source] || 0) + 1;
  $("#oxprovcount").innerHTML =
    `<b>${counts.measured || 0} of ${OXP.params.length}</b> of the oxidant parameters rest on a `
  + `measurement in a paper, ${counts.derived || 0} are derived from one, `
  + `${counts.model || 0} are modelling choices and ${counts.estimate || 0} are my estimates. `
  + `The estimates are concentrated in the iron, which is the least well measured part of this.`;
}

function renderOxVerification() {
  $("#oxverif tbody").innerHTML = OXV.map(v =>
    `<tr><td style="color:${v.pass ? "var(--proved)" : "var(--bad)"}">${v.pass ? "holds" : "FAILS"}</td>`
    + `<td>${v.claim}</td><td class="footnote">${v.result}`
    + (v.err != null ? ` <b>(worst error ${(+v.err).toExponential(2)})</b>` : "")
    + (v.note ? `<div class="footnote">${v.note}</div>` : "") + `</td></tr>`).join("");
  const n = OXV.filter(v => v.pass).length;
  $("#oxverifcount").innerHTML =
    `<b>${n} of ${OXV.length}</b> checks hold. They run in Node against the same `
  + `<code>ox.js</code> this page is running, from <code>src/ox_checks.mjs</code>, and the `
  + `numbers above are pasted from that run, not retyped.`;
}

/* ------------------------------------------------------------- startup */
export async function initOx() {
  [OXP, OXV] = await Promise.all([
    fetch("data/oxparams.json").then(r => r.json()),
    fetch("data/oxverify.json").then(r => r.json()),
  ]);
  resetParams();
  // Until the kinetic model above publishes its first frame, drive the maps
  // with the resting flux it is known to settle to, so nothing ever paints an
  // empty cell. One frame later this is replaced by the live value.
  lastDrive = { maoFlux: P.maoFluxDefault, cdaConc: P.cdaDefault };
  objects = null;
  rebuild(true);
  buildOxControls();
  renderOxProvenance();
  renderOxVerification();
  wireCanvas($("#oxmapH"));
  wireCanvas($("#oxmapD"));
  fillHeadline();

  // Only the buttons that carry a data-tool are tools. Reset and the colour-scale
  // pin sit in the same row and must not clear the active tool when pressed.
  const toolBtns = [...document.querySelectorAll("#oxtools button")].filter(b => b.dataset.tool);
  for (const b of toolBtns) {
    b.addEventListener("click", () => {
      tool = b.dataset.tool;
      for (const o of toolBtns) o.classList.toggle("on", o === b);
    });
  }
  const allTools = [...document.querySelectorAll("#oxtools button")].filter(b => b.dataset.tool);
  $("#oxcell").addEventListener("change", e => {
    cellType = e.target.value;
    $("#oxpathwrap").style.display = cellType === "msn" ? "" : "none";
    // the spine zoom has no iron and no neuromelanin to place, and its own grid
    for (const b of allTools) b.disabled = cellType === "spine" && b.dataset.tool !== "move";
    $("#oxgrid").disabled = cellType === "spine";
    objects = null;
    rebuild(true); buildOxControls(); fillHeadline();
  });
  $("#oxpathway").addEventListener("change", e => { pathway = e.target.value; rebuild(true); });
  $("#oxgrid").addEventListener("change", e => { hx = +e.target.value; rebuild(true); });
  $("#oxmode").addEventListener("change", e => {
    mode = e.target.value;
    field = null; rebuild(false);
  });
  $("#oxpin").addEventListener("click", () => {
    pinned = pinned ? null : scaleFor(field.H);
    $("#oxpin").textContent = pinned ? "unpin the colour scale" : "pin the colour scale";
  });
  $("#oxreset").addEventListener("click", () => {
    resetParams(); objects = null; pinned = null;
    $("#oxpin").textContent = "pin the colour scale";
    rebuild(true); buildOxControls();
  });
  requestAnimationFrame(oxTick);
}
