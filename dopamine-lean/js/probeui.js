// probeui.js — the instrument layer: probes, then a microscope, on top of the oxidant fields.
//
// Two panels. The first asks what a fluorescent probe inside the cell would actually
// report, given the concentrations the oxidant layer solves for. The second takes a
// field and runs it through a microscope: diffraction, pixels, photons, bleaching.
//
// The experiment the page is built around is the local source: a patch of the cell
// making H2O2 at a known rate, with the model predicting the cloud a camera would see.
// That cloud's width is set by the cell's peroxide sink, which is exactly the number
// the page already disagrees with the literature about. So the picture decides it.

import * as PB from "./probe.js";
import * as OPT from "./optics.js";
import * as OX from "./ox.js";

const $ = s => document.querySelector(s);
const fmt = (x, n = 3) => {
  if (!Number.isFinite(x)) return "n/a";
  const a = Math.abs(x);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return x.toExponential(n - 1);
  return String(Number(x.toPrecision(n)));
};
const commas = x => Number.isFinite(x) ? Math.round(x).toLocaleString("en-US") : "n/a";

let PBP = null;      // probeparams.json
let OXL = null;      // the oxidant layer's own diffusion coefficient and sinks, read from its parameters
let PBV = null;      // probeverify.json
let P = {};          // live parameter values, key -> number
let probe = "hyper7";
let cloud = "model";
let mode = "fraction";
let seed = 12345;
let last = null;     // last computed scene, for redraws without recompute

// ---------------------------------------------------------------- probes

// Each entry is only a label and which parameters to read. No constants live here;
// they are all in probeparams.json with a source and a citation.
const PROBES = {
  hyper7: {
    label: "HyPer7",
    kOx: "pbKoxHyper",
    kRed: "pbKredHyper",
    kInterf: "pbKonooHyper",
    interf: "peroxynitrite",
    kind: "reversible",
    ratio: true,
    note: "Reports the balance between oxidation by H2O2 and reset by thioredoxin, so it has no dissociation constant. Its half point is k_red/k_ox, which is set by how fast the cell resets it, not by the probe's own chemistry."
  },
  rogfp: {
    label: "roGFP2-Orp1",
    kOx: "pbKoxRogfp",
    kRed: "pbKredHyper",
    kInterf: null,
    interf: null,
    kind: "reversible",
    ratio: true,
    note: "Same idea as HyPer7 but 59 times slower, because the rate-limiting step is handing the disulfide from Orp1 across to roGFP2, a transfer neither protein evolved to do."
  },
  boronate: {
    label: "Boronate (e.g. a phenylboronic probe)",
    kOx: "pbKoxBoronate",
    kRed: null,
    kInterf: "pbKonooBoronate",
    interf: "peroxynitrite",
    kind: "irreversible",
    ratio: false,
    note: "Cannot be reset, so it adds up flux rather than reporting a concentration. That makes it the only probe here with a chance at a slow, low signal, and also the one most easily fooled: it prefers peroxynitrite by a factor of about 700,000."
  }
};

// ---------------------------------------------------------------- sliders

const SLIDERS = [
  { k: "pbKredHyper", label: "Thioredoxin reset rate", min: 0.001, max: 0.5, step: 0.001, unit: "1/s",
    hint: "My estimate, and the single most important number on this panel: it sets where every reversible probe's half point sits." },
  { k: "pbProbeConc", label: "Probe concentration", min: 0.05, max: 20, step: 0.05, unit: "uM",
    hint: "More probe means more signal and more competition with peroxiredoxin for the same H2O2." },
  { k: "pbNA", label: "Numerical aperture", min: 0.5, max: 1.49, step: 0.01, unit: "",
    hint: "Water immersion stops near 1.27, oil near 1.49." },
  { k: "pbLambda", label: "Emission wavelength", min: 400, max: 700, step: 1, unit: "nm", hint: "" },
  { k: "pbPixel", label: "Pixel size in the sample", min: 0.02, max: 0.4, step: 0.005, unit: "um",
    hint: "Below the Nyquist line you are oversampling and spending photons for nothing." },
  { k: "pbPhotonsToBleach", label: "Photons per fluorophore before bleaching", min: 1e4, max: 1e6, step: 1e4, unit: "",
    hint: "The hard ceiling on the whole experiment. Spans a decade between dyes and fluorescent proteins." },
  { k: "pbCollection", label: "Photons collected per photon emitted", min: 0.005, max: 0.3, step: 0.005, unit: "",
    hint: "Objective solid angle, filters, mirrors and camera quantum efficiency, all multiplied together." },
  { k: "pbFrames", label: "Frames averaged", min: 1, max: 3000, step: 1, unit: "",
    hint: "Noise falls as the square root of this, and bleaching caps it. The single cheapest thing to change." },
  { k: "pbDwell", label: "Exposure per frame", min: 0.005, max: 2, step: 0.005, unit: "s", hint: "" },
  { k: "pbEmission", label: "Photons emitted per fluorophore per second", min: 100, max: 50000, step: 100, unit: "1/s",
    hint: "Brighter illumination buys signal per frame at exactly the cost of frames before bleaching, so it does not move the total budget." },
  { k: "pbReadNoise", label: "Camera read noise", min: 0, max: 10, step: 0.1, unit: "electrons",
    hint: "A good sCMOS sits near 1.5; a cooled CCD higher; an EMCCD trades it for excess noise instead." },
  { k: "pbSourceRate", label: "Local source strength", min: 0.1, max: 200, step: 0.1, unit: "uM/s",
    hint: "What a chemogenetic oxidase makes inside the spot. Set by how much D-alanine you feed it." },
  { k: "pbSourceRadius", label: "Source spot radius", min: 0.1, max: 3, step: 0.05, unit: "um",
    hint: "Changes how bright the cloud is but, exactly, not its shape." },
  { k: "pbResorufinFloor", label: "Resorufin a plate reader can see", min: 0.002, max: 0.2, step: 0.002, unit: "uM",
    hint: "Decides whether the extracellular assay works. My estimate." },
  { k: "pbSliceDepth", label: "Depth each pixel collects from", min: 0.2, max: 2, step: 0.05, unit: "um",
    hint: "Confocal section or the depth a widefield pixel integrates. Sets how many probe molecules a pixel holds." }
];

function resetParams() {
  P = {};
  for (const row of PBP.params) P[row.key] = row.value;
}

function syncSliders() {
  for (const s of SLIDERS) {
    const el = $("#pb_" + s.k);
    if (el) el.value = String(P[s.k]);
    const v = $("#pbv_" + s.k);
    if (v) v.textContent = fmt(P[s.k]) + (s.unit ? " " + s.unit : "");
  }
}

// ---------------------------------------------------------------- the numbers

// Resting H2O2, and the decay length that goes with it. The page's oxidant layer puts
// resting H2O2 at 3.5 pM with a sink near 2000/s. If the 1-10 nM figure usually quoted
// is right instead, production is the same but the sink has to be smaller in the same
// proportion, so the cloud is sqrt of that proportion wider. That is what makes the
// picture a test rather than an illustration.
const CLOUDS = {
  model: { label: "this model: 3.5 pM at rest", hRest: 3.5e-6 },
  nano1: { label: "1 nM at rest, as usually quoted", hRest: 1e-3 },
  nano10: { label: "10 nM at rest, the high end of that range", hRest: 1e-2 }
};

function scene() {
  const pr = PROBES[probe];
  const kOx = P[pr.kOx];
  const kRed = pr.kRed ? P[pr.kRed] : 0;
  const D = OXL.D;
  const sinkModel = OXL.sinkH;
  const hModel = CLOUDS.model.hRest;
  const hRest = CLOUDS[cloud].hRest;

  // Same production, so the sink scales inversely with the resting level it implies.
  const sink = sinkModel * (hModel / hRest);
  const L = Math.sqrt(D / sink);

  // --- probe behaviour at rest
  const half = pr.kind === "reversible" ? PB.halfPoint(kOx, kRed) : NaN;
  const fRest = pr.kind === "reversible" ? PB.oxidisedFraction(hRest, kOx, kRed) : NaN;
  const t1pc = PB.timeToFraction(hRest, kOx, 0.01);

  // --- probe as a bystander in the sink it is reporting on
  const added = PB.addedSink(kOx, P.pbProbeConc);
  const share = PB.sinkShare(kOx, P.pbProbeConc, sink);
  const oneIn = share > 0 ? 1 / share : Infinity;
  const Lprobe = PB.lengthWithProbe(D, sink, kOx, P.pbProbeConc);

  // --- photons
  const mols = PB.moleculesPerPixel(P.pbProbeConc, P.pbPixel, P.pbSliceDepth);
  const ceiling = PB.photonCeiling(P.pbProbeConc, P.pbPixel, P.pbSliceDepth,
                                   P.pbPhotonsToBleach, P.pbCollection);
  const needed = PB.photonsNeeded(hRest, 0.01, P.pbRatioPer10nM);
  const shortfall = needed / ceiling;
  const floor = PB.concFloor(ceiling, 0.01, P.pbRatioPer10nM);
  const floorOverRest = floor / hRest;
  // Per pixel, collected. The bleaching clock instead runs per fluorophore on what
  // it emits, collected or not, so the two use different numbers on purpose.
  const perFrame = PB.photonsPerFrame(P.pbProbeConc, P.pbPixel, P.pbSliceDepth,
                                      P.pbEmission, P.pbDwell, P.pbCollection);
  const perFluor = P.pbEmission * P.pbDwell;
  const frames = OPT.framesToBleach(perFluor, P.pbPhotonsToBleach, 0.5);

  // --- optics
  const sigma = OPT.psfSigma(P.pbLambda, P.pbNA);
  const fwhm = OPT.psfFwhm(P.pbLambda, P.pbNA);
  const abbeR = OPT.abbe(P.pbLambda, P.pbNA);
  const nyq = OPT.nyquistPixel(P.pbLambda, P.pbNA);
  const contrast = Math.exp(-fwhm / L);

  // --- interference
  const cross = pr.kInterf ? PB.interferenceCrossover(kOx, P[pr.kInterf]) : NaN;

  // --- extracellular
  const res = PB.resorufin(P.pbEffluxPerCell, P.pbCellsPerWell, P.pbWellVolume, P.pbAssayMinutes);
  const resScale = res > 0 ? P.pbResorufinFloor / res : Infinity;

  // --- hydroxyl
  const ohShare = PB.interception(P.pbKohProbe, 10, OXL.sinkOh);

  return { pr, kOx, kRed, D, sink, hRest, L, half, fRest, t1pc, added, share, oneIn, Lprobe,
           mols, ceiling, needed, shortfall, floor, floorOverRest, perFrame, frames,
           sigma, fwhm, abbe: abbeR, nyq, contrast, cross, res, resScale, ohShare };
}

// ---------------------------------------------------------------- the field

// A 2D slice through a spherical source, mapped through the probe, then imaged.
function buildField(S) {
  // The field has to cover the cloud and still resolve the blur, so the grid is a
  // fixed size and the spacing follows the span. Clamped, because a slider at an
  // extreme can ask for a cloud wider than any cell.
  const span = Math.min(60, Math.max(2.0, 6 * S.L, 4 * P.pbSourceRadius));   // um across
  const nx = 257, ny = 257;                                  // odd, so there is a centre pixel
  const hx = span / nx;
  const geo = { nx, ny, hx };
  const cx = (nx - 1) / 2, cy = (ny - 1) / 2;

  const prof = PB.sourceProfile({ q: P.pbSourceRate, a: P.pbSourceRadius, D: S.D, k: S.sink,
                                  rMax: span / 2, nR: 400 });

  // Concentration field, then the probe's response to it.
  const conc = new Float64Array(nx * ny);
  const resp = new Float64Array(nx * ny);
  const a = P.pbSourceRadius, L = prof.L, plateau = prof.plateau;
  const Aa = prof.A, Ca = prof.Ca;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const r = Math.hypot(i - cx, j - cy) * hx;
      const c = r < a
        ? plateau + (Aa * Math.sinh(r / L)) / Math.max(r, 1e-12)
        : Ca * (a / r) * Math.exp(-(r - a) / L);
      const idx = j * nx + i;
      conc[idx] = c + S.hRest;
      resp[idx] = S.pr.kind === "reversible"
        ? PB.oxidisedFraction(conc[idx], S.kOx, S.kRed)
        : PB.convertedFraction(conc[idx], S.kOx, P.pbAssayMinutes * 60);
    }
  }

  const shown = mode === "conc" ? conc : resp;

  // Photons, on an absolute scale. Each grid cell holds a known number of probe
  // molecules; the oxidised fraction says what share of them report; each of those
  // emits a known number of photons in the exposure, of which the optics collect a
  // known fraction. Nothing here is normalised to the brightest pixel, because how
  // bright the brightest pixel actually is in photons is the entire question.
  const molsCell = PB.moleculesPerPixel(P.pbProbeConc, hx, P.pbSliceDepth);
  const perMol = P.pbEmission * P.pbDwell * P.pbCollection;
  let peak = 0;
  for (let i = 0; i < shown.length; i++) if (shown[i] > peak) peak = shown[i];
  const photons = new Float64Array(shown.length);
  const unit = mode === "conc" ? (peak > 0 ? 1 / peak : 0) : 1;   // concentration has no photons of its own
  for (let i = 0; i < shown.length; i++) photons[i] = shown[i] * unit * molsCell * perMol;

  // Averaging N frames is exactly a measurement of the mean, so rather than
  // simulate N images, draw one realisation of that mean: Poisson on N times the
  // photons and Gaussian on sqrt(N) times the read noise, divided back by N. The
  // cap is bleaching, which no amount of patience gets round.
  const nAvg = Math.max(1, Math.min(Math.round(P.pbFrames), Math.floor(S.frames) || 1));
  const stacked = new Float64Array(photons.length);
  for (let i = 0; i < photons.length; i++) stacked[i] = photons[i] * nAvg;
  const img = OPT.image(stacked, geo, {
    lambdaNm: P.pbLambda, na: P.pbNA, pixelUm: P.pbPixel,
    readNoise: P.pbReadNoise * Math.sqrt(nAvg), seed
  });
  for (let i = 0; i < img.measured.length; i++) img.measured[i] /= nAvg;

  void 0;
  // Signal is the few pixels at the centre of the spot; background is the corner
  // region, which needs to be a region and not one pixel, because the noise is
  // estimated from its spread.
  const g = img.grid;
  const gcx = (g.nx - 1) / 2, gcy = (g.ny - 1) / 2;
  const sigIdx = [], bgIdx = [];
  const rPix = Math.max(1, Math.round(a / P.pbPixel));
  for (let j = 0; j < g.ny; j++) {
    for (let i = 0; i < g.nx; i++) {
      const d = Math.hypot(i - gcx, j - gcy);
      if (d <= rPix) sigIdx.push(j * g.nx + i);
      else if (d > Math.min(g.nx, g.ny) * 0.42) bgIdx.push(j * g.nx + i);
    }
  }
  const contrastNum = (sigIdx.length && bgIdx.length > 8)
    ? OPT.cnr(img.measured, sigIdx, bgIdx) : NaN;

  // Fit the decay length back out of the simulated image, the way it would be done
  // at the bench: subtract the far-field background, then fit the decay. Only
  // points above the noise are usable, which is itself part of the answer.
  // profileOf measures from a point given in micrometres, not in pixels, and
  // returns each ring's mean as `c`.
  const px = OPT.profileOf(g, img.measured, span / 2, span / 2, span / 2, 80);
  let bg = 0;
  for (const k of bgIdx) bg += img.measured[k];
  bg = bgIdx.length ? bg / bgIdx.length : 0;
  let noise = 0;
  for (const k of bgIdx) noise += (img.measured[k] - bg) ** 2;
  noise = bgIdx.length > 1 ? Math.sqrt(noise / (bgIdx.length - 1)) : 0;
  const fitPts = px.map(p => ({ r: p.r, c: p.c - bg })).filter(p => p.c > 2 * noise);
  const fitOpt = { rMin: a * 1.2, floor: 0 };
  const fitSph = PB.fitLength(fitPts, { ...fitOpt, geometry: "spherical" });
  const fitPlain = PB.fitLength(fitPts, { ...fitOpt, geometry: "plain" });
  const usable = fitPts.filter(p => p.r >= a * 1.2).length;

  // Peak photons in one pixel per frame, and what it would take to see it.
  const peakPhotons = Math.max(...photons) * Math.max(1, (P.pbPixel / hx) ** 2);
  const need = PB.requiredSource(peakPhotons, P.pbReadNoise, sigIdx.length, nAvg, 5);
  const reached = PB.reachedCnr(peakPhotons, P.pbReadNoise, sigIdx.length, nAvg);

  return { geo, span, prof, conc, resp, shown, photons, img, contrastNum,
           px, fitSph, fitPlain, usable, bg, noise, cx, cy, edge: prof.Ca,
           molsCell, peakPhotons, need, reached, nAvg, capped: Math.round(P.pbFrames) > nAvg };
}

// ---------------------------------------------------------------- drawing

function lerpStops(stops, t) {
  t = Math.max(0, Math.min(1, t));
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const [a, ca] = stops[i - 1], [b, cb] = stops[i];
      const u = (t - a) / Math.max(1e-12, b - a);
      return [Math.round(ca[0] + u * (cb[0] - ca[0])),
              Math.round(ca[1] + u * (cb[1] - ca[1])),
              Math.round(ca[2] + u * (cb[2] - ca[2]))];
    }
  }
  return stops[stops.length - 1][1];
}
const RAMP_SIG = [[0, [8, 10, 20]], [0.3, [20, 60, 120]], [0.65, [70, 160, 200]], [1, [240, 250, 255]]];
const RAMP_DIFF = [[0, [40, 90, 200]], [0.5, [16, 16, 20]], [1, [220, 80, 60]]];

function paint(canvas, data, nx, ny, ramp, lo, hi) {
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  if (!ctx || !ctx.createImageData) return;
  const im = ctx.createImageData(nx, ny);
  const span = Math.max(1e-30, hi - lo);
  for (let i = 0; i < nx * ny; i++) {
    const [r, g, b] = lerpStops(ramp, (data[i] - lo) / span);
    im.data[i * 4] = r; im.data[i * 4 + 1] = g; im.data[i * 4 + 2] = b; im.data[i * 4 + 3] = 255;
  }
  // Nearest-neighbour upscale into the visible canvas.
  const tmp = document.createElement("canvas");
  tmp.width = nx; tmp.height = ny;
  const tctx = tmp.getContext("2d");
  if (tctx && tctx.putImageData) tctx.putImageData(im, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  ctx.drawImage(tmp, 0, 0, canvas.width, canvas.height);
}

function range(a) {
  let lo = Infinity, hi = -Infinity;
  for (let i = 0; i < a.length; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; }
  if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
  if (hi === lo) hi = lo + 1e-30;
  return [lo, hi];
}

function drawScene(S, F) {
  const g = F.img.grid;

  // Ground truth, resampled onto the camera's grid so the three panels line up.
  const truth = OPT.sample(F.photons, F.geo, P.pbPixel);
  const [tlo, thi] = range(truth.data);
  paint($("#pbTruth"), truth.data, truth.nx, truth.ny, RAMP_SIG, tlo, thi);

  const [mlo, mhi] = range(F.img.measured);
  paint($("#pbImage"), F.img.measured, g.nx, g.ny, RAMP_SIG, mlo, mhi);

  // Difference, on a symmetric scale so zero is the middle colour.
  const diff = new Float64Array(F.img.measured.length);
  let worst = 0;
  for (let i = 0; i < diff.length; i++) {
    diff[i] = F.img.measured[i] - truth.data[i];
    if (Math.abs(diff[i]) > worst) worst = Math.abs(diff[i]);
  }
  worst = Math.max(worst, 1e-30);
  paint($("#pbDiff"), diff, g.nx, g.ny, RAMP_DIFF, -worst, worst);

  drawProfile(S, F);
}

function drawProfile(S, F) {
  const c = $("#pbProfile");
  if (!c) return;
  const ctx = c.getContext("2d");
  if (!ctx || !ctx.beginPath) return;
  const W = c.width, H = c.height;
  ctx.clearRect(0, 0, W, H);

  const pts = F.px.filter(p => p.c > 0);
  if (pts.length < 2) return;
  const rMax = pts[pts.length - 1].r;
  let vmax = 0, vmin = Infinity;
  for (const p of pts) { if (p.c > vmax) vmax = p.c; if (p.c < vmin) vmin = p.c; }
  vmin = Math.max(vmin, vmax * 1e-4);
  const x = r => 40 + (W - 55) * (r / Math.max(rMax, 1e-9));
  const y = v => H - 24 - (H - 40) * (Math.log(Math.max(v, vmin)) - Math.log(vmin)) /
                           Math.max(1e-9, Math.log(vmax) - Math.log(vmin));

  ctx.strokeStyle = "rgba(255,255,255,0.18)";
  ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(40, 16); ctx.lineTo(40, H - 24); ctx.lineTo(W - 15, H - 24); ctx.stroke();

  // Where the source spot ends.
  ctx.strokeStyle = "rgba(255,200,90,0.5)";
  ctx.setLineDash([3, 3]);
  ctx.beginPath(); ctx.moveTo(x(P.pbSourceRadius), 16); ctx.lineTo(x(P.pbSourceRadius), H - 24); ctx.stroke();
  ctx.setLineDash([]);

  // The true exponential, from the exact solution.
  ctx.strokeStyle = "rgba(120,220,170,0.85)";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  let first = true;
  for (const p of F.prof.outside) {
    const v = p.c / Math.max(F.prof.Ca, 1e-30) * vmax;
    if (first) { ctx.moveTo(x(p.r), y(v)); first = false; } else ctx.lineTo(x(p.r), y(v));
  }
  ctx.stroke();

  // What the camera measured.
  ctx.strokeStyle = "rgba(140,190,255,0.95)";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  pts.forEach((p, i) => i ? ctx.lineTo(x(p.r), y(p.c)) : ctx.moveTo(x(p.r), y(p.c)));
  ctx.stroke();

  ctx.fillStyle = "rgba(255,255,255,0.62)";
  ctx.font = "11px ui-sans-serif, system-ui, sans-serif";
  ctx.fillText("log signal", 4, 14);
  ctx.fillText(fmt(rMax, 2) + " um", W - 56, H - 8);
  ctx.fillStyle = "rgba(120,220,170,0.95)";
  ctx.fillText("true", 48, 14);
  ctx.fillStyle = "rgba(140,190,255,0.95)";
  ctx.fillText("measured", 82, 14);
}

// ---------------------------------------------------------------- tables and text

function row(cells, cls) {
  return "<tr" + (cls ? ` class="${cls}"` : "") + ">" + cells.map(c => `<td>${c}</td>`).join("") + "</tr>";
}

function fillHead(S, F) {
  const el = $("#pbhead");
  if (!el) return;
  el.innerHTML =
    `<p>With <span class="kw">${S.pr.label}</span> at ${fmt(P.pbProbeConc)} uM and a resting level of ` +
    `<span class="kw">${fmt(S.hRest * 1e6)} pM</span>, the probe would need ` +
    `<span class="kw">${fmt(S.shortfall, 3)}x</span> more photons than bleaching allows. ` +
    `Its best floor is ${fmt(S.floor * 1e6)} pM, which is ` +
    `<span class="kw">${commas(S.floorOverRest)}x</span> the resting level. ` +
    `Meanwhile the point spread function is ${fmt(S.fwhm * 1000)} nm across against a cloud ` +
    `${fmt(S.L * 1000)} nm wide, so the gradient itself is ` +
    `<span class="kw">${S.fwhm < S.L ? "resolvable" : "not resolvable"}</span>: ` +
    `${fmt((1 - S.contrast) * 100, 2)}% of the signal is lost across one resolution element.</p>`;
  const st = $("#pbstate");
  if (st) st.textContent =
    `${S.pr.label}, ${CLOUDS[cloud].label}, NA ${fmt(P.pbNA)}, ${fmt(P.pbLambda)} nm`;
  const f = $("#pbfloor"); if (f) f.textContent = fmt(S.floor * 1e6) + " pM";
  const sh = $("#pbshort"); if (sh) sh.textContent = fmt(S.shortfall, 3) + "x";
  const fw = $("#pbfwhm"); if (fw) fw.textContent = fmt(S.fwhm * 1000) + " nm";
  const ll = $("#pbL"); if (ll) ll.textContent = fmt(S.L, 4) + " um";
  const sn = $("#pbsnr");
  if (sn) sn.textContent = F.reached >= 1
    ? fmt(F.reached, 3) + " over the whole spot"
    : "below the noise (" + fmt(F.reached, 2) + ")";
  const ft = $("#pbfit");
  if (ft) ft.textContent = Number.isFinite(F.fitSph.L)
    ? fmt(F.fitSph.L, 4) + " um from " + F.usable + " points"
    : "no fit: " + (F.usable < 3 ? "only " + F.usable + " points clear the noise" : "the decay does not fall");
}

function fillReadout(S, F0) {
  const t = $("#pbread");
  if (!t) return;
  const pr = S.pr;
  const rows = [];
  rows.push(row(["Second-order rate for H2O2", fmt(S.kOx) + " /uM/s",
    pr.kind === "reversible" ? "Oxidation half of the race the probe sits in." : "Every reaction is permanent, so this adds up."]));
  if (pr.kind === "reversible") {
    rows.push(row(["Half point", fmt(S.half * 1e3) + " nM",
      `k_red/k_ox. The resting level is ${commas(S.half / S.hRest)}x below it.`]));
    rows.push(row(["Oxidised fraction at rest", fmt(S.fRest, 3),
      "What the ratio would actually be sitting at, before any noise."]));
  }
  rows.push(row(["Time for 1% of the probe to react at rest", fmt(S.t1pc / 3600) + " h",
    "With no reset at all. This is the kindest possible reading."]));
  rows.push(row(["H2O2 the probe adds to the cell's own sink", fmt(S.added) + " /s",
    `Against the cell's ${fmt(S.sink)} /s.`]));
  rows.push(row(["H2O2 molecules the probe actually meets", "1 in " + commas(S.oneIn),
    "Peroxiredoxin gets the rest. This, not the rate constant, is why these sensors are quiet at rest."]));
  rows.push(row(["Decay length with the probe present", fmt(S.Lprobe, 5) + " um",
    `Against ${fmt(S.L, 5)} um without it, so the probe does not measurably buffer what it reports.`]));
  rows.push(row(["Probe molecules in one pixel", fmt(S.mols, 3),
    `${fmt(P.pbPixel * 1000)} nm pixel, ${fmt(P.pbSliceDepth)} um deep.`]));
  rows.push(row(["Photons available before bleaching", commas(S.ceiling),
    "Molecules in the pixel, times photons each gives, times what the optics collect."]));
  rows.push(row(["Photons the measurement needs", fmt(S.needed, 3),
    "To tell the resting level from zero at the ratio change it produces."]));
  if (pr.kInterf) {
    rows.push(row([`Selectivity over ${pr.interf}`, commas(S.kOx / P[pr.kInterf]) + "x",
      `Half the signal comes from ${pr.interf} once it reaches ${fmt(S.cross * 1e6)} pM.`],
      S.kOx / P[pr.kInterf] < 100 ? "src-estimate" : null));
  }
  rows.push(row(["Probe molecules in one grid cell of the source experiment", fmt(F0.molsCell, 3),
    `${fmt(F0.geo.hx * 1000)} nm cells, ${fmt(P.pbSliceDepth)} um deep.`]));
  rows.push(row(["Photons in the brightest pixel, per frame", fmt(F0.peakPhotons, 3),
    `Against ${fmt(P.pbReadNoise)} electrons of read noise in that same pixel.`],
    F0.peakPhotons < P.pbReadNoise ? "src-estimate" : null));
  rows.push(row(["Source strength needed for a contrast-to-noise ratio of 5", fmt(F0.need.factor, 3) + "x the present one",
    F0.need.factor > 1
      ? `That is ${fmt(P.pbSourceRate * F0.need.factor, 3)} uM/s inside the spot, averaging ${commas(F0.need.pixels)} pixel-frames.`
      : "The present setting already clears it."]));
  rows.push(row(["Frames before half the probe is bleached", fmt(S.frames, 4),
    `${fmt(S.frames * P.pbDwell / 60, 3)} minutes at this exposure.`]));
  t.innerHTML = rows.join("");
}

function fillVerdict(S, F) {
  const el = $("#pbverdict");
  if (!el) return;
  const widerThan = S.L / Math.sqrt(OXL.D / OXL.sinkH);
  el.innerHTML =
    `<p>The cloud this model predicts is <span class="kw">${fmt(S.L, 4)} um</span> wide. ` +
    (cloud === "model"
      ? `If the 1 nM figure usually quoted is right instead, the sink has to be 286 times smaller and the cloud ` +
        `${fmt(Math.sqrt(1e-3 / 3.5e-6), 3)} times wider, at ${fmt(Math.sqrt(OXL.D / (OXL.sinkH * 3.5e-6 / 1e-3)), 3)} um. ` +
        `At 10 nM it is ${fmt(Math.sqrt(OXL.D / (OXL.sinkH * 3.5e-6 / 1e-2)), 3)} um, which fills the cell.`
      : `That is ${fmt(widerThan, 3)} times wider than this model's own 0.4223 um.`) +
    ` The point spread function is ${fmt(S.fwhm, 4)} um. One of those is a spot barely wider than the blur; ` +
    `another fills the whole cross-section. A single image tells them apart, whichever way it comes out.</p>` +
    (Number.isFinite(F.fitSph.L)
      ? `<p>Fitting this image back, the way it would be done at the bench, recovers ` +
        `<span class="kw">${fmt(F.fitSph.L, 4)} um</span> from ${F.usable} points once the fit allows for ` +
        `spherical spreading, and ${fmt(F.fitPlain.L, 4)} um when it does not. The second is the common ` +
        `mistake and it reads ${fmt((1 - F.fitPlain.L / Math.max(F.fitSph.L, 1e-9)) * 100, 3)}% low, because ` +
        `the 1/r of spreading out in three dimensions gets charged to the chemistry.</p>`
      : `<p>There is nothing to fit. The brightest pixel holds ${fmt(F.peakPhotons, 3)} photons a frame ` +
        `against ${fmt(P.pbReadNoise)} electrons of read noise, and the tail that carries the decay length ` +
        `is about ten times fainter again, so after averaging ${commas(F.nAvg)} frames no point in the ` +
        `profile clears twice the background spread. Averaging more does not rescue it: bleaching caps the ` +
        `frames${F.capped ? ", and it is already capping them here" : ""}, and the noise only falls as the ` +
        `square root. <b>Make it visible</b> turns the source up to the point where the fit does work.</p>`) +
    `<p>What it takes, found by scanning this model against its own known answer: below about 50 uM/s inside ` +
    `the spot there is no fit at all; between there and about 500 uM/s the fit appears but reads low, because ` +
    `only the few points nearest the source clear the noise and those are the ones the blur has flattened; at ` +
    `about 1 mM/s it lands within a few per cent whatever the pixel size. A bigger pixel collects photons in ` +
    `proportion to its area, so it helps, but it spends the radial sampling the fit needs, and past roughly ` +
    `half the decay length there are too few rings left to fit. The limit is the source and the probe's ` +
    `brightness, not the camera.</p>`;
}

function fillExtra(S) {
  const el = $("#pbextra");
  if (!el) return;
  el.innerHTML =
    `<p><span class="kw">Outside the cell.</span> The oxidant layer puts the membrane efflux at ` +
    `${fmt(P.pbEffluxPerCell, 4)} molecules per second per cell. Over ${commas(P.pbCellsPerWell)} cells for ` +
    `${fmt(P.pbAssayMinutes)} minutes in ${fmt(P.pbWellVolume)} uL that makes ${fmt(S.res * 1e3, 3)} nM resorufin, ` +
    `against a plate reader's floor near ${fmt(P.pbResorufinFloor * 1e3)} nM. Short by ` +
    `<span class="kw">${fmt(S.resScale, 3)}x</span>, which is a factor of a hundred rather than a million: ` +
    `twenty times the cells, four times the time and half the volume would close it. The price is every scrap of ` +
    `spatial information, and having to trust that nothing else in the dish makes or eats resorufin. ` +
    `Amplex Red is also mildly light-sensitive and needs horseradish peroxidase supplied with it, which is itself ` +
    `a perturbation of the thing being measured.</p>` +
    `<p><span class="kw">The hydroxyl radical.</span> There is no honest optical readout. At 10 uM, a probe reacting ` +
    `at the diffusion limit would intercept 1 HO. in ${commas(1 / Math.max(S.ohShare, 1e-30))}; protein side chains ` +
    `take the rest, within a nanometre of where the radical was born. Hydroxyphenyl fluorescein and ` +
    `coumarin-3-carboxylic acid both light up, but hydroxyphenyl fluorescein also responds to singlet oxygen, and ` +
    `its aminophenyl cousin thirty-five times more so, separable only by subtracting a dimethyl sulfoxide-quenched ` +
    `control. What these probes report is an integrated oxidation score over the whole cell, not a map. ` +
    `Spin trapping with electron paramagnetic resonance is the method that actually identifies the radical, and it ` +
    `is not a microscope.</p>` +
    `<p><span class="kw">Lipid peroxidation.</span> C11-BODIPY shifts its emission from 590 to 510 nm when the ` +
    `conjugated diene between its core and terminal phenyl is oxidised. The products are the same whichever radical ` +
    `did it, bar one peroxynitrite-specific product, so it reports that the membrane was attacked, not by what. ` +
    `It is also an irreversible, integrating readout, which is why it works where the reversible probes do not: ` +
    `it has hours to accumulate rather than one exposure.</p>`;
}

function fillProvenance() {
  const t = $("#pbprov");
  if (!t) return;
  const rows = PBP.params.map(p => {
    const r = p.ref ? PBP.refs[p.ref] : null;
    const cite = r
      ? (r.doi ? `<a href="https://doi.org/${r.doi}" target="_blank" rel="noopener">${r.short}</a>` : r.short)
      : "—";
    return row([
      p.label,
      fmt(p.value) + (p.unit ? " " + p.unit : ""),
      `<span class="srcbadge src-${p.source}">${p.source}</span>`,
      cite,
      p.note || ""
    ]);
  });
  t.innerHTML = rows.join("");
  const c = $("#pbprovcount");
  if (c) {
    const m = PBP.params.filter(p => p.source === "measured").length;
    c.textContent = `${PBP.params.length} parameters, ${m} measured`;
  }
}

function fillVerification() {
  const t = $("#pbverif");
  if (!t || !PBV) return;
  t.innerHTML = PBV.map(v => row([
    `<span class="st ${v.pass ? "st-numeric" : "st-unproved"}">${v.pass ? "ok" : "no"}</span>`,
    v.claim,
    v.result,
    v.note || ""
  ])).join("");
  const c = $("#pbverifcount");
  if (c) c.textContent = `${PBV.filter(v => v.pass).length}/${PBV.length} checks pass`;
}

// ---------------------------------------------------------------- wiring

function recompute() {
  const S = scene();
  const F = buildField(S);
  last = { S, F };
  fillHead(S, F);
  fillReadout(S, F);
  fillVerdict(S, F);
  fillExtra(S);
  drawScene(S, F);
}

function buildSliders() {
  const host = $("#pbsliders");
  if (!host) return;
  host.innerHTML = SLIDERS.map(s => `
    <div class="ctl">
      <label for="pb_${s.k}">${s.label} <span class="sub" id="pbv_${s.k}"></span></label>
      <input type="range" id="pb_${s.k}" min="${s.min}" max="${s.max}" step="${s.step}" value="${P[s.k]}">
      ${s.hint ? `<div class="footnote">${s.hint}</div>` : ""}
    </div>`).join("");
  for (const s of SLIDERS) {
    const el = $("#pb_" + s.k);
    if (!el) continue;
    el.addEventListener("input", () => {
      const v = Number(el.value);
      if (Number.isFinite(v)) P[s.k] = v;
      syncSliders();
      recompute();
    });
  }
}

export async function initProbe() {
  const [pp, pv, op] = await Promise.all([
    fetch("data/probeparams.json").then(r => r.json()),
    fetch("data/probeverify.json").then(r => r.json()).catch(() => null),
    fetch("data/oxparams.json").then(r => r.json())
  ]);
  PBP = pp;
  PBV = pv;
  // The diffusion coefficient and the two sinks are the oxidant layer's, not this
  // panel's. Reading them from its parameters means they cannot quietly disagree.
  const O = {};
  for (const r of op.params) O[r.key] = r.value;
  const LN = OX.lengths(O);
  OXL = { D: O.dH2o2, sinkH: LN.h2o2Sink, sinkOh: LN.ohSink, lenH: LN.h2o2Len };
  resetParams();
  buildSliders();
  syncSliders();
  fillProvenance();
  fillVerification();

  const ps = $("#pbprobe");
  if (ps) ps.addEventListener("change", () => { probe = ps.value; recompute(); });
  const cs = $("#pbcloud");
  if (cs) cs.addEventListener("change", () => { cloud = cs.value; recompute(); });
  const ms = $("#pbmode");
  if (ms) ms.addEventListener("change", () => { mode = ms.value; recompute(); });

  const vz = $("#pbvisible");
  if (vz) vz.addEventListener("click", () => {
    // Settings at which the shape can actually be measured. Found by scanning
    // source strength, frames and pixel size against the known answer: at about
    // 1 mM/s inside the spot the fit lands within a few per cent whatever the
    // pixel, below about 50 uM/s it refuses entirely, and in between it reads low.
    P.pbSourceRate = 1000;
    P.pbFrames = 100;
    P.pbPixel = 0.045;
    syncSliders(); recompute();
  });
  const re = $("#pbreseed");
  if (re) re.addEventListener("click", () => { seed = (seed * 1103515245 + 12345) >>> 0; recompute(); });
  const rs = $("#pbreset");
  if (rs) rs.addEventListener("click", () => {
    resetParams(); probe = "hyper7"; cloud = "model"; mode = "fraction"; seed = 12345;
    if (ps) ps.value = probe;
    if (cs) cs.value = cloud;
    if (ms) ms.value = mode;
    syncSliders(); recompute();
  });

  recompute();
}
