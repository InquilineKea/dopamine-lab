/* ox.js — 2D reaction–diffusion of H2O2, superoxide and glutathione across a
 * dopaminergic neuron, with the oxidant sources taken from the dopamine
 * kinetic model in engine.js.
 *
 * UNITS, everywhere, without exception:
 *   length        µm
 *   time          s
 *   concentration µM
 *   diffusion     µm²/s     (1e-9 m²/s = 1000 µm²/s)
 *   2nd-order k   µM⁻¹s⁻¹   (1 M⁻¹s⁻¹ = 1e-6 µM⁻¹s⁻¹)
 *
 * 1 µM = 602.2 molecules per µm³.  MOL_PER_UM3 below.
 *
 * The hydroxyl radical is deliberately NOT a field on this grid. Its diffusion
 * length is about 1 nm (computed in `lengths()` from the scavenger load), which
 * is two to three orders of magnitude below any grid spacing a browser can
 * afford. At scales far above its diffusion length the Laplacian term is
 * negligible against the reaction term, so HO· sits in local steady state in
 * the voxel where the Fenton event made it:
 *
 *     [HO·] ≈ P_Fenton / Σ kᵢ[Sᵢ]
 *
 * and what is mapped is the damage rate, P_Fenton partitioned over targets by
 * branching fraction, not a concentration. `ohProfile()` solves the real 1D
 * radial PDE on a nanometre grid to show that the approximation is right.
 */

export const MOL_PER_UM3 = 602.214076;   // molecules per µm³ per µM

/* ------------------------------------------------------------------ masks */
export const CYTO = 1, NUCLEUS = 2, MITO = 3, NM = 4, OUTSIDE = 0;

/* ------------------------------------------------------------- geometries
 * Three cross-sections share one solver.
 *
 *   "terminal"  the dopaminergic neuron this page started with: soma, nucleus,
 *               proximal axon, bouton. The dopamine model itself is still a
 *               terminal, so this one stays.
 *   "msn"       a striatal medium spiny neuron: soma, nucleus, a primary
 *               dendrite and a distal dendrite carrying spines on necks.
 *   "spine"     a zoom on one stretch of spiny dendrite. The whole-cell grid
 *               cannot resolve a 0.12 µm neck; this one can.
 *
 * MSN dimensions come from the literature where the literature has them, and
 * every one of them is a parameter the page can change. See oxparams.json for
 * which is measured and which is a modelling choice.
 */

/* Spine centres along a shaft, from a density in spines per µm. Spines
 * alternate sides, as they do on a real dendrite. */
export function spinePositions(shaft, density, { jitter = 0 } = {}) {
  const len = shaft.x1 - shaft.x0;
  const nTotal = Math.max(1, Math.round(len * density));
  const gap = len / nTotal;
  const out = [];
  for (let s = 0; s < nTotal; s++) {
    const x = shaft.x0 + gap * (s + 0.5) + (jitter ? ((s * 37) % 11 - 5) / 5 * jitter : 0);
    out.push({ x, side: s % 2 === 0 ? +1 : -1 });
  }
  return out;
}

export function makeGeometry(opt) {
  const cellType = (opt && opt.cellType) || "terminal";
  if (cellType === "msn") return msnGeometry(opt);
  if (cellType === "spine") return spineGeometry(opt);

  const o = { w: 26, h: 14, hx: 0.2, ...opt, cellType: "terminal" };
  const nx = Math.round(o.w / o.hx), ny = Math.round(o.h / o.hx);
  const mask = new Uint8Array(nx * ny);
  const X = i => (i + 0.5) * o.hx, Y = j => (j + 0.5) * o.hx;

  const soma = { cx: 6.5, cy: 7, rx: 5.6, ry: 5.0 };
  const nuc  = { cx: 6.0, cy: 7, rx: 3.1, ry: 2.7 };
  const axon = { x0: 11.0, x1: 21.5, cy: 7, r: 0.55 };
  const term = { cx: 22.6, cy: 7, rx: 1.6, ry: 1.25 };

  const inEll = (x, y, e) => ((x - e.cx) / e.rx) ** 2 + ((y - e.cy) / e.ry) ** 2 <= 1;

  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const x = X(i), y = Y(j);
    let m = OUTSIDE;
    if (inEll(x, y, soma)) m = CYTO;
    if (x >= axon.x0 && x <= axon.x1 && Math.abs(y - axon.cy) <= axon.r) m = CYTO;
    if (inEll(x, y, term)) m = CYTO;
    if (m === CYTO && inEll(x, y, nuc)) m = NUCLEUS;
    mask[j * nx + i] = m;
  }
  return { ...o, nx, ny, mask, soma, nuc, axon, term, spines: [] };
}

/* MSN cross-section. Soma on the left, a tapering primary dendrite, then a
 * distal shaft with spines. Spine necks are usually below this grid: the
 * rasteriser reports how many voxels wide a neck is so the page can say so. */
export function msnGeometry(opt) {
  const o = {
    w: 40, h: 16, hx: 0.05,
    somaDia: 14.3,        // µm, Gagnon 2017 D1 soma diameter
    protoDia: 2.2,        // µm, proximal dendrite
    shaftDia: 0.8,        // µm, distal spiny dendrite
    spineDensity: 0.64,   // spines per µm, Gagnon 2017 D1
    headDia: 0.5, headLen: 0.5, neckDia: 0.12, neckLen: 0.5,
    ...opt, cellType: "msn",
  };
  const nx = Math.round(o.w / o.hx), ny = Math.round(o.h / o.hx);
  const mask = new Uint8Array(nx * ny);
  const X = i => (i + 0.5) * o.hx, Y = j => (j + 0.5) * o.hx;

  const cy = o.h / 2;
  const somaR = o.somaDia / 2;
  const soma = { cx: 0.6 + somaR, cy, rx: somaR, ry: Math.min(somaR, o.h / 2 - 0.5) };
  // nucleus: MSN nuclei fill most of the soma. Radius set as a fraction of the
  // soma, a modelling choice, so that cytosol is a shell.
  const nuc = { cx: soma.cx - 0.3, cy, rx: somaR * 0.62, ry: soma.ry * 0.62 };
  const protoX0 = soma.cx + somaR * 0.86;
  const proto = { x0: protoX0, x1: protoX0 + 3.2, r0: o.protoDia / 2, r1: o.shaftDia / 2 };
  const shaft = { x0: proto.x1, x1: o.w - 0.4, cy, r: o.shaftDia / 2 };

  const spines = spinePositions(shaft, o.spineDensity).map(s => ({
    x: s.x, side: s.side,
    neckY0: cy + s.side * shaft.r,
    neckY1: cy + s.side * (shaft.r + o.neckLen),
    headY: cy + s.side * (shaft.r + o.neckLen + o.headLen / 2),
    neckR: o.neckDia / 2, headRx: o.headDia / 2, headRy: o.headLen / 2,
  })).filter(s => Math.abs(s.headY - cy) + s.headRy < o.h / 2 - 0.05);

  const inEll = (x, y, e) => ((x - e.cx) / e.rx) ** 2 + ((y - e.cy) / e.ry) ** 2 <= 1;

  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const x = X(i), y = Y(j);
    let m = OUTSIDE;
    if (inEll(x, y, soma)) m = CYTO;
    if (x >= proto.x0 && x <= proto.x1) {
      const f = (x - proto.x0) / (proto.x1 - proto.x0);
      if (Math.abs(y - cy) <= proto.r0 + f * (proto.r1 - proto.r0)) m = CYTO;
    }
    if (x >= shaft.x0 && x <= shaft.x1 && Math.abs(y - cy) <= shaft.r) m = CYTO;
    for (const s of spines) {
      if (Math.abs(x - s.x) <= s.neckR &&
          y >= Math.min(s.neckY0, s.neckY1) && y <= Math.max(s.neckY0, s.neckY1)) m = CYTO;
      if (inEll(x, y, { cx: s.x, cy: s.headY, rx: s.headRx, ry: s.headRy })) m = CYTO;
    }
    if (m === CYTO && inEll(x, y, nuc)) m = NUCLEUS;
    mask[j * nx + i] = m;
  }
  return { ...o, nx, ny, mask, soma, nuc, proto, shaft, spines,
           neckVoxels: o.neckDia / o.hx };
}

/* One stretch of spiny dendrite, fine grid. This is where the spine question is
 * answered, because here a neck is many voxels across. The shaft is clamped at
 * both ends to the dendrite's own peroxide level by making it long enough that
 * the ends do not matter (several diffusion lengths). */
export function spineGeometry(opt) {
  const o = {
    hx: 0.01, nSpines: 3, shaftDia: 0.8, pad: 0.3,
    headDia: 0.5, headLen: 0.5, neckDia: 0.12, neckLen: 0.5,
    spineDensity: 0.64,
    ...opt, cellType: "spine",
  };
  /* The window holds nSpines at the given density. A low density would make it
   * metres wide on a 10 nm grid, so the width is capped and the window then
   * holds fewer spines, centred, with as much shaft either side as fits. Only
   * the middle spine is ever measured, so what matters is that its neighbours
   * are at the right distance, not how many there are. */
  const pitch = 1 / Math.max(1e-6, Number.isFinite(o.spineDensity) ? o.spineDensity : 0.64);
  const maxW = o.maxWidth || 6;
  const nSpines = Math.max(1, Math.min(o.nSpines, Math.round(maxW / pitch)));
  const w = Math.min(maxW, Math.max(3 * o.headDia, nSpines * pitch));
  const h = o.shaftDia + 2 * (o.neckLen + o.headLen) + 2 * o.pad;
  const nx = Math.round(w / o.hx), ny = Math.round(h / o.hx);
  const mask = new Uint8Array(nx * ny);
  const X = i => (i + 0.5) * o.hx, Y = j => (j + 0.5) * o.hx;
  const cy = h / 2, shaftR = o.shaftDia / 2;
  const shaft = { x0: 0, x1: w, cy, r: shaftR };

  const spines = [];
  for (let s = 0; s < nSpines; s++) {
    const side = s % 2 === 0 ? +1 : -1;
    // centred in the window, so a capped window still measures a middle spine
    const x = w / 2 + (s - (nSpines - 1) / 2) * pitch;
    if (x < 0 || x > w) continue;
    spines.push({
      x, side,
      neckY0: cy + side * shaftR,
      neckY1: cy + side * (shaftR + o.neckLen),
      headY: cy + side * (shaftR + o.neckLen + o.headLen / 2),
      neckR: o.neckDia / 2, headRx: o.headDia / 2, headRy: o.headLen / 2,
    });
  }

  const inEll = (x, y, e) => ((x - e.cx) / e.rx) ** 2 + ((y - e.cy) / e.ry) ** 2 <= 1;
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const x = X(i), y = Y(j);
    let m = OUTSIDE;
    if (Math.abs(y - cy) <= shaftR) m = CYTO;
    for (const s of spines) {
      if (Math.abs(x - s.x) <= s.neckR &&
          y >= Math.min(s.neckY0, s.neckY1) && y <= Math.max(s.neckY0, s.neckY1)) m = CYTO;
      if (inEll(x, y, { cx: s.x, cy: s.headY, rx: s.headRx, ry: s.headRy })) m = CYTO;
    }
    mask[j * nx + i] = m;
  }
  // tag the compartments so a measurement can name them
  const tag = new Uint8Array(nx * ny);   // 1 shaft, 2 neck, 3 head
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const k = j * nx + i; if (mask[k] === OUTSIDE) continue;
    const x = X(i), y = Y(j);
    if (Math.abs(y - cy) <= shaftR) { tag[k] = 1; continue; }
    for (const s of spines) {
      if (inEll(x, y, { cx: s.x, cy: s.headY, rx: s.headRx, ry: s.headRy })) { tag[k] = 3; break; }
      if (Math.abs(x - s.x) <= s.neckR) { tag[k] = 2; break; }
    }
  }
  return { ...o, w, h, nx, ny, mask, tag, shaft, spines, soma: null, nuc: null,
           neckVoxels: o.neckDia / o.hx };
}

/* default organelle placement. Dopaminergic axons are famously mitochondria-poor,
 * so only one sits in the axon and one in the bouton.
 *
 * The MSN set has no neuromelanin granule at all. Neuromelanin is made from
 * dopamine oxidation products inside the dopaminergic neuron that makes the
 * dopamine; a medium spiny neuron takes dopamine up but does not accumulate a
 * granule, so the MSN geometry drops that source entirely. It also has no
 * mitochondrion inside a spine head: a head is 0.5 µm across and a
 * mitochondrion is about 1 µm long, so it does not fit. That single fact is
 * what makes the spine question interesting — the head takes dopamine up
 * fastest and makes no peroxide of its own. */
export function defaultObjects(cellType = "terminal") {
  if (cellType === "msn") {
    // The soma is a 14.3 µm ellipse centred near (7.8, 8) with a nucleus of
    // 0.62 its radius, so somatic cytosol is a shell about 2.7 µm thick and
    // the somatic mitochondria sit in it. The dendritic ones sit on the shaft.
    // No mitochondrion is in a spine head: a head is 0.5 µm across and the
    // smallest mitochondrion here is 0.44 µm long, and striatal spine heads
    // are not where the electron micrographs put mitochondria.
    const cy = 8;
    return {
      mito: [
        { x: 3.9, y: 12.3, rx: 0.9, ry: 0.42, rot: 0.9 },
        { x: 3.3, y: 4.4, rx: 0.85, ry: 0.4, rot: -0.9 },
        { x: 10.6, y: 13.0, rx: 0.8, ry: 0.38, rot: -0.4 },
        { x: 11.0, y: 3.2, rx: 0.8, ry: 0.38, rot: 0.4 },
        { x: 19.2, y: cy, rx: 0.7, ry: 0.26, rot: 0 },
        { x: 24.6, y: cy, rx: 0.6, ry: 0.24, rot: 0 },
        { x: 30.2, y: cy, rx: 0.55, ry: 0.22, rot: 0 },
        { x: 36.0, y: cy, rx: 0.5, ry: 0.2, rot: 0 },
      ],
      iron: [
        { x: 4.6, y: 10.4, r: 0.4, kind: "labile" },
        { x: 7.5, y: cy, r: 0.45, kind: "nuclear" },
        { x: 21.5, y: cy, r: 0.28, kind: "labile" },
        { x: 32.8, y: cy, r: 0.25, kind: "labile" },
      ],
      nm: [],
    };
  }
  if (cellType === "spine") {
    // one mitochondrion in the shaft, none in any head
    return { mito: [{ x: 1.6, y: 1.55, rx: 0.5, ry: 0.18, rot: 0 }], iron: [], nm: [] };
  }
  return {
    mito: [
      { x: 4.2, y: 3.6, rx: 0.95, ry: 0.45, rot: 0.4 },
      { x: 9.3, y: 5.1, rx: 0.85, ry: 0.42, rot: -0.9 },
      { x: 3.4, y: 10.1, rx: 0.9, ry: 0.44, rot: -0.3 },
      { x: 9.0, y: 9.6, rx: 0.8, ry: 0.4, rot: 1.1 },
      { x: 15.5, y: 7.0, rx: 0.75, ry: 0.35, rot: 0 },
      { x: 22.4, y: 7.0, rx: 0.6, ry: 0.35, rot: 0 },
    ],
    iron: [
      { x: 7.6, y: 4.2, r: 0.4, kind: "labile" },
      { x: 5.2, y: 9.4, r: 0.4, kind: "labile" },
      { x: 6.0, y: 7.0, r: 0.5, kind: "nuclear" },   // chromatin-bound, inside the nucleus
      { x: 22.6, y: 7.0, r: 0.35, kind: "labile" },
    ],
    nm: [{ x: 9.0, y: 7.4, r: 1.15 }],
  };
}

/* paint organelles into mask + per-voxel fields */
export function rasterize(geo, obj, prm) {
  const { nx, ny, hx } = geo;
  const n = nx * ny;
  const mask = geo.mask.slice();
  const mitoShell = new Float64Array(n);  // 1 where MAO sits (OMM voxels)
  const feT = new Float64Array(n);        // total chelatable iron, µM
  const nmMask = new Uint8Array(n);

  const X = i => (i + 0.5) * hx, Y = j => (j + 0.5) * hx;

  // neuromelanin first: it displaces cytosol
  for (const g of obj.nm) {
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      if (mask[k] === OUTSIDE) continue;
      if ((X(i) - g.x) ** 2 + (Y(j) - g.y) ** 2 <= g.r * g.r) { mask[k] = NM; nmMask[k] = 1; }
    }
  }

  // mitochondria: matrix voxels are MITO; MAO lives on the surface, so the
  // source is laid on the one-voxel shell just OUTSIDE the matrix.
  const isMito = new Uint8Array(n);
  for (const m of obj.mito) {
    const c = Math.cos(m.rot || 0), s = Math.sin(m.rot || 0);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      if (mask[k] !== CYTO) continue;
      const dx = X(i) - m.x, dy = Y(j) - m.y;
      const u = (dx * c + dy * s) / m.rx, v = (-dx * s + dy * c) / m.ry;
      if (u * u + v * v <= 1) { isMito[k] = 1; }
    }
  }
  for (let k = 0; k < n; k++) if (isMito[k]) mask[k] = MITO;
  // shell = cytosolic voxels with a mitochondrial neighbour
  for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) {
    const k = j * nx + i;
    if (mask[k] !== CYTO && mask[k] !== NUCLEUS) continue;
    if (isMito[k - 1] || isMito[k + 1] || isMito[k - nx] || isMito[k + nx]) mitoShell[k] = 1;
  }

  // iron pools
  for (const f of obj.iron) {
    const amp = f.kind === "nuclear" ? prm.feNuclear : prm.fePool;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      if (mask[k] !== CYTO && mask[k] !== NUCLEUS) continue;
      if ((X(i) - f.x) ** 2 + (Y(j) - f.y) ** 2 <= f.r * f.r) feT[k] += amp;
    }
  }
  // background labile iron everywhere in cytosol and nucleus
  for (let k = 0; k < n; k++) {
    if (mask[k] === CYTO || mask[k] === NUCLEUS) feT[k] += prm.feBackground;
  }
  // neuromelanin-bound iron: present but chelated. Redox-active only to the
  // extent prm.nmRedoxFraction says, which the literature does not settle.
  for (let k = 0; k < n; k++) {
    if (mask[k] === NM) feT[k] = prm.feNM * prm.nmRedoxFraction;
  }

  let shellVox = 0;
  for (let k = 0; k < n; k++) if (mitoShell[k]) shellVox++;
  return { mask, mitoShell, shellVox, feT, nmMask, isMito };
}

/* where each species may go. H2O2 crosses every membrane here (VDAC on the
 * OMM, nuclear pores); superoxide is charged and does not; glutathione is
 * cytosolic and enters the nucleus through pores. */
export const PERM = {
  H: k => k === CYTO || k === NUCLEUS || k === MITO || k === NM,
  S: k => k === CYTO || k === NUCLEUS || k === NM,
  G: k => k === CYTO || k === NUCLEUS || k === NM,
  // cytosolic dopamine. It does not enter the mitochondrial matrix: MAO sits on
  // the outer membrane with its active site facing the cytosol.
  D: k => k === CYTO || k === NUCLEUS,
};

/* ------------------------------------------------------- derived lengths */
/* Scavenging load on HO·: Σ kᵢ[Sᵢ], s⁻¹. Protein dominates by three orders of
 * magnitude because it is present at molar residue concentrations. */
export function ohSink(p) {
  return p.kOhProtein * p.proteinResidues
       + p.kOhGsh * p.gshTotal
       + p.kOhDna * p.dnaNucleotides
       + p.kOhLipid * p.lipidAllylic;
}

export function lengths(p) {
  const kOh = ohSink(p);
  const kH = h2o2Sink(p);
  const kS = p.kSod * p.sod;
  return {
    ohSink: kOh,
    ohTau: 1 / kOh,
    ohLen: Math.sqrt(p.dOh / kOh),            // µm
    h2o2Sink: kH,
    h2o2Tau: 1 / kH,
    h2o2Len: Math.sqrt(p.dH2o2 / kH),
    sodSink: kS,
    o2Tau: 1 / kS,
    o2Len: Math.sqrt(p.dO2m / kS),
    ratio: Math.sqrt(p.dH2o2 / kH) / Math.sqrt(p.dOh / kOh),
  };
}

export function h2o2Sink(p) {
  return p.kPrx * p.prx + p.kGpx * p.gpx + p.kCat * p.catalase;
}

/* branching of one HO· over targets — the fraction of radicals each takes */
export function ohBranching(p) {
  const prot = p.kOhProtein * p.proteinResidues;
  const gsh  = p.kOhGsh * p.gshTotal;
  const dna  = p.kOhDna * p.dnaNucleotides;
  const lip  = p.kOhLipid * p.lipidAllylic;
  const tot = prot + gsh + dna + lip;
  return { protein: prot / tot, gsh: gsh / tot, dna: dna / tot, lipid: lip / tot, total: tot };
}

/* ------------------------------------------------- the 1D hydroxyl probe */
/* Solve  D φ'' − k φ + Pδ = 0  radially around one Fenton site, on a grid in
 * NANOMETRES, to show the profile really does vanish inside one µm-grid voxel.
 * Returns concentration in µM against radius in nm. */
/* The exact steady 3D point source, φ(r) = (Q/4πDr)·exp(−r/L), on a nanometre
 * window. Two things are returned per radius, and they answer different
 * questions:
 *   rel  — φ(r) relative to φ at 1 nm. A point source diverges as 1/r, so this
 *          curve is dominated near the origin by geometry, not by the sink.
 *          It is not normalised to the innermost sample, which would make the
 *          plotted shape depend on nR.
 *   cum  — the fraction of all the radicals released that have already reacted
 *          by radius r, 1 − (1 + r/L)·exp(−r/L). This is the quantity that
 *          says how far the damage reaches, and it is what the page plots.
 * L is in nanometres. */
export function ohProfile(p, { rMaxNm = 20, nR = 400 } = {}) {
  const k = ohSink(p);                      // s⁻¹
  const D = p.dOh;                          // µm²/s
  const L = Math.sqrt(D / k) * 1000;        // nm
  const phi = r => Math.exp(-r / L) / r;
  const ref = phi(1);
  const out = [];
  for (let i = 1; i <= nR; i++) {
    const r = (i / nR) * rMaxNm;
    out.push({ r, rel: phi(r) / ref, cum: 1 - (1 + r / L) * Math.exp(-r / L) });
  }
  return { L, points: out };
}

/* ------------------------------------------------------------- the solver */
export function makeField(geo, raster, p) {
  const n = geo.nx * geo.ny;
  return {
    H: new Float64Array(n),         // H2O2, µM
    S: new Float64Array(n),         // superoxide, µM
    G: new Float64Array(n).fill(0), // GSH, µM — filled below
    D: new Float64Array(n),         // cytosolic dopamine, µM (uptake mode only)
    Fe2: new Float64Array(n),       // ferrous iron, µM
    oh: new Float64Array(n),        // HO· production rate, µM/s
    t: 0,
  };
}

export function initField(f, geo, raster, p) {
  const n = geo.nx * geo.ny;
  for (let k = 0; k < n; k++) {
    const m = raster.mask[k];
    f.H[k] = 0; f.S[k] = 0; f.oh[k] = 0; f.D[k] = 0;
    f.G[k] = PERM.G(m) ? p.gshTotal : 0;
    f.Fe2[k] = raster.feT[k] * p.feFerrousFraction;
  }
  f.t = 0;
  return f;
}

/* Source terms, in µM/s, built from the dopamine model's own fluxes.
 *   maoFlux  — µM/s of dopamine deaminated, whole-terminal average (engine
 *              fluxes.MAO). One H2O2 per deamination.
 *   cdaConc  — cytosolic dopamine, µM (engine state.cda).
 * The spatial source integrates to the same total as the well-mixed flux: MAO
 * is concentrated onto the mitochondrial shell and scaled by the volume ratio,
 * so no H2O2 is created or destroyed by the act of localising it. */
export function buildSources(geo, raster, p, drive) {
  const n = geo.nx * geo.ny;
  const pH = new Float64Array(n);   // H2O2 production, µM/s
  const pS = new Float64Array(n);   // superoxide production, µM/s

  let cytoVox = 0;
  for (let k = 0; k < n; k++) if (PERM.H(raster.mask[k])) cytoVox++;

  // --- MAO on the outer mitochondrial membrane ---
  // total molecules/s over the cell = maoFlux × cellVolume. Spread over the
  // shell voxels only.
  const shell = raster.shellVox || 1;
  const maoLocal = drive.maoFlux * (cytoVox / shell) * p.maoMitoFraction;
  // the remainder is MAO that is not on a drawn mitochondrion (small
  // mitochondria below the grid, and the fraction of MAO elsewhere)
  const maoDiffuse = drive.maoFlux * (1 - p.maoMitoFraction);

  // --- cytosolic autoxidation of free dopamine -> superoxide ---
  const autoxFlux = p.kAutox * drive.cdaConc;              // µM/s of dopamine oxidised
  const sFromAutox = autoxFlux * p.superoxidePerDa;

  for (let k = 0; k < n; k++) {
    const m = raster.mask[k];
    if (PERM.H(m)) pH[k] += maoDiffuse;
    if (raster.mitoShell[k]) pH[k] += maoLocal;
    if (PERM.S(m)) pS[k] += sFromAutox;
  }
  return { mode: "terminal", pH, pS, maoLocal, maoDiffuse, autoxFlux, cytoVox, shellVox: shell };
}

/* The MSN source.
 *
 * A medium spiny neuron synthesises no dopamine. It has no tyrosine
 * hydroxylase, no vesicles of its own, and nothing to deaminate unless
 * dopamine arrives from outside and gets in. So the oxidant source cannot be
 * imposed as a flux the way the terminal's is: it has to be the consequence of
 * a dopamine field, and the dopamine field has to be solved.
 *
 * Getting in, in an MSN, is not DAT. The dopamine transporter is on the
 * dopaminergic terminal, not on the spiny neuron. What the spiny neuron has is
 * uptake-2: PMAT (SLC29A4) and OCT3 (SLC22A3), low affinity and high capacity.
 * Duan & Wang 2010 put PMAT's Km for dopamine at 406 µM and OCT3's at 1,033 µM.
 * Extracellular dopamine in striatum sits near 0.02–0.05 µM. That is a
 * ten-thousandth of Km, so uptake-2 never saturates here and the flux is
 * strictly first order in extracellular dopamine:
 *
 *     J = (Vmax/Km)·[DA]out  ≡  P·[DA]out,   P in µm/s
 *
 * Writing it as a permeability also makes it bidirectional, which uptake-2 is,
 * so the same term carries dopamine back out when the cytosol runs higher than
 * the cleft. The whole dopamine field, and therefore the whole peroxide field,
 * is then LINEAR in extracellular dopamine. That matters more than it looks:
 * the absolute size of P is the worst-known number in this layer, and because
 * the system is linear, every map SHAPE and every ratio between two places in
 * the cell is independent of it. Only the absolute concentrations move.
 *
 * Returned is a set of rate constants, s⁻¹, not fluxes. `step` multiplies them
 * by the local dopamine each iteration.
 *   rH[k]  H2O2 produced per second per µM of local cytosolic dopamine
 *   rS[k]  superoxide likewise
 *   rD[k]  dopamine removed per second (MAO-A + autoxidation + any COMT)
 */
export function buildUptakeSources(geo, raster, p, drive) {
  const n = geo.nx * geo.ny;
  const rH = new Float64Array(n);
  const rS = new Float64Array(n);
  const rD = new Float64Array(n);
  const pH = new Float64Array(n);
  const pS = new Float64Array(n);

  let cytoVox = 0, daVox = 0;
  for (let k = 0; k < n; k++) {
    if (PERM.H(raster.mask[k])) cytoVox++;
    if (PERM.D(raster.mask[k])) daVox++;
  }
  const shell = raster.shellVox || 1;

  // MAO-A is the MSN's enzyme. Sader-Mazbar 2013 found MAO-A strongly
  // expressed in medium spiny neurons and MAO-B in glia, with only a little
  // MAO-B in the neurons; blocking MAO-A raised striatal dopamine more than
  // tenfold where blocking MAO-B managed 1.8–2.8×. So the MSN's own peroxide
  // comes from MAO-A, and most of the MAO-B in the tissue belongs to cells
  // that are not in this picture.
  //
  // drive.maoRate is the dopamine model's own first-order MAO rate constant on
  // cytosolic dopamine, fluxes.MAO / state.cda, in s⁻¹. Taking it from there
  // rather than from a parameter means every drug preset still reaches these
  // maps: an MAO inhibitor lowers it and cocaine raises drive.eda. What it does
  // NOT carry is an MSN-specific MAO capacity, which is not in the literature I
  // could find — Sader-Mazbar shows MAO-A is there and dominant but gives no
  // Vmax. So the MSN borrows the terminal's MAO capacity and changes only which
  // enzyme it is attributed to. That is a labelled assumption, not a number.
  const kMao = (drive.maoRate != null ? drive.maoRate : p.kMaoA);
  const onShell = kMao * p.maoMitoFraction * (daVox / shell);
  const diffuse = kMao * (1 - p.maoMitoFraction);

  for (let k = 0; k < n; k++) {
    const m = raster.mask[k];
    if (!PERM.D(m)) continue;
    let kLocal = diffuse;
    if (raster.mitoShell[k]) kLocal += onShell;
    rH[k] = kLocal;                              // one H2O2 per deamination
    rS[k] = p.kAutox * p.superoxidePerDa;
    rD[k] = kLocal + p.kAutox + p.kComtCyto;
  }
  return {
    mode: "uptake", rH, rS, rD, pH, pS,
    eda: drive.eda, pUptake2: p.pUptake2,
    kMaoWhole: kMao, onShell, diffuse, cytoVox, daVox, shellVox: shell,
    maoA: kMao * p.msnMaoAShare, maoB: kMao * (1 - p.msnMaoAShare),
    maoLocal: 0, maoDiffuse: 0, autoxFlux: 0,
  };
}

/* one explicit step. dt must satisfy the stability bound from stableDt(). */
export function step(f, geo, raster, p, src, dt) {
  const { nx, ny, hx } = geo;
  const inv = 1 / (hx * hx);
  const mask = raster.mask;
  const { H, S, G, Fe2, oh } = f;
  const Hn = new Float64Array(H.length), Sn = new Float64Array(S.length),
        Gn = new Float64Array(G.length);

  const kPrx = p.kPrx * p.prx, kCat = p.kCat * p.catalase;
  const kSodS = p.kSod * p.sod;
  const kFen = p.kFenton;

  const lap = (A, k, permit, self) => {
    // zero-flux at impermeable neighbours; the plasma membrane is handled
    // separately as a flux, not as a Dirichlet value.
    let s = 0;
    const i = k % nx, j = (k - i) / nx;
    const nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1,
                j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1];
    for (const q of nb) {
      if (q < 0 || !permit(mask[q])) continue;
      s += A[q] - self;
    }
    return s * inv;
  };

  // how many faces of this voxel look out at the extracellular space
  const exposed = k => {
    const i = k % nx, j = (k - i) / nx;
    let faces = 0;
    if (i === 0 || mask[k - 1] === OUTSIDE) faces++;
    if (i === nx - 1 || mask[k + 1] === OUTSIDE) faces++;
    if (j === 0 || mask[k - nx] === OUTSIDE) faces++;
    if (j === ny - 1 || mask[k + nx] === OUTSIDE) faces++;
    return faces;
  };

  // In uptake mode the oxidant sources are not given: they are whatever the
  // local dopamine makes this instant. Refresh them from the current dopamine
  // field, run the oxidants, then advance dopamine at the end of the step.
  if (src.mode === "uptake") {
    for (let k = 0; k < H.length; k++) {
      if (!PERM.D(mask[k])) { src.pH[k] = 0; src.pS[k] = 0; continue; }
      src.pH[k] = src.rH[k] * f.D[k];
      src.pS[k] = src.rS[k] * f.D[k];
    }
  }

  for (let k = 0; k < H.length; k++) {
    const m = mask[k];
    if (!PERM.H(m) && !PERM.S(m)) { Hn[k] = 0; Sn[k] = 0; Gn[k] = G[k]; continue; }

    // --- superoxide ---
    let sNew = S[k];
    if (PERM.S(m)) {
      const dS = p.dO2m * lap(S, k, PERM.S, S[k]) + src.pS[k] - kSodS * S[k];
      sNew = Math.max(0, S[k] + dt * dS);
    } else sNew = 0;
    Sn[k] = sNew;

    // --- glutathione ---
    let gNew = G[k];
    if (PERM.G(m)) {
      const vGpx = p.kGpx * p.gpx * H[k] * (G[k] / Math.max(1e-9, p.gshTotal));
      const dG = p.dGsh * lap(G, k, PERM.G, G[k])
               - 2 * vGpx + p.kGr * (p.gshTotal - G[k]);
      gNew = Math.max(0, G[k] + dt * dG);
    }
    Gn[k] = gNew;

    // --- hydrogen peroxide ---
    if (PERM.H(m)) {
      const gpxRate = p.kGpx * p.gpx * (G[k] / Math.max(1e-9, p.gshTotal));
      const fenRate = kFen * Fe2[k];
      let dH = p.dH2o2 * lap(H, k, PERM.H, H[k])
             + src.pH[k]
             + 0.5 * kSodS * S[k]                        // 2 O2·⁻ -> 1 H2O2
             - (kPrx + kCat + gpxRate + fenRate) * H[k];
      // plasma-membrane efflux: voxels with an OUTSIDE neighbour lose
      // P·A/V·(H − H_out) = P/hx·(H − H_out) per exposed face
      const i = k % nx, j = (k - i) / nx;
      let faces = 0;
      if (i === 0 || mask[k - 1] === OUTSIDE) faces++;
      if (i === nx - 1 || mask[k + 1] === OUTSIDE) faces++;
      if (j === 0 || mask[k - nx] === OUTSIDE) faces++;
      if (j === ny - 1 || mask[k + nx] === OUTSIDE) faces++;
      if (faces) dH -= faces * (p.pMembrane / hx) * (H[k] - p.h2o2Outside);
      Hn[k] = Math.max(0, H[k] + dt * dH);
    } else Hn[k] = 0;
  }

  // --- iron redox cycling and the hydroxyl production map ---
  for (let k = 0; k < H.length; k++) {
    const feT = raster.feT[k];
    if (feT <= 0) { oh[k] = 0; continue; }
    const fen = kFen * Fe2[k] * H[k];                  // µM/s of HO·
    const fe3 = feT - Fe2[k];
    const dFe = -fen + p.kFeReduce * fe3;
    Fe2[k] = Math.min(feT, Math.max(0, Fe2[k] + dt * dFe));
    oh[k] = fen;
  }

  // --- cytosolic dopamine, uptake mode only ---
  // in through uptake-2 at every exposed face, out the same way, diffusing
  // inside, removed by MAO-A and autoxidation wherever those sit.
  // Normally the dopamine field is pre-solved by solveDopamine() and held
  // fixed here, because it equilibrates about a thousand times more slowly
  // than peroxide does and marching it would cost a million steps. Setting
  // src.evolveD runs it anyway, which is how the check confirms that the
  // pre-solved field really is the steady state of this same equation.
  if (src.mode === "uptake" && src.evolveD) {
    const D = f.D;
    const Dn = new Float64Array(D.length);
    for (let k = 0; k < D.length; k++) {
      if (!PERM.D(mask[k])) { Dn[k] = 0; continue; }
      let dD = p.dDaCyto * lap(D, k, PERM.D, D[k]) - src.rD[k] * D[k];
      const faces = exposed(k);
      if (faces) dD += faces * (p.pUptake2 / hx) * (src.eda - D[k]);
      Dn[k] = Math.max(0, D[k] + dt * dD);
    }
    f.D = Dn;
  }

  f.H = Hn; f.S = Sn; f.G = Gn;
  f.t += dt;
  return f;
}

/* largest stable explicit step: diffusion needs h²/(4D) in 2D, reactions need
 * 1/k, and the membrane flux needs hx/(4P). A safety factor of 0.4. */
export function stableDt(geo, p, { uptake = false } = {}) {
  const h2 = geo.hx * geo.hx;
  let dmax = Math.max(p.dH2o2, p.dO2m, p.dGsh);
  let kmax = Math.max(h2o2Sink(p), p.kSod * p.sod, p.kGr, 1);
  const bounds = [h2 / (4 * dmax), 1 / kmax, geo.hx / (4 * Math.max(1e-12, p.pMembrane))];
  if (uptake) {
    bounds.push(h2 / (4 * Math.max(1e-12, p.dDaCyto)));
    bounds.push(1 / Math.max(1, p.kMaoA + p.kAutox + p.kComtCyto));
    bounds.push(geo.hx / (4 * Math.max(1e-12, p.pUptake2)));
  }
  return 0.4 * Math.min(...bounds);
}

/* run to steady state. Returns the number of steps and the final residual. */
export function relax(f, geo, raster, p, src, { maxSteps = 200000, tol = 1e-7, dt = null } = {}) {
  const h = dt || stableDt(geo, p, { uptake: src && src.mode === "uptake" });
  let last = null, steps = 0, resid = Infinity;
  const probe = [];
  for (let k = 0; k < f.H.length; k += 7) if (PERM.H(raster.mask[k])) probe.push(k);
  for (let it = 0; it < maxSteps; it++) {
    step(f, geo, raster, p, src, h);
    steps++;
    if (it % 50 === 0) {
      let s = 0, m = 0;
      for (const k of probe) { s += f.H[k]; m = Math.max(m, f.H[k]); }
      if (last !== null && m > 0) {
        resid = Math.abs(s - last) / Math.max(1e-30, Math.abs(s));
        if (resid < tol) { last = s; break; }
      }
      last = s;
    }
  }
  return { steps, dt: h, resid, time: f.t };
}

/* ------------------------------------------------- the dopamine field */
/* Steady cytosolic dopamine, per µM of extracellular dopamine.
 *
 *   0 = D_da ∇²d − r(x)·d + n_faces·(P/hx)·(1 − d)
 *
 * d is dimensionless here: multiply by the extracellular concentration to get
 * µM. That the field can be scaled this way is the whole point — uptake-2 is
 * ten-thousand-fold below its Km at striatal dopamine levels, so the problem is
 * linear and the field's SHAPE does not depend on how much dopamine is outside,
 * nor on the absolute permeability, only on the ratio of permeability to
 * removal and on the geometry.
 *
 * Solved by Gauss–Seidel with over-relaxation rather than marched in time.
 * Marching is hopeless: dopamine's removal rate is about 1.4e-3 s⁻¹ against
 * peroxide's 2,018 s⁻¹, so dopamine needs a second of model time where peroxide
 * needs half a millisecond, at a step size peroxide's diffusion sets.
 *
 * The first guess is the well-mixed answer, total influx over total influx plus
 * total removal. It is a good guess for a reason worth stating: dopamine's own
 * diffusion length in cytosol, √(D/r), is about 330 µm. The cell is 20 µm
 * across. So cytosolic dopamine is nearly uniform, and the gradients that do
 * exist are of order (cell/330)², a fraction of a per cent.
 */
export function solveDopamine(geo, raster, p, src, { sweeps = 400, omega = 1.7, tol = 1e-12 } = {}) {
  const { nx, ny, hx } = geo;
  const n = nx * ny, mask = raster.mask;
  const a = p.dDaCyto / (hx * hx);
  const inflow = new Float64Array(n);   // faces·P/hx
  const nbCount = new Int32Array(n);
  const idx = [];

  for (let k = 0; k < n; k++) {
    if (!PERM.D(mask[k])) continue;
    idx.push(k);
    const i = k % nx, j = (k - i) / nx;
    let faces = 0, m = 0;
    const nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1,
                j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1];
    for (const q of nb) {
      if (q < 0 || mask[q] === OUTSIDE) { faces++; continue; }
      if (PERM.D(mask[q])) m++;
    }
    if (nb.some(q => q < 0)) { /* domain edge already counted as exposed */ }
    inflow[k] = faces * (p.pUptake2 / hx);
    nbCount[k] = m;
  }

  // well-mixed first guess
  let infSum = 0, remSum = 0;
  for (const k of idx) { infSum += inflow[k]; remSum += src.rD[k]; }
  const guess = infSum / Math.max(1e-30, infSum + remSum);
  const d = new Float64Array(n);
  for (const k of idx) d[k] = guess;

  /* sweeps = 0 asks for the well-mixed field itself, which is what the page
   * uses. It is not a shortcut taken on faith: solved out to 8,000 sweeps the
   * field departs from uniform by 0.18% of its own mean, and holding it
   * uniform puts every voxel within 0.23% of that solved field. Against an
   * uptake permeability known only to a factor of three that is nothing, and
   * it is the difference between a map that redraws instantly and one that
   * costs 2.4 s per slider move. Check 22 measures the 0.23% and fails if it
   * grows. */
  let resid = sweeps > 0 ? Infinity : 0, used = 0;
  for (let s = 0; s < sweeps; s++) {
    let maxDelta = 0;
    for (const k of idx) {
      const i = k % nx, j = (k - i) / nx;
      let sum = 0;
      if (i > 0 && PERM.D(mask[k - 1])) sum += d[k - 1];
      if (i < nx - 1 && PERM.D(mask[k + 1])) sum += d[k + 1];
      if (j > 0 && PERM.D(mask[k - nx])) sum += d[k - nx];
      if (j < ny - 1 && PERM.D(mask[k + nx])) sum += d[k + nx];
      const denom = a * nbCount[k] + src.rD[k] + inflow[k];
      const next = (a * sum + inflow[k]) / Math.max(1e-30, denom);
      const delta = next - d[k];
      d[k] += omega * delta;
      if (d[k] < 0) d[k] = 0;
      maxDelta = Math.max(maxDelta, Math.abs(delta));
    }
    used = s + 1;
    resid = maxDelta;
    if (maxDelta < tol) break;
  }

  /* Put the field back on the global balance.
   *
   * Dopamine's diffusion coefficient over this grid gives a ~1.5e4 /s coupling
   * between neighbours against a removal rate of ~1.4e-3 /s, four orders of
   * magnitude apart, so the field is nearly a constant and Gauss-Seidel is
   * solving something very close to a pure Laplacian. The per-sweep change
   * falls to nothing long before the one mode that sets the overall level has
   * finished moving, so sweeping harder does not help: after 40,000 sweeps the
   * field can still be several per cent off the balance that total uptake
   * equals total removal.
   *
   * That balance is exact, and it is one number, so impose it rather than
   * iterate toward it. Scaling the whole field by s and asking for
   *   sum inflow*(1 - s d) = sum rD*(s d)
   * gives s in closed form. The uniform first guess already satisfies it, so
   * this only undoes the drift the sweeps introduced; it changes the level,
   * not the shape, which is what the sweeps are actually good at. The size of
   * the correction is reported as balanceShift so a check can see it.
   */
  let infFree = 0, infUsed = 0, remUsed = 0;
  for (const k of idx) {
    infFree += inflow[k];
    infUsed += inflow[k] * d[k];
    remUsed += src.rD[k] * d[k];
  }
  const scale = infFree / Math.max(1e-30, infUsed + remUsed);
  if (isFinite(scale) && scale > 0) for (const k of idx) d[k] *= scale;

  let lo = Infinity, hi = 0, sum = 0;
  for (const k of idx) { lo = Math.min(lo, d[k]); hi = Math.max(hi, d[k]); sum += d[k]; }
  const mean = sum / Math.max(1, idx.length);
  return {
    d, sweeps: used, resid, guess, mean, min: lo, max: hi,
    uniform: used === 0,
    balanceShift: Math.abs(scale - 1),
    spread: mean > 0 ? (hi - lo) / mean : 0,
    voxels: idx.length,
    diffusionLength: Math.sqrt(p.dDaCyto / Math.max(1e-30, remSum / Math.max(1, idx.length))),
  };
}

/* Put a solved dopamine field on the state at a given extracellular level. */
export function applyDopamine(f, geo, raster, sol, eda) {
  for (let k = 0; k < f.D.length; k++) f.D[k] = sol.d[k] * eda;
  return f;
}

/* --------------------------------------- steady peroxide, solved directly */
/* The same steady state `relax` marches to, got by solving the linear system
 * instead. Marching costs h²/(4D) per step, so a 10 nm grid — which is what a
 * 0.12 µm spine neck needs — would take hundreds of thousands of steps on
 * hundreds of thousands of voxels. Solving is the only way to put a real spine
 * neck on a grid.
 *
 *   0 = D∇²H − (k_Prx + k_cat + k_GPx + k_Fenton·[Fe²⁺])·H
 *       − n_faces·(P/hx)·(H − H_out) + p(x)
 *
 * Two approximations against the marched solver, both small and both checked:
 * glutathione is held at its resting total rather than being depleted, which
 * costs the GPx term its feedback, and superoxide dismutation is not fed back
 * as a peroxide source unless the caller puts it in `src.pH`. On the terminal
 * geometry GPx carries 0.7% of the removal and Fenton 0.0000%, so the check
 * below finds the two solutions agree to a fraction of a per cent.
 */
/* A resumable Gauss-Seidel solver for the steady peroxide field.
 *
 * The setup (which voxels, how many neighbours, how much membrane) costs a pass
 * over the whole grid, so it is done once and kept. sweep(n) then runs n sweeps
 * and returns, which is what lets the page settle a 10 nm grid over several
 * frames instead of locking up for twenty seconds on one. */
export function steadyHSolver(geo, raster, p, src, { omega = 1.8 } = {}) {
  const { nx, ny, hx } = geo;
  const n = nx * ny, mask = raster.mask;
  const a = p.dH2o2 / (hx * hx);
  const kPrx = p.kPrx * p.prx, kCat = p.kCat * p.catalase, kGpx = p.kGpx * p.gpx;
  const idx = [], nbCount = new Int32Array(n), memb = new Float64Array(n),
        kloss = new Float64Array(n);

  for (let k = 0; k < n; k++) {
    if (!PERM.H(mask[k])) continue;
    idx.push(k);
    const i = k % nx, j = (k - i) / nx;
    let faces = 0, m = 0;
    const nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1,
                j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1];
    for (const q of nb) {
      if (q < 0 || mask[q] === OUTSIDE) { faces++; continue; }
      if (PERM.H(mask[q])) m++;
    }
    nbCount[k] = m;
    memb[k] = faces * (p.pMembrane / hx);
    kloss[k] = kPrx + kCat + kGpx + p.kFenton * raster.feT[k] * p.feFerrousFraction;
  }

  const H = new Float64Array(n);
  let resid = Infinity, used = 0;
  const sweep = (count = 1, tol = 0) => {
  for (let s = 0; s < count; s++) {
    let maxDelta = 0, scale = 0;
    for (const k of idx) {
      const i = k % nx, j = (k - i) / nx;
      let sum = 0;
      if (i > 0 && PERM.H(mask[k - 1])) sum += H[k - 1];
      if (i < nx - 1 && PERM.H(mask[k + 1])) sum += H[k + 1];
      if (j > 0 && PERM.H(mask[k - nx])) sum += H[k - nx];
      if (j < ny - 1 && PERM.H(mask[k + nx])) sum += H[k + nx];
      const denom = a * nbCount[k] + kloss[k] + memb[k];
      const next = (a * sum + src.pH[k] + memb[k] * p.h2o2Outside) / Math.max(1e-30, denom);
      const delta = next - H[k];
      H[k] += omega * delta;
      if (H[k] < 0) H[k] = 0;
      if (Math.abs(delta) > maxDelta) maxDelta = Math.abs(delta);
      if (H[k] > scale) scale = H[k];
    }
    used++;
    resid = scale > 0 ? maxDelta / scale : maxDelta;
    if (resid < tol) break;
  }
  return resid;
  };
  return { sweep, H, voxels: idx.length,
           get sweeps() { return used; }, get resid() { return resid; } };
}

/* Solve it in one go. Same answer, no resumption. */
export function solveSteadyH(geo, raster, p, src, { sweeps = 4000, omega = 1.8, tol = 1e-11 } = {}) {
  const S = steadyHSolver(geo, raster, p, src, { omega });
  S.sweep(sweeps, tol);
  return { H: S.H, sweeps: S.sweeps, resid: S.resid, voxels: S.voxels };
}

/* ------------------------------------------------- the spine question */
/* Is a spine head its own peroxide microdomain?
 *
 * The head has no mitochondrion — one does not fit — so it makes no peroxide of
 * its own and everything it sees has to come up the neck. Against that, the
 * head destroys peroxide at the cytosolic rate k and loses it through its own
 * membrane. Compare the two, both as volume flows in µm³/s:
 *
 *   neck conductance      g = D·A_neck / L_neck
 *   removal in the head   k·V_head  (+ membrane efflux P·A_head)
 *
 * and to first order the head sits at
 *
 *   c_head / c_shaft ≈ g / (g + k·V_head + P·A_head)
 *
 * This function returns that estimate for the 3D cylinder and for the 2D slice
 * the solver actually uses, which are not the same geometry and should not be
 * quoted as if they were. `spineSolve` below gets the answer from the solver;
 * this is what it is checked against.
 */
/* A neck is not a resistor. The cytosol inside the neck destroys peroxide too,
 * and the neck is longer than one peroxide diffusion length (λ = √(D/k) ≈ 0.42
 * µm against a neck 0.5 µm long), so the neck attenuates on its own before the
 * head's own removal gets a say. Solving the 1D cable along the neck,
 *
 *     D c'' = k c,   c(0) = c_shaft,   −D·A_n·c'(L) = G·c(L)
 *
 * with G = k·V_head + P·A_head the head's total removal, gives
 *
 *     c_head / c_shaft = 1 / [ cosh(L/λ) + (G·λ / (D·A_n))·sinh(L/λ) ]
 *
 * which has a consequence worth stating on its own: as the neck is widened
 * without limit the second term vanishes but the first does not, so a neck 0.5
 * µm long caps the head at 1/cosh(L/λ) of the shaft HOWEVER WIDE IT IS. The
 * simple conductance ratio g/(g + G), which ignores that, is returned as
 * `ratioResistor` for comparison and is the wrong answer here.
 */
export function spineEstimate(p, g) {
  const D = p.dH2o2, k = h2o2Sink(p);
  const lam = Math.sqrt(D / k);
  const Ln = g.neckLen, rn = g.neckDia / 2, rh = g.headDia / 2, hl = g.headLen;
  const t = p.sliceThickness;
  const ch = Math.cosh(Ln / lam), sh = Math.sinh(Ln / lam);

  const cable = (An, G) => {
    const gl = D * An / lam;
    return 1 / (ch + (G / Math.max(1e-30, gl)) * sh);
  };

  // 3D: cylindrical neck, cylindrical head
  const An3 = Math.PI * rn * rn;
  const Vh3 = Math.PI * rh * rh * hl;
  const Ah3 = 2 * Math.PI * rh * hl + Math.PI * rh * rh;   // side + top
  const G3 = k * Vh3 + p.pMembrane * Ah3;

  // 2D slice of thickness t: neck is a strip, head an ellipse
  const An2 = g.neckDia * t;
  const Vh2 = Math.PI * rh * hl * t;        // ellipse area × thickness
  const per = Math.PI * (3 * (rh + hl / 2) - Math.sqrt((3 * rh + hl / 2) * (rh + 3 * hl / 2)));
  const Ah2 = Math.max(0, per - g.neckDia) * t;
  const G2 = k * Vh2 + p.pMembrane * Ah2;

  // neck diameter at which the head reaches half the shaft, if there is one.
  // Solving 1/(ch + (G λ/(D A_n)) sh) = 1/2 for A_n needs ch < 2.
  const widest = 1 / ch;                        // the best any neck can do
  const solveDia = (threeD) => {
    if (widest <= 0.5) return null;             // no diameter reaches a half
    const want = (2 - ch) / sh;                 // = G·λ/(D·A_n)
    if (threeD) {
      const An = (k * Vh3 + p.pMembrane * Ah3) * lam / (D * want);
      return 2 * Math.sqrt(An / Math.PI);
    }
    const An = G2 * lam / (D * want);
    return An / t;
  };
  // the neck LENGTH at which even an infinitely wide neck leaves the head at a
  // half: cosh(L/λ) = 2
  const crossoverLen = lam * Math.acosh(2);
  // and the length at which THIS neck, at the diameter it actually has, would
  // put the head at half the shaft. Monotone in L, so bisect.
  const lenAtHalf = (An, G) => {
    const gl = D * An / lam;
    const r = L => 1 / (Math.cosh(L / lam) + (G / Math.max(1e-30, gl)) * Math.sinh(L / lam));
    let lo = 1e-6, hi = 10;
    if (r(lo) < 0.5) return 0;
    if (r(hi) > 0.5) return null;
    for (let i = 0; i < 80; i++) { const mid = 0.5 * (lo + hi); if (r(mid) > 0.5) lo = mid; else hi = mid; }
    return 0.5 * (lo + hi);
  };

  return {
    k, D, lambda: lam, neckLengthConstants: Ln / lam, widestPossible: widest,
    three: { g: D * An3 / Ln, removal: k * Vh3, efflux: p.pMembrane * Ah3,
             ratio: cable(An3, G3), ratioResistor: (D * An3 / Ln) / (D * An3 / Ln + G3),
             vHead: Vh3, aNeck: An3 },
    two:   { g: D * An2 / Ln, removal: k * Vh2, efflux: p.pMembrane * Ah2,
             ratio: cable(An2, G2), ratioResistor: (D * An2 / Ln) / (D * An2 / Ln + G2),
             vHead: Vh2, aNeck: An2 },
    crossoverDia3: solveDia(true), crossoverDia2: solveDia(false), crossoverLen,
    crossoverLen3: lenAtHalf(An3, G3), crossoverLen2: lenAtHalf(An2, G2),
  };
}

/* Solve the spine zoom and measure head against shaft. The source is uniform
 * through the shaft rather than put on one mitochondrion, so that the answer is
 * about neck geometry and not about where a mitochondrion happens to sit. */
export function spineSolve(p, opts = {}) {
  const geo = spineGeometry(opts);
  const raster = rasterize(geo, { mito: [], iron: [], nm: [] }, p);
  const n = geo.nx * geo.ny;
  const src = {
    mode: "terminal",
    pH: new Float64Array(n), pS: new Float64Array(n),
    maoLocal: 0, maoDiffuse: 0, autoxFlux: 0,
  };
  const rate = opts.shaftSource != null ? opts.shaftSource : 1;   // µM/s in the shaft
  for (let k = 0; k < n; k++) if (geo.tag[k] === 1) src.pH[k] = rate;

  const f = initField(makeField(geo, raster, p), geo, raster, p);
  const rr = solveSteadyH(geo, raster, p, src,
                          { sweeps: opts.sweeps || 6000, tol: opts.tol || 1e-10 });
  f.H = rr.H;

  // measure the middle spine, so the ends of the window cannot reach it
  const mid = geo.spines[Math.floor(geo.spines.length / 2)];
  const X = i => (i + 0.5) * geo.hx;
  let head = 0, headN = 0, neck = 0, neckN = 0, shaft = 0, shaftN = 0, tip = 0;
  for (let k = 0; k < n; k++) {
    if (!geo.tag[k]) continue;
    const i = k % geo.nx;
    const near = Math.abs(X(i) - mid.x) <= geo.headDia / 2 + geo.hx;
    if (geo.tag[k] === 3 && near) { head += f.H[k]; headN++; tip = Math.max(tip, f.H[k]); }
    if (geo.tag[k] === 2 && near) { neck += f.H[k]; neckN++; }
    if (geo.tag[k] === 1 && near) { shaft += f.H[k]; shaftN++; }
  }
  const meanHead = headN ? head / headN : 0;
  const meanShaft = shaftN ? shaft / shaftN : 0;
  return {
    geo, raster, f, src, relax: rr,
    meanHead, meanNeck: neckN ? neck / neckN : 0, meanShaft,
    ratio: meanShaft > 0 ? meanHead / meanShaft : 0,
    estimate: spineEstimate(p, geo),
    neckVoxels: geo.neckDia / geo.hx,
  };
}

/* Sweep neck diameter and report where the head stops being a microdomain.
 * Solver points are expensive, so the sweep is analytic and a few solver points
 * are returned alongside for the page to plot on top of it. */
export function spineSweep(p, base = {}, { lo = 0.04, hi = 1.0, steps = 40 } = {}) {
  const pts = [];
  for (let s = 0; s <= steps; s++) {
    const neckDia = lo + (hi - lo) * (s / steps);
    const g = { ...spineGeometry({ ...base, neckDia }), neckDia };
    const e = spineEstimate(p, g);
    pts.push({ neckDia, ratio3: e.three.ratio, ratio2: e.two.ratio });
  }
  const g0 = spineGeometry(base);
  const e0 = spineEstimate(p, g0);
  return { points: pts, crossoverDia3: e0.crossoverDia3, crossoverDia2: e0.crossoverDia2,
           headDia: g0.headDia, at: e0 };
}

/* --------------------------------------------------------- measurements */
export function summarise(f, geo, raster, p, src) {
  const n = f.H.length;
  const br = ohBranching(p);
  let cytoVox = 0, sumH = 0, maxH = 0, minH = Infinity, sumS = 0, maxS = 0,
      sumOh = 0, maxOh = 0, minG = Infinity, sumG = 0;
  let argMaxH = 0, argMaxOh = 0;
  let nucOh = 0, nucVox = 0;
  for (let k = 0; k < n; k++) {
    const m = raster.mask[k];
    if (!PERM.H(m)) continue;
    cytoVox++;
    sumH += f.H[k]; sumS += f.S[k]; sumG += f.G[k]; sumOh += f.oh[k];
    if (f.H[k] > maxH) { maxH = f.H[k]; argMaxH = k; }
    if (f.H[k] < minH) minH = f.H[k];
    if (f.S[k] > maxS) maxS = f.S[k];
    if (f.oh[k] > maxOh) { maxOh = f.oh[k]; argMaxOh = k; }
    if (f.G[k] < minG) minG = f.G[k];
    if (m === NUCLEUS) { nucOh += f.oh[k]; nucVox++; }
  }
  const vox = geo.hx * geo.hx * p.sliceThickness;     // µm³ per cell
  const ohTotal = sumOh * vox * MOL_PER_UM3;          // radicals per second in the slice
  return {
    cytoVox, vox,
    meanH: sumH / cytoVox, maxH, minH, argMaxH,
    meanS: sumS / cytoVox, maxS,
    meanG: sumG / cytoVox, minG,
    meanOh: sumOh / cytoVox, maxOh, argMaxOh,
    ohTotal,
    ohPerSecond: {
      protein: ohTotal * br.protein, dna: ohTotal * br.dna,
      lipid: ohTotal * br.lipid, gsh: ohTotal * br.gsh,
    },
    nucleusOhRate: nucVox ? nucOh / nucVox : 0,
    dnaHitsPerSecond: nucOh * vox * MOL_PER_UM3 * br.dna,
    branching: br,
    lengths: lengths(p),
    sources: { maoLocal: src.maoLocal, maoDiffuse: src.maoDiffuse, autoxFlux: src.autoxFlux },
  };
}

/* total H2O2 production and removal, for the conservation check */
export function budget(f, geo, raster, p, src) {
  const { nx, ny, hx } = geo;
  const kPrx = p.kPrx * p.prx, kCat = p.kCat * p.catalase, kSodS = p.kSod * p.sod;
  let prod = 0, loss = 0, memb = 0, fenton = 0, prx = 0, gpx = 0, cat = 0, sodIn = 0, autox = 0, sodLoss = 0;
  for (let k = 0; k < f.H.length; k++) {
    const m = raster.mask[k];
    if (PERM.S(m)) { autox += src.pS[k]; sodLoss += kSodS * f.S[k]; }
    if (!PERM.H(m)) continue;
    prod += src.pH[k];
    sodIn += 0.5 * kSodS * f.S[k];
    prx += kPrx * f.H[k];
    cat += kCat * f.H[k];
    gpx += p.kGpx * p.gpx * (f.G[k] / Math.max(1e-9, p.gshTotal)) * f.H[k];
    fenton += p.kFenton * f.Fe2[k] * f.H[k];
    const i = k % nx, j = (k - i) / nx;
    let faces = 0;
    if (i === 0 || raster.mask[k - 1] === OUTSIDE) faces++;
    if (i === nx - 1 || raster.mask[k + 1] === OUTSIDE) faces++;
    if (j === 0 || raster.mask[k - nx] === OUTSIDE) faces++;
    if (j === ny - 1 || raster.mask[k + nx] === OUTSIDE) faces++;
    if (faces) memb += faces * (p.pMembrane / hx) * (f.H[k] - p.h2o2Outside);
  }
  loss = prx + cat + gpx + fenton + memb;
  return { prod, sodIn, inTotal: prod + sodIn, prx, cat, gpx, fenton, memb, loss,
           residual: Math.abs(prod + sodIn - loss) / Math.max(1e-30, prod + sodIn),
           autox, sodLoss };
}

/* dopamine in and out, for the uptake-mode conservation check. Everything that
 * comes in through uptake-2 leaves again as deamination, autoxidation, any
 * cytosolic COMT, or straight back out through the same transporter. */
export function dopamineBudget(f, geo, raster, p, src) {
  const { nx, ny, hx } = geo;
  let influx = 0, efflux = 0, mao = 0, autox = 0, comt = 0, vox = 0;
  for (let k = 0; k < f.D.length; k++) {
    if (!PERM.D(raster.mask[k])) continue;
    vox++;
    const i = k % nx, j = (k - i) / nx;
    let faces = 0;
    if (i === 0 || raster.mask[k - 1] === OUTSIDE) faces++;
    if (i === nx - 1 || raster.mask[k + 1] === OUTSIDE) faces++;
    if (j === 0 || raster.mask[k - nx] === OUTSIDE) faces++;
    if (j === ny - 1 || raster.mask[k + nx] === OUTSIDE) faces++;
    if (faces) {
      const j2 = faces * (p.pUptake2 / hx) * (src.eda - f.D[k]);
      if (j2 > 0) influx += j2; else efflux += -j2;
    }
    mao += src.rH[k] * f.D[k];
    autox += p.kAutox * f.D[k];
    comt += p.kComtCyto * f.D[k];
  }
  const out = mao + autox + comt + efflux;
  return { influx, efflux, mao, autox, comt, out, vox,
           residual: Math.abs(influx - out) / Math.max(1e-30, influx),
           maoShare: out > 0 ? mao / out : 0,
           effluxShare: out > 0 ? efflux / out : 0 };
}

/* Per-compartment peroxide means on an MSN or spine-zoom geometry. */
export function compartments(f, geo, raster) {
  const out = {};
  const add = (name, k) => {
    if (!out[name]) out[name] = { sum: 0, n: 0, max: 0 };
    out[name].sum += f.H[k]; out[name].n++;
    out[name].max = Math.max(out[name].max, f.H[k]);
  };
  const { nx, ny, hx } = geo;
  const X = i => (i + 0.5) * hx, Y = j => (j + 0.5) * hx;
  for (let k = 0; k < f.H.length; k++) {
    const m = raster.mask[k];
    if (!PERM.H(m)) continue;
    if (geo.tag) { const t = geo.tag[k];
      if (t === 1) add("shaft", k); else if (t === 2) add("neck", k); else if (t === 3) add("head", k);
      continue; }
    if (m === NUCLEUS) { add("nucleus", k); continue; }
    const i = k % nx, j = (k - i) / nx, x = X(i), y = Y(j);
    if (geo.cellType === "msn") {
      const inHead = geo.spines.some(s =>
        ((x - s.x) / s.headRx) ** 2 + ((y - s.headY) / s.headRy) ** 2 <= 1);
      if (inHead) { add("spineHead", k); continue; }
      const inNeck = geo.spines.some(s => Math.abs(x - s.x) <= s.neckR &&
        y >= Math.min(s.neckY0, s.neckY1) && y <= Math.max(s.neckY0, s.neckY1));
      if (inNeck) { add("spineNeck", k); continue; }
      if (geo.soma && ((x - geo.soma.cx) / geo.soma.rx) ** 2 + ((y - geo.soma.cy) / geo.soma.ry) ** 2 <= 1)
        add("soma", k);
      else if (geo.shaft && x >= geo.shaft.x0) add("dendrite", k);
      else add("proximal", k);
      continue;
    }
    add("cytosol", k);
  }
  for (const key of Object.keys(out)) out[key].mean = out[key].sum / Math.max(1, out[key].n);
  return out;
}
