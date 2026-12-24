/* probe.js — what a fluorescent probe would actually report from the oxidant fields.
 *
 * Units follow ox.js throughout: length um, time s, concentration uM,
 * second-order rate constants uM^-1 s^-1.
 *
 * Nothing here touches the DOM and nothing here mutates the oxidant field. The
 * one place the probe is allowed to act back on the chemistry is addedSink(),
 * which the caller may fold into the solver on purpose; everything else is a
 * read of a field the solver already produced.
 *
 * The arithmetic is deliberately plain. The point of this file is not clever
 * numerics, it is to put the probe constants and the photon budget in the same
 * place so the two can be compared, because the comparison is the answer.
 */

export const AVOGADRO = 6.02214076e23;
/* molecules per um^3 at 1 uM — same constant ox.js uses, repeated so this
 * module can be read on its own. */
export const MOL_PER_UM3 = 602.214076;

/* ---------- reversible genetically encoded probes ---------------------- */

/* A reversible probe is not a binding sensor and has no dissociation constant.
 * It sits in a race:
 *     reduced --k_ox[H]--> oxidised --k_red--> reduced
 * so the steady-state oxidised fraction is
 *     f = k_ox[H] / (k_ox[H] + k_red)
 * and the concentration at which the probe is half oxidised is k_red/k_ox.
 * That ratio is the honest analogue of a Kd, and it is set by how fast the
 * cell's thioredoxin system resets the probe, not by the probe's chemistry. */
export function halfPoint(kOx, kRed) {
  if (!(kOx > 0)) return Infinity;
  return kRed / kOx;                       // uM
}

export function oxidisedFraction(h, kOx, kRed) {
  const f = kOx * Math.max(h, 0);
  const d = f + kRed;
  return d > 0 ? f / d : 0;
}

/* Local slope of that curve, d(f)/d[H], in fraction per uM. Near zero
 * concentration it is kOx/kRed, which is where the probe is most sensitive —
 * and also where the signal change per molecule is smallest in absolute terms. */
export function sensitivity(h, kOx, kRed) {
  const d = kOx * Math.max(h, 0) + kRed;
  return d > 0 ? (kOx * kRed) / (d * d) : 0;
}

/* With no reductant present — a cuvette, or a cell whose thioredoxin has been
 * knocked out — the probe integrates instead. Time for a given fraction of the
 * probe to be oxidised at a fixed concentration. */
export function timeToFraction(h, kOx, frac) {
  const r = kOx * Math.max(h, 0);
  if (!(r > 0) || !(frac > 0) || frac >= 1) return Infinity;
  return -Math.log(1 - frac) / r;          // s
}

/* ---------- irreversible probes ---------------------------------------- */

/* A boronate keeps its product, so it reports the time integral of the
 * concentration it saw, not the concentration. */
export function convertedFraction(h, kOx, seconds) {
  const r = kOx * Math.max(h, 0) * Math.max(seconds, 0);
  return 1 - Math.exp(-r);
}

/* What fraction of an irreversible probe's signal is the species you wanted?
 * Two oxidants competing for the same probe contribute in proportion to
 * k_i[X_i], whatever their relative concentrations. */
export function signalShare(kWanted, cWanted, kOther, cOther) {
  const a = kWanted * Math.max(cWanted, 0);
  const b = kOther * Math.max(cOther, 0);
  return a + b > 0 ? a / (a + b) : 0;
}

/* The concentration of the interfering oxidant at which it contributes half
 * the signal. For a boronate this number is tiny, which is the finding. */
export function interferenceCrossover(kWanted, cWanted, kOther) {
  if (!(kOther > 0)) return Infinity;
  return (kWanted * Math.max(cWanted, 0)) / kOther;   // uM
}

/* ---------- the probe as a sink ---------------------------------------- */

/* Any probe that reacts with a species also removes it. Whether that matters
 * is a comparison with the sink the cell already has.
 *
 * sinkOwn is the cell's own first-order loss in s^-1 (h2o2Sink from ox.js, or
 * 1/tau for HO.). The share is the fraction of all the molecules produced that
 * ever reach the probe — which is also, for a fast cellular sink, the real
 * reason a probe is insensitive. */
export function addedSink(kOx, probeConc) {
  return Math.max(kOx, 0) * Math.max(probeConc, 0);   // s^-1
}

export function sinkShare(kOx, probeConc, sinkOwn) {
  const p = addedSink(kOx, probeConc);
  const t = p + Math.max(sinkOwn, 0);
  return t > 0 ? p / t : 0;
}

/* How much the probe shortens the diffusion length it is trying to measure.
 * L = sqrt(D/k), so adding to k shortens L. */
export function lengthWithProbe(D, sinkOwn, kOx, probeConc) {
  const k = Math.max(sinkOwn, 0) + addedSink(kOx, probeConc);
  return k > 0 ? Math.sqrt(D / k) : Infinity;         // um
}

/* ---------- photon budget ---------------------------------------------- */

/* Molecules of probe inside one camera pixel's worth of optical slice. This
 * is the number everything downstream is limited by, and on a 65 nm pixel in a
 * 500 nm slice at 1 uM it is about one. */
export function moleculesPerPixel(probeConc, pixelUm, sliceUm) {
  const vol = pixelUm * pixelUm * sliceUm;            // um^3
  return probeConc * MOL_PER_UM3 * vol;
}

/* Every photon the probe will ever give you, before it is destroyed. */
export function photonCeiling(probeConc, pixelUm, sliceUm, photonsToBleach, collection) {
  return moleculesPerPixel(probeConc, pixelUm, sliceUm) * photonsToBleach * collection;
}

/* Photons needed in each channel of a ratio measurement to resolve a given
 * concentration change at signal-to-noise 1.
 *
 * A ratio of two shot-noise-limited measurements has relative noise
 * sqrt(1/N1 + 1/N2), which for equal exposures is sqrt(2/N). The probe's
 * calibration says a change of calConc produces a relative ratio change of
 * calRatio, so the smallest resolvable change is
 *     dH = calConc * sqrt(2/N) / calRatio
 * and inverting for N gives this. */
export function photonsNeeded(targetConc, calConc, calRatio) {
  if (!(targetConc > 0) || !(calConc > 0) || !(calRatio > 0)) return Infinity;
  const rel = (targetConc / calConc) * calRatio;      // fractional ratio change sought
  return 2 / (rel * rel);
}

/* Smallest concentration change a given photon count can resolve. */
export function concFloor(photons, calConc, calRatio) {
  if (!(photons > 0) || !(calRatio > 0)) return Infinity;
  return calConc * Math.sqrt(2 / photons) / calRatio; // uM
}

/* Photons per pixel actually collected in one frame, given a photon rate per
 * fluorophore. Capped at the bleaching ceiling, because you cannot spend what
 * the molecule does not have. */
export function photonsPerFrame(probeConc, pixelUm, sliceUm, emissionRate, dwell, collection) {
  const n = moleculesPerPixel(probeConc, pixelUm, sliceUm);
  return n * Math.max(emissionRate, 0) * Math.max(dwell, 0) * collection;
}

/* ---------- hydroxyl radical: interception ------------------------------ */

/* HO. never reaches a probe in a form worth reporting. The fraction a probe
 * intercepts is its share of the total scavenging capacity, and since the cell
 * scavenges HO. at about 3e9 s^-1 the probe's share is parts per ten thousand
 * even at the diffusion limit. Returns the share and its reciprocal. */
export function interception(kProbe, probeConc, totalSink) {
  const p = Math.max(kProbe, 0) * Math.max(probeConc, 0);
  const share = totalSink > 0 ? p / (p + totalSink) : 0;
  return { share, oneIn: share > 0 ? 1 / share : Infinity };
}

/* ---------- extracellular readout --------------------------------------- */

/* Amplex Red plus peroxidase turns each escaped H2O2 into one resorufin, which
 * then stays put. The assay wins by summing over cells and minutes, which is
 * exactly what a microscope cannot do.
 *
 * effluxPerCell is molecules per second leaving one cell — the oxidant
 * solver's own membrane term. */
export function resorufin(effluxPerCell, cells, wellVolumeUl, minutes) {
  const molecules = Math.max(effluxPerCell, 0) * Math.max(cells, 0) * Math.max(minutes, 0) * 60;
  const litres = Math.max(wellVolumeUl, 0) * 1e-6;
  if (!(litres > 0)) return 0;
  const moles = molecules / AVOGADRO;
  return (moles / litres) * 1e6;                      // uM
}

/* ---------- lipid peroxidation reporter --------------------------------- */

/* C11-BODIPY competes with real fatty acids for the same radicals, so it
 * samples a fixed share of the damage the model computes, and converts
 * irreversibly. damageRate is in uM s^-1 of lipid attack. */
export function c11Share(kProbe, probeConc, kPufa, pufaConc) {
  const a = Math.max(kProbe, 0) * Math.max(probeConc, 0);
  const b = Math.max(kPufa, 0) * Math.max(pufaConc, 0);
  return a + b > 0 ? a / (a + b) : 0;
}

export function c11Oxidised(damageRate, share, probeConc, seconds) {
  if (!(probeConc > 0)) return 0;
  const hit = Math.max(damageRate, 0) * share * Math.max(seconds, 0);  // uM converted
  return 1 - Math.exp(-hit / probeConc);
}

/* ---------- a local source, for a falsifiable prediction ---------------- */

/* Put a production term of rate q (uM/s) uniformly inside a sphere of radius a,
 * in a medium with diffusion D and first-order loss k, and the steady state is
 * the exact two-region solution of  D div^2 C - k C + q*1[r<a] = 0:
 *
 *   inside   C(r) = q/k + A sinh(r/L) / r,    A = -(q/k)(a+L) exp(-a/L)
 *   outside  C(r) = C(a) (a/r) exp(-(r-a)/L), L = sqrt(D/k)
 *   C(a)     = (q/k) [ a - (a+L)(1 - exp(-2a/L))/2 ] / a
 *
 * found by matching value and flux at r = a. The two limits check out: for
 * a << L this reduces to the point-source result q a^2 / 3D, and for a >> L
 * the edge concentration tends to half the well-mixed value q/k.
 *
 * The result worth noticing is that the shape outside the sphere does not
 * depend on a at all. The spot size sets only the amplitude and the interior.
 * So a camera watching the cloud fall away measures the cell's peroxiredoxin,
 * never the beam. */
export function sourceProfile({ q, a, D, k, rMax, nR }) {
  const L = Math.sqrt(D / k);
  const n = Math.max(2, nR | 0);
  const plateau = q / k;                               // uM, well-mixed value
  const x = a / L;
  /* exp(-2x) underflows for large x, which is the correct limit, not an error */
  const Ca = plateau * (a - (a + L) * (1 - Math.exp(-2 * x)) / 2) / a;
  const A = -plateau * (a + L) * Math.exp(-x);
  const Qtot = q * (4 / 3) * Math.PI * a * a * a;      // uM um^3 / s
  const pointLimit = q * a * a / (3 * D);              // uM, the a << L form
  const pts = [], inner = [];
  for (let i = 0; i < n; i++) {
    const r = (rMax * (i + 0.5)) / n;
    const c = r < a
      ? plateau + (A * Math.sinh(r / L)) / Math.max(r, 1e-12)
      : Ca * (a / r) * Math.exp(-(r - a) / L);
    const pt = { r, c, inside: r < a };
    pts.push(pt);
    if (r < a) inner.push(pt);
  }
  return { L, Ca, A, Qtot, plateau, pointLimit, points: pts,
           outside: pts.filter(p => !p.inside), inner };
}

/* Fit an exponential decay length to a radial profile by least squares on the
 * logarithm, over the window where the signal is still above the noise. This
 * is what an experimenter would do to the image, and comparing the fitted L
 * with the true L is the test of whether the microscope saw the gradient. */
export function fitLength(points, { rMin = 0, floor = 0, geometry = "plain" } = {}) {
  let n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (const p of points) {
    if (p.r < rMin || !(p.c > floor)) continue;
    /* A point source falls as exp(-r/L)/r, so fitting log(c) against r charges
     * the geometric 1/r to the chemistry and returns a length that is too
     * short. Fitting log(r*c) removes it and recovers L exactly. Both are
     * offered because the biased one is what gets done in practice. */
    const x = p.r, y = Math.log(geometry === "spherical" ? p.c * p.r : p.c);
    n++; sx += x; sy += y; sxx += x * x; sxy += x * y;
  }
  if (n < 3) return { L: NaN, n };
  const den = n * sxx - sx * sx;
  if (!(Math.abs(den) > 0)) return { L: NaN, n };
  const slope = (n * sxy - sx * sy) / den;
  return { L: slope < 0 ? -1 / slope : NaN, n };
}

/* ---------- field helpers ----------------------------------------------- */

/* Map a concentration field through a probe response, in place into `out`.
 * mask lets the caller keep the probe inside the cytosol. */
export function reportField(H, out, { kOx, kRed, mask, keep }) {
  for (let i = 0; i < H.length; i++) {
    out[i] = (mask && keep && !keep(mask[i])) ? 0 : oxidisedFraction(H[i], kOx, kRed);
  }
  return out;
}

/* A radial profile of a field about a point, averaged over angle. */
export function radialProfile(F, geo, cx, cy, { rMax, nR }) {
  const n = Math.max(2, nR | 0);
  const sum = new Float64Array(n), cnt = new Float64Array(n);
  const { nx, ny, hx } = geo;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const dx = (i + 0.5) * hx - cx, dy = (j + 0.5) * hx - cy;
      const r = Math.hypot(dx, dy);
      if (r > rMax) continue;
      const b = Math.min(n - 1, Math.floor((r / rMax) * n));
      sum[b] += F[j * nx + i]; cnt[b]++;
    }
  }
  const pts = [];
  for (let b = 0; b < n; b++) {
    if (!cnt[b]) continue;
    pts.push({ r: ((b + 0.5) / n) * rMax, c: sum[b] / cnt[b] });
  }
  return pts;
}

/* ---------- summary ------------------------------------------------------ */

/* Everything the page's headline needs, in one object, so the UI does no
 * arithmetic of its own. hRest is the model's resting cytosolic H2O2 in uM. */
export function summarise(p, { hRest, sinkOwn, sinkOh, D }) {
  const probes = {};

  const rev = (name, kOx, kRed) => {
    const half = halfPoint(kOx, kRed);
    return {
      name, kOx, kRed,
      halfPoint: half,
      fracAtRest: oxidisedFraction(hRest, kOx, kRed),
      restOverHalf: half > 0 ? hRest / half : Infinity,
      t1pct: timeToFraction(hRest, kOx, 0.01),
      tHalf: timeToFraction(hRest, kOx, 0.5),
      addedSink: addedSink(kOx, p.pbProbeConc),
      sinkShare: sinkShare(kOx, p.pbProbeConc, sinkOwn),
    };
  };
  probes.hyper7 = rev("HyPer7", p.pbKoxHyper, p.pbKredHyper);
  probes.rogfp2 = rev("roGFP2-Orp1", p.pbKoxRogfp, p.pbKredHyper);

  probes.boronate = {
    name: "Boronate",
    kOx: p.pbKoxBoronate,
    convertedIn1h: convertedFraction(hRest, p.pbKoxBoronate, 3600),
    t1pct: timeToFraction(hRest, p.pbKoxBoronate, 0.01),
    selectivity: p.pbKoxBoronate > 0 ? p.pbKonooBoronate / p.pbKoxBoronate : Infinity,
    crossover: interferenceCrossover(p.pbKoxBoronate, hRest, p.pbKonooBoronate),
    addedSink: addedSink(p.pbKoxBoronate, p.pbProbeConc),
  };

  const hyperSel = p.pbKonooHyper > 0 ? p.pbKoxHyper / p.pbKonooHyper : Infinity;

  const nMol = moleculesPerPixel(p.pbProbeConc, p.pbPixel, p.pbSliceDepth);
  const ceiling = photonCeiling(p.pbProbeConc, p.pbPixel, p.pbSliceDepth,
                                p.pbPhotonsToBleach, p.pbCollection);
  const needRest = photonsNeeded(hRest, 0.01, p.pbRatioPer10nM);  // 10 nM = 0.01 uM
  const floorAtCeiling = concFloor(ceiling, 0.01, p.pbRatioPer10nM);

  const oh = interception(p.pbKohProbe, p.pbProbeConc, sinkOh);

  return {
    hRest,
    probes,
    hyperSelectivity: hyperSel,
    photons: {
      moleculesPerPixel: nMol,
      ceiling,
      needRest,
      shortfall: ceiling > 0 ? needRest / ceiling : Infinity,
      floorAtCeiling,
      floorOverRest: hRest > 0 ? floorAtCeiling / hRest : Infinity,
    },
    hydroxyl: oh,
    lengthTrue: sinkOwn > 0 ? Math.sqrt(D / sinkOwn) : Infinity,
    lengthWithProbe: lengthWithProbe(D, sinkOwn, p.pbKoxHyper, p.pbProbeConc),
  };
}

/* ---------- inverting the experiment ------------------------------------ */

/* The useful question is not "is the default invisible" but "what would it take".
 *
 * In the regime that matters the probe's oxidised fraction is linear in
 * concentration (f = k_ox[H]/k_red for [H] well below the half point) and the
 * concentration is linear in the source strength q, so photons per pixel per
 * frame are linear in q too. That makes the required q a division rather than a
 * search, which is worth having because it can be checked against the field.
 *
 * Signal here is the excess over background in one pixel at the spot centre, and
 * noise is shot noise on the signal plus read noise, per pixel, improved by
 * averaging over the `pixels` that the spot covers and the `frames` available
 * before bleaching. Returns the multiple of the present source strength needed.
 *
 *   photonsAt_q  photons per pixel per frame at the present q
 *   target       the contrast-to-noise ratio wanted, e.g. 5
 */
export function requiredSource(photonsAtQ, readNoise, pixels, frames, target = 5) {
  const n = Math.max(1, pixels) * Math.max(1, frames);
  // Solve target = s*sqrt(n) / sqrt(s + r^2) for s, the per-pixel-per-frame signal.
  // => s^2 * n = target^2 * (s + r^2)  =>  n s^2 - t^2 s - t^2 r^2 = 0
  const t2 = target * target, r2 = readNoise * readNoise;
  const s = (t2 + Math.sqrt(t2 * t2 + 4 * n * t2 * r2)) / (2 * n);
  return { signalNeeded: s, factor: photonsAtQ > 0 ? s / photonsAtQ : Infinity, pixels: n };
}

/* The contrast-to-noise ratio a given per-pixel signal actually reaches, which is
 * the inverse of the above and exists so the two can be checked against each other. */
export function reachedCnr(signal, readNoise, pixels, frames) {
  const n = Math.max(1, pixels) * Math.max(1, frames);
  const s = Math.max(signal, 0);
  const noise = Math.sqrt(s + readNoise * readNoise);
  return noise > 0 ? (s * Math.sqrt(n)) / noise : 0;
}
