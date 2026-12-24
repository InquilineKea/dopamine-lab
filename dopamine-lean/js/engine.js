/* engine.js — the dopamine terminal model.
 *
 * Every rate law and every derivative here is a line-for-line transcription of
 * Dopa/Rates.lean and Dopa/Model.lean. The transcription is checked two ways:
 *   - src/crosscheck.mjs compares this file against the independent Python
 *     reference in src/verify_theorems.py on random states;
 *   - the page displays a flux-balance residual computed live from derivs().
 *     Dopa.pool_flux_balance does not cover it: that theorem compares two
 *     hand-written sums and never mentions a derivative.
 *
 * Units: micromolar and SECONDS throughout.
 */

export const STATE_KEYS = ["tyr", "tyrpool", "bh4", "bh2", "ldopa", "cda",
  "vda", "eda", "dopal", "dopac", "mt3", "hva"];

export const POOL_KEYS = ["cda", "vda", "eda", "dopal", "dopac", "mt3", "hva"];

/* ---- the four rate-law forms (Dopa/Rates.lean) ---- */
export const satFrac = (K, S) => S / (K + S);
export const mmRate  = (V, K, S) => V / (K + S);
export const siRate  = (V, K, Ki, S) => (V * Ki) / (K * Ki + Ki * S + S * S);
export const hillInhib = (K, S, n) => Math.pow(K, n) / (Math.pow(K, n) + Math.pow(S, n));
export const d2Factor = (fmin, span, EC, e, n) => fmin + span * hillInhib(EC, e, n);

/* the velocities themselves, for plotting (Dopa/Kinetics.lean) */
export const mm    = (V, K, S) => (V * S) / (K + S);
export const siVel = (V, K, Ki, S) => (V * Ki * S) / (K * Ki + Ki * S + S * S);

/* ---- Dopa.kTyrApp, Dopa.d2TH, Dopa.d2Rel, Dopa.thCore ---- */
export function kTyrApp(p, s) { return p.kTyr * (1 + s.cda / p.kiCda); }
export function d2TH(p, s)    { return d2Factor(p.d2min, p.d2span, p.d2ec, s.eda, 4); }
export function d2Rel(p, s)   { return d2Factor(p.d2relMin, p.d2relSpan, p.d2relEC, s.eda, 1); }
export function thCore(p, s)  {
  return siRate(p.vmaxTH, kTyrApp(p, s), p.kiTyrSub, s.tyr) * d2TH(p, s);
}

/* ---- Dopa.mkRates ---- */
export function rates(p, s) {
  const th = thCore(p, s);
  return {
    vTyrIn:  p.vTyrIn,
    k1:      p.k1,
    km1:     p.km1,
    rTH:     th * satFrac(p.kBh4, s.bh4),
    kTyrCat: p.kTyrCat,
    kPoolOut: p.kPoolOut,
    rDRR:    mmRate(p.vmaxDRR, p.kBh2, s.bh2),
    rAADC:   mmRate(p.vmaxAADC, p.kAADC, s.ldopa),
    rMAT:    mmRate(p.vmaxMAT, p.kMAT, s.cda),
    kout:    p.kout + p.amphV,
    rMAO:    mmRate(p.vmaxMAOA, p.kMAOA, s.cda) + mmRate(p.vmaxMAOB, p.kMAOB, s.cda),
    rRev:    p.amph * mmRate(p.vmaxRev, p.kRev, s.cda),
    rel:     p.fire * p.pRel * d2Rel(p, s),
    rDAT:    mmRate(p.vmaxDAT, p.kDAT, s.eda),
    krem:    p.krem,
    rCOMT:   mmRate(p.vmaxCOMT, p.kCOMT, s.eda),
    rALDH:   mmRate(p.vmaxALDH, p.kALDH, s.dopal),
    rCOMTd:  mmRate(p.vmaxCOMTd, p.kCOMTd, s.dopac),
    kdoOut:  p.kdoOut,
    rMAOm:   mmRate(p.vmaxMAOm, p.kMAOm, s.mt3),
    kmtOut:  p.kmtOut,
    khva:    p.khva,
    rBh4:    (s.tyr * th) / (p.kBh4 + s.bh4),
    vLdopa:  p.vLdopa,
  };
}

/* ---- Dopa.Model, as {inflow, rate} per compartment ----
 * Keeping the split explicit is what lets the integrator be exact and what
 * makes Dopa.step_nonneg apply, for a compartment whose rate is positive.
 */
export function terms(r, s) {
  return {
    tyr:     { in: r.vTyrIn + s.tyrpool * r.km1, rate: r.k1 + r.rTH + r.kTyrCat },
    tyrpool: { in: s.tyr * r.k1,                 rate: r.km1 + r.kPoolOut },
    bh4:     { in: s.bh2 * r.rDRR,               rate: r.rBh4 },
    bh2:     { in: s.tyr * r.rTH,                rate: r.rDRR },
    ldopa:   { in: s.tyr * r.rTH + r.vLdopa,     rate: r.rAADC },
    cda:     { in: s.ldopa * r.rAADC + s.eda * r.rDAT + s.vda * r.kout,
               rate: r.rMAT + r.rMAO + r.rRev },
    vda:     { in: s.cda * r.rMAT,               rate: r.kout + r.rel },
    eda:     { in: s.vda * r.rel + s.cda * r.rRev,
               rate: r.rDAT + r.krem + r.rCOMT },
    dopal:   { in: s.cda * r.rMAO,               rate: r.rALDH },
    dopac:   { in: s.dopal * r.rALDH,            rate: r.rCOMTd + r.kdoOut },
    mt3:     { in: s.eda * r.rCOMT,              rate: r.rMAOm + r.kmtOut },
    hva:     { in: s.dopac * r.rCOMTd + s.mt3 * r.rMAOm, rate: r.khva },
  };
}

export function derivs(r, s) {
  const t = terms(r, s);
  const d = {};
  for (const k of STATE_KEYS) d[k] = t[k].in - s[k] * t[k].rate;
  return d;
}

/* ---- Dopa.step: exact over one step for constant inflow and rate ----
 * x' = x*decay + (in/rate)*(1 - decay),  decay = exp(-rate*dt)
 * Dopa.step_nonneg: this is non-negative at any dt.
 * Dopa.step_fixed:  it does not move a balanced compartment.
 * Both assume rate > 0. The rate <= 0 branch below is covered by neither. It is
 * reached at 100% TH inhibition (bh4) and 100% neuron loss (bh4 and ldopa), and
 * at rate = 0 it is the exact solution of dx/dt = in. No theorem says so.
 */
export function stepExp(p, s, dt) {
  const r = rates(p, s);
  const t = terms(r, s);
  const out = {};
  for (const k of STATE_KEYS) {
    const { in: inf, rate } = t[k];
    if (rate <= 0) { out[k] = s[k] + inf * dt; continue; }
    const decay = Math.exp(-rate * dt);
    out[k] = s[k] * decay + (inf / rate) * (1 - decay);
  }
  return out;
}

/* ---- diagnostics the page displays live ---- */
export function diagnostics(p, s) {
  const r = rates(p, s);
  const d = derivs(r, s);

  // Sum of the pool derivatives against influx - export. This is a check on
  // derivs(); Dopa.pool_flux_balance is not, since it never mentions them.
  const influx = s.ldopa * r.rAADC;
  const efflux = s.eda * r.krem + s.dopac * r.kdoOut
               + s.mt3 * r.kmtOut + s.hva * r.khva;
  const poolSum = POOL_KEYS.reduce((a, k) => a + d[k], 0);
  const scale = Math.max(1e-12, Math.abs(influx), Math.abs(efflux),
    ...POOL_KEYS.map(k => Math.abs(d[k])));
  const fluxResidual = Math.abs(poolSum - (influx - efflux)) / scale;

  // Dopa.pterin_conservation
  // Scale by the two fluxes that cancel, not by the derivatives: at a steady
  // state the derivatives vanish and any absolute error looks infinitely large.
  const pterinScale = Math.max(1e-12, Math.abs(s.bh2 * r.rDRR), Math.abs(s.tyr * r.rTH));
  const pterinResidual = Math.abs(d.bh4 + d.bh2) / pterinScale;

  // Dopa.th_stoichiometry
  const thA = s.bh4 * r.rBh4, thB = s.tyr * r.rTH;
  const thResidual = Math.abs(thA - thB) / Math.max(1e-12, Math.abs(thB));

  // Dopa.mkRates_physical: no rate should be negative
  let minRate = Infinity, minRateKey = "";
  for (const [k, v] of Object.entries(r)) {
    if (v < minRate) { minRate = v; minRateKey = k; }
  }
  let minState = Infinity, minStateKey = "";
  for (const k of STATE_KEYS) {
    if (s[k] < minState) { minState = s[k]; minStateKey = k; }
  }

  // Dopa.ss / Dopa.no_ss_of_saturated, on the DAT-only cleft reduction
  const release = s.vda * r.rel + s.cda * r.rRev;        // µM/s into the cleft
  const uptakeVmax = p.vmaxDAT;
  const ssExists = release < uptakeVmax;
  const edaSS = ssExists ? (release * p.kDAT) / (uptakeVmax - release) : Infinity;

  // Dopa.fb_gap and Dopa.fb_lipschitz, on the release feedback factor.
  // c is the released flux the autoreceptor can modulate; K is the D2 EC50.
  const c = s.vda * p.fire * p.pRel * p.d2relSpan;
  const K = p.d2relEC, a = s.eda, dstep = Math.max(1e-6, 0.1 * p.d2relEC);
  const gapExact = (c * K * dstep) / ((K + a) * (K + a + dstep));
  const gapBound = (c / K) * dstep;
  const lipschitz = c / K;                                // per second
  const clearance = r.rDAT + r.krem + r.rCOMT;            // per second
  const loopGain = clearance > 0 ? lipschitz / clearance : Infinity;

  // substrate-inhibition geometry, live
  const kApp = kTyrApp(p, s);
  const thPeak = Math.sqrt(kApp * p.kiTyrSub);
  const thMirror = (kApp * p.kiTyrSub) / Math.max(1e-12, s.tyr);

  return {
    rates: r, derivs: d,
    fluxResidual, pterinResidual, thResidual,
    minRate, minRateKey, minState, minStateKey,
    release, uptakeVmax, ssExists, edaSS,
    gapExact, gapBound, gapOk: gapExact <= gapBound * (1 + 1e-12),
    lipschitz, clearance, loopGain,
    thPeak, thMirror, thPastPeak: s.tyr > thPeak,
    fluxes: {
      tyrIn: r.vTyrIn, tyrPool: s.tyr * r.k1, poolBack: s.tyrpool * r.km1,
      poolOut: s.tyrpool * r.kPoolOut, tyrCat: s.tyr * r.kTyrCat,
      TH: s.tyr * r.rTH, DRR: s.bh2 * r.rDRR, AADC: s.ldopa * r.rAADC,
      ldopaLoad: r.vLdopa,
      VMAT2: s.cda * r.rMAT, vleak: s.vda * r.kout,
      release: s.vda * r.rel, DAT: s.eda * r.rDAT, revT: s.cda * r.rRev,
      MAO: s.cda * r.rMAO, ALDH: s.dopal * r.rALDH,
      COMTe: s.eda * r.rCOMT, COMTd: s.dopac * r.rCOMTd, MAOm: s.mt3 * r.rMAOm,
      krem: s.eda * r.krem, doOut: s.dopac * r.kdoOut, mtOut: s.mt3 * r.kmtOut,
      hvaOut: s.hva * r.khva,
    },
  };
}

/* ---- parameters: base table plus the drug and firing knobs ----
 * Drug effects are folded into the vmax fields here, outside the ODE, exactly
 * as the docstring of Dopa.Params says.
 */
export function flatParams(cfg) {
  return Object.fromEntries(cfg.params.map(q => [q.key, q.value]));
}

export function makeParams(cfgOrBase, knobs) {
  const base = Array.isArray(cfgOrBase.params) ? flatParams(cfgOrBase) : cfgOrBase;
  const p = { ...base };
  const k = knobs;
  const live = 1 - k.neuronLoss;           // surviving fraction of terminals

  p.vmaxTH   = base.vmaxTH   * (1 - k.ampt) * live;
  p.vmaxAADC = base.vmaxAADC * live;
  p.vmaxMAT  = base.vmaxMAT  * (1 - k.reserpine) * (1 - 0.8 * k.amph) * live;
  p.vmaxDAT  = base.vmaxDAT  * (1 - k.datBlock) * live;
  p.vmaxMAOB = base.vmaxMAOB * (1 - k.selegiline);
  p.vmaxCOMT = base.vmaxCOMT * (1 - k.entacapone);
  p.vmaxCOMTd = base.vmaxCOMTd * (1 - k.entacapone);
  p.pRel     = base.pRel * live;
  p.amph     = k.amph;
  p.amphV    = 0.02 * k.amph;
  p.vLdopa   = k.ldopaLoad;
  p.fire     = k.fire;
  return p;
}

/* firing pattern: returns the instantaneous rate in Hz */
export function firingRate(pattern, t, o) {
  if (pattern === "silent") return 0;
  if (pattern === "tonic") return o.tonicHz;
  if (pattern === "burst") {
    const phase = t % o.burstPeriod;
    const burstLen = o.burstSpikes / o.burstHz;
    return phase < burstLen ? o.burstHz : o.tonicHz;
  }
  if (pattern === "pause") {
    const phase = t % o.burstPeriod;
    const burstLen = o.burstSpikes / o.burstHz;
    if (phase < burstLen) return o.burstHz;
    if (phase < burstLen + o.pauseLen) return 0;
    return o.tonicHz;
  }
  return o.tonicHz;
}

/* run to steady state from a starting point, used for the dose-response curves */
export function relax(p, s0, seconds, dt) {
  let s = { ...s0 };
  const n = Math.ceil(seconds / dt);
  for (let i = 0; i < n; i++) s = stepExp(p, s, dt);
  return s;
}
