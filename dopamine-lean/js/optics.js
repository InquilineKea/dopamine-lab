/* optics.js — turn a field on the oxidant grid into what a camera records.
 *
 * Units: length um, time s. A "field" is a Float64Array laid out row-major on
 * the geometry ox.js builds, with nx columns of width hx.
 *
 * The chain is the honest minimum: blur with the point spread function, sample
 * onto camera pixels, convert to photons, add shot noise and read noise, and
 * bleach. Each stage is separable and testable, and the page shows the result
 * beside the ground truth so the difference is the point rather than a caption.
 *
 * What is NOT here, and is said on the page: the axial point spread function
 * (the cell is a 2D cross-section, and the real axial blur is about three
 * times the lateral), scattering, autofluorescence, and the Airy tails — the
 * Gaussian approximation used here is good in the core and too clean far out,
 * so every simulated image on this page is slightly better than a real one.
 */

/* Gaussian standard deviation of the widefield point spread function.
 * sigma = 0.21 * lambda / NA with lambda in um. */
export function psfSigma(lambdaNm, na) {
  if (!(na > 0)) return Infinity;
  return 0.21 * (lambdaNm / 1000) / na;             // um
}

export function psfFwhm(lambdaNm, na) {
  return 2 * Math.sqrt(2 * Math.LN2) * psfSigma(lambdaNm, na);
}

/* Abbe's resolution limit, for comparison. The two differ by a few percent and
 * the page quotes both so neither looks like a fudge. */
export function abbe(lambdaNm, na) {
  if (!(na > 0)) return Infinity;
  return 0.5 * (lambdaNm / 1000) / na;              // um
}

/* The finest pixel that is still worth having: Nyquist on the FWHM. */
export function nyquistPixel(lambdaNm, na) {
  return psfFwhm(lambdaNm, na) / 2;                 // um
}

/* A 1D Gaussian kernel, normalised, truncated at 3 sigma or the grid's reach. */
export function kernel1d(sigmaUm, hx) {
  const s = sigmaUm / hx;                           // sigma in grid cells
  if (!(s > 0)) return { w: [1], r: 0 };
  const r = Math.max(1, Math.min(64, Math.ceil(3 * s)));
  const w = new Float64Array(2 * r + 1);
  let sum = 0;
  for (let i = -r; i <= r; i++) {
    const v = Math.exp(-(i * i) / (2 * s * s));
    w[i + r] = v; sum += v;
  }
  for (let i = 0; i < w.length; i++) w[i] /= sum;
  return { w, r };
}

/* Separable Gaussian blur. Edges are handled by clamping, which is what a
 * camera effectively does at the edge of its field, and the cell does not
 * reach the edge of this grid anyway. */
export function blur(src, geo, sigmaUm, out) {
  const { nx, ny, hx } = geo;
  const { w, r } = kernel1d(sigmaUm, hx);
  const dst = out || new Float64Array(src.length);
  const tmp = new Float64Array(src.length);
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      let s = 0;
      for (let k = -r; k <= r; k++) {
        let ii = i + k; if (ii < 0) ii = 0; else if (ii >= nx) ii = nx - 1;
        s += w[k + r] * src[j * nx + ii];
      }
      tmp[j * nx + i] = s;
    }
  }
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      let s = 0;
      for (let k = -r; k <= r; k++) {
        let jj = j + k; if (jj < 0) jj = 0; else if (jj >= ny) jj = ny - 1;
        s += w[k + r] * tmp[jj * nx + i];
      }
      dst[j * nx + i] = s;
    }
  }
  return dst;
}

/* Resample a field onto camera pixels of a given back-projected size, by
 * averaging the grid cells each pixel covers. Returns its own little grid. */
export function sample(src, geo, pixelUm, how = "mean") {
  const { nx, ny, hx } = geo;
  // A camera pixel finer than the simulation grid would invent detail the field
  // does not contain, so the ratio floors at one: at best one output pixel per
  // grid point. A pixel of zero, or no number at all, is not a camera.
  const f = Number.isFinite(pixelUm) && pixelUm > 0 ? Math.max(1, pixelUm / hx) : 1;
  const px = Math.max(1, Math.round(nx / f));
  const py = Math.max(1, Math.round(ny / f));
  const out = new Float64Array(px * py);
  const cnt = new Float64Array(px * py);
  for (let j = 0; j < ny; j++) {
    const jj = Math.min(py - 1, Math.floor((j / ny) * py));
    for (let i = 0; i < nx; i++) {
      const ii = Math.min(px - 1, Math.floor((i / nx) * px));
      out[jj * px + ii] += src[j * nx + i];
      cnt[jj * px + ii]++;
    }
  }
  // A camera pixel COLLECTS: every photon landing inside it is counted, so a
  // bigger pixel is a brighter pixel. Averaging instead is right only for an
  // intensive quantity such as a concentration, which is what "mean" is for.
  if (how === "mean") { for (let k = 0; k < out.length; k++) if (cnt[k]) out[k] /= cnt[k]; }
  return { nx: px, ny: py, hx: pixelUm, data: out, how };
}

/* ---------- noise ------------------------------------------------------- */

/* A seeded generator, so the page is reproducible and a reader who reloads
 * sees the same image. mulberry32. */
export function rng(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/* Standard normal from two uniforms. */
export function gauss(r) {
  let u = 0, v = 0;
  while (u === 0) u = r();
  while (v === 0) v = r();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

/* Poisson. Knuth below 30, Gaussian above, which is accurate to well under a
 * percent there and avoids a loop of thousands of multiplications per pixel. */
export function poisson(lambda, r) {
  if (!(lambda > 0)) return 0;
  if (lambda < 30) {
    const L = Math.exp(-lambda);
    let k = 0, p = 1;
    do { k++; p *= r(); } while (p > L);
    return k - 1;
  }
  return Math.max(0, Math.round(lambda + Math.sqrt(lambda) * gauss(r)));
}

/* Take a field of expected photon counts to a field of measured electrons.
 * Shot noise is Poisson on the photons; read noise is Gaussian on top. */
export function expose(photons, readNoise, seed) {
  const r = rng(seed);
  const out = new Float64Array(photons.length);
  for (let k = 0; k < photons.length; k++) {
    out[k] = poisson(photons[k], r) + (readNoise > 0 ? readNoise * gauss(r) : 0);
  }
  return out;
}

/* ---------- bleaching ---------------------------------------------------- */

/* Fraction of the probe still fluorescent after a given number of frames, if
 * each fluorophore emits `perFrame` photons a frame and dies after `budget`.
 * Exponential, which is the usual single-exponential approximation and is
 * optimistic: real bleaching curves have a fast component. */
export function bleached(perFrame, budget, frames) {
  if (!(budget > 0)) return 0;
  return Math.exp(-(perFrame * Math.max(frames, 0)) / budget);
}

/* How many frames before the signal has fallen to `to` of its start. */
export function framesToBleach(perFrame, budget, to = 0.5) {
  if (!(perFrame > 0) || !(budget > 0)) return Infinity;
  return (-Math.log(to) * budget) / perFrame;
}

/* ---------- signal to noise ---------------------------------------------- */

/* Contrast-to-noise between two regions of a measured image, which is what
 * decides whether a reader believes a gradient is there. */
export function cnr(img, aIdx, bIdx) {
  const stat = idx => {
    let n = 0, s = 0, ss = 0;
    for (const k of idx) { const v = img[k]; n++; s += v; ss += v * v; }
    const m = n ? s / n : 0;
    const varr = n > 1 ? Math.max(0, ss / n - m * m) : 0;
    return { m, sd: Math.sqrt(varr), n };
  };
  const A = stat(aIdx), B = stat(bIdx);
  const den = Math.sqrt(A.sd * A.sd + B.sd * B.sd);
  return { a: A, b: B, cnr: den > 0 ? Math.abs(A.m - B.m) / den : Infinity };
}

/* Plain per-pixel SNR for a shot-noise-limited measurement. */
export function snrShot(photons, readNoise) {
  const n = Math.max(photons, 0);
  const noise = Math.sqrt(n + readNoise * readNoise);
  return noise > 0 ? n / noise : 0;
}

/* ---------- the whole chain --------------------------------------------- */

/* Ground truth in, camera image out, with the intermediate stages kept so the
 * page can show where each loss happened.
 *
 * The field is expected photons per grid cell per frame; the caller works that
 * out from the probe's brightness and the exposure, so the optics here stay free
 * of any chemistry. `scale` is an optional multiplier for a caller using other
 * units and defaults to 1, because a missing multiplier silently turning every
 * photon count into NaN is exactly the kind of fault that reads as "no signal". */
export function image(field, geo, opt) {
  const sigma = psfSigma(opt.lambdaNm, opt.na);
  const blurred = blur(field, geo, sigma);
  const sampled = sample(blurred, geo, opt.pixelUm, "sum");
  // Summing already collects every grid cell that falls inside the pixel, so the
  // pixel's area is in the number and must not be applied a second time. `scale`
  // is only for a caller whose field is in something other than photons per grid
  // cell; one whose field is already in photons leaves it out.
  const scale = Number.isFinite(opt.scale) ? opt.scale : 1;
  const photons = new Float64Array(sampled.data.length);
  for (let k = 0; k < photons.length; k++) {
    photons[k] = Math.max(0, sampled.data[k] * scale);
  }
  const measured = expose(photons, opt.readNoise || 0, opt.seed || 1);
  return {
    sigma,
    fwhm: 2 * Math.sqrt(2 * Math.LN2) * sigma,
    abbe: abbe(opt.lambdaNm, opt.na),
    nyquist: nyquistPixel(opt.lambdaNm, opt.na),
    undersampled: opt.pixelUm > nyquistPixel(opt.lambdaNm, opt.na),
    blurred, sampled, photons, measured,
    grid: { nx: sampled.nx, ny: sampled.ny, hx: sampled.hx },
  };
}

/* A radial profile of a sampled image about a point in micrometres. */
export function profileOf(grid, data, cx, cy, rMax, nR) {
  // More bins than there are pixel rings leaves most bins empty and the rest
  // holding one pixel each, which reads as noise rather than a profile.
  const n = Math.max(2, Math.min(nR | 0, Math.ceil(rMax / Math.max(grid.hx, 1e-9))));
  const sum = new Float64Array(n), cnt = new Float64Array(n);
  for (let j = 0; j < grid.ny; j++) {
    for (let i = 0; i < grid.nx; i++) {
      const dx = (i + 0.5) * grid.hx - cx, dy = (j + 0.5) * grid.hx - cy;
      const r = Math.hypot(dx, dy);
      if (r > rMax) continue;
      const b = Math.min(n - 1, Math.floor((r / rMax) * n));
      sum[b] += data[j * grid.nx + i]; cnt[b]++;
    }
  }
  const pts = [];
  for (let b = 0; b < n; b++) {
    if (!cnt[b]) continue;
    pts.push({ r: ((b + 0.5) / n) * rMax, c: sum[b] / cnt[b] });
  }
  return pts;
}
