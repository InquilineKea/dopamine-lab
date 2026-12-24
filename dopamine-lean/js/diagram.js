/* Builds the pathway diagram as SVG from a declarative spec, and keeps its
 * numbers live. Every node carries a state key and every arrow a flux key, so
 * clicking either selects the thing the formal layer talks about. */

const NS = "http://www.w3.org/2000/svg";

export const NODES = [
  { k: "tyr",     x:  28, y: 126, w: 76, h: 32, t: "tyr",     n: "tyrosine, cytosolic" },
  { k: "tyrpool", x:  22, y: 246, w: 88, h: 32, t: "tyrpool", n: "protein and other tyrosine uses" },
  { k: "bh4",     x: 182, y:  70, w: 64, h: 30, t: "BH4",     n: "tetrahydrobiopterin" },
  { k: "bh2",     x: 318, y:  70, w: 64, h: 30, t: "BH2",     n: "dihydrobiopterin" },
  { k: "ldopa",   x: 228, y: 162, w: 76, h: 32, t: "L-DOPA",  n: "L-DOPA" },
  { k: "cda",     x: 386, y: 162, w: 76, h: 32, t: "DA cyt",  n: "cytosolic dopamine" },
  { k: "vda",     x: 572, y: 104, w: 80, h: 34, t: "DA ves",  n: "vesicular dopamine" },
  { k: "dopal",   x: 362, y: 262, w: 72, h: 30, t: "DOPAL",   n: "3,4-dihydroxyphenylacetaldehyde" },
  { k: "dopac",   x: 506, y: 262, w: 72, h: 30, t: "DOPAC",   n: "3,4-dihydroxyphenylacetic acid" },
  { k: "eda",     x: 578, y: 374, w: 84, h: 34, t: "DA cleft", n: "extracellular dopamine" },
  { k: "mt3",     x: 782, y: 374, w: 70, h: 30, t: "3-MT",    n: "3-methoxytyramine" },
  { k: "hva",     x: 672, y: 492, w: 70, h: 30, t: "HVA",     n: "homovanillic acid" },
];

const N = Object.fromEntries(NODES.map(d => [d.k, d]));

/* anchor: a point on a node's border. s = side, f = fraction along it */
function anchor(key, s, f = 0.5) {
  const d = N[key];
  if (s === "l") return [d.x, d.y + d.h * f];
  if (s === "r") return [d.x + d.w, d.y + d.h * f];
  if (s === "t") return [d.x + d.w * f, d.y];
  return [d.x + d.w * f, d.y + d.h];
}

/* a flux: from/to are [nodeKey, side, frac] or an explicit [x, y] point */
export const FLUXES = [
  { k: "tyrIn",     from: [20, 142],            to: ["tyr", "l"],              lab: "entry",   lx: -4,  ly: -8, free: "start" },
  { k: "tyrPool",   from: ["tyr", "b", 0.3],    to: ["tyrpool", "t", 0.3],     lab: "k₁",      lx: -16, ly: 0 },
  { k: "poolBack",  from: ["tyrpool", "t", 0.7], to: ["tyr", "b", 0.7],        lab: "k₋₁",     lx: 10,  ly: 0 },
  { k: "poolOut",   from: ["tyrpool", "b"],     to: [66, 318],                 lab: "protein", lx: 6,   ly: 12, free: "end" },
  { k: "tyrCat",    from: ["tyr", "t", 0.5],    to: [66, 96],                  lab: "catab.",  lx: -24, ly: -6, free: "end" },
  { k: "TH",        from: ["tyr", "r"],         to: ["ldopa", "l"],            lab: "TH",      lx: 0,   ly: -8 },
  { k: "DRR",       from: ["bh2", "l"],         to: ["bh4", "r"],              lab: "DRR",     lx: 0,   ly: -8 },
  { k: "AADC",      from: ["ldopa", "r"],       to: ["cda", "l"],              lab: "AADC",    lx: 0,   ly: -8 },
  { k: "ldopaLoad", from: [266, 126],           to: ["ldopa", "t"],            lab: "L-DOPA dose", lx: 0, ly: -8, free: "start" },
  { k: "VMAT2",     from: ["cda", "r", 0.3],    to: ["vda", "l", 0.75],        lab: "VMAT2",   lx: 4,   ly: -10 },
  { k: "vleak",     from: ["vda", "l", 0.25],   to: ["cda", "t", 0.85],        lab: "leak",    lx: 24,  ly: -4 },
  { k: "release",   from: ["vda", "b", 0.6],    to: ["eda", "t", 0.7],         lab: "release", lx: 12,  ly: 0 },
  { k: "DAT",       from: ["eda", "t", 0.25],   to: ["cda", "b", 0.75],        lab: "DAT",     lx: -34, ly: 0 },
  { k: "revT",      from: ["cda", "b", 0.45],   to: ["eda", "l", 0.3],         lab: "reverse", lx: -16, ly: 4 },
  { k: "MAO",       from: ["cda", "b", 0.2],    to: ["dopal", "t", 0.6],       lab: "MAO",     lx: -20, ly: 2 },
  { k: "ALDH",      from: ["dopal", "r"],       to: ["dopac", "l"],            lab: "ALDH",    lx: 0,   ly: -8 },
  { k: "COMTe",     from: ["eda", "r"],         to: ["mt3", "l"],              lab: "COMT",    lx: 0,   ly: -8 },
  { k: "COMTd",     from: ["dopac", "b", 0.6],  to: ["hva", "l", 0.35],        lab: "COMT",    lx: -26, ly: 6 },
  { k: "MAOm",      from: ["mt3", "b", 0.5],    to: ["hva", "r", 0.35],        lab: "MAO-B",   lx: 16,  ly: 6 },
  { k: "krem",      from: ["eda", "b", 0.25],   to: [560, 446],                lab: "diffusion", lx: -30, ly: 12, free: "end" },
  { k: "doOut",     from: ["dopac", "r"],       to: [600, 277],                lab: "out",     lx: 12,  ly: -4, free: "end" },
  { k: "mtOut",     from: ["mt3", "r"],         to: [886, 389],                lab: "out",     lx: 12,  ly: -4, free: "end" },
  { k: "hvaOut",    from: ["hva", "b"],         to: [707, 552],                lab: "out",     lx: 12,  ly: 10, free: "end" },
];

/* D2 autoreceptor feedback, drawn as inhibition, not as mass flow */
const FEEDBACK = [
  { k: "d2th",  d: "M 600,352 C 520,330 300,300 196,160 L 196,146", lab: "D2 ⊣ TH",      lx: 150, ly: 300 },
  { k: "d2rel", d: "M 614,352 C 640,336 640,330 622,142",           lab: "D2 ⊣ release", lx: 660, ly: 268 },
];

function el(tag, attrs, parent) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs || {})) e.setAttribute(k, v);
  if (parent) parent.appendChild(e);
  return e;
}

/* An L-shaped-ish path: straight when aligned, else one smooth bend. */
function pathFor(a, b) {
  const [x1, y1] = a, [x2, y2] = b;
  if (Math.abs(x1 - x2) < 2 || Math.abs(y1 - y2) < 2) return `M ${x1},${y1} L ${x2},${y2}`;
  const mx = (x1 + x2) / 2;
  return `M ${x1},${y1} C ${mx},${y1} ${mx},${y2} ${x2},${y2}`;
}

export function build(svg, onSelect) {
  svg.setAttribute("viewBox", "0 0 960 580");
  svg.innerHTML = "";

  const defs = el("defs", {}, svg);
  const mk = el("marker", { id: "ah", viewBox: "0 0 10 10", refX: 9, refY: 5,
    markerWidth: 6, markerHeight: 6, orient: "auto-start-reverse" }, defs);
  el("path", { d: "M 0,1 L 9,5 L 0,9 z", fill: "#52627a" }, mk);
  const mkb = el("marker", { id: "ahx", viewBox: "0 0 10 10", refX: 5, refY: 5,
    markerWidth: 7, markerHeight: 7, orient: "auto-start-reverse" }, defs);
  el("path", { d: "M 5,0 L 5,10", stroke: "#f8514999", "stroke-width": 2, fill: "none" }, mkb);

  // compartment frames
  el("rect", { x: 12, y: 44, width: 672, height: 288, rx: 12, class: "compartbox" }, svg);
  el("text", { x: 22, y: 36, class: "compartlabel" }, svg).textContent = "PRESYNAPTIC TERMINAL";
  el("rect", { x: 480, y: 348, width: 456, height: 76, rx: 10, class: "compartbox" }, svg);
  el("text", { x: 490, y: 342, class: "compartlabel" }, svg).textContent = "SYNAPTIC CLEFT";
  el("text", { x: 490, y: 466, class: "compartlabel" }, svg).textContent = "METABOLITES LEAVING";

  // D2 autoreceptor on the terminal membrane
  const d2 = el("g", {}, svg);
  el("rect", { x: 596, y: 326, width: 26, height: 12, rx: 3, fill: "#2a1a1a",
    stroke: "#f8514966", "stroke-width": 1.2 }, d2);
  el("text", { x: 609, y: 335, "text-anchor": "middle", fill: "#f85149aa",
    style: "font:600 8px var(--mono)" }, d2).textContent = "D2";

  const gFlux = el("g", {}, svg);
  const gFb = el("g", {}, svg);
  const gNode = el("g", {}, svg);

  const fluxEls = {};
  for (const f of FLUXES) {
    const a = Array.isArray(f.from) && typeof f.from[0] === "string" ? anchor(...f.from) : f.from;
    const b = Array.isArray(f.to) && typeof f.to[0] === "string" ? anchor(...f.to) : f.to;
    const g = el("g", { class: "flux", "data-flux": f.k }, gFlux);
    el("path", { class: "hit", d: pathFor(a, b) }, g);
    el("path", { class: "ln", d: pathFor(a, b), "marker-end": "url(#ah)" }, g);
    const t = el("text", { x: (a[0] + b[0]) / 2 + (f.lx || 0), y: (a[1] + b[1]) / 2 + (f.ly || 0),
      "text-anchor": "middle" }, g);
    t.textContent = f.lab;
    const v = el("text", { x: (a[0] + b[0]) / 2 + (f.lx || 0), y: (a[1] + b[1]) / 2 + (f.ly || 0) + 10,
      "text-anchor": "middle", class: "fv" }, g);
    fluxEls[f.k] = { g, v };
    g.addEventListener("click", () => onSelect("flux", f.k));
    el("title", {}, g).textContent = f.lab;
  }

  for (const f of FEEDBACK) {
    const g = el("g", { class: "flux inhib", "data-flux": f.k }, gFb);
    el("path", { class: "hit", d: f.d }, g);
    el("path", { class: "ln", d: f.d, "marker-end": "url(#ahx)" }, g);
    const t = el("text", { x: f.lx, y: f.ly, "text-anchor": "middle" }, g);
    t.textContent = f.lab;
    fluxEls[f.k] = { g, v: null };
    g.addEventListener("click", () => onSelect("flux", f.k));
  }

  const nodeEls = {};
  for (const d of NODES) {
    const g = el("g", { class: "node", "data-node": d.k }, gNode);
    el("rect", { x: d.x, y: d.y, width: d.w, height: d.h, rx: 6 }, g);
    el("text", { x: d.x + d.w / 2, y: d.y + 13, "text-anchor": "middle" }, g).textContent = d.t;
    const v = el("text", { x: d.x + d.w / 2, y: d.y + 25, "text-anchor": "middle", class: "val" }, g);
    nodeEls[d.k] = { g, v };
    g.addEventListener("click", () => onSelect("node", d.k));
    el("title", {}, g).textContent = d.n;
  }

  return { nodeEls, fluxEls };
}

const fmt = (x) => {
  if (!isFinite(x)) return "—";
  if (x === 0) return "0";
  const a = Math.abs(x);
  if (a >= 100) return x.toFixed(0);
  if (a >= 1) return x.toFixed(2);
  if (a >= 1e-3) return x.toFixed(4);
  return x.toExponential(1);
};

export function update(els, s, diag, showFlux) {
  for (const [k, o] of Object.entries(els.nodeEls)) {
    o.v.textContent = fmt(s[k]);
    o.g.classList.toggle("empty", !(s[k] > 1e-9));
  }
  for (const [k, o] of Object.entries(els.fluxEls)) {
    if (!o.v) continue;
    const f = diag.fluxes[k];
    o.v.textContent = showFlux && f !== undefined ? (f * 3600).toFixed(f * 3600 >= 10 ? 0 : 2) : "";
  }
}

export function select(els, kind, key) {
  for (const o of Object.values(els.nodeEls)) o.g.classList.remove("sel");
  for (const o of Object.values(els.fluxEls)) o.g.classList.remove("sel");
  if (kind === "node" && els.nodeEls[key]) els.nodeEls[key].g.classList.add("sel");
  if (kind === "flux" && els.fluxEls[key]) els.fluxEls[key].g.classList.add("sel");
}

export const NODE_NAME = Object.fromEntries(NODES.map(d => [d.k, d.n]));
export const FLUX_NAME = Object.fromEntries(
  FLUXES.map(f => [f.k, f.lab]).concat(FEEDBACK.map(f => [f.k, f.lab])));
