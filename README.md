# Dopamine lab

[![Tests](https://github.com/InquilineKea/dopamine-lab/actions/workflows/test.yml/badge.svg)](https://github.com/InquilineKea/dopamine-lab/actions/workflows/test.yml)

**Preliminary, AI-assisted work; not peer reviewed.** The model, the tests and
this README were written by the Devin coding agent between 2026-12-13 and
2026-12-26; apart from this disclosure, every commit that carries content is the agent's. The human
contribution was the specification and the choice of published anchors. The 25
numerical tests are the agent's own checks, not independent validation, and the
scientific scope below is the honest limit of the work.

Interactive reaction–diffusion workbench inspired by the Rapamycin News discussion:
https://www.rapamycin.news/t/5938/33


Published app: https://inquilinekea.github.io/dopamine-lab/

## Run

The separately attached `dopamine-lab.html` also runs directly in a modern browser without a server or network access. `python3 make-portable.py` rebuilds it after `npm run build`.

Node 20+:

```
npm ci
npm run dev
```

Production:

```
npm run build
npm run preview -- --port 4173
```

Tests: `npm test` (about ten minutes); GitHub Actions runs them, the named conclusions and the build on every push and pull request (`.github/workflows/test.yml`). No backend, accounts, analytics, or remote data fetching.

## What is implemented

- Reconstructed mouse SNc dopamine neurons (six, Henny et al. 2012 via NeuroMorpho.org and [neuron-explorer](https://github.com/InquilineKea/neuron-explorer)) as the diffusion domain, plus a schematic striatal terminal sample. About 1,000 finite volumes for the default cell, 13 evolving fields.
- Optional 150-compartment SNc dopamine neuron (Meza et al. 2018 reconstruction with a dendrite-borne axon), with somatic, axonal and distal-dendritic voltage.
- Action potentials from the Kuznetsova et al. (2010) dopamine neuron conductances (ModelDB 127507) in one compartment: pacemaker, burst and silenced patterns, injected current. Spikes trigger quantal release.
- Published transport constants: dopamine D = 763 µm²/s at 37 °C; extracellular D* = D/λ² (322 µm²/s striatum, 306 µm²/s SNc); DAT Vmax 4.1 µM/s, Km 0.21 µM; 0.051% of the vesicular store released per spike (Gubernator et al. 2009, through Dreyer et al. 2010), 3,000 molecules per release (Pothos et al. 1998), 0.104 sites/µm³ (Rice & Cragg 2008; Dreyer et al. 2010). Cytosolic diffusion = free-solution value × 0.27 (Kao et al. 1993).
- Flux through each step of the dopamine cycle (synthesis, VMAT2, leak, release, DAT, MAO, autoxidation, loss) in µM/s and molecules/s per release site; synthesis and MAO from Best et al. (2009) steady state.
- Spike-resolved extracellular dopamine at 1 ms, the Rice & Cragg quantal point-source solution, and D1/D2 occupancy.
- Postsynaptic medium spiny neurons: three reconstructed D2-type striatal MSNs with the McCarthy et al. (2011) membrane model. Readout only.
- DAQ/aminochrome, DOPAL and peroxide damage pathways; three retained damage pools; GSH, NQO1, GST, ALDH, ascorbate, peroxidases, ATP/NADPH and turnover controls.
- Buffer knockouts/doublings/restoration; paired rate-sensitivity scenarios; spatial inspection, playback, CSV/JSON export.
- Equations, kinetic assumptions, citations and intervention mapping in the app.

## Scientific scope

This is **not a validated whole-cell model or human medication-risk predictor**. Diffusion, release, reuptake and membrane parameters are published values; the dopamine-o-quinone rate constants are anchored to published measurements (see below); the remaining redox and damage rate constants and all pool sizes are illustrative. No medication dose or supplement efficacy is inferred, and the forum's adducts-per-dose or lifespan forecasts are not used.

Known approximations:

- The optional 150-compartment membrane model ("Membrane model" selector) is ported from [sampledopamineneuron](https://github.com/InquilineKea/sampledopamineneuron) (`src/nigra.js`, `src/nigraTrace.js`). Its morphology is the reconstructed mouse SNc neuron of Meza et al. (2018; ModelDB 235320); its channels are that repository's effective channel families, not the fitted kinetics of Meza et al., and are not calibrated to recordings. It pacemakes at about 4.1 Hz (the one-compartment model: 2.2 Hz), has D2-autoreceptor feedback, and does not enter depolarization block (43 Hz at 2.5 µA/cm²), which real dopamine neurons do. Injected current density is converted to somatic pA with the 171 pF whole-cell capacitance. Release is triggered when a spike reaches the distal axon compartment. The Meza cell is a different neuron from the MYUX reconstruction that carries the chemistry, and voltage is still not mapped onto that chemistry morphology. ATP use is estimated from Na⁺ entry over whole-cell volume and is not comparable with the one-compartment pump figure. The reference run uses the same membrane model as the experiment.
- "150 compartments, fitted to Dufour 2014" (`membrane:'dufour'`, `NIGRA_DUFOUR` in `src/nigra.js`) is the same neuron with channel densities and kinetics fitted by CMA-ES to the P21–P23 group means of Table 1 in [Dufour et al. (2014)](https://doi.org/10.7554/eLife.04059) (rat SNc slices), using the A-type K⁺ and SK forms of Meza et al. (2018; ModelDB 235320). Recorded / model: interspike interval 0.72 / 0.81 s, input resistance 319 / 356 MΩ, sag 27.5 / 24.0 mV, threshold −43.9 / −44.9 mV, spike amplitude 62.6 / 64.7 mV, half-width 1.50 / 1.50 ms, after-hyperpolarization 29.1 / 33.3 mV, gain 6.8 / 7.9 Hz per 100 pA at pulse start and 7.0 / 6.7 at pulse end. Not matched: membrane time constant 93 / 28 ms (the reconstruction has 171 pF against 293 pF recorded) and rebound delay 388 / 119 ms. Caveats: the targets are rat group means on a mouse reconstruction; several fitted values are at the edge of the allowed range or implausible (A-type activation slope 59 mV, inactivation slope 0.7 mV, HCN time constant 3 s, Na⁺ leak and passive leak about 20-fold below the default); D2 feedback strength was not fitted; above about 1 µA/cm² of total injected current the axon fires faster than the soma (56 Hz at 1.5, 117 Hz at 2.5 with the soma held depolarized), so use this mode only up to that current. Burst pulses add 1 µA/cm² to the slider value: bursts follow the soma up to a slider value of 0.5 and run away at 0.85. The default channel set is unchanged.
- The dopamine neuron membrane model is a one-compartment reduction of a three-compartment model. An isolated soma with the published somatic A-current density is silent, so the published proximal-dendrite A-current parameters are used. Voltage does not propagate along the morphology; every spike is assumed to reach every release site.
- The reconstructions stop in the midbrain. The striatal terminal sample is schematic and is not connected to the soma by diffusion.
- Extracellular dopamine is one well-mixed pool per region at the 0.25 s chemistry step; millisecond transients are computed separately with the vesicular store held fixed.
- Terminal concentrations follow Best et al.: amounts per tissue share of one release site. The same numbers are used as local cytosolic concentrations for the oxidation chemistry.
- Somatodendritic release uses one tenth of the terminal release fraction (assumed). Quinone, aminochrome and DOPAL diffusion are set equal to dopamine; GSH and H2O2 coefficients are estimates that were not checked against primary sources.
- No D2 autoreceptor feedback on firing or synthesis, no reverse DAT transport, and dopamine does not alter the MSN.
- With Best's synthesis rate, total dopamine turns over in hours, so a tenfold synthesis increase changes a five-minute run far less than a VMAT2 reduction does.

Büchel et al. (2013), BioModels MODEL1302200000, and Muddapu & Chakravarthy (2021), ModelDB 265591, provide whole-cell modeling context and are linked in the app but not ported.

All scenarios begin from the same reference after 600 s of pacemaker pre-equilibration, with damage pools at zero. Synthesis, leakage, firing pattern and injected current return to reference after the challenge; other changes persist.

## Numerics

Chemistry: backward Euler finite-volume tree solver, 0.25 s steps, lagged nonlinear sinks, sequential transfers, no nonnegative clipping. Extracellular pools: backward Euler with the saturable DAT term solved exactly. Membrane models: exponential Euler for gates, forward Euler for voltage, 0.02 ms (dopamine neuron) and 0.01 ms (MSN); one 20 s spike window is repeated.

Forty-six model tests and seven coupling tests (`npm test`, about five minutes; output in `test-results.txt`) cover conservation, uniform states, positivity, reference reproducibility, pathway directions, route accounting, time and space convergence, pacemaking/bursting/depolarization block, MSN firing, tonic extracellular dopamine with release balanced by reuptake, and molecule conservation of the quantal kernel. These are numerical checks, not biological validation.

## Structure

- `src/model.js`: morphology import, equations, solver, spike trains, metrics, analytic reach and quantal kernel.
- `src/electro.js`: dopamine neuron and medium spiny neuron membrane models.
- `src/morphologies.js`: reduced SWC reconstructions.
- `src/panels.jsx`: firing, flux-cycle, spillover and MSN views.
- `src/worker.js`: simulation, matched reference, buffer experiments and sensitivity.
- `src/main.jsx`: workbench and documentation.
- `src/sources.js`: citations, parameters and intervention mapping.
- `src/diagnostics.js`: per-run regime diagnostics (below).
- `src/model.test.js`: numerical tests.
- `vendor/devin-ds-kit.tgz`: bundled UI kit dependency, installed by `npm ci` as
  `@devin/ds-kit`. It is a pre-bundled React component library with no published
  source, so it cannot be rebuilt from source. [vendor/README.md](vendor/README.md)
  inventories it: hash, file list, exports, and what was and was not checked. The
  model and its tests do not import it.

Model output uses µM equivalents for protein damage; it does not quantify specific damaged proteins, axon loss, human neurons, or clinical risk. Source code is supplied for inspection and extension.

## How much one spike releases

The model used to describe release as a 6% probability of releasing 3,000 molecules at each site. That 6% was never measured. Dreyer et al. (2010) computed it from the fraction of the store released per action potential, R = 0.05%, so vesicle size and site density cancel and one pulse always gives

```
peak = R × store / α = 0.00051 × 60.7 µM / 0.21 = 0.148 µM
```

R is an average over long 4 to 20 Hz trains (Gubernator et al. 2009). It suits a neuron that keeps firing. It does not suit one pulse in a rested slice, where voltammetry finds 1.7 to 2.9 µM in mouse.

**Rested release and run-down** (`rundown:1`, off by default) replaces it with measurements made after rest, all from mouse striatum and none a dopamine concentration. The first pulse releases 0.61% of the store (below), the next one at 100 ms 0.41 of that (Liu et al. 2018), and release recovers with time constants of 3 and 20 s (Schmitz et al. 2002).

| | Default | Rested, optical fraction, no run-down | Same, with run-down | One vesicle per site, with run-down (the switch) |
|---|---|---|---|---|
| Released by the first pulse | 0.051% | 2.8% | 2.8% | 0.61% |
| One pulse after rest | 0.148 µM | 8.2 µM | 8.2 µM | 1.8 µM |
| Five pulses at 10 Hz, share of the first | 100% each | 100% each | 100, 41, 18, 9, 5% | 100, 41, 18, 9, 5% |
| Resting striatal dopamine, one-compartment / 150-compartment neuron | 26 / 42 nM | 1,480 / 1,750 nM | 112 / 75 nM | 16 / 14 nM |

Mouse slices give 1.7 to 2.9 µM for one pulse. Slices rest for one to two minutes between pulses, long enough to recover almost completely, so run-down does not change the first pulse. It changes trains and the resting level, which it lowers 13 to 23 times for the optical fraction (values are after ten minutes).

**Run-down is a stand-in, not a mechanism.** It covers vesicle depletion, depression of the axon, D2 autoreceptors on terminals and, in slices, nicotinic receptors that acetylcholine drives on dopamine terminals (Rice & Cragg 2004; Zhang & Sulzer 2004). The model has none of these. One visible cost: with the switch on, resting dopamine barely changes with firing rate, because release is limited by recovery. That is not a prediction.

**One vesicle per site.** The optical first-pulse fraction is 4.7/28.5 of the vesicles in a releasing varicosity, in 17.2% of varicosities (Pereira et al. 2016). A dopamine terminal in mouse striatum holds 28 vesicles on average (Lapios et al. 2025), so that is 4.6 vesicles from each releasing site. Release models such as Dreyer et al. (2010) allow one. Three things were checked:

- *Is the store too large?* No sign of it. 60.7 µM is 351,000 molecules per varicosity, or 12,600 per vesicle, between the 3,000 released per event and the 33,000 contained.
- *Is the fraction of a different pool?* Not by the paper's own controls. The 28.5 is all of the dye held in vesicles.
- *So one of the two is wrong.* Either dopamine sites release several vesicles, or the dye overstates the fraction. A review puts the readily releasable pool at a few percent of vesicles, which favors the second. Nothing found measures it directly.

The switch uses the one-vesicle limit. Its 1.8 µM falls inside the measured range as a consequence and was not a target, and it is weak evidence: it assumes every releasing site fires and the vesicle empties, other published vesicle counts move it from 0.55 to 3.2 µM, and it is 0.42 µM if one release lets out 3,000 molecules. `siteVesicles()` computes these.

A constant fraction per spike cannot fit both states. One large enough to give 1.7 µM after rest would release dopamine faster than DAT can remove it at 4 Hz, so run-down is required, not optional.

The switch is off by default because the calibration, the P187S sweeps and the Signaling gains were all built on the constant fraction. Whether the Signaling tab still tells bursts from pacemaker firing depends on the neuron (D1 cell, pairing, median measured spine; weight after 130 s, pacemaker against burst):

| Neuron | Switch off | Switch on |
|---|---|---|
| One compartment (default) | 85% / 197% | 75% / 192% |
| 150 compartments | 197% / 200%, both potentiate | 74% / 74%, both depress |
| 150 compartments, fitted to Dufour | 74% / 200% | 76% / 82%, both depress |

So the 150-compartment neuron never separated them, and the Dufour version stops doing so with the switch on. The tab now shows the pacemaker result beside the selected one and warns when both end the same way. The stored calibration was not refitted, the sweeps have not been rerun with it on, and the 3-D tissue tab keeps its own specification (6%, 10,000 molecules, 25% of sites). For scale, basal dopamine measured by voltammetry in mouse accumbens is 90 ± 9 nM (Atcherley et al. 2015).

**Molecules per vesicle.** The spillover table used 9,800 while the pool used 3,000. The 9,800 is the nigral 14,000 scaled by 0.21/0.30 (Rice & Cragg 2008), not a striatal measurement. Striatum now uses 3,000 (cultured dopamine varicosities) and SNc 14,000. Vesicles isolated from mouse striatum hold 33,000 (Omiatek et al. 2013), so 3,000 may be low. This choice changes the spillover table and nothing else.

**Uptake near a release site.** `quantal()` linearizes DAT uptake, which is valid only well below Km (0.21 µM). For one site its peaks are within 10% of the saturable solution (`quantalSaturable()`) out to 10 µm. It must not be summed over sites: at 1.7 to 2.9 µM dopamine takes 240 to 390 ms to halve, not 35 ms. The pool equations always used the saturable form.

## Quinone chemistry

The fate of dopamine-o-quinone follows `scripts/network.py` of [da-detox-qc](https://github.com/InquilineKea/da-detox-qc) (`Q`, `quinoneRates` and `quinoneSinks` in `src/model.js`; the source commit is recorded in `Q.rev`). At pH 7.4 the second-order constants are 6 µM⁻¹ s⁻¹ for cysteine (Jameson et al. 2004), 4 for GSH and 0.0013 for lysine (relative rates of Tse, McCreery & Adams 1976), and cyclization is 0.15 s⁻¹. Each scales with the deprotonated fraction of its thiol or amine at the cytosolic pH, which is a control.

With 2 mM GSH and 1 mM ascorbate the quinone lives about 60 µs: 67% goes to GSH, 28% is reduced by ascorbate, 2.5% goes to free cysteine, 3.3% adducts protein and 0.001% cyclizes to aminochrome. The model reproduces that repository's branching table at pH 7.4 to six decimals (tested).

Assumed, as in that repository: the ascorbate constant (GSH/1.2), protein cysteine reacting like free cysteine with pKa 8.5, the amine pKa of 9.6, and the pools of free cysteine (50 µM), ascorbate (1 mM), reactive protein cysteine (100 µM) and lysine (5 mM). That repository quotes the measurements from reviews rather than the primary papers. Its computed semiquinone and adduct-reoxidation estimates are upper bounds and are not used.

Consequences: aminochrome, and with it NQO1 and GST, matter only when GSH and ascorbate are depleted; the fraction of oxidized dopamine that adducts protein is 3.3% instead of the earlier illustrative 1.8%. The dopamine autoxidation rate that feeds the quinone (0.001 s⁻¹) is still illustrative, so absolute damage is not calibrated.

## Signaling and plasticity

The **Signaling & plasticity** tab adds a reduced model of one corticostriatal spine on a D1 or D2 medium spiny neuron (`src/signaling.js`). Dopamine from the selected firing pattern and Ca²⁺ from cortical input converge on AC1/AC5, cAMP, PKA, DARPP-32 (Thr34 and Thr75), PP1, calcineurin and CaMKII, which set GluA1 phosphorylation and a synaptic weight (LTP or LTD). D2 neurons also have an endocannabinoid branch (mGluR5, Gq, 2-AG, CB1). The tab draws the protein interaction network, lists every interaction with its site and source, and computes the dopamine timing window.

Topology and the constants for AC1 latency, PKA, DARPP-32, PP1 and CaMKII follow Urakubo et al. (2020); the Thr75 loop and the AMPA receptor readout follow Nakano et al. (2010). Receptor gain, cAMP turnover, trafficking rates, the LTP threshold and the endocannabinoid branch are assumptions chosen to give the reported signs of plasticity. The weights are model outputs, not measured EPSC or spine-volume changes, and this spine does not feed back on the MSN membrane model or the damage chemistry.

### Spine geometry

The spine's Ca²⁺ can follow measured geometry. `src/spines.js` holds the neck and head dimensions of 525 mouse visual cortex spines (MICrONS) and 451 human temporal cortex spines (H01) measured in [spine-neck-tortuosity](https://github.com/InquilineKea/spine-neck-tortuosity), with the Ca²⁺ decay time and escape fraction that repository's buffered diffusion-and-pump model computed for each. `python3 make-spines.py ../spine-neck-tortuosity` regenerates it and records the source commit.

The median mouse spine is given the calibrated Ca²⁺ transient. Other spines differ by their computed decay time and by head volume: the rise per event scales as (reference volume / head volume) to the power 1 (same Ca²⁺ entry in every spine, the default), 1/3 (entry proportional to head surface) or 0 (entry proportional to head volume). "Well-mixed pool" restores the single pool without geometry.

Limits: these are cortical pyramidal-cell spines, not striatal MSN spines. The diffusion coefficient, buffer capacity and pump rate behind the decay times are hypothetical values from that repository. Geometry changes only Ca²⁺; receptor numbers, dopamine access and protein concentrations are identical in every spine. In this reduced model the sign of plasticity depends on dopamine only within a band of Ca²⁺ dose: with the default entry assumption, spines with large heads see too little Ca²⁺ to change and spines with small heads potentiate whatever the dopamine timing.

**Kinase contrast and persistence.** "Run 30-minute readout" (`readout()` in `src/signaling.js`) runs the selected protocol and two controls (pacemaker firing with the same cortical input; the selected firing without cortical input), reports mean and peak PKA and active CaMKII for each, and then follows postsynaptic AMPA for 30 min of pacemaker firing without cortical input. The consolidation step is an assumption, not a fitted model: the induced change is labile and relaxes to a stable weight with a 10 min time constant, and a tag set by induction (30 min lifetime) lets the stable weight capture part of it. With the Burst firing preset and the app's default measured spine, D1 burst pairing gives 3.1 times the PKA and 2.6 times the active CaMKII of pacemaker pairing; AMPA is 193% of baseline at the end of the protocol, 156% after 10 min and 146% after 30 min. Pacemaker pairing depresses to 87% and returns to 98%. Dopamine and pacemaker firing continue during the 30 min, so the change can keep growing instead of decaying (it does with DAT at 0). The weight shown elsewhere on the tab is the induced change before decay. The 10 and 30 min values depend directly on the four assumed constants (`S.tauLab`, `S.tauTag`, `S.kCons`, `S.kTag`).

## Unified cell and two-pool vesicles (optional)

Both are off by default; with them off every earlier result is unchanged.

**Unified cell** (`membrane:'multi'` with `neuron:'Meza2018'`). The chemistry mesh is built from the same Meza et al. (2018) reconstruction that the 150-compartment membrane model uses, and each chemistry node reads the electrical compartment it lies in (`geom.sec`). `simulateNigra({profile:true})` returns, per compartment, the ATP needed to extrude Na⁺ entry (µM/s of that compartment's volume), mean Ca²⁺ and the number of spikes that reach it. In `step()`:

- Local ATP fraction: supply is `(0.02 + 4·restCost/2500)` s⁻¹ and demand `cost/2500` s⁻¹, so pacemaking leaves the fraction near 0.8 and faster firing lowers it. The fourfold headroom and the 2.5 mM pool are assumptions.
- Mitochondrial peroxide production is multiplied by `1 + caMito·(Ca/Ca_soma,rest − 1)`. The direction follows Guzman et al. (2010); the gain is assumed.
- Somatodendritic release uses the spikes that reach each compartment.

The striatal terminal sample is not part of the reconstruction and carries no local membrane cost. The channels are the effective set of `sampledopamineneuron`, so these gradients are model output, not measurements.

**Two-pool vesicles** (`vesicle:'two'`). Reserve and releasable pools (one sixth releasable at rest), release only from the releasable pool, reserve-to-releasable transfer, and VMAT2 loading proportional to a V-ATPase proton gradient and to free capacity (75% full at rest):

```
loading  = k_VMAT · C/(3 + C) · ATP_rest · (G/0.8) · (1 − 0.75·V/V_rest)/0.25
dG/dt    = 0.6 · pump · ATP/ATP_rest · (1 − G) − 0.05 · G − 0.08 · loading/loading_rest
transfer = out_rest · refill · (reserve/reserve_rest) · (1 − ready/capacity)/0.25
```

The structure and the 0.6, 0.05, 0.8 and 0.75 values come from the VMAT2 lab of `sampledopamineneuron`, which labels them illustrative. They are rescaled here so the starting state equals the one-pool model. Consequences: V-ATPase off collapses the gradient (20 s time constant) and empties the stores; at 0.2× VMAT2 the partly emptied store loads faster, so damage rises less than in the one-pool model.

## Regime diagnostics per run

The Overview tab ends with a table computed from the finished run and its matched reference by `src/diagnostics.js`. The same values are written to `diagnostics` and `referenceDiagnostics` in "Export run". Nothing is fitted.

| Diagnostic | Definition | Convention or assumption |
|---|---|---|
| DAT screening length | √(D*·Km/Vmax), with Vmax scaled by the DAT slider | Low-concentration limit of saturable uptake; tissue constants from `src/tissue.js` |
| Peak-to-tonic ratio | P99.5 / P50 of extracellular dopamine | Well-mixed striatal compartment over the 4 s spike-resolved window, vesicle content taken at the start of the run. The tissue tab reports the spatial value |
| Quinone Damköhler number | k·r²/D | r = 0.35 µm is an assumed varicosity radius, not read from the reconstruction. k is evaluated at the bouton GSH and NADPH at the exact end of the challenge (with extended redox, also scaled by the bouton-mean condensate and induced-defense factors, as in the solver). Reported for all quinone sinks and for the NQO1-on-quinone route alone (zero unless the ledger and its unmeasured rate are on) |
| GSH half time | First time bouton GSH is at or below half its value at the start of the run | If not reached, the export gives `tauGSHProjected` = half the pool divided by the net loss rate over the challenge, a linear extrapolation; `gshCrossed` says which. With no net loss it is `null`; if the pool starts empty, `gshDefined` is false and no time is given |
| ATP nadir | Lowest bouton ATP availability and its time | Over challenge and recovery |
| DOPAL / quinone adducts | Ratio of retained damage equivalents at the end | Retained, not cumulative; generated equivalents, not measured protein loss |

Not implemented from the specification: the quinone saturation ratio (NQO1 is first order here, so there is no Km), and Pareto frontiers across working-NQO1 fractions (the P187S sweep recorded no specificity). The exposure-delay question is answered in the P187S tab: the mutant-to-wild-type ratio does not change between 1 h and 6 h. With the tissue cube linked to the neuron run, the tissue table gives specificity per molecule released, per ATP, per µM equivalent of total damage and per µM equivalent of quinone adducts for each DAT level.

## Extracellular tissue in 3-D (separate model)

The **Extracellular tissue (3-D)** tab solves dopamine in a 20 µm periodic cube of striatal neuropil (`src/tissue.js`):

```
∂C/∂t = D*∇²C − Vmax·C/(Km + C) + Σ releases
```

| Quantity | Value | Status |
|---|---|---|
| Volume fraction, apparent diffusivity | 0.21, 310 µm²/s | user-supplied specification (close to Rice & Cragg 2008) |
| DAT | Km 0.2 µM, Vmax 4.5 µM/s, swept 0.5×, 1×, 2× | specification |
| Release | 10,000 molecules × fill, probability 0.06 per spike, 25% of 0.104 varicosities/µm³ active | specification (the other tabs use 3,000 molecules) |
| D1, D2 dissociation constants | 1.5 µM, 20 nM | specification |
| D1, D2 unbinding rates, burst synchrony, eligibility rule | 10 s⁻¹, 1 s⁻¹, all sites, multiplicative | assumed |

**Near field.** A release is not placed on the grid. Until its Gaussian spans 1.5 voxels (at least 2 ms) it is evaluated at every receptor with the exact free-diffusion formula, and receptor binding uses its exact time integral over each step; it is then deposited on the grid as that Gaussian with mass conserved. Tests compare this with the analytic solution (peaks exact, within 15% after the handoff on the 1 µm grid) and with single-voxel deposition, which gives peaks several-fold too low.

**Specificity.** A glutamate tag gives a spine an eligibility that decays with 1 s. ΔW is the eligibility-weighted rise of D1 occupancy. The target spine is 0.2 to 1 µm from one release site; off-target tagged spines are 2, 4 and 8 µm from it; an untagged neighbour has no eligibility and so ΔW = 0 by construction (its D1 rise is reported instead). S = ΔW(target) − max(0, worst off-target). The tab also reports the DAT screening length, the 99.5th/50th percentile concentration ratio, D1 and D2 radii of one release, and S per molecule and per ATP.

**Link to the neuron (one way, optional).** With "Take release from the neuron in the sidebar" on, the worker reruns the neuron model at each DAT level (`fromNeuron()` in `src/tissue.js`) and passes to the cube: bouton vesicle content at the end of the challenge relative to the reference neuron (scales molecules per release; the releasable pool only with two-pool vesicles; the neuron is run without recovery so the value does not depend on it), the release-probability multiplier, DAT capacity and the firing rate. The table then adds the neuron's bouton damage relative to reference, `S / damage ratio`, and, with the ledger on, ATP spent relative to reference. The damage is an uncalibrated model equivalent, so this ranks settings and is not a measured cost.

**Two-way exchange (optional, `src/coupling.js`).** With "Two-way exchange during each trial" on, the neuron's state at the end of its challenge is stepped together with the cube (`step(..., exchange)` every 20 ms): each release is debited from the bouton releasable store, and the dopamine the cube's DAT removes enters bouton cytosol. This replaces the neuron's own well-mixed striatal release, uptake and nonspecific loss, so nothing is counted twice; `src/coupling.test.js` checks that debited = emitted, removed = returned and the extracellular balance closes to 1e-7 molecules. It is a mean-field mapping: all 832 varicosities of the cube share scaled copies of the neuron's bouton pool, sized by an assumed bouton volume (default 0.2 µm³). It is not calibrated: the neuron's vesicular store is in illustrative µM equivalents, so at that volume a varicosity holds about 7,000 to 9,000 molecules, less than one 10,000-molecule release of the cube, and one burst trial removes over 10% of the store and raises cytosolic dopamine several-fold. Those magnitudes scale inversely with the assumed volume and are not predictions. Each trial restarts from the same neuron state; nothing is carried between trials or to other tabs.

Not done in the one-way link: dopamine taken up in the cube is not fed back into the neuron (the neuron keeps its own extracellular compartment), the burst in the cube is set by the tab's controls and not by the neuron's firing pattern, and ΔW is not the kinase model of the Signaling tab.

## Stoichiometric ATP and thiol ledger (optional)

`ledger:1`, off by default; with it off every earlier result is unchanged. It replaces two shortcuts of the base model: VMAT2 loading that costs almost no ATP, and a GSH pool that relaxes back to 2 mM whatever consumed it.

**ATP.** Demand on the local ATP fraction is `(sum of the items below)/2500 µM` per second:

| Item | Price | Basis |
|---|---|---|
| Vesicle loading | 0.8 ATP per dopamine | VMAT2 exchanges 2 H⁺ per dopamine; V-ATPase pumps about 2.5 H⁺ per ATP |
| Vesicular proton leak | 0.5 × resting loading cost × VMAT2 multiplier; in two-pool mode replaced by the protons the V-ATPase actually pumps | assumed |
| DAT reuptake | 0.67 ATP per dopamine | 2 Na⁺ per dopamine; 3 Na⁺ per ATP |
| Ca²⁺ clearance | 1 ATP per Ca²⁺; 1 µM total Ca²⁺ per spike; in the unified cell scaled by each compartment's mean Ca²⁺, which is proportional to L-type influx and continues when the cell is silenced | stoichiometry of the plasma-membrane pump; entry assumed |
| GSH synthesis | 2 ATP per GSH | GCL + GS |
| Extra expression | 0.5 µM/s per 1× above baseline of VMAT2, ALDH, NQO1, GSH regeneration, GST, PRX, GPx, catalase, and of induced defenses | assumed |

**Thiols.** `GSSG` and cumulative exported conjugate are new fields. Quinone and aminochrome conjugation remove glutathione permanently; GPx converts 2 GSH to GSSG; glutathione reductase returns it with one NADPH (0.5 s⁻¹, assumed); de novo synthesis is `min(0.1·jcys, 0.001·deficit)` µM/s (assumed ceiling). The implicit GSH step books exactly the amount it consumed, so `GSH + 2·GSSG + exported − synthesized` is conserved to rounding.

**NQO1 on the quinone** (`nqoQ`, default 0). Optional two-electron reduction of dopamine-o-quinone to dopamine, spending NADPH and no GSH. It is hypothetical: the established substrate is aminochrome.

Tests assert dopamine and glutathione mass balance per step to 10⁻⁹ and that 2× VMAT2 with damage disabled lowers ATP.

## Ion-pumping cost compared with pyramidal cells

`simulateNigra` already returned the ATP needed to pump out the Na⁺ that entered (`atp`). It now also returns `atpCa`: the Ca²⁺ that entered through the L-type channel, at one ATP per Ca²⁺. `node scripts/energy.mjs` runs 30 s of each firing mode and writes `src/energy.json`. The accounting (1 ATP per 3 Na⁺, 1 ATP per Ca²⁺, entry only) is that of [pyramidal-neuron-in-lean](https://github.com/InquilineKea/pyramidal-neuron-in-lean), whose stored runs supply the pyramidal rows.

| Cell | Mode | Rate (Hz) | Na⁺ (amol ATP/s) | Ca²⁺ (amol ATP/s) | Ca²⁺ share | Per spike (amol) |
|---|---|---|---|---|---|---|
| Nigral, fitted to Dufour 2014 | silent | 0 | 39 | 0.3 | 1% | |
| | tonic | 1.27 | 104 | 44 | 30% | 85 |
| | burst | 4.47 | 359 | 122 | 25% | 99 |
| Nigral, default channels | silent | 0 | 582 | 45 | 7% | |
| | tonic | 4.07 | 1150 | 47 | 4% | 140 |
| | burst | 6.3 | 1540 | 52 | 3% | 153 |
| Pyramidal, mouse layer 2/3 | rest / driven at 60 Hz | | 163 at rest | | 6% when driven | 147 |
| Pyramidal, mouse layer 5 | rest / driven at 60 Hz | | 232 at rest | | 8% | 177 |
| Pyramidal, rat CA1 | rest / driven at 60 Hz | | 245 at rest | | 9% | 250 |

"Per spike" is the cost above the silent (nigral) or resting (pyramidal) cell divided by the spikes. Readings:

- With the fitted channels, Ca²⁺ entry is 30% of the pacemaking cost, against under 10% in the driven pyramidal cells. A large Ca²⁺ load during pacemaking is the usual account of why these neurons are metabolically stressed; here it follows from the fitted L-type density, which was fitted to voltage features, not to Ca²⁺ measurements.
- The two channel sets disagree about tenfold on the cost of pacemaking (148 against 1200 amol/s), mostly through the Na⁺ leak, which the fit cut twentyfold. The cost is therefore not constrained by the recordings the fit used.
- A nigral spike costs less than a pyramidal one in these models. The nigral model's axon is a short stub; the striatal arbor, which dominates published estimates of these cells' energy use, is not in the membrane model.

Limits: the silent cell is held by −0.2 µA/cm², so it is not a true resting cost; Na⁺ carried by Ih is not counted; the pyramidal resting cost is an estimate from the leak conductance and its spikes are driven by current pulses at 60 Hz; no pump is modelled in either project, so these are costs of restoring the ions, not measured consumption. The chemistry model's ATP fraction does not use `atpCa`.

## Arbor structure: axon loss and plasticity drugs (optional, assumed rates)

Off by default; with both sliders at 0 every result is unchanged. Each compartment of the striatal arbor carries a structural fraction x (1 = intact). The traced cell (soma, dendrites, proximal axon) does not change.

- **What x does.** Release from a bouton and its share of DAT uptake are multiplied by x, and the striatal uptake capacity by the bouton mean of x. The 3-D viewer draws arbor branches and boutons at their width times x.
- **Axon loss.** x falls as exp(−sensitivity × excess damage ÷ 1 µM equivalent), where excess damage is the damage formed faster than in the unstressed cell (the resting rate for minute runs; the unstressed hours-to-days run at the same time for slow runs). An unstressed cell therefore keeps its arbor. **Assumed:** no measurement links this model's damage equivalents to axon loss. The direction follows the argument that dopamine axons and terminals degenerate before cell bodies (Cheng, Ulane & Burke 2010; Kordower et al. 2013 found putaminal dopamine fibres almost gone 4 years after diagnosis). The speed is not realistic: real loss takes months to years, and here minutes to hours of stress remove tens of percent.
- **Plasticity-promoting drug.** x grows towards 1.10 with a 12 h time constant, scaled by the slider. A single dose of psilocybin raised dendritic spine density and size by about 10% within 24 h in mouse frontal cortex (Shao et al. 2021); psychedelics and ketamine increase neurite growth and spine number in cortical neurons (Ly et al. 2018). **Assumed:** that the same size and timing apply to dopamine boutons; those studies measured cortical pyramidal dendrites. The slider is not a dose, there is no pharmacokinetics or receptor, and regrowth of lost arbor at this rate is also assumed.
- **Not included.** Dendrite or soma changes, cell death, changes to firing. When the tissue cube is linked to the neuron, the surviving fraction at the end of the challenge scales the cube's release probability and DAT capacity; the cube does not follow x during its own run.
- **Small loss at rest with calibrated rates.** The calibrated cell is not fully at steady state when a minute run starts, so its damage rate creeps above the resting rate: at sensitivity 1 an unstressed calibrated cell loses 0.2% of its arbor in 5 min and 0.4% in 30 min (the same with the extended redox mechanisms on). The uncalibrated cell loses none.
- **Example** (hours-to-days run, 24 h, uncalibrated): VMAT2 at 0.7× with loss sensitivity 1 leaves 82% of the arbor; with the drug at 1 as well, 106%. The drug alone gives 108.6%.

## Axonal transport: supplying boutons from the soma (optional)

Off by default (`cargo: 0`); with it off every result is unchanged. With it on, three cargo classes are made only in the soma, carried outward along the axon, and kept by each compartment in proportion to what is delivered:

| Cargo | What it sets | Speed | Half-life of the delivered pool |
|---|---|---|---|
| Vesicle precursors | VMAT2 loading capacity | 3.5 µm/s (fast component, 200–400 mm/day; Lasek, Garner & Brady 1984) | 3.5 days (synaptic proteins 2–5 days in cultured cortical neurons; Cohen et al. 2013) |
| Mitochondria | ATP supply | 0.87 µm/s (50–100 mm/day; same source) | 25.8 days (median of 412 proteins of mouse striatal synaptic mitochondria) |
| Soluble enzymes (tyrosine hydroxylase) | Dopamine synthesis | 0.058 µm/s (slow component b, 2–8 mm/day; Scott et al. 2011) | 3.5 days, **assumed** equal to synaptic proteins |

How it works. Each class has an amount in transit and a delivered amount per compartment, both stored as ratios to the unstressed steady state, so an unstressed cell stays at 1 (within 0.1% over 72 h). Cargo is advected from the soma through 4 mm of axon that the model does not draw (the reconstructions end in the midbrain) and then through the striatal arbor (upwind, backward Euler, 200 cells for the gap). The soma loads cargo at its production rate, so uniformly slower motors pile cargo up rather than deliver less. Delivery follows the cargo flux (speed × amount in transit) and the delivered pool relaxes to it with the half-life above. Motors slow when ATP falls, with half speed at 3% of resting ATP. Cargo crossing a compartment is lost at 0.001 s⁻¹ per µM damage equivalent above what the unstressed cell has accumulated by the same time. The unstressed cell is taken with default repair, so damage that stays because repair is lowered counts.

Assumed, not measured: the 4 mm gap; the enzyme's half-life; the ATP level for half speed; the damage-to-cargo-loss rate (no measurement links the model's damage equivalents to transport failure; `cargoHit: 0` removes the link); that all three classes are made only in the soma (no local translation, no mitochondrial fission or biogenesis in the axon); that the soma, and the dendrite of the coarse long-run geometry, are supplied at once. There is no return transport, and delivery to an arbor node does not deplete the cargo that travels on. One ligated-nerve study measured tyrosine hydroxylase moving at about 1.9 mm/h, far faster than the slow rate used here; with that speed the enzyme would behave like the vesicle cargo.

Example, 72 h run on the coarse long-run geometry, delivered machinery in boutons as a fraction of the unstressed cell (generated model outputs, not predictions):

| Setting | Vesicle machinery | Mitochondria | Enzymes |
|---|---|---|---|
| Unstressed | 1.00 | 1.00 | 1.00 |
| Motors stopped | 0.55 | 0.92 | 0.55 |
| Somatic production halved | 0.78 | 0.96 | 0.82 |
| Motor speed 0.2× | 0.99 | 0.99 | 0.62 |
| Synthesis 5× (damage loses cargo) | 0.85 | 0.95 | 0.57 |
| Synthesis 5×, damage link off | 1.00 | 1.00 | 1.00 |

Things to know. Machinery lasts days, so a run of minutes changes the delivered amounts by less than 0.01%; only cargo in transit moves on that timescale (a few percent in a strongly stressed 5 min run). At this axon length, speed alone hardly matters for the fast cargo: 0.2× speed costs 1%, because transit (about 20 min) is short against a half-life of days; it matters for the slow enzyme, whose transit rises from about 21 h to over 4 days. In the 5× synthesis example the loss of enzyme lowers synthesis and with it damage (7.2 against 9.8 µM equivalents), a feedback that follows from the assumed link. The 3-D viewer's outward transport dots are shaded by the cargo in transit when the option is on; their speed and number stay illustrative.

## Full-size striatal arbor and spike conduction cost (optional)

Two switches, both off by default; with both off every result is unchanged.

**`arbor: 1`** replaces the 400 µm sample arbor (66 boutons) with 467,000 µm of axon, the mean total axon length of eight rat nigrostriatal neurons (Matsuda et al. 2009; range 138,000–780,000 µm). Assumed: a symmetric binary tree of 12 branch orders (4,095 segments of 114 µm, 1.4 mm from the first branch to a tip), the sample arbor's shaft radius (0.15 µm) and bouton spacing (one 2 µm bouton every 6 µm, so 77,833 boutons; Bolam & Pissadaki 2012 estimate 102,165–245,103 synapses per neuron). Because all branches of one order are identical in a symmetric tree, each order is solved as one shaft compartment and one bouton compartment that stand for 2^(order−1) branches; this is exact for the symmetric tree apart from mixing along the 114 µm of one segment. Real arbors are not symmetric, so differences between branches of the same order are not represented. The 3-D viewer draws one path from trunk to tip, not the 4,095 branches.

**`axonCost: 1`** charges each arbor compartment, per spike, the ATP that pumps out the least Na⁺ able to depolarise its membrane: C·ΔV with 1 µF/cm² and 100 mV, 1 ATP per 3 Na⁺ (the accounting of Attwell & Laughlin 2001). That is 46 µM ATP per spike in the shaft and 17 µM in a bouton, of the compartment's own volume. Supply is raised by 4 × the pacemaking cost, the assumed headroom the multi-compartment membrane already uses. Real unmyelinated axons use more than this minimum (Na⁺ and K⁺ currents overlap), and Ca²⁺ entry at boutons is priced separately by the ledger.

What the model says about the "large arbor is an energy burden" idea (generated outputs, not measurements):

| Quantity | 400 µm sample | Full-size arbor |
|---|---|---|
| Axon length, boutons | 0.4 mm, 66 | 467 mm, 77,833 |
| Least Na⁺ pumping cost of one spike over the arbor | 2.0 amol ATP | 2,365 amol ATP |
| The same when pacemaking at 2.16 Hz | 4.4 amol/s | 5,100 amol/s |
| Machinery the soma must supply (bouton volume) | 1× | 1,168× |
| Soma to the average bouton; enzyme decaying on the way | 4.1 mm; 15% | 5.3 mm; 19% |

For comparison, the cell body's membrane model costs 148 (fitted channels) to about 1,200 (default channels) amol ATP/s when pacemaking (see the ion-pumping section), so even the least conduction cost of the full arbor is 4 to 34 times the cell body's.

- **A bouton's own balance does not depend on arbor size.** The conduction cost per membrane area is fixed, so ATP in a bouton is the same in the sample and the full arbor (bouton means agree within 0.5% in a stressed 2 min run). The burden appears in whole-cell totals. The power-law rise of cost with arbor size that Pissadaki & Bolam 2013 computed from a membrane model is not reproduced, because no spike propagation is solved in the arbor.
- **With conduction cost on,** arbor ATP settles at 0.79 when pacemaking instead of 0.96 (72 h run), stored dopamine is 19% lower and damage 21% higher. Lowering energy supply to 0.7× takes ATP to 0.73 with the cost on, against 0.95 with it off.
- **With transport on, a longer arbor loses more supply to damage on the way.** 72 h at 3× synthesis: delivered vesicle machinery averages 0.79 in the full arbor against 0.91 in the sample; it is 0.98 in branch order 1 and 0.78 in order 12. The enzyme falls to 0.56 in both, because it is lost mostly in the 4 mm before the arbor.
- **Speed still hardly matters for fast cargo:** at 0.2× motor speed delivered vesicle machinery is 0.99.

Limits: the hours-to-days run uses a 1,000 µm³ soma and a 5,000 µm³ dendrite with the arbor; the somatic capacity to make 1,168× the machinery is not modelled (use "Somatic production" to lower it); the 1.4 mm path follows from the assumed tree; one level per order means half of all boutons share one compartment.

## Slow degeneration over weeks (optional, assumed time constants)

`degen` (0 to 1, off at 0) adds a slower structural law, and the hours-to-days experiment gains horizons of 4, 12 and 24 weeks. The arbor-loss slider above removes arbor in minutes to hours, which is far too fast; this one works on the time scale of rodent degeneration models. The chemistry is unchanged: the same reduced model is simply run for longer (10 s steps), and it is steady within a few days.

- **Loss.** While a compartment forms damage faster than the unstressed cell, its intact fraction is lost at `degen × (rate / resting rate − 1) / 56 days`.
- **Regrowth.** Lost arbor regrows towards 1 with a 35-day time constant.
- **Cell body.** A number between 0 and 1, the chance the cell body is still alive, falls at `degen × (lost fraction of arbor) / 182 days`. It feeds back on nothing.

The three time constants are assumed. They are placed by published rodent time courses, not fitted: striatal dopamine axons are dystrophic about 4 weeks after AAV-A53T α-synuclein, cell bodies are lost by about 17 weeks and striatal dopamine is reduced by 24 weeks (Chung et al. 2009, J Neurosci); after a partial nigral lesion terminal density is lowest at 4 weeks and near normal by 16 weeks (Stanic et al. 2003). Nothing measured links the model's damage equivalents to a loss rate, so the choice "twice the resting rate gives 8 weeks" is arbitrary.

Generated results (reduced three-volume model, `degen: 1`; intact arbor / chance the cell body is alive):

| Setting | 4 weeks | 12 weeks | 24 weeks |
|---|---|---|---|
| Unstressed | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| Synthesis 2× | 0.81 / 0.98 | 0.72 / 0.91 | 0.71 / 0.80 |
| Synthesis 3× | 0.69 / 0.97 | 0.59 / 0.86 | 0.58 / 0.71 |
| Synthesis 5× | 0.54 / 0.96 | 0.45 / 0.81 | 0.45 / 0.63 |
| Iron 3× | 0.70 / 0.97 | 0.60 / 0.87 | 0.59 / 0.72 |
| VMAT2 0.3× | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| Synthesis 3×, `degen: 0.5` | 0.82 / 0.99 | 0.75 / 0.96 | 0.74 / 0.90 |

What follows from the law and what does not:

- The arbor settles where loss balances regrowth, so a constant stress gives a plateau, not loss to zero. Arbor loss leads; the cell-body number keeps falling after the arbor has settled.
- Lower VMAT2 loses almost no arbor here. In the reduced model at mean pacemaker firing, steady damage formation with VMAT2 at 0.3× is within 1% of the unstressed cell. The minutes model with burst firing behaves differently.
- With transport and the full-size arbor on, synthesis 3× loses 3% of the arbor at 4 weeks and recovers to 0.999 by 24 weeks, and the first branch order loses more than the twelfth. Enzyme lost in transit lowers synthesis, and so damage, in distal boutons; that follows from the assumed damage-to-cargo link.
- The plasticity-drug slider acts with its 12-hour time constant, so it largely cancels this law: at 4 weeks with synthesis 3× the arbor is 1.00 at a setting of 0.1, 1.06 at 0.3 and 1.09 at 1 (0.94, 1.04 and 1.08 with synthesis 5×). Both laws act together; the two were not designed for the same time scale.
- No glia, inflammation, α-synuclein spread or ageing of the parameters. The cell-body number is not a probability for any animal or person, and no run is a lifetime, disease or drug prediction.

## Plasticity drug: dose, receptor and TrkB/mTOR pathway (optional)

`drugPeak` (peak plasma psilocin in µg/L, off at 0) replaces the constant `plast` setting with a dose that has a time course. `plast` is kept and unchanged. The chain, written for psilocybin, is:

1. **Plasma level.** One oral dose at the start, or one every `drugEvery` days. Absorption time constant 1 h (assumed, puts the peak near 2 h) and elimination half-life 3 h (Brown et al. 2017). `drugLevel(t, peak, every)`.
2. **Receptor.** 5-HT2A occupancy from the human PET curve: `0.766 × C / (C + 1.95 µg/L)` (Madsen et al. 2019). `occupancy(c)`.
3. **TrkB step.** Occupied receptors switch on a growth signal with a 1 h time constant, scaled by `trkb` (0 blocks it, as ANA-12 does in culture; Ly et al. 2018). An hour of exposure is enough to start growth in culture (Ly et al. 2021).
4. **mTOR step.** The signal lasts 72 h after the drug is gone (growth continues over that time in culture; Ly et al. 2021). While it lasts, the arbor grows towards +10% at the `plast` law's 12 h rate, scaled by `mtor` (0 blocks it, as rapamycin does; Ly et al. 2018).
5. **Persistence.** Arbor above 1 is lost again with a 60-day time constant (assumed; cortical spines are still raised 34 days after one dose, Shao et al. 2021).

The occupancy curve and the half-life are published human values. Everything after the receptor is assumed timing taken from cortical neurons, in culture or in mouse frontal cortex. None of it was measured in dopamine neurons, and whether nigral dopamine neurons respond at all is assumed.

Generated results (reduced model; intact arbor):

| Setting | 1 day | 7 days | 28 days | 84 days |
|---|---|---|---|---|
| One dose, peak 15 µg/L | 1.084 | 1.096 | 1.072 | 1.028 |
| The same every 7 days | 1.084 | 1.096 | 1.097 | 1.097 |
| One dose, `trkb: 0` or `mtor: 0` | 1.000 | 1.000 | 1.000 | 1.000 |
| One dose, slow degeneration at synthesis 3× | 1.074 | 1.051 | 0.778 | 0.593 |
| Every 28 days, slow degeneration at synthesis 3× | 1.074 | 1.051 | 0.778 | 0.778 |
| Every 7 days, slow degeneration at synthesis 3× | 1.074 | 1.051 | 1.051 | 1.051 |

What follows from the assumptions and what does not:

- Dose barely matters above a low level. Peak 2 µg/L gives 1.078 at one day against 1.083 for 15 µg/L, because occupancy saturates and the signal needs only an hour of it. That is a property of the assumed chain, not a finding about low doses.
- The drug regrows arbor that damage removed, at the same rate as it adds new arbor. That is assumed.
- A single dose delays slow degeneration by weeks and does not change where it settles (0.593 at 84 days against 0.588 without the drug).
- The drug does nothing to the chemistry: damage, ATP and dopamine are unchanged except through arbor size.
- No tolerance, receptor downregulation, other receptors, or any other drug. Not a dosing guide; no run predicts benefit or harm in a person.

## Dendrites and firing (optional, 150-compartment membrane only)

Two settings let structure reach the membrane model, so that firing itself changes. Both leave every result unchanged at their defaults.

- `dendrite` (default 1, 0.3 to 1.2): every dendritic section of the 150-compartment membrane model is made this fraction of its reconstructed length at unchanged diameter. Its membrane area and axial resistance scale with it, and the membrane model is rerun (`simulateNigra({dend})`, `train(mode, drive, model, dend)`).
- `dendFollow` (default 0): dendrites lose and gain structure by the same laws as the striatal arbor (`axonLoss`, `degen`, `plast`, `drugPeak`), and their mean structure multiplies `dendrite` (`dendScale`). That dendrites obey the arbor's laws is assumed.

Generated results (not measurements): steady firing rate, and ATP needed to pump out Na⁺ entry per unit of remaining cell volume.

| Dendrite length | Pacemaking (default channels) | Burst input (default) | Pacemaking (Dufour fit) | Burst input (Dufour fit) |
|---|---|---|---|---|
| 0.3 | 5.14 Hz, 80 µM/s | 8.00 Hz | 1.16 Hz, 5.9 µM/s | 9.00 Hz |
| 0.5 | 4.21 Hz, 86 µM/s | 7.00 Hz | 1.21 Hz, 7.4 µM/s | 7.00 Hz |
| 0.7 | 4.14 Hz, 98 µM/s | 6.50 Hz | 1.23 Hz, 8.7 µM/s | 6.00 Hz |
| 1 | 4.07 Hz, 114 µM/s | 6.25 Hz | 1.26 Hz, 10.2 µM/s | 4.50 Hz |
| 1.2 | 3.88 Hz, 121 µM/s | 6.00 Hz | 1.27 Hz, 11.1 µM/s | 4.00 Hz |

With `dendFollow: 1`, burst firing, synthesis 3× and slow degeneration, dendrite structure falls to 0.62 in 4 weeks (arbor 0.69), the membrane model moves to length 0.6, and the burst rate rises from 6.25 to 6.5 Hz. One dose of the plasticity drug (peak 15 µg/L) grows dendrites to 1.10 and lowers the burst rate to 6.2 Hz.

What follows from the assumptions and what does not:

- Pacemaking rate barely depends on dendrite length in this membrane model (within 5% from 0.5 to 1.2). The response to a fixed input current depends on it strongly, because a smaller cell has a higher input resistance. In a real neuron shorter dendrites would also receive fewer synapses; that is not modelled, so the larger response is an upper bound.
- The pumping cost per unit volume falls as dendrites shorten, because dendritic Na⁺ entry is removed.
- The effect on chemistry is small: in the 4-week run above, bouton damage differs by less than 0.1% with and without `dendFollow`.
- Dendrite length is rounded to tenths, since each value needs its own membrane run of several seconds; firing therefore changes in steps.
- Only the membrane model changes. Chemistry compartments keep their volume, dendritic dopamine release is not scaled, and the 3-D viewer draws full-length dendrites (thinned by structure when a loss or growth law is on). The viewer's live firing uses the length at the start of the run.
- Channel densities do not change with damage, and there is no ATP-sensitive K⁺ channel, so energy failure does not silence the cell here.
- No effect with the one-compartment membrane, which has no dendrites.

## Extended redox mechanisms (exploratory)

Off by default ("Extended redox mechanisms" switch); with it off the chemistry is unchanged. Code: `src/redox.js`, tab "Microchemistry & adaptation" (`src/redox.jsx`). Every rate constant in this section is an assumption unless marked measured; the sources support the direction of each link, not its size.

- **Neuromelanin and iron.** A finite pool of somatic iron-binding sites (pre-existing capacity plus aminochrome retained as pigment) in binding equilibrium with an assumed 1 µM reactive iron pool. Unbound iron scales dopamine autoxidation and peroxide-driven protein damage. No iron import/export, valence cycling, pigment maturation or release. The mouse reconstructions carry no measured neuromelanin.
- **Enzyme-catalyzed oxidation.** Optional peroxidase-like DA + H₂O₂ → quinone flux, zero by default. No endogenous enzyme concentration is known to the model.
- **Mitochondria.** One "functional fraction" per compartment: injured by H₂O₂, DOPAL and α-synuclein species, renewed by a lumped mitophagy/biogenesis rate; it sets ATP supply and a local H₂O₂ source. No electron transport chain, membrane potential or calcium.
- **α-Synuclein.** A conserved pool split into soluble, condensed, DOPAL-driven oligomer and fibrillar states. Oligomers reduce VMAT2 uptake and injure mitochondria. Oligomers and fibrils are separate branches (DOPAL adducts inhibit fibril formation; Follmer et al. 2015).
- **Phase condensates.** Above an assumed saturation concentration α-synuclein forms a condensed phase (Ray et al. 2020 show this in vitro). A two-phase partition approximation changes how often the quinone meets GSH (excluded) and protein (enriched). Partition coefficients are hypothetical; droplets are not spatially resolved.
- **Hormesis.** A delayed NRF2-like sensor of H₂O₂ raises peroxiredoxin, GPx, NQO1, GST, GSH renewal and mitochondrial renewal by up to 4× (mitochondrial renewal by up to 2×). No benefit is imposed: in the tested stress case (3× synthesis, 0.3× VMAT2) induction lowers 6 h damage by under 1%, and a preconditioning hour at 2× stress before a test pulse ends with slightly more total damage than the pulse alone, because the damage from the extra hour exceeds what the induced defenses save.
- **H₂O₂ diffusion.** Measured in vivo extracellular D* = 2,500 µm²/s and half-life 2.2 s in striatum (Ledo et al. 2022) are shown beside the intracellular estimate (386 µm²/s), which stays an estimate and has its own multiplier. The two are not coupled across the membrane.
- **P187S sweep.** `scripts/p187s-sweep.mjs` precomputes 96 six-hour burst-firing runs on the reconstructed-tree reaction–diffusion model (working NQO1 fraction 0.02 to 1 × GSH 50%, VMAT2 75%, reactive iron 3× × an assumed NQO1 rate on dopamine-o-quinone of 0, 0.1× or 1× the GSH route) and the same grid on the three-volume model; `node scripts/p187s-sweep.mjs 6 8 src/p187s.json` regenerates it (about 1.8 h on 8 cores). It is a sensitivity map: the NQO1-on-quinone rate is unmeasured, the 3× iron level is assumed, injury rates are uncalibrated, and it says nothing about carriers of the variant. In these runs the mutant diverges smoothly with no tipping point. `node scripts/p187s-sweep.mjs 6 8 src/p187s-cal.json 1` repeats it with the calibrated VMAT2, MAO, ALDH and autoxidation rates; the tab's Rates selector switches between the two. With calibrated rates total damage is over 99% DOPAL adducts, so the working fraction changes total damage by less than 0.01% at every assumed rate, while quinone adducts alone still rise ×1.74 to ×2.12 at f = 0.02 and rate 1×. Damage rates are uncalibrated in both sweeps. The tab's "Run one case now" panel solves one mutant and its wild type live in a worker (`liveCase` in `src/p187s.js`) with the sweep's settings for 5 to 60 simulated minutes and shows the ratio beside the precomputed 6 h value; a short run is not a substitute for the sweep.
- **Ranges over the unmeasured rates.** The P187S tab also shows, for DOPAL-to-protein rates of 0 to 4× the model value and each swept NQO1-on-quinone rate, the damage shares and the range of mutant-to-wild-type total damage across the stressor combinations. These rows rescale the DOPAL-adduct pool of the stored runs (`ranges` in `src/p187s.js`); `scripts/dopal-check.mjs` reruns 24 six-hour cases at 10⁻⁴, 0.01 and 4× (`dopalAdduct`, with `dopalHold` moving the difference out of ALDH for calibrated rates so the fitted DOPAL level stays close) and the tab reports the largest disagreement. The multipliers are an exploratory range, not a published interval, and the quinone and peroxide damage yields are not varied.
- **Ranges over the damage yields.** `quinoneAdduct` and `peroxideDamage` (both 1 by default, so earlier results are unchanged) multiply the quinone/aminochrome-to-protein and peroxide-to-damage rates. The P187S tab shows mutant-to-wild-type total damage for quinone yields 0.1 to 100× and peroxide yields 0.01 to 100×, at a chosen DOPAL-to-protein rate. Cells are the stored runs rescaled (`rescaleYields` in `src/p187s.js`): each route competes with the other sinks of its precursor, so its pool scales as y/(1+s(y−1)), with s the route's share of those sinks estimated from regional means. `node scripts/dopal-check.mjs 6 8 src/p187s-yield-check.json yields` reruns the 40 full 6 h runs the panel is checked against; whole-neuron total damage differs by at most 1.7% (calibrated) and 13% (default, quinone yield 100×), and the mutant-to-wild-type ratio by at most 0.02. The yields are unmeasured and the ranges are my choice: a sensitivity map, not an uncertainty interval.
- **Calibration (optional, off by default).** `scripts/calibrate.mjs` fits three rate multipliers on the reconstructed-tree model at rest and writes `src/calibrationFit.js`; the **Calibration** tab shows targets, model values before and after, and what stays unidentified. The "Calibrated rates" switch (or the Calibrated preset) applies them; the reference run then uses them too. Default rates and every earlier result, including the P187S sweep, are unchanged.
  - Fitted: VMAT2 uptake ×4.73 (somatic cytosolic dopamine at the 0.1 µM detection limit of Mosharov et al. 2009, an upper bound), MAO ×11.2 (bouton store held at its reference size, a modelling constraint, not data), ALDH ×0.0099 (bouton DOPAL at 3% of dopamine, Goldstein et al. 2011, post-mortem human putamen).
  - Set directly: autoxidation 3.3 × 10⁻⁶ s⁻¹ instead of 10⁻³ s⁻¹ (20 µM dopamine gives 0.24 µM H₂O₂ per hour at pH 7.4 in buffer, Sun et al. 2018). This is a lower bound: building neuromelanin at the rate measured by Zecca et al. 2002 would need roughly 17 to 38 times the calibrated somatic oxidation flux under a rough unit conversion.
  - Not calibrated: every protein-damage rate (quinone, DOPAL and peroxide yields, 6 h turnover), iron-catalysed and enzymatic oxidation, GSH turnover. With calibrated rates quinone adducts fall about 2,400-fold and DOPAL adducts rise about 130-fold after 600 s at rest, so the DOPAL route dominates the proxy; that ranking rests on the assumed DOPAL-to-protein rate. Damage remains generated equivalents, not measured protein loss.
  - The targets mix cultured mouse neurons, rat and human tissue and buffer chemistry; each mapping onto the model neuron is an assumption listed in the tab.
- **Neuromelanin-implied oxidation (optional, needs calibrated rates).** `oxBound: 1` multiplies the calibrated autoxidation rate by `OX_BOUND` (about 38): the ratio of the oxidation flux needed to build neuromelanin at the upper measured rate (Zecca et al. 2002, every oxidized dopamine ending as pigment) to the calibrated somatic oxidation flux. That is still about 0.13× the default rate. It is the least oxidation that accounts for the pigment, not a ceiling: with partial conversion to pigment the real rate is higher. Calibrated rates alone (buffer autoxidation, no iron) are too slow to build the pigment; neither setting is a best estimate. It is a sidebar switch and a preset, and an "oxidation rate" selector on the P187S damage-yield panel, where quinone adducts of the stored calibrated runs are multiplied by `OX_BOUND`; `node scripts/dopal-check.mjs 6 8 src/p187s-nm-check.json nm` reruns the 8 full 6 h runs that selector is checked against.
- **Named conclusions.** `src/claims.js` restates each conclusion of the P187S tab as one number against a limit (for example `calibrated-mutant-invisible`: mutant total damage within 0.5% of wild type in either direction; range claims check both the lowest and the highest case), computed from the stored sweeps, the full check runs and the calibration fit. `npm run claims` lists them and exits 1 if any fails; the test suite asserts that all hold, so regenerating the sweeps with different rates fails by name instead of leaving the text stale. `npm run claims m=0 yh=0.01` (also `yq=`, `ox=`) and the “What if” selectors in the tab rescale the stored runs to other assumed rates and list which conclusions stop holding; conclusions about the stored runs themselves are not rescaled. The limits restate the wording, they are not measurements, and a conclusion that holds is a statement about this model's output, not about neurons.
- **Public copy.** `.github/workflows/pages.yml` publishes the production build to GitHub Pages on every push to `main` (after `npm run claims` passes). It needs Pages enabled once in the repository settings with source “GitHub Actions”. The page is the same static app; all computation runs in the visitor's browser.
- **Hours to days.** `simulateSlow` runs the same reactions for 1 to 72 h on three illustrative volumes (soma, dendrite, isolated bouton) with mean firing instead of individual spikes. It is not the reconstructed PDE run for days, and cell death, glia and inflammation are absent.
