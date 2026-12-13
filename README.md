# Dopamine lab

Interactive reaction–diffusion workbench inspired by the Rapamycin News discussion:
https://www.rapamycin.news/t/5938/33


Published app: https://dopamine-lab--h27on5fj.preview.devinapps.com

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

Tests: `npm test` (about one minute). No backend, accounts, analytics, or remote data fetching.

## What is implemented

- 505 finite volumes on a branched cable plus lumped soma, 13 evolving fields.
- Conservative implicit graph diffusion; local VMAT, DAT, vesicle leakage/release.
- DAQ/aminochrome, DOPAL and peroxide damage pathways; three retained damage pools.
- GSH, NQO1, GST, ALDH, ascorbate, peroxidases, ATP/NADPH and turnover controls.
- Independent buffer knockouts/doublings/restoration; paired rate-sensitivity scenarios.
- Source placement, challenge/recovery, spatial inspection, playback and CSV/JSON export.
- Equations, all kinetic assumptions, model lineage, citations and intervention mapping in the app.

## Scientific scope

This is **not a validated whole-cell model or human medication-risk predictor**. Most effective redox and damage rate constants are illustrative. The software does not use the forum's proposed adducts-per-dose or lifespan forecasts. No medication dose or supplement efficacy is inferred.

Best et al. (2009) provides selected VMAT/DAT kinetics; these are placed in a new illustrative spatial geometry and are not a reproduction of that model. Büchel et al. (2013), BioModels MODEL1302200000, and Muddapu & Chakravarthy (2021), ModelDB 265591, provide whole-cell modeling context. The full SBML/MATLAB models are linked in the application but are not ported. The detailed electrical, calcium, metabolic, glial and alpha-synuclein networks are omitted.

All scenarios begin from the same pre-equilibrated reference, with new damage pools at zero. The GSH reserve is rescaled at t=0. Only dopamine synthesis and leakage multipliers stop after the challenge; VMAT/defense perturbations persist during recovery. A six-hour protein-turnover half-life has little effect over ten minutes.

Quinone submicron hotspots are not resolved by the 2 µm grid. The reach table is an analytic infinite-cable approximation using assumed uniform low-concentration rates, not molecule survival probabilities or measured brain diffusion distances.

## Numerics

Backward Euler finite-volume tree solver, 0.25 s steps, lagged nonlinear sinks, sequential transfers. Stiff fast-species reaction sinks are solved jointly with diffusion. No post-hoc nonnegative clipping. Diffusion conserves volume-weighted amount at branches and sealed ends. Source/sink biology is intentionally open-system.

Ten tests cover conservation, uniform concentrations, positivity at severe perturbations, deterministic reference, expected directional responses, route accounting and endpoint convergence. Observed endpoint discrepancies: 0.67% after temporal refinement (0.25 → 0.125 s, combined stress); 0.0053% after spatial refinement (2 → 1 µm, bouton source). These are numerical checks, not biological validation.

## Structure

- `src/model.js`: geometry, equations, solver, metrics, analytic reach.
- `src/worker.js`: simulation, matched reference, buffer experiments and sensitivity.
- `src/main.jsx`: workbench and documentation.
- `src/sources.js`: citations, parameters and intervention mapping.
- `src/model.test.js`: numerical tests.
- `vendor/devin-ds-kit.tgz`: bundled UI kit dependency.

Model output uses µM equivalents for protein damage; it does not quantify specific damaged proteins, axon loss, human neurons, or clinical risk. Source code is supplied for inspection and extension.
