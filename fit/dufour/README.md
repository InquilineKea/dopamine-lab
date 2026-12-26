# Fit of the 150-compartment nigral neuron to Dufour et al. 2014

- `feat.mjs`: runs the protocols on `src/nigra.js` and extracts the features (`node feat.mjs '<params JSON>'`).
- `fit_da.py`: CMA-ES over channel densities and kinetics (`python fit_da.py <generations> fit.json <seed> <sigma>`; needs `cma`, `numpy`, run from this folder).
- `fit.json`: fitted parameters, model features and targets (mean, SD from Table 1, P21–P23). `NIGRA_DUFOUR` in `src/nigra.js` is this set rounded to 4 digits.
