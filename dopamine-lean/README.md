# Dopamine pathway, simulated, with its rate laws proved in Lean

Source of the rebuilt dopamine page: a static site plus the Lean 4 project it quotes.
It is separate from the spatial redox app in the rest of this repository and shares no code with it.

## Lean build status

The Lean compiles as it stands here. On 24 December 2026 comments were corrected in `Model.lean` and
`Integrator.lean`, with no declaration changed. Later that day a copy of `lean/` was built with Lean
4.14.0: `lake build` succeeded for all six modules, with three unused-variable warnings, and
`AxiomCheck.lean` listed no axiom other than `propext` for the 21 theorems it names. The page records
that build in "The formal layer".

There is no CI here, so any later edit to the Lean is unchecked until someone rebuilds it.

## Run the page

It loads its data with `fetch`, so it needs a web server; opening `index.html` from disk won't work.
From this folder:

```
python3 -m http.server 8000
```

Then open http://localhost:8000. There is no build step and no package to install.

## Build the Lean

With [elan](https://github.com/leanprover/elan) installed, from `lean/`:

```
lake build
lake env lean AxiomCheck.lean
```

The toolchain is pinned to `leanprover/lean4:v4.14.0`. There is no Mathlib dependency, or any other.

## Layout

- `index.html`, `css/`, `js/`: the page.
- `data/`: parameters, extracted theorem list and stored check results the page reads.
- `lean/Dopa.lean`: root module; `lean/Dopa/*.lean`: the six modules it imports.
- `lean/AxiomCheck.lean`: prints the axioms behind selected theorems. Not part of `lake build`.

## Differences from the published page

This copy is of artifact version `1798139368-f407`. The page serves 26 files, and 25 are here byte
for byte. It serves the Lean files flat under `lean/`;
the six modules moved into `lean/Dopa/` so their imports resolve. That needed one edit, in
`js/app.js`: `leanFile` now fetches from `lean/Dopa/`. `lakefile.toml`, `lake-manifest.json`,
`lean-toolchain`, `.gitignore` and this README were written for this folder.

The page's footnote points to `/mnt/project-files/dopamine-lean/` for a verification script and another
README. The page does not serve those, so they are not here.
