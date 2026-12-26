# What is in `devin-ds-kit.tgz`

`package.json` depends on `@devin/ds-kit` as `file:vendor/devin-ds-kit.tgz`, so
`npm ci` installs this tarball rather than anything from a registry. No source
tree and no build for it is published, here or anywhere this repository points
at, so it **cannot be rebuilt from source** and nothing in this repository
reproduces it. What follows is an inventory of the artefact as shipped, read on
2026-12-26.

| | |
|---|---|
| SHA-256 | `8edf33bec7e503fac9e503a846f4b0d1714073c77ff0247ada4e46e45ef9fba6` |
| Size | 552,724 bytes |
| Declared name and version | `@devin/ds-kit` 0.1.0, `private: true` |
| Peer dependencies | react >= 18, react-dom >= 18 |
| Licence | none declared in its `package.json`; the bundle carries 8 copyright or MIT notices belonging to libraries bundled inside it |

## Files it contains

Five, and no others:

| File | Size | What |
|---|---|---|
| `index.mjs` | 1,639,889 B | the whole library as one pre-bundled ES module |
| `index.d.ts` | 60,061 B | TypeScript declarations |
| `styles.css` | 134,377 B | the stylesheet |
| `styles.css.d.ts` | 11 B | declaration stub |
| `package.json` | 507 B | manifest, reproduced above |

## What it is

A React user-interface component library: 172 exported names, covering layout
(`PageLayout`, `Card`, `Sheet`, `Dialog`, `ScrollArea`), controls (`Button`,
`Input`, `Switch`, `Menu`, `SegmentedControl`, `Tab`), tables, a large icon set,
and charts. The chart exports (`AreaChart`, `BarChart`, `LineChart`, `PieChart`,
`ScatterChart`, `ChartTooltip` and a `Recharts` re-export) show that Recharts is
bundled inside it, alongside `react-is` and other React libraries.

It draws this application's interface. It is not part of the model: nothing in
`src/model.js`, `src/electro.js`, `src/worker.js` or `src/model.test.js` imports
it, so the 25 numerical tests do not touch it and no scientific result in this
repository depends on it.

## What was and was not checked

Checked by reading the extracted bundle: the file list above, the manifest, the
export list, and that `index.mjs` contains no `fetch(`, no `XMLHttpRequest`, no
`eval(` and no `new Function` (0 occurrences of each).

Not checked, and not checkable from here: that the bundle's behaviour matches
its declarations, that the bundled third-party code is unmodified, or what the
licence terms of `@devin/ds-kit` itself are, since it declares none.

## If you want this dependency to be reproducible

Replace it with the registry packages it bundles, pinned in `package.json`
(Recharts and whichever primitives the components wrap), and keep the component
code in `src/ui/` where it can be read and diffed. That is a real piece of work,
not a config change, and it changes the interface only, not the model.
