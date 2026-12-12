# Ketcher editor — how this folder was built

This folder is a self-contained Ketcher 3.21.0 page, used by the *2D structure*
card when the Ketcher editor is selected. It is built once and shipped as plain
files; nothing is downloaded when the page runs.

```
npm install ketcher-react@3.21.0 ketcher-core@3.21.0 ketcher-standalone@3.21.0 \
            react@18.3.1 react-dom@18.3.1 vite@5.4.11 @vitejs/plugin-react@4.3.4 \
            vite-plugin-node-polyfills@0.22.0
```

`src/App.jsx` mounts Ketcher's `<Editor>` with the standalone (Indigo-WASM)
struct service; `vite.config.js` uses `base: './'`, keeps the Wasm as its own
file (`assetsInlineLimit: 0`) and turns ketcher-core's one remaining
CommonJS `require('raphael')` into a normal import, because a browser has no
`require`.

```
npm run build      # dist/ is copied here as index.html + assets/
```

`dist/assets/indigo-ketcher-*.wasm` (about 12 MB) is the Indigo chemistry
toolkit compiled to WebAssembly; it does layout, format conversion and SMILES
generation inside the browser. Ketcher is Apache-2.0 — see
`LICENSES/Ketcher.txt` in the repository root.

The page talks to the parent page only through the iframe's `window.ketcher`
object (`getMolfile`, `setMolecule`, `getSmiles`, `setMolecule('')` to clear), so
replacing this build with a newer Ketcher keeps working as long as those methods
are unchanged.
