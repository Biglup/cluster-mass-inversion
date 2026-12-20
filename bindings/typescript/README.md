# TypeScript and WebAssembly

From this folder run `sh build-wasm.sh`, `tsc` and `node tests/conformance.mjs`. Requires Clang with wasm32 support, wasm-ld, Python 3 and TypeScript. The generated module embeds the C core, with standard math functions imported from the host. The high-level interface runs in modern browsers and Node with atob. Use a Web Worker to keep the UI responsive.

```ts
import { fit, type Profile } from './dist/index.js';

async function compare(input: Profile) {
  const {lens, joint} = await fit(input);
  return joint.density.map((bin,i) => lens.density[i].sd / bin.sd);
}
```

Supply JSON-compatible measurements. The web application handles extraction of calibrated FITS tables separately. This binding reports a basic split R-hat. Python provides rank-normalized diagnostics and bulk ESS.
