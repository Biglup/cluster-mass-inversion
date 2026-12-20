# Cluster Mass Inversion for TypeScript and JavaScript

Run the C11 radial mass solver in Node or a modern browser. The ESM package embeds WebAssembly and imports math functions from JavaScript. No backend or separate WASM fetch is required.

[Source](https://github.com/Biglup/cluster-mass-inversion) · [Tested archives](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml) · [npm destination after publication](https://www.npmjs.com/package/@biglup/cluster-mass-inversion)

## Install the preview

Download and extract the checked-packages artifact. In a Node 18+ application run `npm install ./npm/*.tgz` from the extracted directory. For a checkout build, install a wasm32-capable Clang and wasm-ld, Python 3, npm and TypeScript. From the repository root run the following commands.

```sh
cd bindings/typescript
npm run build
npm test
node examples/predict.mjs
```

The [two-bin example](examples/predict.mjs) uses synthetic measurements and predicts an escape amplitude of 629.627 km/s. The TypeScript [comparison example](examples/compare.ts) computes the ratio of the two posterior standard deviations for every convergence bin.

## Compare profiles

```ts
import { fit, type Profile } from '@biglup/cluster-mass-inversion';

export async function compare(input: Profile) {
  const { lens, joint } = await fit(input);
  console.log(joint.maxSplit);
  return lens.density.map((bin, i) => bin.sd / joint.density[i].sd);
}
```

Use the calibrated JSON object in `testdata/weak.json` to start. Supply finite, unit-consistent values and independent errors. Run inference in a Web Worker for a responsive browser interface. The asynchronous call performs synchronous CPU work after instantiation.

| Function | Result |
| --- | --- |
| `predict(profile, parameters, velocities)` | A copied Float64Array containing parameters, masses and predictions. Velocities default to enabled. |
| `fit(profile)` | Both estimates, with per-bin centers, standard deviations, intervals and basic split R-hat. |

Python provides additional rank diagnostics and effective sample sizes. The solver compares radial estimates and does not reconstruct images. See the [method paper](https://arxiv.org/abs/2505.04694).
