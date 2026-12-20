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
| `predict(profile, parameters, velocities = true, options = {})` | A copied Float64Array containing parameters, masses and predictions. Velocities default to enabled. |
| `fit(profile, tick?, options?)` | Both estimates, with per-bin centers, standard deviations, intervals and basic split R-hat. |
| `velocityError(amplitude, error, includesProjection)` | A final standard error in km/s. |
| `distances(z, omegaM?)` | Comoving and angular diameter distances in Mpc/h and critical volume density. |
| `calibrate(lens, redshifts, weights, omegaM?, reference?)` | Source efficiency moments and critical surface density. |

## Choose an annular convention

The default estimator uses discrete ring weights and averages the edge integrals. Exact integration uses the continuous ring areas and integrates up to the area-weighted center. The dynamics use continuous areas in both cases. Keep the same option when predicting and fitting.

```ts
import { fit, predict, velocityError, type Profile } from '@biglup/cluster-mass-inversion';

export async function exact(profile: Profile, parameters: number[]) {
  const options = { exactAnnuli: true };
  const row = await predict(profile, parameters, true, options);
  const result = await fit(profile, (done) => console.log(done), options);
  return { row, result };
}

console.log(velocityError(600, 50, false), velocityError(600, 130, true));
```

The optional second argument of `fit` reports completed chains from 1 to 4 for lensing, then 5 to 8 for the joint fit. Use `fit(profile, undefined, options)` to skip the callback. Each `split` compares eight half-chains of 500 untransformed draws. `maxSplit` uses only active parameters. Python additionally computes rank-normalized and folded R-hat and bulk effective sample sizes.

## Prepare errors and geometry

The example gives 130 km/s in both calls. Pass `false` for a raw positive standard error to add 20% of the nonnegative amplitude in quadrature. Pass `true` if the supplied error already includes projection scatter. Verify which applies before storing the returned error in the amplitude pair. The solver uses the supplied errors unchanged.

The [geometry functions](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/cosmology.md) use a flat matter and cosmological constant model. The defaults are Ωm = 0.3089 and reference redshift 20000. Supply population weights for each bin and independently estimated calibration intervals. See the [method paper](https://arxiv.org/abs/2505.04694).
