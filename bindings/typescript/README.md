# Cluster Mass Inversion for TypeScript and JavaScript

Run the C11 radial mass solver in Node or a modern browser. The ESM package embeds WebAssembly and imports math functions from JavaScript. No backend or separate WASM fetch is required.

[Source](https://github.com/Biglup/cluster-mass-inversion) · [Tested archives](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml) · [npm](https://www.npmjs.com/package/@biglup/cluster-mass-inversion)

## Install from npm

Use Node 18 or later. Run this command in your application directory.

```sh
npm install @biglup/cluster-mass-inversion@0.1.0
```

## Install from checked archives

Download and [verify the checked-packages artifact](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/releases.md#verify-the-archives) and install the extracted tarball.

```sh
npm install ./npm/biglup-cluster-mass-inversion-0.1.0.tgz
```

## Build from a checkout

For a checkout build, install a wasm32-capable Clang and wasm-ld, Python 3, npm and TypeScript. From the repository root run the following commands.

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

Use the calibrated JSON object in `testdata/weak.json` to start. Supply finite, unit-consistent values and independent errors. Run inference in a Web Worker for a responsive browser interface. The asynchronous call performs synchronous CPU work after instantiation. By default the results are summaries. In the development checkout, pass `keepDraws: true` to retain `draws` and `width` on both branches. Each Float64Array contains four consecutive chains of 1,000 complete prediction rows in C order. The new `rhat` and `bulkEss` arrays cover active parameters and are separate from `maxSplit`. These fields are unavailable in npm 0.1.0. Supply one-dimensional numeric vectors and pairs of [measurements and final errors in profile units](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#profile). Check the [coupled storage limit](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#simple-c-interface) as well as individual grid sizes.

| Function | Result |
| --- | --- |
| `predict(profile, parameters, velocities = true, options = {})` | A copied Float64Array containing parameters, masses and predictions. Velocities default to enabled. |
| `sphericalMass(profile, parameters, radii)` | Signed enclosed and adjacent shell masses for one prediction vector. |
| `fit(profile, tick?, options?)` | Both estimates, with per-bin centers, standard deviations, intervals and basic split R-hat. |
| `score(result, truth)` | A pair containing relative absolute profile error and fractional uncertainty. |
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

A constant half-chain in any sampled parameter causes the fit to reject. If the median absolute deviation vanishes, the reported location is the median. Use booleans for all switches, including the third argument of `predict`.

## Check signed spherical masses

Use `fit(profile, undefined, { massRadii: [2.5, 3, 4] })` to add `mass_bands` to the joint fit. Supply 1 to 1024 increasing radii in (1e-8, 20) Mpc/h. Bands use the actual exterior slope of each draw. The joint result always includes `velocity_diagnostics` from the stored masses at the velocity sites. Both summaries give the 16th, 50th and 84th percentiles by radius and the fractions of draws with negative masses or declining enclosed mass. Inspect `any_drop_fraction` for the whole grid and `drop_fraction` for individual shells.

The [spherical diagnostics](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#spherical-diagnostics) flag masses and differences below -1e-9 in units of 10^14 solar masses/h. They leave the likelihood and signed values unchanged.

## Compare fits on the same dynamical support

The `lens` branch skips dynamical checks. The default `joint` branch requires positive enclosed mass and potential depth at each velocity radius and includes velocity residuals. To isolate the contribution of those residuals, compare the default joint fit with the `joint` result of `fit(profile, undefined, { physicalOnly: true })`. This control samples the same parameters and retains the positivity checks while omitting velocity residuals. It uses flags 17 for the fixed-calibration weak profile. Positivity at the measured radii does not guarantee increasing enclosed mass.

Set `fixedDepletion: true` in the fit options to hold depletion at seven. The `joint.F` estimate has zero spread and a null split statistic, and is excluded from `parameters` and `maxSplit`. Both options affect only the joint branch. Prediction uses the supplied parameter vector.

Use `score(joint, truth)` or `score(lens, truth)` with a finite nonnegative truth vector in disk and annulus order. Its sum must be positive. The two ratios divide the summed absolute error and summed nonnegative marginal standard deviations by that sum.

## Prepare errors and geometry

The example gives 130 km/s in both calls. Pass `false` for a raw positive standard error to add 20% of the nonnegative amplitude in quadrature. Pass `true` if the supplied error already includes projection scatter. Verify which applies before storing the returned error in the amplitude pair. The solver uses the supplied errors unchanged.

The [geometry functions](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/cosmology.md) use a flat matter and cosmological constant model. The defaults are Ωm = 0.3089 and reference redshift 20000. Supply population weights for each bin and independently estimated calibration intervals. See the [method paper](https://arxiv.org/abs/2505.04694).

## Fit a spherical halo

Use either inversion result to estimate the mass and concentration of a spherical Navarro-Frenk-White (NFW) halo. Pass the profile's original reference surface density and the critical volume density at the lens. Supply both additional covariances in convergence squared.

```ts
import {
  distances, fit, fitNfw, type CovarianceOptions, type Profile,
} from '@biglup/cluster-mass-inversion';

export async function halo(profile: Profile, redshift: number, scatter: CovarianceOptions) {
  const { rho_critical } = await distances(redshift);
  const { joint } = await fit(profile);
  return fitNfw(joint, profile.edges, {
    rhoCritical: rho_critical, sigmaCritical: profile.sigma,
    lss: scatter.lss, intrinsic: scatter.intrinsic,
  });
}
```

Both `lens` and `joint` always include `covariance`, the full K by K sample covariance of convergence across the 4,000 retained draws. The field is optional on `Fit` for compatibility. Halo functions require it and use each `density[i].center` as the measurement. The first bin is a disk, followed by consecutive annuli.

| Async function | Result |
| --- | --- |
| `nfwProfile(radius, mass, concentration, { rhoCritical })` | Local `density`, `enclosed_mass`, `radius_200c` and `scale_radius`. |
| `nfwKappa(edges, mass, concentration, geometry)` | A copied `Float64Array` of projected mean convergence for up to 8192 bins. |
| `composeCovariance(result, { lss, intrinsic })` | A new `number[][]` containing the statistical convergence block plus both independent scatter terms for up to 64 bins. |
| `fitNfw(result, edges, { ...geometry, lss, intrinsic })` | A conditional least-squares `NfwFit` for 3 to 64 bins. |
| `nfwPosterior(result, edges, { ...geometry, lss, intrinsic, gridSize: 256 })` | Joint log-uniform posterior weights and marginalized intervals at fixed covariance. |
| `lssCovariance(theta, ell, power, inner?)` | Cosmic noise covariance from angular edges in radians and supplied convergence spectra. |
| `intrinsicCovariance(kappa, fraction)` | Diagonal intrinsic scatter covariance for a representative profile and fractional standard deviation. |

Use physical radii and strictly increasing outer edges in Mpc/h. Mass is in 10^14 solar masses/h. The `NfwGeometry` fields are `rhoCritical` in 10^14 h² solar masses/Mpc³ and `sigmaCritical` in 10^14 h solar masses/Mpc².

For independent measurements, pass a `Convergence` object `{ kappa, covariance }` as `result`. Use a `number[]` or `Float64Array` of K measured means in [0, 5] and a square `number[][]` in the same radial order. If the statistical covariance includes nuisance parameters, supply `names` for all rows (up to 71). Begin with `kappa_0` through `kappa_(K-1)` in order and use distinct labels. Only `kappa_ext` may carry the same prefix after this block.

Each matrix must be finite, symmetric and positive semidefinite. Both `lss` (large-scale structure) and `intrinsic` (halo scatter) must have K rows and K columns. Supply explicit zero matrices only when a contribution can be neglected or is already included. Fitting requires a positive definite total.

The result gives `mass_200c` in [1, 100], `concentration_200c` in [0.1, 10], `radius_200c`, fitted `kappa` and total `covariance`. The squared norm of `whitened_residuals` is `chi2`. Diagnostics include nominal `dof` (K minus two), model `evaluations` and `active_bounds` for mass and concentration in that order. Values of -1, 0 and 1 mean lower bound, interior and upper bound respectively.

Check [grid resolution and edge probabilities](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/halo.md#checking-grid-resolution) before quoting posterior intervals. The [scatter examples](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/scatter.md) describe the required spectral normalization and the limits of diagonal intrinsic scatter.
