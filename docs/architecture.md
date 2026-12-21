# Architecture and units

The [public umbrella](../lib/include/cmi/cmi.h) includes the [inversion interface](../lib/include/cmi/simple/simple.h), [cosmology](../lib/include/cmi/cosmology.h) and [halo operations](../lib/include/cmi/halo.h). Each function has a self-contained header. Return codes, option bits and array limits use separate headers so that a consumer can include a single operation. The Python extension reads declarations from those headers. The WebAssembly bridge includes the same umbrella.

| Internal header | Responsibility |
| --- | --- |
| [dimensions.h](../lib/src/dimensions.h) and [layout.h](../lib/src/layout.h) | Workspace bounds and checked element offsets |
| [cholesky.h](../lib/src/cholesky.h) | Lower triangular factor of a positive definite convergence covariance |
| [grid.h](../lib/src/grid.h) | Quadrature nodes, weights and borrowed radial edges used during preparation |
| [model.h](../lib/src/model.h) | Borrowed model view shared by prediction and sampling |
| [sampling.h](../lib/src/sampling.h) | Simulation state transitions and row retention |
| [validation.h](../lib/src/validation.h) and [numeric.h](../lib/src/numeric.h) | Profile validation and the native or WASM math interface |

The native C library owns quadrature, mass and potential responses, forward predictions, priors, likelihood and Metropolis sampling. It also computes spherical NFW profiles and covariance terms, fits mass and concentration and integrates their joint posterior on a grid. It uses caller buffers, no heap allocation and no I/O. Python CFFI and the WebAssembly bridge use the same public C API. The WebAssembly instance has its own scratch memory. Each fit gets a new instance. Python and TypeScript still summarize the returned draws in their own languages. This allows full rank diagnostics and optional chains in Python and lighter summaries in the browser.

## Equation coverage

Equation numbers follow [Umetsu, Pizzardo, Diaferio and Geller (2025), arXiv 2505.04694v2](https://arxiv.org/html/2505.04694v2). This is an independent radial implementation. The article describes additional observational and simulation work.

| Equations | Calculation here | Inputs or limits |
| --- | --- | --- |
| 1, 5 to 7, 37 | [Distances, critical densities and source moments](cosmology.md) | Flat matter plus Λ, weighted source bins and a finite reference plane |
| 2 to 4, 8 to 12, A1 to A5 | [Ring means and contrast](annuli.md), reduced shear and magnification counts | Effective source weights, subcritical predictions, supplied count normalization and slope |
| 13 to 15 | Cumulative cylindrical masses for circular apertures via A2 | Supply the aperture measurements. Image reconstruction and critical curves are upstream |
| 16 to 18, A8 | Amplitude from the square root of potential depth divided by depletion | Supply measured amplitudes. The model uses one depletion factor throughout the velocity range and does not infer anisotropy |
| 19 to 23, 26 to 27, A6 to A7 | Disk, annuli, exterior power law, depletion and calibration | K = N+1, hence K+7 = N+8 coordinates. Use the order below. The A7 boundary uses continuous areas |
| 24 to 25 | [Potential and Abel mass responses](../lib/src/prepare.c), signed mass on independent radii | Truncation at 20 Mpc/h. The potential is internal to the amplitude model |
| 28 to 35 | [Metropolis sampling](../lib/src/sample.c) with log likelihood equal to minus half the sum of squared residuals in units of each error | Independent Gaussian errors, bounded priors, optional fixed coordinates and support checks |
| 36, 40 | Posterior sample covariance and [fractional error and uncertainty](assurance.md#posterior-summaries) | Biweight centers for estimates. Scoring needs matching independent truth |
| 38 to 39 | [Simulation geometry checks](reference-data.md) | No particle projection, galaxy selection, simulated noise or caustic extraction |
| 41 and Section VI.2 | [Scatter and covariance](scatter.md), [NFW point estimates and marginal intervals](halo.md) | Supply spectra and a scatter prescription or both extra matrices. The covariance stays fixed during halo inference |

The additional covariance prescriptions draw on [Umetsu et al. (2016), equations 21 to 23](https://arxiv.org/pdf/1507.04385v4#page=8). The [published apertures](reference-data.md#a2261-aperture-check) also come from that work. Neither comparison establishes agreement with the authors' software.

## Profile

Use [weak.json](../testdata/weak.json) or [full.json](../testdata/full.json). Provide kind (synthetic or observed), source, strictly increasing physical edges in (0,20) Mpc/h, strictly increasing velocity_radii in (2,20) Mpc/h, sigma (critical surface density in 10^14 h solar masses/Mpc²), fg (dimensionless shear efficiency ratio ≥ 1) and calibration limits for shear efficiency, magnification efficiency, unlensed count normalization and count slope. Both bindings sample the four calibrations by default during fitting. With `fixed=true`, fits hold them at their interval midpoints. Prediction always uses the four values supplied in the parameter vector, even with `fixed=true`. Each value must lie within its interval.

Aperture, shear, counts and amplitude are arrays of value and positive standard error. They represent cumulative projected mass in 10^14 solar masses/h, dimensionless reduced tangential shear, surface counts per square arcminute and projected velocity amplitude in km/s. The likelihood assumes independent errors. Include projection scatter exactly once. The input format does not support correlated measurement errors.

The [distance and source calibration functions](cosmology.md) compute critical densities and efficiency moments from redshifts and population weights. The caller supplies the source selection, uncertainties in calibration, aperture reconstructions, count slope and velocity envelope. No image extraction, simulation observer or velocity anisotropy estimator is supplied.

### Velocity uncertainty

[Section IV.4](https://arxiv.org/html/2505.04694v2#S4.SS4) includes 20% projection scatter in quadrature. To prepare individual pairs, the bindings take the measured amplitude A as the scale of that term. For a raw error s, the final error is $\sqrt{s^2+(0.20 A)^2}$. A = 600 and s = 50 give 130 km/s. Both inputs must be finite in km/s, with A nonnegative and s positive.

| Data source | Python | TypeScript |
| --- | --- | --- |
| Raw measurement errors | `velocity_error(600, 50, includes_projection=False)` | `velocityError(600, 50, false)` |
| Projection already included | `velocity_error(600, 130, includes_projection=True)` | `velocityError(600, 130, true)` |

There is no scatter flag in a stored profile. Check the provenance of the uncertainties before converting them. Fit and prediction always accept the final errors as supplied. Leave the synthetic regression profiles unchanged.

## Simple C interface

S aperture points precede W+1 weak bin edges, K = S+W+1. Require S ≥ 0, W ≥ 1, 2 ≤ K ≤ 64 and 1 ≤ V ≤ 32 velocity sites. These limits also apply to lensing-only input. D = S+2W+V. All arrays are contiguous doubles. Allocate a caller-owned buffer of CMI_MAX_INPUT doubles. Set its prefix to the following items in order.

1. K, S, V, sigma, fg.
2. K edges, then four low/high pairs.
3. D measurements in aperture, shear, count, velocity order, then D standard errors in the same order.
4. V velocity radii.

Pass this compact length and the actual capacity to cmi_prepare. On success it replaces the final radii with two row-major V × (K+101) matrices (potential depth first, spherical mass second) and reports the expanded length. The first column of each spherical mass row stores the negated velocity radius in place of the central disk coefficient. Reading the profile restores that coefficient from the radius and the first bin edge. Retain the original profile to label outputs. The total of 13 + K + 2D + 2V(K+101) doubles must fit in `CMI_MAX_INPUT` (8192). **Regenerate prepared buffers from the compact profile when upgrading.** The radius encoding changes the old layout while retaining the same length and capacity. Supply the expanded length for all further calls. Failure invalidates the output. Validate caller-provided buffer lengths before crossing the ABI.

Use the following zero-based layout for a prediction or a retained sample. P = K+7 and T = P+K+V. A single row occupies T+D doubles.

| Start | Count | Values |
| --- | ---: | --- |
| 0 | K | Disk convergence, then successive annular convergences |
| K | 3 | Exterior convergence `kappa_ext`, slope `q`, depletion |
| K+3 | 4 | `Wg`, `Wmu`, `n0`, `alpha` in the order of the calibration bounds |
| P | K | Projected masses inside the edges |
| P+K | V | Enclosed spherical masses at velocity sites |
| T | S | Aperture masses at the first S edges |
| T+S | W | Reduced shear |
| T+S+W | W | Counts |
| T+S+2W | V | Projected escape amplitudes |

The first P columns are the parameter vector. Allocate up to `CMI_MAX_PARAMETERS` doubles for it. With velocities off, ignore the three inactive dynamical coordinates and the zero-filled spherical mass and amplitude columns. All input coordinates must still satisfy their priors. Each `cmi_sample` call emits 1000 rows. The bindings use four streams with the seeds in the [manifest](../testdata/manifest.json), 7200 warmup sweeps and thinning 24.

### Spherical diagnostics

Call `cmi_spherical_mass` with the prepared profile, a K+7 parameter vector and an independent grid of N strictly increasing physical radii in (1e-8, 20) Mpc/h. The lower bound limits the range of scales in the Abel quadrature. N may range from 1 to `CMI_MAX_RADII` (1024). Provide 2N - 1 writable doubles. The first N values give signed enclosed masses in 10^14 solar masses/h. Each remaining value is the outer mass minus the inner mass of one pair of consecutive radii, in the same units.

The calculation uses the continuous cylinder and the supplied exterior slope in equation 25. It checks the parameter priors independently of the lensing and velocity predictions. A negative difference indicates a negative shell mass estimate. A grid can miss a drop between radii, particularly near bin edges. Changing this grid leaves the likelihood and posterior support unchanged.

| Operation | Python | TypeScript |
| --- | --- | --- |
| Evaluate one vector | `spherical_mass(profile, parameters, radii)` | `sphericalMass(profile, parameters, radii)` |
| Request independent mass bands | `fit(profile, mass_radii=radii)` | `fit(profile, undefined, { massRadii: radii })` |

Both point evaluations return `radii`, `mass`, `shell_mass`, `negative_mass` and `drop`. The two flags mark an enclosed mass or shell mass strictly below -1e-9 in the reported units. This absolute tolerance keeps roundoff out of the counts. All signed values, including smaller decreases, remain available.

With dynamics enabled, `velocity_diagnostics` summarizes the stored masses at the velocity radii. These reflect the sampler's slope interpolation and support checks. The optional `mass_bands` uses equation 25 at each retained draw's actual slope, even when its grid coincides with the velocity radii. The two sets of masses can therefore differ slightly. Lensing alone leaves the exterior parameters inactive, so both summaries are absent (Python `None`, TypeScript `null`). Python rejects a request for independent bands with velocities disabled.

Each summary gives `radii` and one row of `quantiles` per radius (16th, 50th and 84th percentiles). The `negative_fraction` vector counts flagged masses by radius and `drop_fraction` counts flagged differences by shell. For a single radius the shell vector is empty. The scalars `any_negative_fraction` and `any_drop_fraction` count each affected draw once, even if several sites are flagged. All fractions use all retained draws, including repeated states. They describe a sampled profile on a particular grid. A decline in marginal centers is a different statistic.

### Model options

Combine the [option bits](../lib/include/cmi/simple/flags.h) with bitwise OR as needed. With no flags set, the model uses lensing only and the discrete estimator. Without `CMI_FREE_CALIBRATION`, `cmi_sample` holds the calibrations at their interval midpoints. The flag has no effect on `cmi_predict`. Python enables velocities by default and TypeScript fits both likelihoods.

| Operation | Python | TypeScript |
| --- | --- | --- |
| Require dynamical support without fitting velocity residuals | `fit(profile, physical_only=True)` | `fit(profile, undefined, { physicalOnly: true }).then(r => r.joint)` |
| Hold depletion at seven | `fit(profile, fixed_depletion=True)` | `fit(profile, undefined, { fixedDepletion: true })` |
| Predict with continuous ring areas | `predict(profile, parameters, exact_annuli=True)` | `predict(profile, parameters, true, { exactAnnuli: true })` |
| Fit with continuous ring areas | `fit(profile, exact_annuli=True)` | `fit(profile, undefined, { exactAnnuli: true })` |

Use `CMI_VELOCITIES | CMI_PHYSICAL_ONLY` as a control for `CMI_VELOCITIES`. Both require positive mass and depth at all velocity sites and sample the exterior parameters. Only the latter includes the amplitude residuals. Depletion has no likelihood constraint in the control. Add `CMI_FIXED_DEPLETION` to either dynamical fit to hold it at seven. Keep all other options identical in a comparison. These two sampling modifiers alone do not enable dynamics in C. Neither changes a supplied prediction vector. Python rejects either modifier with `velocities=False`. In TypeScript the modifiers apply to the `joint` branch only.

### Experimental ordering priors

Pass `ordering='outer'` or `ordering='global'` to Python's `fit`, or pass `{ ordering: 'outer' }` or `{ ordering: 'global' }` as the third argument in TypeScript. The default is `'none'`. In C, combine exactly one of `CMI_ORDER_OUTER` and `CMI_ORDER_GLOBAL` with `CMI_VELOCITIES` to opt in at sampling time. Prediction accepts neither flag. TypeScript leaves the lensing-only fit unchanged.

The sampler rejects upward jumps in projected convergence at physical bin edges strictly above 2 Mpc/h (outer) or at all edges (global), including the join to the exterior amplitude. Equal values are allowed. This support restriction is independent of the requested output radii. It changes the prior and can narrow marginal intervals or bias profiles with substructure. Check recovery and coverage on independent mocks before scientific use. These are experimental sensitivity tests, with no claim that the authors of CLUMI+ used these priors.

[Annular integration](annuli.md) changes both the lensing mass at the edges and the mean convergence within each ring. The default follows the discrete Appendix A estimator. The alternative integrates a piecewise constant density. Dynamics use the continuous cylinder in either mode. The default lensing boundary can therefore differ from the dynamical one. A change of lensing likelihood can change the fitted dynamical parameters even when the response matrices stay fixed.

## Scientific assumptions

[Sections IV and V and Appendix A](https://arxiv.org/html/2505.04694v2#S4) motivate the method. The implementation truncates the Abel and potential integrals at 20 Mpc/h, uses 40-point Gauss-Legendre quadrature and interpolates between 101 slope nodes spaced by 0.02. When a bound on the interpolation error allows a change of sign, the response is recomputed at the actual slope before checking support. Convergences at indices 0 through S have uniform bounds [0,5], the remaining weak bins and exterior normalization [0,1], and depletion [2,15]. Use the open slope interval (0,2) from the discussion of A7 even though Eq. 35 prints closed endpoints. Subcritical lensing checks and positive spherical mass and potential depth at velocity radii further restrict dynamical fits. These conditions allow negative mass in a shell between sites. If the initial profile falls outside support, the sampler makes up to twelve attempts with zero exterior density and successively halved interior densities. This leaves the random sequence and successful starts unchanged. These choices and the numerical sampling schedule can affect comparisons with published estimates.

## Spherical halo analysis

The optional [spherical NFW fit](halo.md) uses the reconstructed convergence and its statistical sample covariance. Python stores the full covariance of active parameters. TypeScript stores the convergence block, computed from the same retained rows as the per-bin estimates. Both bindings pass the statistical matrix, its dimension and two additional K by K matrices to `cmi_compose_covariance`. For large-scale structure and intrinsic scatter supply these matrices directly or [compute them from external inputs](scatter.md). They are separate from the measurement errors in the inversion.

The [projection](../lib/src/nfw.c) averages the untruncated halo over the disk and annuli. The [covariance calculation](../lib/src/covariance.c) validates all components and the [bounded solver](../lib/src/fit.c) uses a single Cholesky factor of their sum. This gives a conditional least-squares point estimate. The separate [posterior integral](halo.md#marginalized-halo-intervals) uses the same fixed total covariance to marginalize over log mass and log concentration. Both depend on the adopted covariance and critical densities.

The [A2261 comparison](reference-data.md) uses four published apertures. Full comparisons still require the original calibrated observables, errors, source information and covariance terms for A2261 and the projected TNG300-1 data and truth vectors. A fixed author-supplied parameter vector with masses, potential, amplitudes and likelihoods would help settle the outer boundary convention.
