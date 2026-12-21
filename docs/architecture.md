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

The native C library owns quadrature, mass and potential responses, forward predictions, priors, likelihood and Metropolis sampling. It also computes spherical NFW profiles, combines convergence covariances and fits mass and concentration. It uses caller buffers, no heap allocation and no I/O. Python CFFI and the WebAssembly bridge use the same public C API. The WebAssembly instance has its own scratch memory. Each fit gets a new instance. Python and TypeScript still summarize the returned draws in their own languages. This allows full rank diagnostics and optional chains in Python and lighter summaries in the browser.

## Profile

Use [weak.json](../testdata/weak.json) or [full.json](../testdata/full.json). Provide kind (synthetic or observed), source, physical edges in Mpc/h, velocity_radii strictly inside (2,20) Mpc/h, sigma (critical surface density in 10^14 h solar masses/Mpc²), fg (dimensionless shear efficiency ratio ≥ 1) and calibration limits for shear efficiency, magnification efficiency, unlensed count normalization and count slope. Both bindings sample the four calibrations by default during fitting. With `fixed=true`, fits hold them at their interval midpoints. Prediction always uses the four values supplied in the parameter vector, even with `fixed=true`. Each value must lie within its interval.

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

S aperture points precede W+1 weak bin edges, K = S+W+1. W must be positive. V is the number of velocities. D = S+2W+V. All arrays are contiguous doubles. Allocate a caller-owned buffer of CMI_MAX_INPUT doubles. Set its prefix to the following items in order.

1. K, S, V, sigma, fg.
2. K edges, then four low/high pairs.
3. D measurements in aperture, shear, count, velocity order, then D standard errors in the same order.
4. V velocity radii.

Pass this compact length and the actual capacity to cmi_prepare. On success it replaces the final radii with two row-major V × (K+101) matrices and reports the expanded length. The first column of each spherical mass row stores the negated velocity radius in place of the central disk coefficient. Reading the profile restores that coefficient from the radius and the first bin edge. Retain the original profile to label outputs. The total of 13 + K + 2D + 2V(K+101) doubles must fit in `CMI_MAX_INPUT` (8192). Regenerate prepared buffers from the compact profile when upgrading. Supply the expanded length for all further calls. Failure invalidates the output. Validate caller-provided buffer lengths before crossing the ABI.

The parameter vector comprises K convergence values, exterior normalization, power-law slope, velocity depletion factor, then the four calibrations. Allocate up to `CMI_MAX_PARAMETERS` doubles for this vector. A row contains these K+7 values, K projected masses, V spherical masses and D predicted measurements. With velocities off, ignore unused exterior coordinates, spherical masses and velocity predictions. Each cmi_sample call emits 1000 rows. Four streams use the seeds in the [manifest](../testdata/manifest.json), 7200 warmup sweeps and thinning 24.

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

Combine `CMI_VELOCITIES`, `CMI_FREE_CALIBRATION` and `CMI_EXACT_ANNULI` with bitwise OR as needed. With no flags set, the model uses lensing only and the discrete estimator. Without `CMI_FREE_CALIBRATION`, `cmi_sample` holds the calibrations at their interval midpoints. The flag has no effect on `cmi_predict`. Python enables velocities by default and TypeScript fits both likelihoods.

| Operation | Python | TypeScript |
| --- | --- | --- |
| Predict with continuous ring areas | `predict(profile, parameters, exact_annuli=True)` | `predict(profile, parameters, true, { exactAnnuli: true })` |
| Fit with continuous ring areas | `fit(profile, exact_annuli=True)` | `fit(profile, undefined, { exactAnnuli: true })` |

[Annular integration](annuli.md) changes both the lensing mass at the edges and the mean convergence within each ring. The default follows the discrete Appendix A estimator. The alternative integrates a piecewise constant density. Dynamics use the continuous cylinder in either mode. The default lensing boundary can therefore differ from the dynamical one. A change of lensing likelihood can change the fitted dynamical parameters even when the response matrices stay fixed.

## Scientific assumptions

[Sections IV and V and Appendix A](https://arxiv.org/html/2505.04694v2#S4) motivate the method. The implementation truncates the Abel and potential integrals at 20 Mpc/h, uses 40-point Gauss-Legendre quadrature and interpolates between 101 slope nodes spaced by 0.02. When a bound on the interpolation error allows a change of sign, the response is recomputed at the actual slope before checking support. The open slope interval, subcritical lensing checks and positive spherical mass and potential depth at velocity radii restrict posterior support. If the initial profile falls outside support, the sampler makes up to twelve attempts with zero exterior density and successively halved interior densities. This leaves the random sequence and successful starts unchanged. These choices and the numerical sampling schedule can affect comparisons with published estimates.

## Spherical halo analysis

The optional [spherical NFW fit](halo.md) uses the reconstructed convergence and its statistical sample covariance. Python stores the full covariance of active parameters. TypeScript stores the convergence block, computed from the same retained rows as the per-bin estimates. Both bindings pass the statistical matrix, its dimension and two additional K by K matrices to `cmi_compose_covariance`. Large-scale structure and intrinsic scatter require external estimates and are separate from the measurement errors in the inversion.

The [projection](../lib/src/nfw.c) averages the untruncated halo over the disk and annuli. The [covariance calculation](../lib/src/covariance.c) validates all components and the [bounded solver](../lib/src/fit.c) uses a single Cholesky factor of their sum. This conditional fit cannot recover the authors' marginalized posterior.

The [A2261 comparison](reference-data.md) uses four published apertures. Full comparisons still require the original calibrated observables, errors, source information and covariance terms for A2261 and the projected TNG300-1 data and truth vectors. A fixed author-supplied parameter vector with masses, potential, amplitudes and likelihoods would help settle the outer boundary convention.
