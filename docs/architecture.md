# Architecture and units

The [public umbrella](../lib/include/cmi/cmi.h) and [binding interface](../lib/include/cmi/simple/simple.h) expose the same numeric ABI. Each function has a self-contained header. Return codes, option bits and array limits use separate headers so that a consumer can include a single operation. The Python extension reads declarations from those headers. The WebAssembly bridge includes the same umbrella.

| Internal header | Responsibility |
| --- | --- |
| [dimensions.h](../lib/src/dimensions.h) and [layout.h](../lib/src/layout.h) | Workspace bounds and checked element offsets |
| [grid.h](../lib/src/grid.h) | Quadrature nodes, weights and borrowed radial edges used during preparation |
| [model.h](../lib/src/model.h) | Borrowed model view shared by prediction and sampling |
| [sampling.h](../lib/src/sampling.h) | Simulation state transitions and row retention |
| [validation.h](../lib/src/validation.h) and [numeric.h](../lib/src/numeric.h) | Profile validation and the native or WASM math interface |

The native C library owns quadrature, mass and potential responses, forward predictions, priors, likelihood and Metropolis sampling. It uses caller buffers, no heap allocation and no I/O. Python CFFI and the WebAssembly bridge use [the same API](../lib/include/cmi/simple/simple.h). The WebAssembly instance has its own scratch memory. Each fit gets a new instance. Python and TypeScript still summarize the returned draws in their own languages. This allows full rank diagnostics and optional chains in Python and lighter summaries in the browser.

## Profile

Use [weak.json](../testdata/weak.json) or [full.json](../testdata/full.json). Provide kind (synthetic or observed), source, physical edges in Mpc/h, velocity_radii strictly inside (2,20) Mpc/h, sigma (critical density in 10^14 h solar masses/Mpc²), fg (dimensionless shear efficiency ratio ≥ 1) and calibration limits for shear efficiency, magnification efficiency, unlensed count normalization and count slope. With fixed=true use their midpoints.

Aperture, shear, counts and amplitude are arrays of value and positive standard error. They represent cumulative projected mass in 10^14 solar masses/h, dimensionless reduced tangential shear, surface counts per square arcminute and projected velocity amplitude in km/s. The likelihood assumes independent errors. Include projection scatter exactly once. The input format does not support correlated measurement errors.

## Simple C interface

S aperture points precede W+1 weak bin edges, K = S+W+1. W must be positive. V is the number of velocities. D = S+2W+V. All arrays are contiguous doubles. Allocate a caller-owned buffer of CMI_MAX_INPUT doubles. Set its prefix to the following items in order.

1. K, S, V, sigma, fg.
2. K edges, then four low/high pairs.
3. D measurements in aperture, shear, count, velocity order, then D standard errors in the same order.
4. V velocity radii.

Pass this compact length and the actual capacity to cmi_prepare. On success it replaces the final radii with two row-major V × (K+101) matrices and reports the expanded length. Retain the original profile to label outputs. Supply the expanded length for all further calls. Failure invalidates the output. Validate caller-provided buffer lengths before crossing the ABI.

The parameter vector comprises K convergence values, exterior normalization, power-law slope, velocity depletion factor, then the four calibrations. A row contains these K+7 values, K projected masses, V spherical masses and D predicted measurements. With velocities off, ignore unused exterior coordinates, spherical masses and velocity predictions. Each cmi_sample call emits 1000 rows. Four streams use the seeds in the [manifest](../testdata/manifest.json), 7200 warmup sweeps and thinning 24. The ordinary flags are 0 or 1 with fixed calibration and 2 or 3 otherwise. Odd flags include velocity data. Other flags are diagnostic controls.

## Scientific assumptions

[Sections IV–V and Appendix A](https://arxiv.org/html/2505.04694v2#S4) motivate the method. The implementation truncates dynamics integrals at 20 Mpc/h, integrates a 101-point slope response with 40-point Gauss–Legendre quadrature and interpolates between slopes. Lens predictions follow the discrete annular estimator. Dynamics use continuous annular areas. The spherical mass and depth positivity checks at velocity radii are local choices affecting the effective prior. The statistical covariance of fitted parameters omits the extra noise terms in the paper's later NFW fit.
