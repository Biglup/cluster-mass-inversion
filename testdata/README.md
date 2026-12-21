# Numerical reference cases

These are synthetic cases, with no private or observational inputs. The JSON and FITS profiles come from the previously tested local preview. weak uses a smooth NFW halo at z=0.21, mass 3.57 × 10^14 solar masses/h, concentration 3.48 and seed 94001. It has 11 convergence bins, 10 velocities, zero aperture measurements and fixed calibration. The bare vector in `truth.json` applies only to weak. [weak-truth.json](weak-truth.json) carries that same vector with its source, kind, physical edges and critical surface density for the [comparison script](../docs/reference-data.md#radial-comparison-with-supplied-data). full uses seed 2261, 15 convergence bins, 4 aperture measurements, 8 velocities and floating calibration.

The [manifest](manifest.json) records one fixed forward vector for weak from the earlier SciPy response implementation and native prediction. All three interfaces compare the entire predicted row at 1e-9 absolute plus 1e-9 relative tolerance. Computed convergence-profile errors use [Eq. 40](https://arxiv.org/html/2505.04694v2#S5.SS6). The Python and TypeScript tests allow 0.015 absolute Monte Carlo variation. The gold values are local regression targets. They are unrelated to the paper's X, Y and Z results.

Reference regeneration uses the historical preview in the parent workspace. It is intentionally excluded from standalone CI.
