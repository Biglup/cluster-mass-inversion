# Cluster Mass Inversion for Python

Fit calibrated radial lensing profiles with or without projected escape velocities. The `cmi` module calls the native C11 core through CFFI. It returns NumPy arrays, including optional chain draws, and computes convergence diagnostics with SciPy.

[Source](https://github.com/Biglup/cluster-mass-inversion) · [Tested archives](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml) · [PyPI](https://pypi.org/project/cluster-mass-inversion/)

## Install from PyPI

If version 0.1.0 is available on PyPI, install it in a virtual environment. Omit `[fits]` if you do not need Astropy.

```sh
python3 -m pip install "cluster-mass-inversion[fits]==0.1.0"
```

## Install from checked archives

Extract [checked-packages](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/releases.md#verify-the-archives), verify its checksums and select a wheel from the local directory. Use a virtual environment with CFFI, NumPy and SciPy installed. Add Astropy for FITS.

```sh
python3 -m pip install --no-index --find-links=python --only-binary=:all: cluster-mass-inversion==0.1.0
```

Wheels cover CPython 3.11, 3.12 and 3.13 on Linux x86_64 and macOS arm64. To compile the source archive, use `python3 -m pip install python/*.tar.gz`.

## Build from a checkout

From the repository root, in a virtual environment with Python development headers and a C11 compiler, run the following commands. The optional FITS reader needs Astropy.

```sh
python3 -m pip install "./bindings/python[fits]"
python3 bindings/python/examples/predict.py
```

## Compare two fits

```python
from cmi import load, fit

profile = load("testdata/weak.json")
lens = fit(profile, velocities=False)
joint = fit(profile, keep_draws=True)
print(joint["kappa"])
print(lens["sigma"] / joint["sigma"])
print(joint["rhat"], joint["bulk_ess"])
print(joint["draws"].shape)
```

Each ratio compares posterior standard deviations in the same bin. Inspect rank-normalized split R-hat, effective sample sizes and sensitivity to calibration before interpreting any fitted mass. A narrower interval can still miss the true value.

With `keep_draws=True`, the shape is (4, 1000, P) for P active columns in `names` order. The covariance and parameter quantiles follow that order. The draws exclude fixed coordinates, derived masses and observable predictions. For projected mass intervals, restore the full K+7 vector per draw, including any fixed calibration midpoints and fixed depletion of seven, then call `predict` with the original switches and summarize the K projected mass columns. For a lensing-only draw supply valid placeholders for the three inactive dynamical coordinates. See the [row layout and storage limits](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#simple-c-interface). Use the dedicated mass summaries below for spherical intervals.

| Function | Use |
| --- | --- |
| `load(path)` | Read a JSON profile or a LENSPROF 1 FITS table. |
| `prepare(profile)` | Validate dimensions and precompute the response matrices. |
| `predict(profile, parameters, *, velocities=True, exact_annuli=False)` | Evaluate one point. See the runnable [two-bin example](examples/predict.py). |
| `spherical_mass(profile, parameters, radii)` | Evaluate signed enclosed and adjacent shell masses for one prediction vector. |
| `fit(profile, *, velocities=True, keep_draws=False, exact_annuli=False, physical_only=False, fixed_depletion=False, mass_radii=None)` | Estimate parameters, covariance, projected masses and optional dynamical masses. |
| `score(result, truth)` | Evaluate relative absolute profile error and fractional uncertainty against a known truth vector. |
| `velocity_error(amplitude, error, *, includes_projection)` | Return one final standard error in km/s. |

Only calibrated radial profiles with independent measurement errors are supported. Supply the velocity channel for both runs. The included examples are synthetic. See the [method paper](https://arxiv.org/abs/2505.04694).

Supply finite real numbers in the profile units. Convert quantities explicitly before passing them to the binding. Masked values, unit-bearing inputs and boolean measurements are rejected even inside pairs. Use booleans for all switches. Grids and parameter vectors must be one-dimensional. For K bins, supply K convergence values followed by exterior normalization, slope, depletion and the four calibrations.

## Check signed spherical masses

Use `fit(profile, mass_radii=[2.5, 3., 4.])` to add `mass_bands` to a fit with velocities enabled. Supply 1 to 1024 increasing radii in (1e-8, 20) Mpc/h. Bands use the actual exterior slope of each draw. The joint result always includes `velocity_diagnostics` from the stored masses at the velocity sites. Both summaries give the 16th, 50th and 84th percentiles by radius and the fractions of draws with negative masses or declining enclosed mass. Inspect `any_drop_fraction` for the whole grid and `drop_fraction` for individual shells.

The [spherical diagnostics](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#spherical-diagnostics) flag masses and differences below -1e-9 in units of 10^14 solar masses/h. They leave the likelihood and signed values unchanged.

## Compare fits on the same dynamical support

The lensing fit skips dynamical checks. The joint fit requires positive enclosed mass and potential depth at the velocity radii and includes velocity residuals. To isolate the contribution of those residuals, compare the joint fit with `fit(profile, physical_only=True)`. This control samples the same parameters and retains the same positivity checks while omitting the velocity residuals. For the fixed-calibration weak profile it uses flags 17. Positivity at the measured radii does not guarantee increasing enclosed mass.

Pass `fixed_depletion=True` to hold depletion at seven in either dynamical fit. The fixed value is excluded from parameter names, draws, covariance and diagnostics. Both options require `velocities=True`. Prediction always uses the supplied parameter vector.

A constant half-chain in any sampled parameter raises `ArithmeticError`. When the median absolute deviation is zero, the reported location is the median. For `score`, supply independent nonnegative truth in the same disk and annulus order as `kappa`, with a positive sum. The two ratios divide the summed absolute error and summed nonnegative marginal standard deviations by that sum.

## Choose annuli and prepare velocity errors

The default lensing estimator uses discrete ring weights and averages the edge integrals. Pass `exact_annuli=True` to both `predict` and `fit` for continuous ring areas and the integral inside each area-weighted center. Both modes use the same continuous dynamical response for a given parameter vector. Changing the lensing likelihood can change a joint fit.

```python
from cmi import fit, load, predict, velocity_error

profile = load("testdata/weak.json")
parameters = load("testdata/manifest.json")["forward"]["parameters"]
row = predict(profile, parameters, exact_annuli=True)
joint = fit(profile, exact_annuli=True)
assert velocity_error(600, 50, includes_projection=False) == 130
assert velocity_error(600, 130, includes_projection=True) == 130
```

The two error calculations describe the same illustrative measurement in km/s. For a raw positive standard error, `False` adds 20% of the measured nonnegative amplitude in quadrature. For a final error that includes projection scatter, `True` returns the error unchanged. Check the data source before choosing. Store the final error in each amplitude pair. The solver never adjusts it automatically.

## Calibration and halo models

Use [distances and source weights](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/cosmology.md) from `cmi.cosmology.distances` and `cmi.cosmology.calibrate` for a flat matter and cosmological constant model. Supply separate source populations for shear and counts. The calibration intervals still require uncertainty estimates.

### Evaluate a spherical NFW halo

`nfw_profile` returns the local three-dimensional density and enclosed mass at one physical radius, plus the overdensity and scale radii. `nfw_kappa` projects the same untruncated halo into a central disk and successive rings. Supply strictly increasing outer radii. The example uses the weak synthetic lens redshift of 0.21.

```python
from cmi.cosmology import distances
from cmi.halo import nfw_profile, nfw_kappa

rho_critical = distances(0.21)["rho_critical"]
sphere = nfw_profile(0.5, 16., 3.5, rho_critical=rho_critical)
print(sphere["density"], sphere["enclosed_mass"], sphere["radius_200c"], sphere["scale_radius"])
model = nfw_kappa([0.1, 0.2, 0.5], 16., 3.5, rho_critical=rho_critical, sigma_critical=35.)
```

Convert quantities to plain numbers before calling the functions. Output values use the same units.

| Input | Unit | Range |
| --- | --- | --- |
| Radius or outer edge | Physical Mpc/h | [1e-12, 20) |
| `mass_200c` | 10¹⁴ solar masses/h | [1, 100] |
| `concentration_200c` | Dimensionless | [0.1, 10] |
| `rho_critical` | 10¹⁴ h² solar masses/Mpc³ | [0.001, 10] |
| `sigma_critical` | 10¹⁴ h solar masses/Mpc² | [0.001, 1e8] |

### Fit reconstructed convergence

For a [spherical NFW fit](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/halo.md), use the original profile normalization and critical volume density at the lens. The example continues with the synthetic `joint` result above and illustrative diagonal covariances. Replace both matrices with estimates of large-scale structure and intrinsic scatter for your data.

```python
import numpy as np
from cmi.halo import compose_covariance, fit_nfw

bins = len(profile["edges"])
lss = np.eye(bins) * 0.002**2
intrinsic = np.eye(bins) * 0.003**2
covariance = compose_covariance(joint, lss=lss, intrinsic=intrinsic)
halo = fit_nfw(joint, profile["edges"], rho_critical=rho_critical,
               sigma_critical=profile["sigma"], lss=lss, intrinsic=intrinsic)
print(halo["mass_200c"], halo["concentration_200c"], halo["chi2"], halo["dof"])
```

`compose_covariance` accepts 1 to 64 bins and up to 71 named parameters. Each added matrix must be square in convergence squared, with one row per bin in the original disk and ring order. All covariance components must be symmetric and positive semidefinite. The fit requires 3 to 64 bins, reconstructed convergence in [0, 5] and a numerically positive definite sum. Projection alone accepts grids longer than 64 bins.

The fit holds the covariance fixed and returns a conditional estimate. The squared norm of `whitened_residuals` gives `chi2`. Check `active_bounds` for mass and concentration in that order. Values of -1 and 1 identify lower and upper limits, while 0 indicates an interior estimate.

To obtain marginalized intervals, call `cmi.halo.nfw_posterior` with the same arguments and optional `grid_size` (default 256). It integrates a joint log-uniform prior for mass and concentration at fixed covariance. Check grid resolution and boundary probabilities before quoting the 16th, 50th and 84th percentiles. The [scatter functions](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/scatter.md) can build the two matrices from angular spectra and an explicit intrinsic scatter model.

## Verify a build

From the repository root run `python3 bindings/python/tests/conformance.py` after installing with FITS support. Run `python3 bindings/python/tests/annuli.py` to compare lensing and dynamical predictions with independent NumPy and SciPy calculations. To build both distribution archives and run isolated installation tests, use `bash scripts/bindings.sh` with the repository toolchain.
