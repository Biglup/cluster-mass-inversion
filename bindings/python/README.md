# Cluster Mass Inversion for Python

Fit calibrated radial lensing profiles with or without projected escape velocities. The `cmi` module calls the native C11 core through CFFI. It returns NumPy arrays, including optional chain draws, and computes convergence diagnostics with SciPy.

[Source](https://github.com/Biglup/cluster-mass-inversion) · [Tested archives](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml) · [PyPI destination after publication](https://pypi.org/project/cluster-mass-inversion/)

## Install the preview

From the repository root, in a virtual environment with Python development headers and a C11 compiler, run the following commands. The optional FITS reader needs Astropy.

```sh
python3 -m pip install "./bindings/python[fits]"
python3 bindings/python/examples/predict.py
```

Alternatively, unzip the checked-packages artifact and run `python3 -m pip install python/*.tar.gz`. Install Astropy separately for FITS input. The source archive includes the native code. The wheel in the artifact targets the CPython and Linux platform shown in its filename.

## Compare two fits

```python
from cmi import load, fit

profile = load("testdata/weak.json")
lens = fit(profile, velocities=False)
joint = fit(profile, keep_draws=True)
print(joint["kappa"])
print(lens["sigma"] / joint["sigma"])
print(joint["rhat"], joint["bulk_ess"])
print(joint["draws"].shape)  # (4, 1000, 14) for this synthetic case
```

Each ratio compares posterior standard deviations in the same bin. Inspect rank-normalized split R-hat, effective sample sizes and sensitivity to calibration before interpreting any fitted mass. A narrower interval can still miss the true value.

| Function | Use |
| --- | --- |
| `load(path)` | Read a JSON profile or a LENSPROF 1 FITS table. |
| `prepare(profile)` | Validate dimensions and precompute the response matrices. |
| `predict(profile, parameters)` | Evaluate one point. See the runnable [two-bin example](examples/predict.py). |
| `fit(profile, velocities=True, keep_draws=False)` | Estimate parameters, covariance, projected masses and optional dynamical masses. |
| `score(result, truth)` | Evaluate relative absolute profile error and fractional uncertainty against a known truth vector. |

Only calibrated radial profiles with independent measurement errors are supported. Supply the velocity channel for both runs. The included examples are synthetic. See the [method paper](https://arxiv.org/abs/2505.04694).

## Verify a build

From the repository root run `python3 bindings/python/tests/conformance.py` after installing with FITS support. To build both distribution archives and run isolated installation tests, use `bash scripts/bindings.sh` with the repository toolchain.
