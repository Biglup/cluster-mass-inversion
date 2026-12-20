# Cluster Mass Inversion

[繁體中文](README.zh-TW.md) · [C API](lib/include/cmi/simple/simple.h) · [Python](bindings/python/README.md) · [TypeScript / WebAssembly](bindings/typescript/README.md) · [Verification](docs/assurance.md)

Compare the radial mass profile of a galaxy cluster inferred from gravitational lensing with the profile inferred when projected escape velocities are included. A C11 library performs the forward model and Metropolis sampling. Python and TypeScript share the same numerical implementation.

**Research preview.** This is an independent implementation of selected methods in [Umetsu, Pizzardo, Diaferio and Geller (2025)](https://arxiv.org/abs/2505.04694). The authors' IllustrisTNG and Abell 2261 results remain unreplicated here. No endorsement is implied.

## Try a synthetic profile

Use a Python environment with a C11 compiler, Python headers and libm.

```sh
python3 -m pip install "./bindings/python[fits]"
python3 examples/compare.py
```

```python
from cmi import fit, load

profile = load("testdata/weak.json")
lens = fit(profile, velocities=False)
joint = fit(profile, keep_draws=True)
print(lens["sigma"] / joint["sigma"])
print(joint["rhat"], joint["bulk_ess"])
```

A ratio above one means that the estimated posterior standard deviation of a bin decreased. Check convergence and bias separately. The example compares both estimates with known synthetic truth.

## Build the native library

```sh
cmake -S . -B build/native -DTESTING_ENABLED=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/native
ctest --test-dir build/native --output-on-failure
cmake --install build/native --prefix "$PWD/build/install"
cmake -S examples -B build/example -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/example
build/example/cmi_example
```

Consumers use `find_package(cmi CONFIG REQUIRED)` and link `cmi::cmi`. The test fixture generator uses Python 3. See the [two-bin C example](examples/predict.c) and [units and buffer layouts](docs/architecture.md).

| Entry point | Purpose |
| --- | --- |
| `cmi_prepare` | Validate a calibrated profile and precompute spherical mass and potential responses in place |
| `cmi_predict` | Evaluate the observables for one parameter vector |
| `cmi_sample` | Produce 1,000 retained draws from one seeded chain |

## What the inputs mean

The core fits azimuthally averaged radial bins. It accepts calibrated aperture masses, reduced tangential shear, magnification counts and projected escape amplitudes with independent errors. It cannot infer a sky map from pixels. The current format requires a velocity channel even for the lensing-only comparison. Python reads JSON and the project-specific LENSPROF 1 FITS tables. The [WebAssembly binding](bindings/typescript/README.md) accepts typed profile objects.

## Engineering and validation

- [Shared synthetic profiles and tolerances](testdata/README.md) and [binding requirements](bindings/README.md)
- [CI workflow](.github/workflows/ci.yml) with GCC, Clang, sanitizers, Valgrind, libFuzzer, Cppcheck, CBMC and packaged binding checks
- [MISRA C:2012 analysis scope](MISRA.md) and [bounded proof contracts](docs/assurance.md)

The [Apache-2.0 license](LICENSE) applies by default. The C files marked BSD-3-Clause retain [their license](LICENSES/BSD-3-Clause.txt). See [NOTICE](NOTICE).
