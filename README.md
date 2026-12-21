<p align="center"><b>Cluster Mass Inversion</b></p>
<p align="center">A C11 library for inferring radial galaxy cluster mass profiles from lensing and escape velocities.</p>
<p align="center"><b>English</b> · <a href="README.zh-TW.md">繁體中文</a></p>

<p align="center">
<a href="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/ci.yml"><img alt="Native tests and bounded verification" src="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/ci.yml/badge.svg"></a>
<a href="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/static-code-analysis.yml"><img alt="Static code analysis" src="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/static-code-analysis.yml/badge.svg"></a>
<a href="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml"><img alt="Binding packages" src="https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml/badge.svg"></a>
<a href="MISRA.md"><img alt="MISRA C 2012 scope" src="https://img.shields.io/badge/MISRA_C%3A2012-scan-007571"></a>
<a href="LICENSE"><img alt="Apache License 2.0" src="https://img.shields.io/badge/license-Apache_2.0-365872"></a>
</p>

[Quick start](#quick-start) · [Bindings](#language-bindings) · [C API](#c-interface) · [Verification](#engineering-and-verification) · [Method](docs/architecture.md)

## What can you measure?

How much does a measurement of galaxy escape velocities change a cluster mass estimate? Fit the same calibrated radial profile twice, once with lensing alone and once with the velocity measurements included. Compare convergence and projected mass in each bin. With dynamics enabled, you can also inspect spherical mass on a separate radial grid.

![Eleven synthetic bins. Joint and lensing-only estimates overlap closely and depart from the known input in several bins. Posterior spread decreases by 14 percent in the outermost bin.](docs/figures/profile.svg)

In this [synthetic example](testdata/README.md), the fractional convergence error falls from **0.3431 to 0.3343**. The upper panel offsets the markers for legibility. Both fits use identical radii. The lower panel shows the percent decrease in posterior standard deviation, 100 × (1 − σ joint / σ lensing). Spread decreases in eight bins and increases in three. In the last bin a **14.0% decrease in σ** corresponds to a **16.2% increase in 1/σ**. [Regenerate the chart](examples/profile_figure.py) with the installed Python binding.

**Check the mass profile.** The joint fit includes velocity measurements and requires positive enclosed mass and potential depth at each velocity radius. To isolate the effect of those measurements, use the [control with the same positivity checks](docs/architecture.md#model-options). Enclosed mass still decreases between some adjacent velocity sites in 3,821 of 4,000 joint draws for this profile and 2,302 of 4,000 for the four-channel example. Inspect [signed shell masses](docs/architecture.md#spherical-diagnostics) before interpreting a reconstruction as a physical model.

**Research scope.** This independent implementation of the radial CLUMI+ method follows [Umetsu, Pizzardo, Diaferio and Geller (2025)](https://doi.org/10.3847/1538-4357/aded91) and uses covariance prescriptions from [Umetsu et al. (2016)](https://doi.org/10.3847/0004-637X/821/2/116). The original IllustrisTNG and Abell 2261 results remain [unreplicated here](docs/reference-data.md). No endorsement is implied.

## How it works

```mermaid
flowchart LR
    P["Calibrated radial profile"] --> C["C11 response matrices"]
    C --> L["Lensing likelihood"]
    C --> D["Lensing + dynamics"]
    L --> S["Seeded Metropolis chains"]
    D --> S
    S --> A["Mass and convergence profiles"]
    S --> B["Uncertainties and diagnostics"]
```

Python and TypeScript call the same C functions. Input consists of calibrated aperture masses, reduced tangential shear, magnification counts and projected escape amplitudes with independent errors. The current format requires a velocity channel even for the lensing-only comparison. FITS support covers the project's LENSPROF 1 tables. Image reduction, source selection and two-dimensional sky mapping are separate tasks.

A [spherical NFW fit](docs/halo.md) estimates mass and concentration from the reconstructed convergence. Choose a conditional least-squares estimate or marginalized posterior intervals under log-uniform priors. Both hold the covariance fixed. Supply critical densities and two covariance matrices for large-scale structure and intrinsic scatter, or [compute the matrices](docs/scatter.md) from convergence power spectra and an explicit scatter model.

## Quick start

### Python

In a virtual environment with a C11 compiler and Python headers, run the following commands from the repository root.

```sh
python3 -m pip install "./bindings/python[fits]"
python3 examples/compare.py
python3 examples/profile_figure.py
```

### Native C

The library requires CMake 3.16 or later. Tests also use Python 3 to generate the shared fixture.

```sh
cmake -S . -B build/native -DTESTING_ENABLED=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/native
ctest --test-dir build/native --output-on-failure
cmake --install build/native --prefix "$PWD/build/install"
cmake -S examples -B build/example -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/example
build/example/cmi_example
```

The [C example](examples/predict.c) predicts an escape amplitude of **629.627 km/s** at 2.5 Mpc/h for the two-bin synthetic input. The Python and TypeScript examples check the same value.

## Language bindings

The **0.1.0 research release** is prepared for PyPI and npm. Neither package has been published. Download **checked-packages** from a successful [Binding packages run](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml), unzip it and [verify the checksums](docs/releases.md#verify-the-archives) before installing. For a local wheel install, first install CFFI, NumPy and SciPy in a virtual environment.

| Binding | Install from the extracted artifact | Registry after release | Runnable example |
| --- | --- | --- | --- |
| [Python / CFFI](bindings/python/README.md) | `python3 -m pip install --no-index --find-links=python --only-binary=:all: cluster-mass-inversion==0.1.0` | [PyPI · cluster-mass-inversion](https://pypi.org/project/cluster-mass-inversion/) | [predict.py](bindings/python/examples/predict.py) |
| [TypeScript / WebAssembly](bindings/typescript/README.md) | `npm install ./npm/biglup-cluster-mass-inversion-0.1.0.tgz` | [npm · @biglup/cluster-mass-inversion](https://www.npmjs.com/package/@biglup/cluster-mass-inversion) | [predict.mjs](bindings/typescript/examples/predict.mjs) |

The workflow builds CPython 3.11, 3.12 and 3.13 wheels on Linux x86_64 and macOS arm64. Other platforms can build the source archive with a C11 compiler and Python development headers.

The [Rust 1.85](bindings/rust/README.md) and [Julia 1.10](bindings/julia/README.md) bindings support profile preparation, forward prediction, spherical masses and distances. Build them from source. Use Python or TypeScript for posterior sampling.

<details>
<summary><b>Python · inspect chains and convergence</b></summary>

```python
from cmi import fit, load

profile = load("testdata/weak.json")
lens = fit(profile, velocities=False)
joint = fit(profile, keep_draws=True, mass_radii=[1., 2., 3.])
print(lens["sigma"] / joint["sigma"])
print(joint["rhat"], joint["bulk_ess"])
print(joint["velocity_diagnostics"]["any_drop_fraction"])
print(joint["mass_bands"]["quantiles"])
```

A ratio above one means the posterior standard deviation decreased in that bin. Check bias and convergence separately.
</details>

<details>
<summary><b>TypeScript · compare both profiles in one call</b></summary>

```ts
import { fit, type Profile } from '@biglup/cluster-mass-inversion';

export async function compare(profile: Profile) {
  const { lens, joint } = await fit(profile);
  return lens.density.map((bin, i) => bin.sd / joint.density[i].sd);
}
```

Run inference in a Web Worker to keep a browser interface responsive.
</details>

## C interface

Include [cmi/cmi.h](lib/include/cmi/cmi.h), use `find_package(cmi CONFIG REQUIRED)` and link `cmi::cmi`. The [binding umbrella](lib/include/cmi/simple/simple.h) remains available. Array capacities count doubles. [Regenerate prepared buffers](docs/architecture.md#simple-c-interface) from compact input on upgrade. Buffers are caller-owned and must be disjoint.

| Header | Responsibility |
| --- | --- |
| [cosmology.h](lib/include/cmi/cosmology.h) | Compute distances, critical densities and source efficiency moments |
| [halo.h](lib/include/cmi/halo.h) | Evaluate spherical and projected NFW profiles, combine covariance terms and fit a halo |
| [prepare.h](lib/include/cmi/simple/prepare.h) | Validate a compact profile and precompute spherical mass and potential responses in place |
| [predict.h](lib/include/cmi/simple/predict.h) | Predict all observables for one parameter vector |
| [spherical.h](lib/include/cmi/simple/spherical.h) | Evaluate signed enclosed and shell masses on independent radii |
| [sample.h](lib/include/cmi/simple/sample.h) | Produce 1,000 retained rows from one seeded chain |
| [error.h](lib/include/cmi/error.h) · [flags.h](lib/include/cmi/simple/flags.h) · [limits.h](lib/include/cmi/simple/limits.h) | Status codes, model options and storage bounds |

## Engineering and verification

| Check | Scope |
| --- | --- |
| [C and CMake](scripts/native.sh) | GCC and Clang, standalone installed consumer, analytical mass and potential checks, ASan, UBSan and Valgrind |
| [Static analysis](.github/workflows/static-code-analysis.yml) | Header isolation, Doxygen, formatting, Cppcheck and a dedicated [MISRA C:2012 scan](MISRA.md) |
| [CBMC](proofs/cbmc) | Six bounded contracts covering inversion, scatter and halo input guards, layout arithmetic and sampler indices |
| [Fuzzing](fuzz/profile.c) | A bounded smoke test for mutated profile fields and prediction parameters |
| [Packaging](.github/workflows/release.yml) | Installable Python and npm archives, examples, numerical conformance and SHA-256 checksums |

## Documentation

- [Equation coverage](docs/architecture.md#equation-coverage) and [physical units, data layout and velocity errors](docs/architecture.md)
- [Distances and source calibration](docs/cosmology.md) and [annular integration choices](docs/annuli.md)
- [Spherical NFW profiles and fits](docs/halo.md) and [covariance from source spectra and intrinsic scatter](docs/scatter.md)
- [Published A2261 apertures and missing inputs](docs/reference-data.md)
- [Synthetic data and numerical tolerances](testdata/README.md)
- [Binding conventions](bindings/README.md) and [release process](docs/releases.md)
- [Verification commands and limits](docs/assurance.md)

## License

Biglup Labs distributes the C library and its bindings under the [Apache License 2.0](LICENSE). Each package includes the license and [attribution notices](NOTICE).
