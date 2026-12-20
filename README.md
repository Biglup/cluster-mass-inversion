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

How much does a measurement of galaxy escape velocities change a cluster mass estimate? Fit the same calibrated radial profile twice, once with lensing alone and once with the velocity measurements included. Compare the estimated convergence, enclosed mass and uncertainty in each bin.

![Eleven synthetic bins. Joint and lensing-only estimates overlap closely and depart from the known input in several bins. Posterior spread decreases by 14 percent in the outermost bin.](docs/figures/profile.svg)

This [synthetic example](testdata/README.md) is deliberately noisy. The fractional profile error falls from **0.3431 to 0.3343**. Posterior spread decreases in nine bins and increases in two. The upper panel offsets the two sets of markers slightly for legibility. Both fits use identical radii. The lower panel shows 100 × (1 − σ joint / σ lensing). [Regenerate the chart](examples/profile_figure.py) with the installed Python binding.

**Research preview.** The library independently implements selected methods in [Umetsu, Pizzardo, Diaferio and Geller (2025)](https://arxiv.org/abs/2505.04694). The authors' IllustrisTNG and Abell 2261 results remain unreplicated here. No endorsement is implied.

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

A [spherical NFW fit](docs/halo.md) estimates mass and concentration from the reconstructed convergence. Supply the critical densities and two additional covariance matrices for large-scale structure and intrinsic scatter. C, Python and browser WebAssembly use the same bounded C11 solver.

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

The [C example](examples/predict.c) predicts an escape amplitude of **629.627 km/s** at 2.5 Mpc/h for the two-bin synthetic input. Both binding examples check the same value.

## Language bindings

Download **checked-packages** from a successful [Binding packages run](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml). Unzip it, verify the files with `sha256sum -c SHA256SUMS` and install the local archive. The registry columns link to the intended destinations after publication. Both packages are currently previews.

| Binding | Install from the extracted artifact | Registry after release | Runnable example |
| --- | --- | --- | --- |
| [Python / CFFI](bindings/python/README.md) | `python3 -m pip install python/*.tar.gz` | [PyPI · cluster-mass-inversion](https://pypi.org/project/cluster-mass-inversion/) | [predict.py](bindings/python/examples/predict.py) |
| [TypeScript / WebAssembly](bindings/typescript/README.md) | `npm install ./npm/*.tgz` | [npm · @biglup/cluster-mass-inversion](https://www.npmjs.com/package/@biglup/cluster-mass-inversion) | [predict.mjs](bindings/typescript/examples/predict.mjs) |

<details>
<summary><b>Python · inspect chains and convergence</b></summary>

```python
from cmi import fit, load

profile = load("testdata/weak.json")
lens = fit(profile, velocities=False)
joint = fit(profile, keep_draws=True)
print(lens["sigma"] / joint["sigma"])
print(joint["rhat"], joint["bulk_ess"])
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

Include [cmi/cmi.h](lib/include/cmi/cmi.h), use `find_package(cmi CONFIG REQUIRED)` and link `cmi::cmi`. The [binding umbrella](lib/include/cmi/simple/simple.h) remains available. All lengths count doubles. Buffers are caller-owned and must be disjoint.

| Header | Responsibility |
| --- | --- |
| [cosmology.h](lib/include/cmi/cosmology.h) | Compute distances, critical densities and source efficiency moments |
| [halo.h](lib/include/cmi/halo.h) | Evaluate spherical and projected NFW profiles, combine covariance terms and fit a halo |
| [prepare.h](lib/include/cmi/simple/prepare.h) | Validate a compact profile and precompute spherical mass and potential responses in place |
| [predict.h](lib/include/cmi/simple/predict.h) | Predict all observables for one parameter vector |
| [sample.h](lib/include/cmi/simple/sample.h) | Produce 1,000 retained rows from one seeded chain |
| [error.h](lib/include/cmi/error.h) · [flags.h](lib/include/cmi/simple/flags.h) · [limits.h](lib/include/cmi/simple/limits.h) | Status codes, model options and storage bounds |

## Engineering and verification

| Check | Scope |
| --- | --- |
| [C and CMake](scripts/native.sh) | GCC and Clang, standalone installed consumer, analytical mass and potential checks, ASan, UBSan and Valgrind |
| [Static analysis](.github/workflows/static-code-analysis.yml) | Header isolation, Doxygen, formatting, Cppcheck and a dedicated [MISRA C:2012 scan](MISRA.md) |
| [CBMC](proofs/cbmc) | Five bounded contracts covering inversion and halo input guards, layout arithmetic and sampler indices |
| [Fuzzing](fuzz/profile.c) | A bounded smoke test for mutated profile fields and prediction parameters |
| [Packaging](.github/workflows/release.yml) | Installable Python and npm archives, examples, numerical conformance and SHA-256 checksums |

## Documentation

- [Physical units, data layout and velocity errors](docs/architecture.md)
- [Distances and source calibration](docs/cosmology.md) and [annular integration choices](docs/annuli.md)
- [Spherical NFW profiles, covariance and fits in C, Python and TypeScript](docs/halo.md)
- [Published A2261 apertures and missing inputs](docs/reference-data.md)
- [Synthetic data and numerical tolerances](testdata/README.md)
- [Binding conventions](bindings/README.md) and [release process](docs/releases.md)
- [Verification commands and limits](docs/assurance.md)

## License

Biglup Labs distributes the C library and both bindings under the [Apache License 2.0](LICENSE). Each package includes the license and [attribution notices](NOTICE).
