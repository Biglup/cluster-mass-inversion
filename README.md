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

[Interactive laboratory](https://cluster-mass-inversion.biglup.io/) · [Quick start](#quick-start) · [Bindings](#language-bindings) · [C API](#c-interface) · [Verification](#engineering-and-verification) · [Method](docs/architecture.md)

## What can you measure?

[Try the comparison in your browser](https://cluster-mass-inversion.biglup.io/#laboratory) with a synthetic cluster, then [see the code for each language](https://cluster-mass-inversion.biglup.io/#library). The Abell 2261 example uses four published projected masses for a separate comparison with a spherical halo model.

How much does a measurement of galaxy escape velocities change a cluster mass estimate? Fit the same calibrated radial profile twice, once with lensing alone and once with the velocity measurements included. Compare convergence and projected mass in each bin. With dynamics enabled, you can also inspect spherical mass on a separate radial grid.

![Eleven synthetic bins. Both fits miss the input convergence by over two posterior standard deviations in several bins. Inverse standard deviation rises 16.2% in the last bin. Joint spherical mass falls between some velocity sites.](docs/figures/profile.svg)

In this [synthetic example](testdata/README.md), the fractional convergence error ([Eq. 40](https://arxiv.org/html/2505.04694v2#S5.SS6)) falls from **0.3431 to 0.3343**. A shows the input and biweight estimates of convergence. B divides each estimate's residual by its posterior standard deviation σ. The markers in A and B are offset for clarity. C shows the change in precision (1/σ), up **16.2%** in the last bin. A through C use the same nonuniform outer radii on a log scale. D shows joint biweight estimates of enclosed spherical mass at the velocity radii. Whiskers and shading mark the marginal 16th to 84th percentiles. [Regenerate the chart](examples/profile_figure.py) with the installed Python binding.

Across [72 paired noise trials for nine synthetic halos](docs/validation.md), the joint fit reduced mean error from 0.1684 to 0.1661 but improved on lensing alone in only **36 of 72** trials. It improved on the positivity-only control in **52 of 72**. The largest mean reductions occurred at the lowest mass.

**Check the mass profile.** The joint fit includes velocity measurements and requires positive enclosed mass and potential depth at each velocity radius. The chart reflects both changes. To isolate the effect of the velocity residuals, use the [control with the same positivity checks](docs/architecture.md#model-options). Enclosed mass still decreases between some adjacent velocity sites in [3,821 of 4,000 joint draws](docs/assurance.md#posterior-summaries) for this profile and 2,302 of 4,000 for the four-channel example. Inspect [signed shell masses](docs/architecture.md#spherical-diagnostics) before interpreting a reconstruction as a physical model.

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

The four bindings share a C11 core. A calibrated profile can include aperture masses, reduced tangential shear, magnification counts and projected escape amplitudes. The likelihood assumes independent measurement errors. The current format requires a velocity channel even for the lensing-only comparison. FITS support covers the project's LENSPROF 1 tables. Image reduction, source selection and two-dimensional sky mapping are separate tasks.

A [spherical NFW fit](docs/halo.md) estimates mass and concentration from the reconstructed convergence. Choose a conditional least-squares estimate or marginalized posterior intervals under log-uniform priors. Both hold the covariance fixed. Supply critical densities and two covariance matrices for large-scale structure and intrinsic scatter, or [compute the matrices](docs/scatter.md) from convergence power spectra and an explicit scatter model.

## Quick start

### Python

In a virtual environment, install the [PyPI release](https://pypi.org/project/cluster-mass-inversion/0.1.0/) with FITS support and run the examples from the repository root.

```sh
python3 -m pip install "cluster-mass-inversion[fits]==0.1.0"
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

The [C example](examples/predict.c) predicts an escape amplitude of **629.627 km/s** at 2.5 Mpc/h for the two-bin synthetic input. All four [binding examples](#predict-an-escape-amplitude) use the same inputs.

## Language bindings

**Development checkout.** All four bindings expose the C11 forward model, calibrated source efficiencies, lensing and joint sampling, convergence covariance, signed mass bands, NFW fits and posterior intervals. See the [binding comparison](bindings/README.md#scientific-operations) for names, data layouts and limitations.

**Published 0.1.0 packages.** Use Python or TypeScript for sampling with this release. The Rust and Julia packages at this version support predictions, signed spherical masses and distances. Their expanded APIs require the development checkout. The [v0.1.0 release](https://github.com/Biglup/cluster-mass-inversion/releases/tag/v0.1.0) includes all four packages and checksums.

| Binding and guide | Registry | Install 0.1.0 | Runnable example |
| --- | --- | --- | --- |
| [Python](bindings/python/README.md) | [PyPI](https://pypi.org/project/cluster-mass-inversion/0.1.0/) | `python3 -m pip install cluster-mass-inversion==0.1.0` | [predict.py](bindings/python/examples/predict.py) |
| [TypeScript / JavaScript](bindings/typescript/README.md) | [npm](https://www.npmjs.com/package/@biglup/cluster-mass-inversion) | `npm install @biglup/cluster-mass-inversion@0.1.0` | [predict.mjs](bindings/typescript/examples/predict.mjs) |
| [Rust](bindings/rust/README.md) | [crates.io](https://crates.io/crates/cluster-mass-inversion/0.1.0) | `cargo add cluster-mass-inversion@=0.1.0` | [predict.rs](bindings/rust/examples/predict.rs) |
| [Julia](bindings/julia/README.md) | [General registration request](https://github.com/JuliaRegistries/General/pull/181570) | [Install from the signed tag](#install-julia) | [predict.jl](bindings/julia/examples/predict.jl) |

PyPI provides CPython 3.11–3.13 wheels for Linux x86_64 (glibc 2.35+) and macOS arm64 (11+). A source build needs a C11 compiler and Python development headers. The npm package embeds WebAssembly and runs in Node.js 18+ or a modern browser. For Rust, run the command in a Cargo project with Rust 1.85+, a C11 compiler and an archiver.

### Install Julia

Use Julia 1.10+ and a GCC-compatible C11 compiler on Linux or macOS. This command selects the package subdirectory at the release tag and works independently of the General registry review.

```julia
using Pkg
Pkg.add(url="https://github.com/Biglup/cluster-mass-inversion.git", subdir="bindings/julia", rev="v0.1.0")
Pkg.build("ClusterMassInversion")
```

### Predict an escape amplitude

Each example runs without a data file. The synthetic profile contains a mock measurement of **900 ± 100 km/s** at **2.5 physical Mpc/h**. The final output is the model prediction of **629.627 km/s** for fixed parameters. No fit is performed.

The vector starts with two bin convergences, then exterior convergence, slope and depletion. The last four values are the calibration parameters Wg, Wμ, n₀ and α. See the [units and array layout](docs/architecture.md#simple-c-interface).

<details>
<summary><b>Python</b></summary>

Run in the environment where you installed the Python package.

```python
from math import isclose

from cmi import predict

profile = {
    "kind": "synthetic",
    "source": "Two-bin installation example",
    "sigma": 34.2,
    "fg": 1.0,
    "edges": [0.3, 0.7],
    "velocity_radii": [2.5],
    "calibration": [[0.75, 0.85], [0.68, 0.78], [19, 21], [0.2, 0.4]],
    "aperture": [],
    "shear": [[0.1, 0.05]],
    "counts": [[20, 1]],
    "amplitude": [[900, 100]],
}

parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35]
row = predict(profile, parameters)
assert isclose(row[-1], 629.627, abs_tol=0.001)
print(f"Predicted escape amplitude at 2.5 Mpc/h = {row[-1]:.3f} km/s")
```

</details>

<details>
<summary><b>TypeScript</b></summary>

Use an ES module with top-level await. The [JavaScript version](bindings/typescript/examples/predict.mjs) runs directly in Node.js.

```ts
import { predict, type Profile } from '@biglup/cluster-mass-inversion';

const profile: Profile = {
  kind: 'synthetic',
  source: 'Two-bin installation example',
  sigma: 34.2,
  fg: 1,
  edges: [0.3, 0.7],
  velocity_radii: [2.5],
  calibration: [[0.75, 0.85], [0.68, 0.78], [19, 21], [0.2, 0.4]],
  aperture: [],
  shear: [[0.1, 0.05]],
  counts: [[20, 1]],
  amplitude: [[900, 100]],
};
const parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35];
const row = await predict(profile, parameters);
const amplitude = row[row.length - 1];
console.log(`Predicted escape amplitude at 2.5 Mpc/h = ${amplitude.toFixed(3)} km/s`);
```

</details>

<details>
<summary><b>Rust</b></summary>

Save as `src/main.rs` and run `cargo run`.

```rust
use cluster_mass_inversion::{Error, Kind, Options, Profile, prepare};

/** Predict a single escape amplitude for a synthetic two-bin profile. */
fn main() -> Result<(), Error> {
    let profile = Profile {
        kind: Kind::Synthetic,
        source: "Two-bin installation example",
        sigma: 34.2,
        fg: 1.0,
        edges: &[0.3, 0.7],
        velocity_radii: &[2.5],
        calibration: [[0.75, 0.85], [0.68, 0.78], [19., 21.], [0.2, 0.4]],
        fixed: false,
        aperture: &[],
        shear: &[[0.1, 0.05]],
        counts: &[[20., 1.]],
        amplitude: &[[900., 100.]],
    };
    let parameters = [0.25, 0.15, 0.001, 1.3, 7., 0.8, 0.72, 20., 0.35];
    let model = prepare(&profile)?;
    let row = model.predict(&parameters, Options::default())?;
    let amplitude = row.last().unwrap();
    assert!((amplitude - 629.627).abs() < 0.001);
    println!("Predicted escape amplitude at 2.5 Mpc/h = {amplitude:.3} km/s");
    Ok(())
}
```

</details>

<details>
<summary><b>Julia</b></summary>

Run in the same Julia project used for installation.

```julia
using ClusterMassInversion

"""Predict a synthetic escape amplitude at 2.5 physical Mpc/h."""
function example()
    profile = prepare(kind="synthetic", source="Two-bin installation example",
                      sigma=34.2, fg=1.0, edges=[0.3, 0.7], velocity_radii=[2.5],
                      calibration=[0.75 0.85; 0.68 0.78; 19 21; 0.2 0.4],
                      aperture=zeros(0, 2), shear=[0.1 0.05], counts=[20 1],
                      amplitude=[900 100])
    parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35]
    row = predict(profile, parameters)
    @assert isapprox(row[end], 629.627; atol=0.001)
    println("Predicted escape amplitude at 2.5 Mpc/h = ", round(row[end]; digits=3), " km/s")
end

example()
```

</details>

### Compare two fits

The Python example reads the [bundled synthetic profile](testdata/weak.json) from the repository root. The TypeScript function takes a calibrated profile supplied by the caller.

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
| [Packaging](.github/workflows/release.yml) | Python and npm archives with SHA-256 checksums, plus separate Rust and Julia package tests |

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
