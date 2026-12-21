# Language bindings

[Python](python/README.md) and [TypeScript](typescript/README.md) provide the sampler and posterior summaries. [PyPI](https://pypi.org/project/cluster-mass-inversion/0.1.0/) hosts the Python source distribution and CPython 3.11 to 3.13 wheels for Linux x86_64 and macOS arm64. The [GitHub release](https://github.com/Biglup/cluster-mass-inversion/releases/tag/v0.1.0) includes these files and the TypeScript tarball with embedded WebAssembly. The same tarball is available from [npm](https://www.npmjs.com/package/@biglup/cluster-mass-inversion).

```sh
python3 -m pip install cluster-mass-inversion==0.1.0
npm install @biglup/cluster-mass-inversion@0.1.0
```

[Rust 1.85](rust/README.md) and [Julia 1.10](julia/README.md) provide native interfaces to prepare a profile, predict a single parameter vector, calculate signed spherical masses and evaluate distances. In a Cargo project, run `cargo add cluster-mass-inversion@=0.1.0` to install the [published crate](https://crates.io/crates/cluster-mass-inversion/0.1.0). With a C11 compiler available, install the signed tag in a Julia project. This works independently of the [General registration request](https://github.com/JuliaRegistries/General/pull/181570).

```julia
using Pkg
Pkg.add(url="https://github.com/Biglup/cluster-mass-inversion.git", subdir="bindings/julia", rev="v0.1.0")
Pkg.build("ClusterMassInversion")
```

To check a Rust or Julia checkout, run `bash check.sh` in its binding directory. See the [release guide](../docs/releases.md) for archive verification.

## Scientific operations

The following table describes the development checkout. The new Rust and Julia operations and the npm chain export are unreleased. Use a local path dependency for Rust or build the Julia checkout as described in its guide.

| Operation | Python | JavaScript / TypeScript | Rust | Julia |
| --- | --- | --- | --- | --- |
| Prepare or predict | `prepare`, `predict` | `predict` prepares internally | `prepare`, `Prepared::predict` | `prepare`, `predict` |
| Signed spherical profile | `spherical_mass` | `sphericalMass` | `Prepared::spherical_mass` | `spherical_mass` |
| Distance and efficiency | `cosmology.distances`, `calibrate` | `distances`, `calibrate` | `distances`, `calibrate` | `distances`, `calibrate` |
| Final velocity error | `velocity_error` | `velocityError` | `velocity_error` | `velocity_error` |
| Sampling and Equation 40 | `fit`, `score` | `fit` returns both fits, `score` | `Prepared::fit`, `score` | `fit`, `score` |
| Independent mass bands | `mass_radii` | `massRadii` | `FitOptions.mass_radii` | `mass_radii` |
| Retain draws | `keep_draws` | `keepDraws` | `FitOptions.keep_draws` | `keep_draws` |
| Rank diagnostics | `rhat`, `bulk_ess` | `rhat`, `bulkEss` | `rhat`, `bulk_ess` | `rhat`, `bulk_ess` |
| Scatter matrices | `scatter.lss_covariance`, `intrinsic_covariance` | `lssCovariance`, `intrinsicCovariance` | `lss_covariance`, `intrinsic_covariance` | `lss_covariance`, `intrinsic_covariance` |
| Total covariance | `halo.compose_covariance` | `composeCovariance` | `compose_covariance` | `compose_covariance` |
| NFW prediction | `halo.nfw_profile`, `nfw_kappa` | `nfwProfile`, `nfwKappa` | `nfw_profile`, `nfw_kappa` | `nfw_profile`, `nfw_kappa` |
| NFW inference | `halo.fit_nfw`, `nfw_posterior` | `fitNfw`, `nfwPosterior` | `fit_nfw`, `nfw_posterior` | `fit_nfw`, `nfw_posterior` |

Python reports covariance and retained samples for active parameters. The other bindings expose convergence covariance and optional full native rows including predictions. Rust uses flat row-major matrices. Julia exposes matrices and stores one prediction per column. For Rust and Julia, first compose the convergence covariance, then pass the resulting total matrix to the halo fit or posterior. Keep the covariance fixed. All four interfaces use the same chain seeds, draw count, thinning and priors.

Rank diagnostics cover active parameters in native order. The reported rank R-hat is the maximum of rank-normalized and folded split R-hat. Bulk effective sample size uses positive monotone pairs of lag correlations. Python uses FFT autocovariances. The other implementations directly sum the biased lag products until the first nonpositive pair. The basic split statistic remains a separate diagnostic.

## File interchange

The Python adapter reads calibrated JSON and LENSPROF 1 FITS tables. Run the following from the repository root with the Python package and its FITS extra installed.

```sh
python3 examples/export_profile.py testdata/weak.fits output-weak
```

Choose a new directory. The command writes `profile.json` for JavaScript or Python and `profile.txt` for native numeric input. Preserve the JSON sidecar because the compact format omits kind, provenance and the fixed-calibration flag. The converter makes no image measurements. Both files contain the input data.

## Binding contract

1. Use the [public C umbrella](../lib/include/cmi/cmi.h) or its operation-specific headers. Read native sources in place when building a checkout.
2. Validate shapes, provenance and units before flattening. Reject unsupported fields such as observational covariance. Never download inputs.
3. Keep preparation, forward modeling and sampling in C. Own all buffers through the full call and discard outputs after errors.
4. Use the same seeds, chain count, thinning and calibration mode. Report differences in posterior summaries explicitly.
5. Run the [shared cases](../testdata/README.md), including the supplied forward vector and failure paths. Compare floating-point values with stated tolerances.
6. Generate distribution artifacts during builds. Keep WASM, generated package copies and dependency trees out of source control.

For another language, implement predict first, then the sampler and summaries. Verify the packaged consumer in a clean directory. Document the toolchain and public API in English.

## Inputs

Follow the [compact profile and output layout](../docs/architecture.md#simple-c-interface), including the joint limit of 8192 prepared doubles. Supply finite plain numbers, one-dimensional vectors and two-column measurement/error pairs. Use actual booleans for switches. Convert radii to physical Mpc/h, masses to 10¹⁴ solar masses/h, surface densities to 10¹⁴ h solar masses/Mpc² and amplitudes to km/s. Counts are per square arcminute. Convergence and reduced shear are dimensionless. Retain original inputs and prepare again after upgrading.

## Sampling controls

All four development bindings share the same dynamical options. The matched-support control (`physical_only` or `physicalOnly`) keeps velocity predictions and positivity checks while omitting velocity residuals. Fixed depletion (`fixed_depletion` or `fixedDepletion`) holds the depletion factor at seven. Both options default to false.

Check each half-chain for movement in every active parameter. Exclude fixed values from the convergence check. All four report the median for zero median absolute deviation and return the two Equation 40 ratios from `score`.
