# Language bindings

[Python](python/README.md) and [TypeScript](typescript/README.md) provide the sampler and posterior summaries. The [0.1.0 research archives](../docs/releases.md) include a Python source distribution, CPython 3.11 to 3.13 wheels for Linux x86_64 and macOS arm64, and an npm tarball with embedded WebAssembly. Registry publication is pending.

[Rust 1.85](rust/README.md) and [Julia 1.10](julia/README.md) provide native interfaces to prepare a profile, predict a single parameter vector, calculate signed spherical masses and evaluate distances. Build each from source and run `bash check.sh` in its binding directory.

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

The [Python](python/README.md) and [TypeScript](typescript/README.md) fits share the same dynamical options. The matched-support control (`physical_only` or `physicalOnly`) keeps velocity predictions and positivity checks while omitting velocity residuals. Fixed depletion (`fixed_depletion` or `fixedDepletion`) holds the depletion factor at seven. Both options default to false.

Check each half-chain for movement in every active parameter. Exclude fixed values from the convergence check. Both bindings report the median for zero median absolute deviation and return the two Equation 40 ratios from `score`.
