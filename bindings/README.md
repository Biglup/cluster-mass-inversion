# Binding contract

1. Call only the [simple C interface](../lib/include/cmi/simple/simple.h). Read native sources in place when building a checkout.
2. Validate shapes, provenance and units before flattening. Reject unsupported fields such as observational covariance. Never download inputs.
3. Keep preparation, forward modeling and sampling in C. Own all buffers through the full call and discard outputs after errors.
4. Use the same seeds, chain count, thinning and calibration mode. Report differences in posterior summaries explicitly.
5. Run the [shared cases](../testdata/README.md), including the supplied forward vector and failure paths. Compare floating-point values with stated tolerances.
6. Generate distribution artifacts during builds. Keep WASM, generated package copies and dependency trees out of source control.

For another language, implement predict first, then the sampler and summaries. Verify the packaged consumer in a clean directory. Document the toolchain and public API in English.

## Sampling controls

The [Python](python/README.md) and [TypeScript](typescript/README.md) fits share the same dynamical options. The matched-support control (`physical_only` or `physicalOnly`) keeps velocity predictions and positivity checks while omitting velocity residuals. Fixed depletion (`fixed_depletion` or `fixedDepletion`) holds the depletion factor at seven. Both options default to false.

Check each half-chain for movement in every active parameter. Exclude fixed values from the convergence check. Both bindings report the median for zero median absolute deviation and return the two Equation 40 ratios from `score`.
