# Verification record

Run the [CI commands](../.github/workflows/ci.yml) from a fresh checkout. The full suite is `sh scripts/check.sh` in the Ubuntu 24.04 tool environment described by [tools.Dockerfile](../scripts/tools.Dockerfile). With an arm64 OrbStack Docker context named mac, use `sh scripts/build-image.sh` followed by `python3 scripts/mac.py`. The latter uploads selected sources, then runs the suite with four CPUs, 8 GiB of memory, no network and temporary writable storage.

| Command | What it checks |
| --- | --- |
| `bash scripts/scan.sh` | General Cppcheck, clang-format 18, standalone headers and public Doxygen documentation |
| `bash scripts/misra/check_misra.sh` | [MISRA control and scan](../MISRA.md), production translation unit inventory and report |
| `sh scripts/native.sh` | CTest, installed CMake consumer, ASan and UBSan in Debug, Valgrind on both release tests |
| `sh scripts/fuzz.sh` | 512 libFuzzer executions mutating individual fields of a compact two-bin input or a parameter vector with ASan, UBSan and float-cast checks |
| `bash scripts/bindings.sh` | Python archive to wheel in an isolated target, FITS/JSON consistency, npm pack, offline consumer installation, TypeScript declarations and Node execution of embedded WASM |
| `bash scripts/run-cbmc.sh` | Production C contracts with [CBMC 6.11.0](https://github.com/diffblue/cbmc/releases/tag/cbmc-6.11.0) |

## Bounded proof contracts

[The runner](../scripts/run-cbmc.sh) checks bounds, pointers, integer overflow, conversions, division by zero and shifts. It enables unwinding assertions at depth six. Each harness must conclude with VERIFICATION SUCCESSFUL. A timeout, tool failure or unwinding failure fails the job. Inspect build/proofs for detailed logs. Some generated checks are unreachable by design, so the raw property count is a poor measure of coverage.

| Harness | Domain and assertions |
| --- | --- |
| [entry](../proofs/cbmc/entry.c) | Null arguments, invalid lengths or flags, invalid stream, thinning or seed. The corresponding prediction and sampling guards reject these calls without changing a sentinel output. |
| [prepare](../proofs/cbmc/prepare.c) | Arbitrary signed counts and capacities. Nulls, counts outside 5…8192 and capacities below a valid count are rejected before processing a profile. |
| [layout](../proofs/cbmc/layout.c) | Arbitrary integer dimension triples. Accepted dimensions give consistent compact and expanded sizes, bounded row widths and valid response indices when the expanded buffer fits. Some legal dimensions exceed capacity and must be rejected separately. |
| [sampling](../proofs/cbmc/sampling.c) | All 32-bit simulation states, thinning 1…128 and a sweep in the production schedule. Nonzero states stay nonzero. Returned indices are skipped or in range and correctly aligned. The first and last kept sweeps map to 0 and 999. |

These contracts omit full quadrature, Markov-chain execution, numerical accuracy, caller-supplied memory validity, host math functions and the language runtimes. Bounds on an indexing formula do not establish whole-program safety.

## Numerical checks and limitations

The [two-bin test](../lib/tests/boundaries.c) uses disk and annular areas to check projected mass. For a truncated profile with zero exterior density and velocity radius beyond its last edge, the enclosed spherical mass is constant. The squared escape amplitude should be 2 G M (1/r − 1/20) divided by the depletion factor. This gives a closed-form test of potential integration.

All interfaces compare the same forward vector and run the [synthetic cases](../testdata/README.md). The arm64 Linux run gave fractional profile errors of 0.343094 for lensing and 0.334295 for the joint fit on weak. This single comparison measures regression consistency. It cannot establish accuracy across clusters, scientific replication or convergence on new data. The two bindings use different diagnostic summaries. Examine chains, effective sample sizes and sensitivity to priors before interpreting any fit.

Remaining work includes independent response grids, randomized coverage of boundary cases, sustained fuzzing, cross-platform numerical error analysis, and author-supplied reference inputs for published reconstructions.
