# Verification record

Run the [CI commands](../.github/workflows/ci.yml) from a fresh checkout. The full suite is `sh scripts/check.sh` in the Ubuntu 24.04 tool environment described by [tools.Dockerfile](../scripts/tools.Dockerfile). With an arm64 OrbStack Docker context named mac, use `sh scripts/build-image.sh` followed by `python3 scripts/mac.py`. The latter uploads selected Git-tracked inputs, then runs the suite with four CPUs, 8 GiB of memory, no network and temporary writable storage.

| Command | What it checks |
| --- | --- |
| `bash scripts/scan.sh` | General Cppcheck, clang-format 18, standalone headers and public Doxygen documentation |
| `bash scripts/misra/check_misra.sh` | [MISRA control and scan](../MISRA.md), production translation unit inventory and report |
| `sh scripts/native.sh` | CTest, installed CMake consumer, ASan and UBSan in Debug, Valgrind on all seven native tests |
| `sh scripts/fuzz.sh` | 512 libFuzzer executions mutating individual fields of a compact two-bin input or a parameter vector with ASan, UBSan and float-cast checks |
| `bash scripts/bindings.sh` | Python archive to wheel in an isolated target, FITS/JSON consistency, npm pack, offline consumer installation, TypeScript declarations and Node execution of embedded WASM and direct comparisons between the installed packages, [local links and code examples](../scripts/check-docs.py) |
| `bash scripts/run-cbmc.sh` | Production C contracts with [CBMC 6.11.0](https://github.com/diffblue/cbmc/releases/tag/cbmc-6.11.0) |

## Bounded proof contracts

[The runner](../scripts/run-cbmc.sh) checks bounds, pointers, integer overflow, conversions, division by zero and shifts. Unwinding assertions use depth six, except for the loop-free rejection paths in the halo and scatter checks, which use depth one. Each harness must conclude with VERIFICATION SUCCESSFUL. A timeout, tool failure or unwinding failure fails the job. Inspect build/proofs for detailed logs. Some generated checks are unreachable by design, so the raw property count is a poor measure of coverage.

| Harness | Domain and assertions |
| --- | --- |
| [entry](../proofs/cbmc/entry.c) | Null arguments, invalid lengths or flags, invalid stream, thinning or seed. The corresponding prediction and sampling guards reject these calls without changing a sentinel output. |
| [prepare](../proofs/cbmc/prepare.c) | Arbitrary signed counts and capacities. Nulls, counts outside 5…8192 and capacities below a valid count are rejected before processing a profile. |
| [halo](../proofs/cbmc/halo.c) | Null arguments, zero profile radius, invalid bin or parameter counts and insufficient projection or covariance capacity, invalid posterior grid dimensions and short weight buffers. Checks status codes and sentinel values for the selected early returns. |
| [scatter](../proofs/cbmc/scatter.c) | Null inputs, missing paired spectra, invalid bin and sample counts and short output buffers. Rejections preserve a sentinel. |
| [layout](../proofs/cbmc/layout.c) | Arbitrary integer dimension triples. Accepted dimensions give consistent compact and expanded sizes, bounded row widths and valid response indices when the expanded buffer fits. Some legal dimensions exceed capacity and must be rejected separately. |
| [sampling](../proofs/cbmc/sampling.c) | All 32-bit simulation states, thinning 1…128 and a sweep in the production schedule. Nonzero states stay nonzero. Returned indices are skipped or in range and correctly aligned. The first and last kept sweeps map to 0 and 999. |

These contracts omit full quadrature, Markov-chain execution, halo projection, matrix factorization, nonlinear optimization, numerical accuracy, caller-supplied memory validity, host math functions and the language runtimes. Bounds on an indexing formula do not establish whole-program safety.

## Numerical checks and limitations

The [two-bin test](../lib/tests/boundaries.c) uses disk and annular areas to check projected mass. For a truncated profile with zero exterior density and velocity radius beyond its last edge, the enclosed spherical mass is constant. The squared escape amplitude should be 2 G M (1/r − 1/20) divided by the depletion factor. This gives a closed-form test of potential integration.

The [native fixture](../lib/tests/fixture.py) uses the weak profile and one fixed forward vector. The two bindings compare this vector and exercise both [synthetic cases](../testdata/README.md). The [package checks](../scripts/bindings.sh) run the SciPy response test, [Astropy comparisons](cosmology.md), [halo and covariance checks](halo.md) and [published aperture comparison](reference-data.md) using the installed Python wheel. The installed npm tests check WebAssembly geometry, annular masses, shear, velocity errors, profile dimensions and posterior summaries.

The [boundary tests](../lib/tests/boundaries.c) check compact initialization, repeated seeded runs, [off-node signs](annuli.md#checking-the-sign-near-zero-mass) and negative shell masses. The [spherical comparisons](../bindings/python/tests/spherical_parity.py) check signed results and draw fractions across packages. A constant half-chain in any active coordinate fails the fit. This check catches some stuck chains but cannot establish good mixing.

[Documentation checks](../scripts/check-docs.py) resolve local Markdown links, images and heading fragments, compile and run the C examples, execute Python blocks against the installed wheel, and strictly compile TypeScript blocks against the installed npm package before running their top-level statements in Node. Exported functions need caller inputs. The check skips remote sites and shell instructions, including publication commands.

### Spherical halos

The [Python tests](../bindings/python/tests/halo.py) integrate the density along sight lines and over annular area with SciPy. They compare the native projection with quadrature to relative tolerance 10⁻⁹. The [independent fit](../bindings/python/tests/halo_reference.py) uses NumPy Cholesky factorization and SciPy bounded least squares. Its objective, step and gradient tolerances are 10⁻¹² because small changes in the objective can still shift concentration on the weak profile. The tests include noisy correlated convergence and halos outside each parameter limit. [Native tests](../lib/tests/fit.c) also check residuals against a known triangular factor and exercise both bounds together.

The [wheel](../bindings/python/tests/halo_parity.py) sends its weak-profile inversion and a perturbed synthetic halo to the [installed npm consumer](../bindings/typescript/tests/halo_parity.mjs). Both receive identical measurements and explicit extra covariance matrices. Checks cover spherical and projected profiles, total covariance, fitted parameters, signed residuals, active bounds, degrees of freedom and the correlated quadratic form. Both packages must reject misordered labels, negative variances, singular totals and reversed edges. A separate WebAssembly inversion checks the weak profile's statistical convergence block against Python.

The [posterior reference](../bindings/python/tests/posterior.py) independently normalizes a two-dimensional likelihood grid, solves the overdensity relation by root finding and sorts weighted samples for derived intervals. It checks both packages on an interior and a boundary case. The [scatter comparisons](../bindings/python/tests/scatter.py) use SciPy windows and adaptive integration for the supplied spectra.

These comparisons test selected profiles. Different math libraries can change the number of evaluations or the trajectory of a sampled chain. Agreement between the two builds alone cannot establish the accuracy of a shared C implementation.

### Response comparison

After installing the Python package, run `python3 bindings/python/tests/annuli.py` from the repository root. The [independent calculation](../bindings/python/tests/annuli.py) evaluates projected masses, shear and counts in NumPy for both [annular conventions](annuli.md), with absolute tolerance 10⁻¹² in the corresponding profile units. The same parameter vector must give identical native spherical masses and amplitudes across conventions.

For [Eqs. 24 and 25](https://arxiv.org/html/2505.04694v2#S4.E24), SciPy adaptive quadrature splits the integrals at every edge. It integrates the continuous projected cylinder and subtracts an Abel correction using $R=r\sec u$. A second adaptive integral of $M(<r)/r^2$ gives the potential depth with the same 20 Mpc/h cutoff. The reference evaluates the power law at the requested slope without using the native response grid.

The weak profile uses [its synthetic truth](../testdata/truth.json) and exterior normalization 0.0007. The full profile uses the artificial vector $0.23/[1+(R_i/0.25)^{1.7}]$ at its edges in Mpc/h and exterior normalization 0.003. Both use midpoint calibration and depletion 7. The table gives maximum absolute relative differences against quadrature on arm64 Linux for 36 radius and slope combinations.

| Profile | Slope | Radii | Spherical mass | Amplitude |
| --- | ---: | ---: | ---: | ---: |
| weak | 1.40 | 10 | 4.44 × 10⁻¹⁶ | 4.44 × 10⁻¹⁶ |
| weak | 1.41 | 10 | 4.05 × 10⁻⁷ | 3.51 × 10⁻⁷ |
| full | 1.40 | 8 | 4.44 × 10⁻¹⁶ | 6.66 × 10⁻¹⁶ |
| full | 1.41 | 8 | 4.92 × 10⁻⁶ | 2.71 × 10⁻⁶ |

The tests require relative differences below 10⁻⁹ at the 1.40 node and 6 × 10⁻⁶ at 1.41, halfway to the next node. The latter threshold accommodates the observed interpolation difference on these two profiles. Neither threshold bounds the error at other slopes, radii or parameter vectors.

### Posterior summaries

[Equation 40](https://arxiv.org/html/2505.04694v2#S5.SS6) divides both the sum of absolute convergence errors and the sum of marginal standard deviations by the sum of true convergences, including the disk. The Python checks include a hand calculation with a zero truth bin and a direct standard deviation calculation from retained draws. TypeScript computes both ratios from marginal summaries. The following values use the weak profile on arm64 Linux with the [recorded seeds](../testdata/manifest.json).

| Lensing convention | Velocity data | Fractional error | Fractional uncertainty |
| --- | --- | ---: | ---: |
| Discrete | Off | 0.343094 | 0.288708 |
| Discrete | Positivity only | 0.346307 | 0.290104 |
| Discrete | On | 0.334259 | 0.286271 |
| Exact areas | Off | 0.343421 | 0.291356 |
| Exact areas | On | 0.334799 | 0.286399 |

The positivity-only row uses the same dynamical parameters and checks as the discrete joint fit and omits the velocity residuals. Comparing those rows isolates the effect of the velocity likelihood within Monte Carlo error. The lensing-only fit also removes the positivity checks. Changing the annular convention changes both lensing likelihoods.

In default joint fits, 3821 of 4000 weak draws and 2302 of 4000 full draws had at least one [enclosed mass decrease](architecture.md#spherical-diagnostics) on their respective velocity grids. Each count includes repeated draws and uses a shell mass threshold of −10⁻⁹ in profile units. These are grid-specific diagnostics, independent of the Eq. 40 scores. No draws are discarded based on the diagnostic.

The TypeScript split statistic compares the means and within-chain variances of eight half-chains using raw draws. Python uses rank-normalization and folding for split R-hat and also estimates bulk effective sample size. Inspect chains, prior sensitivity and calibration before interpreting a result. These fixtures cannot establish bias, convergence for new data or agreement with the authors. Broader response grids, cross-platform error analysis and [original inputs](reference-data.md) remain necessary.

### Paired noise trials

The [validation report](validation.md) compares lensing, positivity only and joint fits on the same 72 noise realizations. The [installed package checks](../examples/check_validation.py) reconstruct the first observation stream, repeat one triplet of fits with the same 0.015 score tolerance as the weak fixture, recompute the [archived summaries](validation.json) and check the four panels of both the generated and stored figure. The full grid runs separately with `python3 examples/validation.py`.
