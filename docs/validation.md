# Do projected velocities improve the reconstruction?

Across 72 synthetic observations the joint fit reduced the mean fractional convergence error from **0.16844 to 0.16611**. It gave a smaller error than lensing alone in **36 of 72** observations. The size of the change depended on the input halo. At the lowest mass all three concentrations benefited on average. At the two higher masses the differences were small and varied in sign.

The joint fit also changes which profiles are allowed. To separate that effect, each trial includes a third fit with the same dynamical parameters and positivity requirements as the joint fit, but with the velocity residuals omitted (`physical_only=True`). Adding those residuals lowered the error in 52 trials. Adding the dynamical support alone to the lensing model raised mean error on this grid.

## Results

Each row averages the same 72 observations. [Eq. 40](assurance.md#posterior-summaries) divides the sum of absolute errors in the biweight estimates (δ) or the sum of posterior standard deviations (Δ) by the sum of the 11 input convergences. Both include the central disk. Smaller δ indicates a closer fit to the input. Smaller Δ indicates less posterior spread.

| Fit | Mean δ | Mean Δ | Coverage | Draws with a drop | Max R-hat | Min bulk ESS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lensing | 0.16844 | 0.20447 | 68.3% | N/A | 1.00342 | 2857 |
| Positivity only | 0.17106 | 0.20469 | 66.2% | 90.77% | 1.00306 | 3176 |
| Joint | 0.16611 | 0.20237 | 67.8% | 88.44% | 1.00264 | 2476 |

Coverage counts how often a marginal 16th to 84th percentile interval contains the corresponding input κ, pooling 72 × 11 correlated bin outcomes. Joint coverage ranges from 61.1% to 75.0% across bins. Simultaneous profile coverage would require a different calculation. Diagnostics are extrema over all active coordinates and fits in each row. Good split-chain diagnostics do not establish unbiased recovery.

A drop means at least one decrease in enclosed mass exceeding 10⁻⁹ in units of 10¹⁴ solar masses/h between adjacent velocity sites in a draw. The fractions average over the 4,000 stored draws per trial, including repeats. Lensing alone leaves exterior parameters inactive. Positivity at the sampled radii allows negative shell masses. The fractions depend on the grid, and no draw was removed or ordered. See [signed mass diagnostics](architecture.md#spherical-diagnostics).

### Paired changes

Each difference subtracts the second fit's score from the first fit's score on the same observation. The standard errors (SE) describe noise variation for this fixed grid. For each of nine halos, compute the sample variance of the eight paired differences. Take the square root of the mean of these variances divided by 72. This treats each realization as one observation. The uncertainty excludes halo population variation, model choice and independent repeats of the sampler.

| Comparison | Mean change in δ ± SE | Lower δ | Mean change in Δ ± SE | Lower Δ |
| --- | ---: | ---: | ---: | ---: |
| Joint minus lensing | −0.00233 ± 0.00069 | 36 | −0.00210 ± 0.00022 | 59 |
| Joint minus positivity only | −0.00495 ± 0.00088 | 52 | −0.00233 ± 0.00023 | 60 |
| Positivity only minus lensing | +0.00261 ± 0.00036 | 12 | +0.00023 ± 0.00014 | 32 |

Mean change in δ for joint minus lensing, with eight trials per cell, varies as follows.

| M200c (10¹⁴ solar masses/h) | c200c = 2.5 | c200c = 3.48 | c200c = 5.5 |
| ---: | ---: | ---: | ---: |
| 3.57 | −0.00462 | −0.00476 | −0.01222 |
| 7 | +0.00178 | −0.00166 | +0.00059 |
| 14 | +0.00010 | −0.00054 | +0.00032 |

The outermost convergence bin gained 6.23% in precision on average, compared with 16.2% for the separate [README example](../README.md#what-can-you-measure). Precision here is inverse marginal standard deviation. We average σ comparison / σ joint − 1 across trials. This statistic alone cannot tell whether the fitted center is closer to the input.

## Synthetic observations

The [generator](../examples/validation.py) borrows the [weak fixture](../testdata/weak.json) geometry, fixed calibration and errors for shear and counts. It replaces every measurement and all amplitude errors. The original measurement noise law is unknown. The README figure uses the original fixture and [its own truth](../testdata/truth.json), independently of this experiment.

1. Compute the critical density at redshift 0.21 using [the default cosmology](cosmology.md). With the fixture's far-source critical surface density 35.85625941813406 in units of 10¹⁴ h solar masses/Mpc², integrate the [spherical NFW projection](halo.md) over the central disk and ten annuli. Use the identical bins for fitting and scoring.
2. Set exterior convergence to the NFW mean in a thin ring from the final edge R to 1.001 R. Continue with the model's power law of slope 1.4. Set depletion to 7. Hold calibration at the interval midpoints (Wg = Wμ ≈ 0.82229, n₀ = 20 per square arcminute, α = 0), with fg = 1.
3. Generate means with the default discrete lensing and continuous dynamical response in `cmi.predict`. The ten projected amplitudes come from this binned model and its 20 Mpc/h cutoff. They need not equal escape velocities of an untruncated analytic NFW halo. The fits infer exterior normalization, slope and depletion whenever dynamics are active.
4. Draw independent Gaussian errors in native order, ten each for shear, counts and projected amplitudes. For a noiseless amplitude A, the supplied standard deviation in km/s is √(40² + (0.20 A)²). The 40 km/s component is illustrative. The projection term uses the noiseless amplitude so that each error is fixed before adding noise. No extra scatter is applied during fitting.
5. Use NumPy PCG64 seeds 20262100 through 20262171 in ascending mass, concentration and repeat order. For each realization use the same measurements across all three fits, the [four default streams](../testdata/manifest.json), 7,200 warmup sweeps, thinning by 24 and 1,000 retained draws per chain. Observation streams vary independently while sampler seeds stay fixed.

This is a matched-model test with known calibration, fixed lens geometry, diagonal errors and nine selected smooth profiles. It omits correlated structure, selection, asphericity, radial changes in depletion and uncertainty about the noise model. It cannot predict gains for an observed population or reproduce an external simulation or cluster measurement.

## Regeneration

From the repository root with the installed Python 0.1.0 binding, first check the saved summaries and chart and repeat one trial. The next two commands replace the [four-panel SVG](figures/profile.svg) and [JSON archive](validation.json), respectively. The full grid uses two workers.

```sh
python3 examples/check_validation.py
python3 examples/profile_figure.py
python3 examples/validation.py
```

The archive records the runtime versions, each seed, input parameters, marginal standard deviations, coverage indicators, scores, diagnostics and paired summaries. Each `by_halo` matrix follows the row and column order of the mass table. The recorded runs used Linux aarch64, Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4 and CMI 0.1.0. Two runs gave identical trial records in that environment. Different math libraries can change chain trajectories, precision labels and the number of trials with smaller error. The regression checks use the saved reference values for these comparisons.
