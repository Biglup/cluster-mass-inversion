# Published TNG300-1 and A2261 checks

The [reference calculation](../examples/reference_data.py) checks the published simulation setup, A2261 calibration and mass scales. It also compares four Hubble Space Telescope aperture masses with the projection of a spherical Navarro-Frenk-White (NFW) halo. The mass and concentration come from a fit that already used these apertures. The calculation checks units, geometry and projection. It cannot independently validate the fit or recover the CLUMI+ posterior.

Run the example with NumPy, SciPy and Astropy. The [numerical checks](../bindings/python/tests/reference_data.py) also compare against `cmi.halo.nfw_kappa` when the [Python binding](../bindings/python/README.md) is installed. Both commands work offline.

```sh
python3 examples/reference_data.py
python3 bindings/python/tests/reference_data.py -v
```

## Inputs and units

1. Retrieve [Umetsu et al. (2016)](https://arxiv.org/pdf/1507.04385#page=4), *ApJ* 821, 116, DOI 10.3847/0004-637X/821/2/116, arXiv 1507.04385v4. In Table 1 on page 4, select the Abell 2261 row and the last four mass and error pairs under M2D. Note d defines cumulative cylindrical masses. The preceding temperature and Einstein radius columns do not enter the calculation. To check the transcription, run `pdftotext -f 4 -l 4 -layout 1507.04385v4.pdf -` and compare with `MASS_H70` and `ERROR_H70`. The reference PDF had SHA-256 `317abf5549022c28774a4393ebab7e11fd590b9699a2d57ee4da3282ae2b21de`.
2. Convert both masses and errors from 10¹³ M☉/h₇₀ to [profile units](architecture.md) of 10¹⁴ M☉/h. Since h₇₀ = H₀/70 = h/0.7, the numerical multiplier is 0.1 × 0.7 = 0.07.
3. Use [Umetsu, Pizzardo, Diaferio and Geller (2025)](https://arxiv.org/html/2505.04694v2), DOI 10.3847/1538-4357/aded91, arXiv 2505.04694v2, Sections I and VI. Use z = 0.225 for this comparison. The 2016 table lists z = 0.224. Convert the angles to physical Mpc/h using h times the angular diameter distance in Mpc times the angle in radians. The flat matter and cosmological constant model has h = 0.6774 and Ωm = 0.3089.

## Independent numerical checks

The calculations use Astropy distances with zero radiation density, matching the expansion law in Eq. 37. For lens redshift z, multiply the angular diameter distance by h and by each edge in radians. Evaluate Eq. 7 using the distance ratio β = 1 - χ(z)/χ(20000), where χ is comoving distance.

| Quantity | Published input or comparison | Independent calculation |
| --- | --- | --- |
| TNG300-1 particle masses | Section V.1 gives 5.88 × 10⁷ M☉ for dark matter and 1.10 × 10⁷ M☉ for the mean gas cell | The [archive masses](https://www.tng-project.org/data/downloads/TNG300-1/) 0.00398342749867548 and 0.000743736 times 10¹⁰/h give 5.88047 × 10⁷ and 1.09793 × 10⁷ M☉ |
| TNG300-1 R200c | Section V.2 gives 1.07 Mpc/h for M200c = 3.57 × 10¹⁴ M☉/h at z = 0.21 | 1.074312 Mpc/h |
| TNG300-1 weak lensing | Ten logarithmic rings from 2 to 35 arcmin | 0.287509 to 5.031399 Mpc/h |
| A2261 weak lensing | Ten logarithmic rings from 0.9 to 16 arcmin | 0.136395 to 2.424807 Mpc/h at z = 0.225 |
| A2261 far-source surface density | Section VI.2 gives 34.2 in 10¹⁴ h M☉/Mpc² | 34.162517 in the same units |
| A2261 CLASH M500c | [2016 Table 3](https://arxiv.org/pdf/1507.04385#page=11) gives (15.65 ± 3.05) × 10¹⁴ M☉ at h = 0.7 | Multiply by 0.7 to recover the Section VI.1 comparison of (11.0 ± 2.1) × 10¹⁴ M☉/h |
| A2261 joint M500c | Section VI.2 gives (11.3 ± 2.3) × 10¹⁴ M☉/h from posterior samples | 11.443908 × 10¹⁴ M☉/h from the reported central NFW pair |

For the last row solve `F(c x)/F(c) = 2.5 x³` for x = R500c/R200c, with `F(t) = ln(1+t) - t/(1+t)`. Then M500c = 2.5 x³ M200c. A conversion of marginal central values need only approximate a summary over posterior samples.

[Umetsu et al. (2014), Tables 3 to 5](https://arxiv.org/pdf/1404.1375#page=8) give A2261 effective source redshifts 0.88 and 1.26, shear and count depths 0.70 ± 0.04 and 0.77 ± 0.04, shear moment ratio 1.05 and the logarithmic bin prescription. The calculated depths are 0.700597 and 0.770106 using their cosmology (h = 0.7, Ωm = 0.27, lens z = 0.224). These are β values. Eq. 6 requires dividing by β∞ for relative efficiencies. Table 4 gives 20.0 ± 0.4 galaxies per square arcminute and a magnitude slope of 0.14 ± 0.04. Multiplication of the slope and error by 2.5 recovers α = 0.35 ± 0.10. These summaries do not uniquely specify the 2025 calibration bounds.

Section V.2 places both TNG source populations at z = 1.2, with 20 galaxies per square arcminute, α = 0 and a shear moment ratio of one. The binding check verifies the fixed calibration midpoints and weak grid of the synthetic example against this geometry. The resulting far-source surface density is 35.856259 in 10¹⁴ h M☉/Mpc².

### TNG300-1 map width

[Eq. 39](https://arxiv.org/html/2505.04694v2#S5.E39) gives a full width of `2 asin((1 + z) × 10 Mpc / χ(z))`. At the printed z = 0.21 this spans 548.3075 intervals of 0.00005 rad. Inverting the [snapshot 83 lookback time](https://www.tng-project.org/data/downloads/TNG300-1/) of 2.665 Gyr in the same cosmology gives an estimated z = 0.214410. This spans 539.5968 intervals. Rounding to 540 and adding one recovers the reported 541 samples per side. The estimate illustrates sensitivity to rounding. The exact snapshot redshift and pixel assignment still require confirmation. All radial checks above retain z = 0.21.

## A2261 aperture check

Section VI.2 reports marginal central values M200c = 17.1 × 10¹⁴ M☉/h and c200c = 3.43. Equating the mean density to 200 times the critical density at the cluster gives R200c = 1.801015 Mpc/h, consistent with the published 1.80 ± 0.14 Mpc/h.

For each radius R the calculation adds the enclosed sphere to the two polar caps of each outer shell at radius r. The caps occupy the fraction `1 - sqrt(1 - (R/r)^2)`. Integrating to infinity with the substitution `t = R/r` gives the untruncated projected NFW mass. The binding check sums its disk and ring mean convergences times their physical areas and the reported critical surface density of 34.2 in 10¹⁴ h M☉/Mpc².

| Angle (arcsec) | R (Mpc/h) | CLASH (10¹⁴ M☉/h) | NFW (10¹⁴ M☉/h) | (NFW - CLASH) / quoted error |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 0.025258 | 0.1337 ± 0.0217 | 0.089569 | -2.0337 |
| 20 | 0.050517 | 0.3353 ± 0.0483 | 0.282757 | -1.0878 |
| 30 | 0.075775 | 0.5369 ± 0.0882 | 0.538934 | 0.0231 |
| 40 | 0.101034 | 0.7294 ± 0.1288 | 0.838488 | 0.8470 |

The innermost aperture has the largest shortfall. These signed differences omit halo parameter uncertainty, aperture correlations and the covariance terms of Eq. 41. They have no joint significance interpretation. Combining marginal central values need not give the best fitting joint parameter pair.

## Original inputs still missing

The [2025 journal article](https://doi.org/10.3847/1538-4357/aded91) and [preprint](https://arxiv.org/html/2505.04694v2) describe proprietary software in the acknowledgments. Neither provided a separate data availability statement identifying downloadable input vectors. Appendices B and C show figures. No points were extracted from them. The [synthetic examples](../testdata/README.md) remain separate.

| Analysis | Missing numerical inputs |
| --- | --- |
| A2261, Section VI.1 | Ten Subaru reduced shear and ten magnification count measurements with errors, confirmation of the 2025 grid and calibration bounds, and eight HeCS caustic amplitudes with radii and errors over 2 to 5 Mpc/h. The four published apertures alone cannot specify a joint profile. |
| TNG300-1, Section V | Original X, Y and Z projected maps, true convergence vectors, noise realizations and binned synthetic measurements with errors for FoF 3 at z near 0.21. |

## Independent reconstruction options

* [MAST CLASH](https://stdatu.stsci.edu/prepds/clash/) provides HST imaging and lens models for Abell 2261. Subaru source selection, redshift weights and masking still require separate calibration. Rines et al. (2013), [VizieR J/ApJ/767/15](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/767/15), provides HeCS spectroscopy. Reconstructing the velocity envelope requires the cluster center, tracer selection and caustic estimation.
* [Mistele et al. (2025)](https://arxiv.org/abs/2506.13716v2), arXiv 2506.13716v2, Section 2.1, use CLASH shear in another reconstruction. [Zenodo record 15476959](https://zenodo.org/records/15476959) lists `abell2261.csv` and mass and density correlation files. The listing was visible. Both the direct CSV download and the Zenodo API file endpoint returned HTTP 403. These derived profiles cannot stand in for the original CLUMI+ observables.
* The [IllustrisTNG TNG300-1 snapshot index](https://www.tng-project.org/data/downloads/TNG300-1/) lists snapshot 83 at z = 0.21. Confirm the halo identity against M200c = 3.57 × 10¹⁴ M☉/h before using it. The anonymous [FoF 3 API request](https://www.tng-project.org/api/TNG300-1/snapshots/83/halos/3/) returned HTTP 403. The full snapshot is 1.5 TB and the group catalogue is 13.4 GB. A reconstruction needs all four matter species within a 20 physical Mpc cube centered on the brightest cluster galaxy, including surrounding structure outside the FoF group. Section V.1 selects Subfind tracers above 10⁸ M☉ in stellar mass. Recreating the three projections would constitute a separate simulation analysis.

## Radial comparison with supplied data

Install the [Python binding](../bindings/python/README.md). The following examples use only the synthetic profiles. Running without arguments selects the same weak profile and matched truth as the second command.

```sh
python3 examples/compare.py --check testdata/full.json
python3 examples/compare.py testdata/weak.json --truth testdata/weak-truth.json
```

Replace the paths with a [calibrated JSON or FITS profile](architecture.md#profile) and optional [truth JSON](../testdata/weak-truth.json). Use a unique source string identifying the run, halo, projection and realization. Both files must agree on source, kind, physical edges and far-source surface density (`sigma`). Truth supplies one independent `kappa` per edge, starting with the central disk, on precisely that grid. Check provenance, units and final velocity errors separately. Metadata alone cannot establish independence.

`--check` validates the supplied inputs without sampling. Missing or inconsistent channels and mismatched truth fail validation. Without supplied truth a custom profile supports fitting and precision ratios only. With truth, the two fits report Eq. 40 accuracy δ and uncertainty Δ. Each divides by the sum of true convergences. Numerators are the sum of absolute errors and sum of posterior standard deviations, respectively. Inspect R-hat and bulk effective sample size before interpreting the ratios or scores.

[Section V.6](https://arxiv.org/html/2505.04694v2#S5.SS6) reports joint and lensing-only δ of 0.171 and 0.192 for X, 0.133 and 0.143 for Y, and 0.116 and 0.129 for Z. The bundled smooth halo differs from all three realizations. The reported scores cannot validate fits to that substitute.

## Reference quantities to request

A fixed X projection with the 11 true convergence components, bin edges, calibration, ten measurements per channel and uncertainties would allow an Eq. 40 comparison. For A2261 the priorities are the calibrated radial vectors, the treatment of the 20% velocity projection scatter, the fitted convergence and the three Eq. 41 covariance matrices. A fixed parameter vector with aperture masses, spherical masses, potentials, amplitudes and per-channel likelihoods would help distinguish integration conventions from sampling differences.
