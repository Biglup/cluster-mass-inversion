# A2261 aperture comparison

The [reference calculation](../examples/reference_data.py) compares four Hubble Space Telescope aperture masses with the projection of a spherical Navarro-Frenk-White (NFW) halo. The mass and concentration come from a fit that already used these apertures. The calculation checks units, geometry and projection. It cannot independently validate the fit or recover the CLUMI+ posterior.

Run the example with NumPy, SciPy and Astropy. The [numerical checks](../bindings/python/tests/reference_data.py) also compare against `cmi.halo.nfw_kappa` when the [Python binding](../bindings/python/README.md) is installed. Both commands work offline.

```sh
python3 examples/reference_data.py
python3 bindings/python/tests/reference_data.py -v
```

## Inputs and units

1. Retrieve Umetsu et al. (2016), *ApJ* 821, 116, DOI 10.3847/0004-637X/821/2/116, arXiv 1507.04385v4. In Table 1 on page 4, select the Abell 2261 row and the last four mass and error pairs under M2D. Note d defines cumulative cylindrical masses. The preceding temperature and Einstein radius columns do not enter the calculation. To check the transcription, run `pdftotext -f 4 -l 4 -layout 1507.04385v4.pdf -` and compare with `MASS_H70` and `ERROR_H70`. The reference PDF had SHA-256 `317abf5549022c28774a4393ebab7e11fd590b9699a2d57ee4da3282ae2b21de`.
2. Convert both masses and errors from 10¹³ M☉/h₇₀ to [profile units](architecture.md) of 10¹⁴ M☉/h. Since h₇₀ = H₀/70 = h/0.7, the numerical multiplier is 0.1 × 0.7 = 0.07.
3. Use Umetsu, Pizzardo, Diaferio and Geller (2025), DOI 10.3847/1538-4357/aded91, arXiv 2505.04694v2, Sections I and VI. Use z = 0.225 for this comparison. The 2016 table lists z = 0.224. Convert the angles to physical Mpc/h using h times the angular diameter distance in Mpc times the angle in radians. The flat matter and cosmological constant model has h = 0.6774 and Ωm = 0.3089.

## Numerical check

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

The 2025 article and preprint describe proprietary software in the acknowledgments. Neither provided a separate data availability statement identifying downloadable input vectors. Appendices B and C show figures. No points were extracted from them. The [synthetic examples](../testdata/README.md) remain separate.

| Analysis | Missing numerical inputs |
| --- | --- |
| A2261, Section VI.1 | Ten Subaru reduced shear and ten magnification count measurements over 0.9 to 16 arcmin, their exact edges, errors and calibration, and eight HeCS caustic amplitudes with radii and errors over 2 to 5 Mpc/h. The four published apertures alone cannot specify a joint profile. |
| TNG300-1, Section V | Original X, Y and Z projected maps, true convergence vectors, noise realizations and binned synthetic measurements with errors for FoF 3 at z near 0.21. |

## Independent reconstruction options

* MAST CLASH provides HST imaging and lens models for Abell 2261. Subaru source selection, redshift weights and masking still require separate calibration. Rines et al. (2013), VizieR J/ApJ/767/15, provides HeCS spectroscopy. Reconstructing the velocity envelope requires the cluster center, tracer selection and caustic estimation.
* Mistele et al. (2025), arXiv 2506.13716v2, Section 2.1, use CLASH shear in another reconstruction. Zenodo record 15476959 lists `abell2261.csv` and mass and density correlation files. The listing was visible but the file download returned HTTP 403. These derived profiles cannot stand in for the original CLUMI+ observables.
* The IllustrisTNG TNG300-1 snapshot index lists snapshot 83 at z = 0.21. Confirm the halo identity against M200c = 3.57 × 10¹⁴ M☉/h before using it. The API requires a key. A reconstruction needs all four matter species within a 20 physical Mpc cube centered on the brightest cluster galaxy, including surrounding structure outside the FoF group. Section V.1 selects Subfind tracers above 10⁸ M☉ in stellar mass. Recreating the three projections would constitute a separate simulation analysis.

## Reference quantities to request

A fixed X projection with the 11 true convergence components, bin edges, calibration, ten measurements per channel and uncertainties would allow an Eq. 40 comparison. For A2261 the priorities are the calibrated radial vectors, the treatment of the 20% velocity projection scatter, the fitted convergence and the three Eq. 41 covariance matrices. A fixed parameter vector with aperture masses, spherical masses, potentials, amplitudes and per-channel likelihoods would help distinguish integration conventions from sampling differences.
