# Spherical halo fits

A radial inversion estimates the mean convergence in a central disk and successive annuli. A spherical Navarro-Frenk-White (NFW) fit summarizes those measurements with a three-dimensional mass and concentration. Use the reconstructed profile once. Reusing any observations from the inversion as independent constraints would count them twice.

## Convergence covariance

[Umetsu et al., equations 36 and 41](https://arxiv.org/html/2505.04694v2#S6.E41) distinguish three contributions to the covariance of the profile.

| Term | Meaning | Source |
| --- | --- | --- |
| Statistical | Posterior covariance of the reconstructed convergence | The first K rows and columns of the covariance from `cmi.fit` |
| Large-scale structure | Uncorrelated matter along the line of sight | Caller-supplied `lss` |
| Intrinsic | Scatter at fixed halo mass, including variations in projection | Caller-supplied `intrinsic` |

For K outer edges, each additional matrix has shape K by K in dimensionless convergence squared. Use the same bins, order and source normalization as the inversion. A line of sight uncorrelated with the halo can still introduce correlations between annuli.

`compose_covariance(result, lss=lss, intrinsic=intrinsic)` adds the three terms. The statistical block starts at `kappa_0` and ends at `kappa_(K-1)`. It marginalizes over the remaining fitted parameters, including any exterior convergence. The sum assumes no cross covariance between contributions. Check that no source of scatter appears twice. Explicit zero matrices omit those contributions and require a scientific justification.

Each matrix must be finite, symmetric and positive semidefinite. The fit requires a positive definite sum so the residuals can be whitened without regularization.

## Physical scales

Use physical distances at the lens redshift and the same dimensionless Hubble parameter h throughout. Pass plain numeric values after converting units.

| Quantity | Unit | Accepted range |
| --- | --- | --- |
| Outer edges, strictly increasing | Mpc/h | [1e-12, 20) |
| `rho_critical`, critical volume density at the lens | 10^14 h² solar masses/Mpc³ | [0.001, 10] |
| `sigma_critical`, lensing critical surface density for the reconstructed convergence | 10^14 h solar masses/Mpc² | [0.001, 10^8] |
| `mass_200c`, mass within the overdensity sphere | 10^14 solar masses/h | [1, 100] |
| `concentration_200c`, overdensity radius divided by scale radius | Dimensionless | [0.1, 10] |

The density ranges are broad checks for unit mistakes. They cannot verify the cosmology. Compute the critical volume density as 3 H(z)² / (8 pi G). For a density expressed in solar masses/Mpc³, divide by 10^14 h². Use the profile's `sigma` for the surface density, preserving its reference source distance. Applying a source efficiency again would rescale the mass.

## Projection and fit

The spherical density is proportional to 1 / [x (1 + x)²], with x the radius divided by the scale radius. The sphere of radius R200c encloses the specified mass at mean density 200 times the critical volume density. This fixes the density normalization. The projection extends along the entire line of sight, including matter outside R200c.

`nfw_kappa` uses the [projected NFW profile of Wright and Brainerd, equations 11 and 13](https://arxiv.org/pdf/astro-ph/9908213#page=5). The first edge bounds a disk starting at zero. Each following ring uses the difference of the two enclosed cylindrical masses divided by the ring area and critical surface density. The calculation uses a logarithmic rearrangement near zero and a series near the scale radius. For a fractional width below 0.00001, the local surface density at the midpoint avoids subtracting nearly equal masses.

Given a profile, its inversion result and both extra covariances, fit all K bins together.

```python
from cmi.halo import fit_nfw

halo = fit_nfw(result, profile['edges'], rho_critical=rho_critical,
               sigma_critical=profile['sigma'], lss=lss, intrinsic=intrinsic)
print(halo['mass_200c'], halo['concentration_200c'], halo['radius_200c'])
print(halo['chi2'], halo['dof'], halo['active_bounds'])
```

The fit requires at least three bins. It treats the total covariance as fixed and the residuals as Gaussian. For a lower triangular Cholesky factor L of the total covariance, solving L w = observed convergence minus model convergence gives `whitened_residuals`. Their squared norm is `chi2`. The optimizer starts at mass 10 and concentration 4 and varies both logarithms within the [section VI.2 bounds](https://arxiv.org/html/2505.04694v2#S6.SS2).

The returned `radius_200c` is in physical Mpc/h. The result also contains the model `kappa`, total `covariance`, number of function `evaluations` and nominal `dof` of K minus two. The two `active_bounds` values refer to mass and concentration in that order. A value of -1 or +1 indicates a lower or upper bound, respectively. An active bound limits the interpretation of the nominal degrees of freedom.

This is a conditional least-squares estimate. It supplies neither marginalized posterior intervals nor models for the two extra covariance terms. Reproducing the A2261 analysis would require its reconstructed profile, covariance inputs and posterior inference.
