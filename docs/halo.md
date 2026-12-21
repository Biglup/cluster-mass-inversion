# Spherical halo fits

A radial inversion estimates the mean convergence in a central disk and successive annuli. A spherical Navarro-Frenk-White (NFW) fit summarizes those measurements with a three-dimensional mass and concentration. Use the reconstructed profile once. Reusing any observations from the inversion as independent constraints would count them twice.

The [C11 halo API](../lib/include/cmi/halo.h) implements these operations. Python calls it through CFFI. TypeScript runs the same code in WebAssembly in a browser or Node. The fit runs locally in each environment.

| Operation | C | Python (`cmi.halo`) | TypeScript |
| --- | --- | --- | --- |
| Density and enclosed mass | `cmi_nfw_profile` | `nfw_profile` | `nfwProfile` |
| Disk and ring means | `cmi_nfw_kappa` | `nfw_kappa` | `nfwKappa` |
| Total convergence covariance | `cmi_compose_covariance` | `compose_covariance` | `composeCovariance` |
| Conditional least squares | `cmi_fit_nfw` | `fit_nfw` | `fitNfw` |
| Joint log-uniform posterior | `cmi_nfw_posterior` | `nfw_posterior` | `nfwPosterior` |

## Convergence covariance

[Umetsu et al., equations 36 and 41](https://arxiv.org/html/2505.04694v2#S6.E41) distinguish three contributions to the covariance of the profile.

| Term | Meaning | Source |
| --- | --- | --- |
| Statistical | Posterior covariance of the reconstructed convergence | The leading K by K block from Python `fit` or the convergence covariance from TypeScript `fit` |
| Large-scale structure | Uncorrelated matter along the line of sight | Caller-supplied `lss` |
| Intrinsic | Scatter at fixed halo mass, including variations in projection | Caller-supplied `intrinsic` |

See [source spectra and profile scatter](scatter.md) to compute `lss` and `intrinsic` from scientific inputs.

For K outer edges, each additional matrix has shape K by K in dimensionless convergence squared. Use the same bins, order and source normalization as the inversion. A line of sight uncorrelated with the halo can still introduce correlations between annuli.

`compose_covariance(result, lss=lss, intrinsic=intrinsic)` adds the three terms. The statistical block starts at `kappa_0` and ends at `kappa_(K-1)`. It marginalizes over the remaining fitted parameters, including any exterior convergence. The sum assumes no cross covariance between contributions. Check that no source of scatter appears twice. Explicit zero matrices omit those contributions and require a scientific justification.

Each matrix must be finite, symmetric to relative tolerance 10⁻¹² and positive semidefinite, including any nuisance parameters. A zero variance requires a zero row and column. The fit requires a positive definite sum. To reject numerically singular inputs, the solver checks the correlation matrix after subtracting 32 K times double precision machine epsilon from its diagonal. Whitening uses the original covariance without regularization.

## Physical scales

Use physical distances at the lens redshift and the same dimensionless Hubble parameter h throughout. Pass plain numeric values after converting units.

| Quantity | Unit | Accepted range |
| --- | --- | --- |
| Spherical radius or strictly increasing outer edges | Mpc/h | [1e-12, 20) |
| `rho_critical`, critical volume density at the lens | 10^14 h² solar masses/Mpc³ | [0.001, 10] |
| `sigma_critical`, lensing critical surface density for the reconstructed convergence | 10^14 h solar masses/Mpc² | [0.001, 10^8] |
| `mass_200c`, mass within the overdensity sphere | 10^14 solar masses/h | [1, 100] |
| `concentration_200c`, overdensity radius divided by scale radius | Dimensionless | [0.1, 10] |

The density ranges are broad checks for unit mistakes. They cannot verify the cosmology. Compute the critical volume density as 3 H(z)² / (8 pi G). For a density expressed in solar masses/Mpc³, divide by 10^14 h². Use the profile's `sigma` for the surface density, preserving its reference source distance. Applying a source efficiency again would rescale the mass.

## Projection and fit

The spherical density is proportional to 1 / [x (1 + x)²], with x the radius divided by the scale radius. The sphere of radius R200c encloses the specified mass at mean density 200 times the critical volume density. This fixes the density normalization. The spherical profile reports `density` and `enclosed_mass` at the supplied radius, in the same units as the critical volume density and halo mass respectively. It also gives `radius_200c` and `scale_radius` in physical Mpc/h. The projection extends along the entire line of sight, including matter outside R200c.

`nfw_kappa` uses the [projected NFW profile of Wright and Brainerd, equations 11 and 13](https://arxiv.org/pdf/astro-ph/9908213#page=5). The first edge bounds a disk starting at zero. Each following ring uses the difference of the two enclosed cylindrical masses divided by the ring area and critical surface density. The calculation uses a logarithmic rearrangement near zero and a series near the scale radius. For a fractional width below 0.00001, the local surface density at the midpoint avoids subtracting nearly equal masses.

Projection accepts more bins than fitting. The C and Python interfaces accept a positive count representable as a C `int`. WebAssembly accepts up to 8192 outer edges. Covariance composition accepts 1 to 64 bins. Fitting requires 3 to 64 bins with reconstructed convergence in [0, 5].

For a lower triangular Cholesky factor L of the fixed total covariance, the solver computes `whitened_residuals` by solving L w = observed convergence minus model convergence. Their squared norm is `chi2`. This objective assumes Gaussian residuals.

The solver starts at mass 10 and concentration 4 and varies their logarithms within the [section VI.2 bounds](https://arxiv.org/html/2505.04694v2#S6.SS2). It estimates derivatives by bounded finite differences and takes damped Gauss-Newton steps. A rejected step increases the damping. The solver accepts only a smaller residual norm and stops when both coordinates satisfy a first-order test along feasible directions. It allows up to 200 iterations and 24 trials per step. A successful fit can be a local minimum.

## Using the C API

This example uses three illustrative measurements and separate statistical, large-scale structure and intrinsic covariances. All matrices are row-major. The statistical covariance can have P rows and columns, with K ≤ P ≤ `CMI_MAX_PARAMETERS` (71). The convergence parameters must come first. Allocate separate output buffers with capacities in doubles.

```c
#include <cmi/cmi.h>
#include <stdio.h>

/** Fit a central disk and two annuli with correlated convergence errors. */
int
main(void)
{
  const double edges[] = { 0.1, 0.3, 1.0 };
  const double observed[] = { 0.45, 0.25, 0.08 };
  const double statistical[] = { 4.e-4, 0., 0., 0., 2.e-4, 0., 0., 0., 1.e-4 };
  const double lss[] = { 2.e-5, 1.e-5, 0., 1.e-5, 2.e-5, 1.e-5, 0., 1.e-5, 2.e-5 };
  const double intrinsic[] = { 1.e-4, 0., 0., 0., 5.e-5, 0., 0., 0., 1.e-5 };
  double total[9];
  cmi_nfw_fit_t halo;
  int status = cmi_compose_covariance(statistical, 3, lss, intrinsic, 3, total, 9);
  if (status == CMI_OK)
  {
    status = cmi_fit_nfw(edges, observed, 3, 0.004, 35., total, &halo);
  }
  if (status != CMI_OK)
  {
    return 1;
  }
  printf("M200c %.6g  c200c %.6g  chi2 %.6g\n", halo.mass_200c, halo.concentration_200c, halo.chi2);
  enum { N = 256 };
  static double weights[N * N];
  cmi_nfw_posterior_t posterior;
  status = cmi_nfw_posterior(edges, observed, 3, 0.004, 35., total, N, weights, N * N, &posterior);
  if (status != CMI_OK)
  {
    return 1;
  }
  printf("M500c median %.6g\n", posterior.mass_500c[1]);
  return 0;
}
```

Link against `cmi::cmi`. Read outputs only after `CMI_OK`. Invalid inputs return `CMI_INVALID`, short output buffers return `CMI_CAPACITY`, and numerical failures including lack of convergence return `CMI_NUMERIC`. Only the first K entries of each result vector are defined for this fit.

## Using an inversion result

Python takes the named covariance returned by `cmi.fit`. TypeScript accepts either the lensing or the joint result from `fit`. Both bindings require explicit `lss` and `intrinsic` matrices and return the combined `covariance` alongside the fit. The Python example uses the weak synthetic lens at z = 0.21. The two diagonal terms illustrate the API only. Use a calibrated [scatter model](scatter.md) for inference.

```python
import numpy as np
from cmi import fit, load
from cmi.cosmology import distances
from cmi.halo import fit_nfw

profile = load('testdata/weak.json')
result = fit(profile)
rho_critical = distances(0.21)['rho_critical']
bins = len(profile['edges'])
lss = np.eye(bins) * 0.002**2
intrinsic = np.eye(bins) * 0.003**2
halo = fit_nfw(result, profile['edges'], rho_critical=rho_critical,
               sigma_critical=profile['sigma'], lss=lss, intrinsic=intrinsic)
print(halo['mass_200c'], halo['concentration_200c'], halo['radius_200c'])
print(halo['chi2'], halo['dof'], halo['active_bounds'])
```

In TypeScript, the [binding example](../bindings/typescript/README.md#fit-a-spherical-halo) passes the same inputs to the optimizer.

## Interpreting the result

The returned `radius_200c` is in physical Mpc/h. The fitted `kappa` and `whitened_residuals` follow the input radial order. The `evaluations` count includes trial and derivative projections. The nominal `dof` is K minus two. The two `active_bounds` values refer to mass and concentration in that order. A value of -1, 0 or +1 indicates a lower bound, interior solution or upper bound, respectively. An active bound limits the interpretation of the nominal degrees of freedom.

This is a conditional least-squares estimate. Use the separate grid calculation below for marginalized intervals. Both procedures condition on the same chosen covariance. Neither propagates uncertainty in the covariance model itself.

## Marginalized halo intervals

Use the [section VI.2 priors](https://arxiv.org/html/2505.04694v2#S6.SS2) with the same measurements and fixed total covariance as the fit. The independent uniform coordinates are log10 M200c in [0, 2] in the mass units above and log10 c200c in [-1, 1]. The posterior integrates over both coordinates. It requires no starting point or fitted minimum. Continue with the Python measurements above.

```python
from cmi.halo import nfw_posterior

halo = nfw_posterior(result, profile['edges'], rho_critical=rho_critical,
                     sigma_critical=profile['sigma'], lss=lss, intrinsic=intrinsic,
                     grid_size=256)
print(halo['mass_500c'], halo['radius_500c'])
print(halo['enclosed_mass'][-1], halo['projected_mass'][-1])
mass_probability = halo['weights'].sum(axis=1)
```

For an independent TypeScript calculation, the following uses the same three illustrative measurements and covariances as the C example.

```ts
import { nfwPosterior } from '@biglup/cluster-mass-inversion';

const result = {
  kappa: [0.45, 0.25, 0.08],
  covariance: [[4e-4, 0, 0], [0, 2e-4, 0], [0, 0, 1e-4]],
};
const posterior = await nfwPosterior(result, [0.1, 0.3, 1.0], {
  rhoCritical: 0.004, sigmaCritical: 35, gridSize: 256,
  lss: [[2e-5, 1e-5, 0], [1e-5, 2e-5, 1e-5], [0, 1e-5, 2e-5]],
  intrinsic: [[1e-4, 0, 0], [0, 5e-5, 0], [0, 0, 1e-5]],
});
console.log(posterior.mass_500c, posterior.radius_500c, posterior.edge_probability);
```

C callers supply the same six inputs as `cmi_fit_nfw` followed by the grid size N, a separate buffer for N squared doubles, its capacity and a result pointer. Large buffers can use static storage as shown above.

Every interval gives the weighted 16th, 50th and 84th percentiles. For each joint grid point the mean density within R500c equals 500 times the critical density. Writing x = R500c / R200c, the solver bisects the spherical NFW mass relation M(<x R200c) / M200c = 2.5 x³. This fraction depends only on concentration and applies at each mass in the column. The radius percentiles at either overdensity follow by monotone conversion of the corresponding mass percentiles. The spherical `enclosed_mass` and cylindrical `projected_mass` bands are pointwise intervals at each physical outer edge. The cylinder extends over the entire line of sight. Medians of different quantities can describe different grid points.

### Checking grid resolution

Both bindings default to N = 256 and accept integers from 32 through 512. Midpoints have spacing 2/N dex. The normalized `weights` are an N by N probability matrix in Python and a flat row-major buffer in C and TypeScript. At row i and column j, starting from zero, the mass is 100^((i + 0.5)/N) and the concentration is 0.1 times 100^((j + 0.5)/N). Sum over columns for the mass marginal and over rows for the concentration marginal. The likelihood calculation subtracts the largest log likelihood before exponentiating.

| Diagnostic | Meaning |
| --- | --- |
| `grid_size` | Number of cells per logarithmic coordinate |
| `log_normalization` | Natural log of the prior average of exp(-chi2/2), omitting the Gaussian covariance prefactor |
| `edge_probability` | Probability in the first and last mass rows, followed by the first and last concentration columns |
| `effective_cells` | Reciprocal sum of squared probabilities, equal to N squared for a uniform grid |
| `peak_fraction` | Larger of the sum of row maxima and sum of column maxima, sensitive to narrow correlated ridges |

The calculation fails with `CMI_NUMERIC`, Python `ArithmeticError` or TypeScript `RangeError` if the grid has fewer than 32 effective cells or the average conditional peak probability in either direction exceeds 0.25. These checks flag severe undersampling. Check convergence separately by increasing N and comparing the intervals and log normalization. Percentiles are discrete grid values. Large edge probabilities warrant examining sensitivity to the adopted prior limits. A posterior that remains unresolved at N = 512 needs finer integration before interpretation.
