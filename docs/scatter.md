# Convergence covariance from source spectra and profile scatter

[Equation 41 of Umetsu et al. (2025)](https://arxiv.org/pdf/2505.04694v2#page=17) adds statistical covariance, cosmic noise from unrelated structures along the line of sight and intrinsic variation at fixed halo mass. The last two matrices can be computed separately and passed to [covariance composition or a halo fit](halo.md). All three use the same radial order and far-background convergence normalization. This sum assumes independent contributions and excludes the separate systematic term of the earlier CLASH analysis.

| Contribution | [C](../lib/include/cmi/halo/scatter.h) | Python (`cmi.scatter`) | TypeScript |
| --- | --- | --- | --- |
| Cosmic noise | `cmi_lss_covariance` | `lss_covariance` | `lssCovariance` |
| Diagonal intrinsic scatter | `cmi_intrinsic_covariance` | `intrinsic_covariance` | `intrinsicCovariance` |

Each returns a symmetric K by K matrix in dimensionless convergence squared, with 1 to 64 bins. Native callers provide a separate row-major buffer of at least K squared doubles and read it only after `CMI_OK`.

## Angular power and windows

Use the outer angular radii in radians. For physical projected edges in Mpc/h, divide by the lens [angular diameter distance](cosmology.md) in Mpc/h. The first bin is a disk. Each following bin spans the previous edge to the current one. The windows assume uniform area weighting and circular coverage on the flat sky. A masked or differently weighted measurement may need a different window.

For a bin with radii $a < b$, put $x = \ell a$ and $y = \ell b$. The area average of $J_0$ and the resulting covariance follow [Umetsu et al. (2016), equations 21 and 22](https://arxiv.org/pdf/1507.04385#page=8).

$$
W_i(\ell) = \frac{2[y J_1(y) - x J_1(x)]}{y^2-x^2},
\qquad
C^{\rm lss}_{ij} = \int_{\ell_{\min}}^{\ell_{\max}} \frac{\ell\,d\ell}{2\pi}
C^{\kappa\kappa}_{p_i p_j}(\ell) W_i(\ell) W_j(\ell).
$$

For the disk, $a=0$ and $W=2J_1(y)/y$. Every window tends to one at zero multipole. The indices $p_i,p_j$ select the source populations for the two bins. Supply angular convergence power $C_\ell$ in the convention above, with angles in radians. Convert any $\ell(\ell+1)C_\ell/(2\pi)$ values first. A three-dimensional matter spectrum requires a separate projection with the appropriate source kernels.

* With one population, supply its auto spectrum as `power`.
* With two populations, supply the outer auto spectrum as `power`, the inner auto spectrum as `inner_power` and the signed cross spectrum as `cross_power`. The first `inner_bins` entries, including the disk, use the inner population. Both groups must have at least one bin. This can represent inner HST constraints and outer weak lensing. The split depends on the observations.
* Use a common reference plane for every pair. If each measured field is divided by a lens efficiency $w_p$ to estimate far-background convergence, divide its pair spectrum by $w_p w_q$ once. Retain the [distinct source kernels](https://arxiv.org/pdf/astro-ph/0311104) when computing the original pair spectra. The routines supply no cosmology or source distributions.

Each auto spectrum must be nonnegative. At every node the magnitude of the cross power must be at most the geometric mean of the auto powers. Linear interpolation of all spectra on a common grid preserves positive semidefiniteness. The covariance integral uses positive weights and can be singular.

## Intrinsic profile variation

For nonnegative representative convergence $s$ and an explicit nonnegative fractional standard deviation $f$, the approximation is

$$
C^{\rm int}_{ij} = \delta_{ij} (f s_i)^2.
$$

[Umetsu et al. (2016), equation 23 and footnote 19](https://arxiv.org/pdf/1507.04385#page=8) used a maximum-likelihood profile and $f \simeq 0.2$ for massive CLASH clusters near $M_{200c}=10^{15}$ solar masses/h in the one-halo regime, roughly inside $r_{200m}$. The `fit` biweight is a different estimator. Record the choice of representative profile and fraction. Neither is inferred here.

This approximation discards correlations across radii and can underestimate parameter uncertainties as the binning changes. When fitting concentration and mass together, exclude any scatter already explained by their variation. A fixed fraction cannot separate that contribution. For correlated scatter, use a calibrated covariance such as a suitable adaptation of [Gruen et al. (2015)](https://arxiv.org/abs/1501.01632), taking care to count uncorrelated line-of-sight structure only once.

## Using the matrices

The two examples below use illustrative spectra and a fractional scatter of 0.2. The Python example combines a single source population with the weak synthetic inversion. It uses the biweight profile only to demonstrate the inputs.

```python
import numpy as np
from cmi import fit, load
from cmi.cosmology import distances
from cmi.halo import compose_covariance
from cmi.scatter import intrinsic_covariance, lss_covariance

profile = load('testdata/weak.json')
geometry = distances(0.21)
result = fit(profile)
ell = [10, 100, 1000, 10000]
power = [1e-8, 1e-9, 1e-10, 1e-12]
theta = np.asarray(profile['edges']) / geometry['angular_diameter']
lss = lss_covariance(theta, ell, power)
intrinsic = intrinsic_covariance(result['kappa'], fraction=0.2)
total = compose_covariance(result, lss=lss, intrinsic=intrinsic)
```

For two populations, add `inner_bins`, `inner_power` and `cross_power` as Python keyword arguments. TypeScript takes these in an optional fourth argument.

```ts
import { intrinsicCovariance, lssCovariance } from '@biglup/cluster-mass-inversion';

const theta = [0.0002, 0.0005, 0.001];
const ell = [10, 100, 1000, 10000];
const power = [1e-8, 1e-9, 1e-10, 1e-12];
const innerPower = power.map(x => 2 * x);
const crossPower = power.map(x => 0.8 * x);
const innerBins = 1;
const lss = await lssCovariance(theta, ell, power, { innerBins, innerPower, crossPower });
const intrinsic = await intrinsicCovariance([0.45, 0.25, 0.08], 0.2);
```

In C, a single population uses `inner_bins = 0` and two null optional spectra. With two populations all three spectral arrays have `samples` elements.

## Numerical limits

Use 2 to 8192 strictly increasing multipoles between zero and $10^8$. Outer angles must lie in $[10^{-9},0.1]$ radians and each bin must be at least 1% as wide as its outer radius to limit cancellation. The maximum product $\ell_{\max}\theta_{\max}$ is 10000. For an outer radius of 20 arcminutes this permits multipoles up to about 1.72 million.

Only the tabulated interval contributes. The integrator interpolates linearly in multipole and power. Eight-point Gauss-Legendre panels limit the phase change at the largest radius to two radians per panel. They resolve oscillations of the window but cannot recover missing spectral features or tails. Refine the input grid and extend its endpoints to check convergence before interpreting results. If the limits prevent this, supply a separately computed covariance.

The disk calculation uses a series below argument 1, [backward recurrence](https://dlmf.nist.gov/10.74#iv) from order 60 below 20 and [Hankel's expansion](https://dlmf.nist.gov/10.17#i) through order 20 above that boundary. [Independent numerical checks](../bindings/python/tests/scatter.py) compare signed window values with SciPy and both bindings with adaptive quadrature. These checks concern the supplied mathematical model. Reproducing a published cluster covariance would also require the original spectra, radial selection and intrinsic calibration.
