# Distances and source calibration

The C, Python and TypeScript interfaces use the same flat universe with matter and a cosmological constant. The Python and TypeScript defaults follow [Umetsu et al. (2025), Sections I and II.2](https://arxiv.org/html/2505.04694v2#S2.SS2), with Ωm = 0.3089, ΩΛ = 1 - Ωm and a reference redshift of 20000. Radiation is omitted even at the reference plane. This convention provides a lensing normalization and has limited physical meaning at early times.

## Calibrate a profile

This example uses illustrative source bins. Each weight represents the total population weight in that bin. Multiply a sampled redshift density by the corresponding bin width first.

```python
from cmi.cosmology import calibrate, distances

lens = 0.225
geometry = distances(lens)
shear = calibrate(lens, [0.1, 0.8, 1.2], [1, 4, 3])
counts = calibrate(lens, [0.7, 1.5], [3, 2])
print(geometry["rho_critical"], shear["sigma_critical"])
print(shear["w"], counts["w"], shear["fg"])
```

Use the shear population's `fg` and the common `sigma_critical` for the profile's `fg` and `sigma`. The two values of `w` estimate Wg and Wmu. Their calibration intervals require independent uncertainties. Use the same normalization for the inversion and the [halo fit](halo.md). For example, the weak synthetic fixture has lens redshift 0.21. Use `distances(0.21)["rho_critical"]` and the fixture's own `sigma` for its halo fit. The 0.225 example here illustrates the A2261 geometry.

```ts
import { calibrate, distances } from '@biglup/cluster-mass-inversion';

const geometry = await distances(0.225);
const shear = await calibrate(0.225, [0.1, 0.8, 1.2], [1, 4, 3]);
console.log(geometry.rho_critical, shear.sigma_critical, shear.w, shear.fg);
```

Both bindings accept the matter fraction as the last argument of `distances` and the fourth argument of `calibrate`. The optional fifth argument of `calibrate` selects the reference plane. Python accepts the keywords `omega_m` and `reference`. WebAssembly stores up to 4096 redshift and weight pairs per call.

Native callers include [cmi/cosmology.h](../lib/include/cmi/cosmology.h) or [cmi/cmi.h](../lib/include/cmi/cmi.h) and supply both cosmological inputs explicitly. Read the output only on `CMI_OK`.

```c
#include <cmi/cmi.h>

/** Check lens geometry and source calibration for three illustrative bins. */
int
main(void)
{
  cmi_distances_t geometry;
  cmi_calibration_t shear;
  const double sources[] = { 0.1, 0.8, 1.2 };
  const double weights[] = { 1., 4., 3. };
  int status = cmi_distances(0.225, 0.3089, &geometry);
  if (status == CMI_OK)
  {
    status = cmi_calibrate(0.225, sources, weights, 3, 0.3089, 20000., &shear);
  }
  return status == CMI_OK ? 0 : 1;
}
```

## Physical units and reference plane

Write H₀ = 100 h km/s/Mpc and E(z)² = Ωm (1 + z)³ + 1 - Ωm. The reported units absorb h. For the paper's h = 0.6774, divide the numerical distances by 0.6774 to obtain Mpc. The constants are c = 299792.458 km/s and G = 4.30091727003628 × 10⁻⁹ Mpc (km/s)² per solar mass.

| Field | Definition | Unit |
| --- | --- | --- |
| `comoving` | χ = (c/H₀) times the integral of 1/E from 0 to z, Eq. 37 | Mpc/h |
| `angular_diameter` | D = χ/(1 + z) | Mpc/h |
| `rho_critical` | 3 H₀² E(z)² / (8 π G) | 10¹⁴ h² M☉/Mpc³ |
| `sigma_critical` | c² / (4 π G D_lens β_reference), Eqs. 1 and 7 | 10¹⁴ h M☉/Mpc² |

For a source behind the lens, β = D_ls / D_s = (χ_s - χ_l) / χ_s. Sources at or in front of the lens have β = 0. Their weights remain in the total. The paper's β∞ is `beta_reference` evaluated at a finite redshift of 20000. The mathematical limit as redshift approaches infinity is different. To calculate Eq. 1 for a single source at z = 1.5, use `calibrate(0.225, [1.5], [1], reference=1.5)`. A source beyond a custom reference can have relative efficiency above one. Use a sufficiently distant reference for profiles whose calibration bounds require W at most one.

Equations 5 and 6 give the dimensionless moments. The outputs `beta` and `beta2` are the weighted means of β and β². The relative moments `w` and `w2` divide those means by β_reference and β_reference² respectively. The scatter correction `fg` is `beta2 / beta²`, bounded below by one up to rounding.

## Numerical range and checks

All redshifts must lie in [0, 20000] and Ωm in [0, 1]. Calibration requires a positive lens redshift below the reference and equal nonempty vectors of finite redshifts and nonnegative finite weights. At least one background bin must have positive weight. Without it the scatter ratio is undefined. The implementation scales the weights by their maximum before accumulating moments.

With x = 1 / √(1 + z), the distance integrand becomes 2 / √(Ωm + ΩΛ x⁶) with reversed bounds. Each interval uses eight-point Gauss-Legendre quadrature. The panel count doubles from one through 2048 until two successive estimates agree to within 10⁻¹² of the newer estimate. This stopping criterion estimates convergence without guaranteeing a global error bound. Direct integration between lens and source avoids subtracting nearly equal distances. Failed convergence or unrepresentable calibration returns `CMI_NUMERIC`. Invalid data returns `CMI_INVALID`.

The [native tests](../lib/tests/cosmology.c) cover matter-only and Lambda-only limits. The [Python comparisons](../bindings/python/tests/cosmology.py) use Astropy FlatLambdaCDM with Tcmb0 = 0, including distances to z = 20000. For A2261, [Section VI](https://arxiv.org/html/2505.04694v2#S6) uses z = 0.225. The resulting surface density is 34.16252 in profile units, 0.110% below the reported 34.2 and equal at the quoted precision. Using z = 0.224 from the [2016 CLASH table](reference-data.md) gives 34.26808, 0.199% above 34.2. This comparison checks the geometry alone.
