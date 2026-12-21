# Annular lensing and the outer boundary

The [forward model](../lib/src/model.c) uses the discrete estimator in [Appendix A, equations A1 to A4](https://arxiv.org/html/2505.04694v2#A1.SS1) by default. Set [`CMI_EXACT_ANNULI`](../lib/include/cmi/simple/flags.h) for direct area integration of a piecewise constant convergence profile. The flag changes both the projected mass at each edge and the mean convergence used for weak lensing. It leaves the dynamical response matrices unchanged.

## Lensing inside the field

Let $a$ and $b$ be consecutive physical radii, $0 < a < b$, and let $k$ be the convergence in that ring. Both conventions evaluate the weak observables at the area-weighted radius

$$
t = \frac{2(a^2 + ab + b^2)}{3(a+b)}.
$$

Write $C(R) = R^2\bar\kappa(<R)$. At the first edge $R_0$, both conventions start with $C(R_0) = R_0^2\bar\kappa_0$ from the central disk. For each successive edge, update $C(b) = C(a) + wk$. The projected mass is $\pi\Sigma_{\rm cr,\infty} C(b)$.

| Convention | Ring weight $w$ | Mean convergence inside $t$ |
| --- | --- | --- |
| Default | $2(b-a)t$ | $[C(a)+C(b)]/(2t^2)$ |
| Exact annuli | $b^2-a^2$ | $[C(a)+(t^2-a^2)k]/t^2$ |

The default weight follows from the discrete logarithmic width $(b-a)/t$ in A1. Its fractional excess over the exact weight is $(b-a)^2/[3(a+b)^2]$. The excess tends to zero as the relative bin width shrinks. The default mean averages the edge integrals as in A4. The exact mean includes only the part of the ring inside $t$. Subtracting $k$ gives the contrast for both reduced shear and magnification counts.

## Dynamics beyond the last edge

[Preparation](../lib/src/prepare.c) integrates the continuous cylinder for both settings. At the last edge $B$, the boundary term $C_{\rm area}(B)$ includes the central disk and each ring weighted by $b^2-a^2$. For $R \ge B$, the projected integral used in the dynamical calculation is

$$
C_{\rm dyn}(R) = C_{\rm area}(B) +
2\kappa_{\rm ext} B^2 \frac{(R/B)^{2-q}-1}{2-q}.
$$

The exterior contribution vanishes at $R=B$. Adding it farther out follows the power law in [A6 and A7](https://arxiv.org/html/2505.04694v2#A1.SS2). The choice of a continuous boundary term is specific to this implementation. The default lensing mass at $B$ can therefore differ from the projected boundary mass used in dynamics.

The spherical mass also includes the Abel correction, with the integration truncated at 20 Mpc/h. The potential is integrated inward from the same cutoff. Predictions require $0 < q < 2$. The response grid includes both endpoints for interpolation, using $\ln(R/B)$ for the quotient at $q=2$.

## A two-bin check

The [analytical example](../lib/tests/boundaries.c) uses edges 0.3 and 0.7 Mpc/h, central convergence 0.25, ring convergence 0.15 and a nonzero exterior with $\kappa_{\rm ext}=0.001$ and $q=1.3$. Here $t=79/150$ Mpc/h. The discrete ring weight is $158/375$ and the exact weight is $2/5$ in squared radius units. The corresponding edge integrals are 0.0857 and 0.0825. Changing only the flag leaves spherical mass and velocity amplitude identical for this fixed parameter vector.

Setting both convergences to 0.15 gives zero shear under exact integration. Setting the exterior normalization to zero instead leaves the lensing observables unchanged. Outside the last edge the spherical mass then equals the continuous projected boundary mass, providing an independent check of the potential integral.

## Checking the sign near zero mass

The [boundary test](../lib/tests/boundaries.c) also moves the outer edge to the velocity site at 2.5 Mpc/h and sets both interior convergences to 0.1. With slope 1.01, exterior normalization 0.13851240975 and critical surface density 34.2 in [profile units](architecture.md), direct evaluation gives a small positive enclosed mass of about 0.00023214. Linear interpolation can reverse the sign near a zero. If the interpolation error bound covers zero, the solver recomputes the response at the requested slope before testing positivity. The test varies the exterior normalization by ±10⁻¹⁰ around the zero for five slopes and checks both acceptance and rejection. This safeguard applies to the sign at a site. It leaves the differences between neighboring masses unconstrained.
