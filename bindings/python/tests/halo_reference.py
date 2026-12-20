# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Independent analytic NFW projection and bounded SciPy fits."""

# INCLUDES ********************************************************************

from math import atan, atanh, log, log1p, pi, sqrt

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

# CONSTANTS *******************************************************************

_MASS_BOUNDS = (1., 100.)
_CONCENTRATION_BOUNDS = (.1, 10.)
_OVERDENSITY = 200.
_THIN_ANNULUS = 1.e-5

# INTERNAL FUNCTIONS **********************************************************


def _projection(x):
    """Return dimensionless cylindrical mass and local surface density at R/r_s."""
    offset = (x - 1) * (x + 1)
    root = sqrt(abs(offset))
    logarithm = log(2 / x)
    if x < .5:
        difference = x * x / (1 + root)
        mass = (difference * logarithm + log1p(-difference / 2)) / root
        return mass, (mass + logarithm - 1) / (-offset)
    if abs(offset) < 1.e-4:
        surface = 1 / 3 - offset * (1 / 5 - offset * (1 / 7 - offset / 9))
        return 1 - offset * surface - logarithm, surface
    factor = (atanh(root) if x < 1 else atan(root)) / root
    return factor - logarithm, (1 - factor) / offset


def _annuli(radii):
    """Average the NFW surface kernel over a disk and contiguous rings in scale radii."""
    means = np.empty_like(radii)
    lower = previous = 0.
    for i, upper in enumerate(radii):
        mass, _ = _projection(upper)
        if upper - lower < _THIN_ANNULUS * upper:
            means[i] = _projection((upper + lower) / 2)[1]
        else:
            means[i] = 2 * (mass - previous) / ((upper - lower) * (upper + lower))
        lower, previous = upper, mass
    return means


def _radius(mass, density):
    """Return R200c in physical Mpc/h for the supplied critical density."""
    return (3 * mass / (4 * pi * _OVERDENSITY * density)) ** (1 / 3)


# PUBLIC FUNCTIONS ************************************************************


def nfw_kappa(edges, mass, concentration, *, rho_critical, sigma_critical):
    """Normalize the untruncated profile by the mass inside the overdensity radius."""
    scale = _radius(mass, rho_critical) / concentration
    enclosed = log1p(concentration) - concentration / (1 + concentration)
    normalization = mass / (2 * pi * scale**2 * enclosed * sigma_critical)
    return normalization * _annuli(edges / scale)


def fit_nfw(edges, observed, covariance, *, rho_critical, sigma_critical):
    """Fit log mass and log concentration with a fixed total convergence covariance."""
    geometry = dict(rho_critical=rho_critical, sigma_critical=sigma_critical)
    lower = np.linalg.cholesky(covariance)

    def residuals(parameters):
        """Whiten the observed minus predicted convergence in radial order."""
        predicted = nfw_kappa(edges, *np.exp(parameters), **geometry)
        return solve_triangular(lower, observed - predicted, lower=True)

    bounds = np.log([_MASS_BOUNDS, _CONCENTRATION_BOUNDS]).T
    solution = least_squares(residuals, np.log([10., 4.]), bounds=bounds,
                             ftol=1.e-12, xtol=1.e-12, gtol=1.e-12)
    if not solution.success:
        raise ArithmeticError(solution.message)
    mass, concentration = np.exp(solution.x)
    return dict(mass_200c=mass, concentration_200c=concentration,
                radius_200c=_radius(mass, rho_critical),
                kappa=nfw_kappa(edges, mass, concentration, **geometry),
                covariance=covariance, whitened_residuals=solution.fun,
                chi2=2 * solution.cost, dof=observed.size - 2,
                active_bounds=solution.active_mask, evaluations=solution.nfev)
