# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0
"""Convergence covariance and conditional spherical NFW fits."""

# INCLUDES ********************************************************************

from math import atan, atanh, log, log1p, pi, sqrt

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

from . import _core as core

# CONSTANTS *******************************************************************

_MASS_BOUNDS = (1., 100.)
_CONCENTRATION_BOUNDS = (.1, 10.)
_VOLUME_DENSITY_BOUNDS = (1.e-3, 10.)
_SURFACE_DENSITY_BOUNDS = (1.e-3, 1.e8)
_OVERDENSITY = 200.
_THIN_ANNULUS = 1.e-5

# INTERNAL FUNCTIONS **********************************************************


def _array(value, name):
    """Require finite real numbers in the declared units without implicit conversions."""
    core.require_unmasked(value)
    data = np.asarray(value)
    if hasattr(value, 'unit') or data.dtype.kind not in 'iuf':
        raise ValueError('Expected real numbers in profile units for ' + name)
    data = data.astype(float, copy=False)
    if not np.isfinite(data).all():
        raise ValueError('Nonfinite ' + name)
    return data


def _scalar(value, name, bounds):
    """Check a physical scalar against the supported range in profile units."""
    data = _array(value, name)
    if data.ndim != 0 or not bounds[0] <= data <= bounds[1]:
        raise ValueError('Check units and range of ' + name)
    return float(data)


def _geometry(edges, rho_critical, sigma_critical):
    """Validate physical bin edges, volume density and lensing surface density."""
    radii = _array(edges, 'edges')
    if (radii.ndim != 1 or not radii.size or radii[0] < 1.e-12 or radii[-1] >= 20.
            or np.any(np.diff(radii) <= 0)):
        raise ValueError('Expected increasing edges in [1e-12, 20) Mpc/h')
    density = _scalar(rho_critical, 'rho_critical', _VOLUME_DENSITY_BOUNDS)
    surface = _scalar(sigma_critical, 'sigma_critical', _SURFACE_DENSITY_BOUNDS)
    return radii, density, surface


def _covariance(value, size, name):
    """Check symmetry and positive semidefiniteness after scaling out marginal units."""
    matrix = _array(value, name)
    if matrix.shape != (size, size) or not np.allclose(matrix, matrix.T, rtol=1.e-12, atol=0):
        raise ValueError('Check shape and symmetry of ' + name)
    variance = matrix.diagonal()
    if np.any(variance < 0) or np.any(matrix[variance == 0] != 0):
        raise ValueError('Invalid marginal variance in ' + name)
    deviation = np.sqrt(np.where(variance > 0, variance, 1.))
    with np.errstate(over='ignore'):
        correlation = matrix / deviation[:, None] / deviation
    tolerance = 32 * size * np.finfo(float).eps
    if (np.max(abs(correlation)) > 1 + tolerance
            or np.linalg.eigvalsh(correlation)[0] < -tolerance):
        raise ValueError('Expected positive semidefinite ' + name)
    return matrix + (matrix.T - matrix) * .5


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


def _predict(mass, concentration, radii, density, surface):
    """Normalize the untruncated profile by the mass inside the overdensity radius."""
    scale = _radius(mass, density) / concentration
    enclosed = log1p(concentration) - concentration / (1 + concentration)
    normalization = mass / (2 * pi * scale**2 * enclosed * surface)
    return normalization * _annuli(radii / scale)


# PUBLIC FUNCTIONS ************************************************************


def compose_covariance(result, *, lss, intrinsic):
    """Add the convergence block of cmi.fit to two supplied K by K covariances (Eq. 41).

    The rows of each additional matrix follow result['kappa'] in disk and annulus
    order. Both inputs are required in dimensionless convergence squared.
    """
    if not isinstance(result, dict) or not {'kappa', 'names', 'covariance'} <= result.keys():
        raise ValueError('Expected a fit result with named covariance')
    kappa = _array(result['kappa'], 'kappa')
    if kappa.ndim != 1 or not kappa.size or np.any((kappa < 0) | (kappa > 5)):
        raise ValueError('Invalid reconstructed convergence')
    size = len(kappa)
    names = result['names']
    labels = ['kappa_' + str(i) for i in range(size)]
    if (not isinstance(names, (list, tuple)) or not all(isinstance(n, str) for n in names)
            or list(names[:size]) != labels or len(set(names)) != len(names)
            or any(n.startswith('kappa_') and n != 'kappa_ext' for n in names[size:])):
        raise ValueError('Check convergence labels and covariance order')
    statistical = _covariance(result['covariance'], len(names), 'statistical covariance')
    cosmic = _covariance(lss, size, 'large-scale structure covariance')
    scatter = _covariance(intrinsic, size, 'intrinsic covariance')
    with np.errstate(over='ignore'):
        total = statistical[:size, :size] + cosmic + scatter
    if not np.isfinite(total).all():
        raise ValueError('Nonfinite total covariance')
    return total


def nfw_kappa(edges, mass_200c, concentration_200c, *, rho_critical, sigma_critical):
    """Predict disk and annular mean convergence for a spherical NFW halo.

    Supply positive outer edges in physical Mpc/h and M200c in 1e14 Msun/h.
    The critical densities are in 1e14 h^2 Msun/Mpc^3 and 1e14 h Msun/Mpc^2.
    """
    mass = _scalar(mass_200c, 'mass_200c', _MASS_BOUNDS)
    concentration = _scalar(concentration_200c, 'concentration_200c', _CONCENTRATION_BOUNDS)
    return _predict(mass, concentration, *_geometry(edges, rho_critical, sigma_critical))


def fit_nfw(result, edges, *, rho_critical, sigma_critical, lss, intrinsic):
    """Fit a spherical NFW halo to cmi.fit convergence with a fixed Eq. 41 covariance.

    Use the units of nfw_kappa and the matrix order of compose_covariance. Return
    the bounded least-squares solution, model, whitened residuals and diagnostics.
    """
    geometry = _geometry(edges, rho_critical, sigma_critical)
    covariance = compose_covariance(result, lss=lss, intrinsic=intrinsic)
    observed = _array(result['kappa'], 'kappa')
    if observed.size != geometry[0].size or observed.size < 3:
        raise ValueError('Expected at least three matching radial bins')
    try:
        lower = np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as error:
        raise ValueError('Expected positive definite total covariance') from error

    def residuals(parameters):
        """Whiten the observed minus predicted convergence in radial order."""
        predicted = _predict(*np.exp(parameters), *geometry)
        return solve_triangular(lower, observed - predicted, lower=True)

    bounds = np.log([_MASS_BOUNDS, _CONCENTRATION_BOUNDS]).T
    solution = least_squares(residuals, np.log([10., 4.]), bounds=bounds)
    if not solution.success:
        raise ArithmeticError(solution.message)
    mass, concentration = np.exp(solution.x)
    return dict(mass_200c=mass, concentration_200c=concentration,
                radius_200c=_radius(mass, geometry[1]),
                kappa=_predict(mass, concentration, *geometry),
                covariance=covariance, whitened_residuals=solution.fun,
                chi2=2 * solution.cost, dof=observed.size - 2,
                active_bounds=solution.active_mask, evaluations=solution.nfev)
