# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare the installed native and WebAssembly posterior with independent quadrature."""

# INCLUDES ********************************************************************

import json
import subprocess
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp

import halo_reference
from cmi.halo import nfw_posterior

# INTERNAL FUNCTIONS **********************************************************


def _case(mass, concentration):
    """Build correlated measurements with separate Eq. 41 terms."""
    edges = np.array([.1, .3, .7, 1.4])
    geometry = dict(rho_critical=.004, sigma_critical=35.)
    kappa = halo_reference.nfw_kappa(edges, mass, concentration, **geometry)
    result = dict(kappa=kappa, covariance=.004 * np.eye(4) + .0002,
                  names=['kappa_' + str(i) for i in range(4)])
    mode = np.array([.01, -.01, -.02, .01])
    return dict(result=result, edges=edges, grid_size=96, lss=np.outer(mode, mode),
                intrinsic=np.diag((.05 * kappa)**2), **geometry)


def _integral(x):
    """Integrate the dimensionless density up to x scale radii."""
    return np.log1p(x) - x / (1 + x)


def _fraction(concentration):
    """Find R500c in scale radii by a bracketed root solve."""
    target = 2.5 * _integral(concentration) / concentration**3
    scale = brentq(lambda x: _integral(x) / x**3 - target, .001, concentration)
    return _integral(scale) / _integral(concentration)


def _reference(*, result, edges, grid_size, rho_critical, sigma_critical, lss, intrinsic):
    """Normalize the correlated quadratic form and sort every weighted derived sample."""
    covariance = result['covariance'] + lss + intrinsic
    axis = 10**((np.arange(grid_size) + .5) * 2 / grid_size)
    mass, concentration = np.meshgrid(axis, axis / 10, indexing='ij')
    geometry = dict(rho_critical=rho_critical, sigma_critical=sigma_critical)
    model = np.array([halo_reference.nfw_kappa(edges, m, c, **geometry)
                      for m, c in zip(mass.ravel(), concentration.ravel())])
    residuals = result['kappa'] - model
    chi2 = np.sum(residuals * np.linalg.solve(covariance, residuals.T).T, axis=1)
    log_total = logsumexp(-chi2 / 2)
    weights = np.exp(-chi2 / 2 - log_total).reshape(mass.shape)

    def interval(values):
        """Invert the empirical CDF at the three reported levels."""
        order = np.argsort(values.ravel())
        cdf = np.cumsum(weights.ravel()[order])
        return values.ravel()[order[np.searchsorted(cdf, [.16, .5, .84])]]

    radius = np.cbrt(3 * mass / (800 * np.pi * rho_critical))
    mass500 = mass * np.array([_fraction(c) for c in concentration[0]])
    radius500 = np.cbrt(3 * mass500 / (2000 * np.pi * rho_critical))
    spherical = [mass * _integral(r * concentration / radius) / _integral(concentration)
                 for r in edges]
    areas = np.pi * np.diff(np.r_[0., edges**2])
    cylinders = sigma_critical * np.cumsum(model * areas, axis=1)
    return dict(mass_200c=interval(mass), concentration_200c=interval(concentration),
                radius_200c=interval(radius), mass_500c=interval(mass500),
                radius_500c=interval(radius500),
                enclosed_mass=[interval(m) for m in spherical],
                projected_mass=[interval(m) for m in cylinders.T],
                covariance=covariance, weights=weights, grid_size=grid_size,
                log_normalization=log_total - np.log(weights.size),
                effective_cells=1 / np.sum(weights**2),
                peak_fraction=max(weights.max(axis=i).sum() for i in (0, 1)),
                edge_probability=np.r_[weights.sum(axis=1)[[0, -1]], weights.sum(axis=0)[[0, -1]]])


def _check(consumer):
    """Check an interior posterior, a truncated one, and invalid measurements or grids."""
    class WithUnits(int):
        """Integer measurement whose units would be lost during conversion."""

        units = 'kpc'

    interior = _case(16., 3.5)
    boundary = _case(1., .1)
    cases = [interior, boundary]
    raw = json.dumps(cases, default=np.ndarray.tolist, allow_nan=False)
    wasm = json.loads(subprocess.check_output(['node', consumer], text=True, input=raw))
    assert len(cases) == len(wasm)
    for case, web in zip(cases, wasm):
        reference = _reference(**case)
        native = nfw_posterior(**case)
        web['weights'] = np.reshape(web['weights'], native['weights'].shape)
        for actual in (native, web):
            np.testing.assert_allclose(np.sum(actual['weights']), 1., atol=1.e-12, rtol=0)
            for name, value in reference.items():
                np.testing.assert_allclose(actual[name], value, rtol=1.e-9, atol=1.e-13, err_msg=name)
        refined = nfw_posterior(**dict(case, grid_size=192))
        for key in ('mass_200c', 'concentration_200c', 'mass_500c', 'enclosed_mass', 'projected_mass'):
            np.testing.assert_allclose(native[key], refined[key], rtol=.05)
        print('NFW posterior M500c', native['mass_500c'], 'effective cells', native['effective_cells'])

    for field in ('rho_critical', 'sigma_critical', 'grid_size'):
        for invalid in (True, WithUnits(96)):
            with np.testing.assert_raises_regex(ValueError, 'declared units'):
                nfw_posterior(**dict(interior, **{field: invalid}))

    for size in (32.5, 31, 513, 2**32 + 64, np.nan):
        with np.testing.assert_raises(ValueError):
            nfw_posterior(**dict(interior, grid_size=size))

    for edges in ([.1, .3], [.1, .2, .2, 1.], [.1, np.nan, .7, 1.]):
        with np.testing.assert_raises(ValueError):
            nfw_posterior(**dict(interior, edges=edges))

    zero = np.zeros((4, 4))
    narrow = dict(interior['result'], covariance=1.e-12 * np.eye(4))
    with np.testing.assert_raises(ArithmeticError):
        nfw_posterior(**dict(interior, result=narrow, lss=zero, intrinsic=zero))


if __name__ == '__main__':
    _check(sys.argv[1])
