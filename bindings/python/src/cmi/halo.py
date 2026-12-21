# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Spherical NFW profiles, convergence covariance and conditional fits."""

# INCLUDES ********************************************************************

import numpy as np

from . import _core as core
from ._native import ffi, lib

# INTERNAL FUNCTIONS **********************************************************


def _edges(edges):
    """Require a nonempty vector of outer radii with a representable bin count."""
    radii = core.numbers(edges, 'edges')
    if radii.ndim != 1 or not 0 < radii.size <= np.iinfo(np.int32).max:
        raise ValueError('Expected a nonempty vector of radial edges')
    return radii


def _covariance(value, size, name):
    """Check both matrix dimensions before borrowing the row-major buffer."""
    matrix = core.numbers(value, name)
    if matrix.shape != (size, size):
        raise ValueError('Check shape of ' + name)
    return matrix


def _measurements(result, lss, intrinsic):
    """Pair reconstructed convergence with its total covariance in radial order."""
    if not isinstance(result, dict) or not {'kappa', 'names', 'covariance'} <= result.keys():
        raise ValueError('Expected a fit result with named covariance')

    kappa = core.numbers(result['kappa'], 'kappa')
    if (kappa.ndim != 1 or not 0 < kappa.size <= lib.CMI_NFW_MAX_BINS
            or np.any((kappa < 0) | (kappa > 5))):
        raise ValueError('Invalid reconstructed convergence')

    size = len(kappa)
    names = result['names']
    labels = ['kappa_' + str(i) for i in range(size)]
    if (not isinstance(names, (list, tuple)) or len(names) > lib.CMI_MAX_PARAMETERS
            or not all(isinstance(n, str) for n in names)
            or list(names[:size]) != labels or len(set(names)) != len(names)
            or any(n.startswith('kappa_') and n != 'kappa_ext' for n in names[size:])):
        raise ValueError('Check convergence labels and covariance order')

    statistical = _covariance(result['covariance'], len(names), 'statistical covariance')
    cosmic = _covariance(lss, size, 'large-scale structure covariance')
    scatter = _covariance(intrinsic, size, 'intrinsic covariance')
    total = np.empty((size, size))

    status = lib.cmi_compose_covariance(core._ptr(statistical), len(names), core._ptr(cosmic),
                                        core._ptr(scatter), size, core._ptr(total), total.size)

    if status == lib.CMI_NUMERIC:
        raise ValueError('Nonfinite total covariance')
    if status != lib.CMI_OK:
        raise ValueError('Expected symmetric positive semidefinite covariance matrices')

    return kappa, total


# PUBLIC FUNCTIONS ************************************************************


def compose_covariance(result, *, lss, intrinsic):
    """Add the convergence block of cmi.fit to two supplied K by K covariances (Eq. 41).

    The rows of each additional matrix follow result['kappa'] in disk and annulus
    order. Both inputs are required in dimensionless convergence squared.
    """
    return _measurements(result, lss, intrinsic)[1]


def nfw_profile(radius, mass_200c, concentration_200c, *, rho_critical):
    """Return spherical density, enclosed mass, overdensity radius and scale radius.

    Radii are in physical Mpc/h, masses in 1e14 Msun/h and volume densities in
    1e14 h^2 Msun/Mpc^3. Supply a single positive radius.
    """
    result = ffi.new('cmi_nfw_profile_t *')
    status = lib.cmi_nfw_profile(core.scalar(radius, 'radius'), core.scalar(mass_200c, 'mass_200c'),
                                 core.scalar(concentration_200c, 'concentration_200c'),
                                 core.scalar(rho_critical, 'rho_critical'), result)

    if status != lib.CMI_OK:
        raise ValueError('Check radius, halo parameters and critical density')

    return dict(density=result.density, enclosed_mass=result.enclosed_mass,
                radius_200c=result.radius_200c, scale_radius=result.scale_radius)


def nfw_kappa(edges, mass_200c, concentration_200c, *, rho_critical, sigma_critical):
    """Predict disk and annular mean convergence for a spherical NFW halo.

    Supply positive outer edges in physical Mpc/h and M200c in 1e14 Msun/h.
    The critical densities are in 1e14 h^2 Msun/Mpc^3 and 1e14 h Msun/Mpc^2.
    """
    radii = _edges(edges)
    model = np.empty(radii.size)

    status = lib.cmi_nfw_kappa(core._ptr(radii), radii.size, core.scalar(mass_200c, 'mass_200c'),
                               core.scalar(concentration_200c, 'concentration_200c'),
                               core.scalar(rho_critical, 'rho_critical'),
                               core.scalar(sigma_critical, 'sigma_critical'),
                               core._ptr(model), model.size)

    if status != lib.CMI_OK:
        raise ValueError('Check increasing edges, halo parameters and critical densities')

    return model


def fit_nfw(result, edges, *, rho_critical, sigma_critical, lss, intrinsic):
    """Fit a spherical NFW halo to cmi.fit convergence with a fixed Eq. 41 covariance.

    Use the units of nfw_kappa and the matrix order of compose_covariance. Return
    the bounded least-squares solution, model, whitened residuals and diagnostics.
    """
    radii = _edges(edges)
    observed, covariance = _measurements(result, lss, intrinsic)
    size = observed.size
    if size != radii.size or size < 3:
        raise ValueError('Expected at least three matching radial bins')

    fit = ffi.new('cmi_nfw_fit_t *')
    status = lib.cmi_fit_nfw(core._ptr(radii), core._ptr(observed), size,
                             core.scalar(rho_critical, 'rho_critical'),
                             core.scalar(sigma_critical, 'sigma_critical'), core._ptr(covariance), fit)

    if status == lib.CMI_NUMERIC:
        raise ArithmeticError('NFW fit failed to converge to a finite solution')
    if status != lib.CMI_OK:
        raise ValueError('Check edges, critical densities and positive definite total covariance')

    return dict(mass_200c=fit.mass_200c, concentration_200c=fit.concentration_200c,
                radius_200c=fit.radius_200c, kappa=np.array(ffi.unpack(fit.kappa, size)),
                covariance=covariance,
                whitened_residuals=np.array(ffi.unpack(fit.whitened_residuals, size)),
                chi2=fit.chi2, dof=fit.dof, active_bounds=np.array(list(fit.active_bounds)),
                evaluations=fit.evaluations)


def nfw_posterior(result, edges, *, rho_critical, sigma_critical, lss, intrinsic, grid_size=256):
    """Integrate a fixed-covariance NFW likelihood with uniform logarithmic priors.

    Use the units and measurements of fit_nfw. Intervals contain the weighted
    16th, 50th and 84th percentiles. Each row of weights corresponds to one
    mass midpoint, each column to a concentration midpoint. Increase grid_size
    up to 512 to check resolution.
    """
    if (not isinstance(grid_size, (int, np.integer))
            or not lib.CMI_NFW_MIN_GRID <= core.scalar(grid_size, 'grid_size') <= lib.CMI_NFW_MAX_GRID):
        raise ValueError('Expected an integer grid size from 32 through 512')

    radii = _edges(edges)
    observed, covariance = _measurements(result, lss, intrinsic)
    size = observed.size
    if size != radii.size or size < 3:
        raise ValueError('Expected at least three matching radial bins')

    posterior = ffi.new('cmi_nfw_posterior_t *')
    weights = np.empty((grid_size, grid_size))
    status = lib.cmi_nfw_posterior(core._ptr(radii), core._ptr(observed), size,
                                   core.scalar(rho_critical, 'rho_critical'),
                                   core.scalar(sigma_critical, 'sigma_critical'), core._ptr(covariance),
                                   int(grid_size), core._ptr(weights), weights.size, posterior)

    if status == lib.CMI_NUMERIC:
        raise ArithmeticError('Nonfinite NFW likelihood or unresolved posterior grid')
    if status != lib.CMI_OK:
        raise ValueError('Check edges, critical densities and positive definite total covariance')

    return dict(mass_200c=np.array(list(posterior.mass_200c)),
                concentration_200c=np.array(list(posterior.concentration_200c)),
                radius_200c=np.array(list(posterior.radius_200c)),
                mass_500c=np.array(list(posterior.mass_500c)),
                radius_500c=np.array(list(posterior.radius_500c)),
                enclosed_mass=np.array([list(posterior.enclosed_mass[i]) for i in range(size)]),
                projected_mass=np.array([list(posterior.projected_mass[i]) for i in range(size)]),
                weights=weights, covariance=covariance, grid_size=posterior.grid_size,
                edge_probability=np.array(list(posterior.edge_probability)),
                log_normalization=posterior.log_normalization,
                effective_cells=posterior.effective_cells, peak_fraction=posterior.peak_fraction)
