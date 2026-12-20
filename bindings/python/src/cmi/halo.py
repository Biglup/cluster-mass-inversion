# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Spherical NFW profiles, convergence covariance and conditional fits."""

# INCLUDES ********************************************************************

import numpy as np

from . import _core as core
from ._native import ffi, lib

# INTERNAL FUNCTIONS **********************************************************


def _array(value, name):
    """Return aligned, contiguous doubles in the declared profile units."""
    core.require_unmasked(value)
    data = np.asarray(value)
    if hasattr(value, 'unit') or data.dtype.kind not in 'iuf':
        raise ValueError('Expected real numbers in profile units for ' + name)

    data = np.require(data, dtype=float, requirements=['C', 'A'])
    if not np.isfinite(data).all():
        raise ValueError('Nonfinite ' + name)

    return data


def _scalar(value, name):
    """Require one physical value rather than a vector of length one."""
    data = _array(value, name)
    if data.ndim != 0:
        raise ValueError('Expected a scalar for ' + name)
    return float(data)


def _edges(edges):
    """Require a nonempty vector of outer radii with a representable bin count."""
    radii = _array(edges, 'edges')
    if radii.ndim != 1 or not 0 < radii.size <= np.iinfo(np.int32).max:
        raise ValueError('Expected a nonempty vector of radial edges')
    return radii


def _covariance(value, size, name):
    """Check both matrix dimensions before borrowing the row-major buffer."""
    matrix = _array(value, name)
    if matrix.shape != (size, size):
        raise ValueError('Check shape of ' + name)
    return matrix


def _measurements(result, lss, intrinsic):
    """Pair reconstructed convergence with its total covariance in radial order."""
    if not isinstance(result, dict) or not {'kappa', 'names', 'covariance'} <= result.keys():
        raise ValueError('Expected a fit result with named covariance')

    kappa = _array(result['kappa'], 'kappa')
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
    status = lib.cmi_nfw_profile(_scalar(radius, 'radius'), _scalar(mass_200c, 'mass_200c'),
                                 _scalar(concentration_200c, 'concentration_200c'),
                                 _scalar(rho_critical, 'rho_critical'), result)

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

    status = lib.cmi_nfw_kappa(core._ptr(radii), radii.size, _scalar(mass_200c, 'mass_200c'),
                               _scalar(concentration_200c, 'concentration_200c'),
                               _scalar(rho_critical, 'rho_critical'),
                               _scalar(sigma_critical, 'sigma_critical'),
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
                             _scalar(rho_critical, 'rho_critical'),
                             _scalar(sigma_critical, 'sigma_critical'), core._ptr(covariance), fit)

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
