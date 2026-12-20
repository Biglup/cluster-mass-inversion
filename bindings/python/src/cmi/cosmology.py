# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Flat matter and Lambda distances and weighted source calibration."""

# INCLUDES ********************************************************************

import numpy as np

from . import _core as core
from ._native import ffi, lib

# CONSTANTS *******************************************************************

_OMEGA_M = .3089
_REFERENCE = 20000.

# INTERNAL FUNCTIONS **********************************************************


def _numbers(value, dimension):
    """Return aligned, contiguous doubles for dimensionless values of the specified rank."""
    core.require_unmasked(value)
    data = np.asarray(value)
    if hasattr(value, 'unit') or data.dtype.kind not in 'iuf' or data.ndim != dimension:
        raise ValueError('Expected dimensionless real values with the specified shape')

    return np.require(data, dtype=float, requirements=['C', 'A'])


def _check(status):
    """Distinguish invalid populations and geometry from numerical failures."""
    if status == lib.CMI_NUMERIC:
        raise ArithmeticError('Distance integral or calibration outside numerical range')
    if status != lib.CMI_OK:
        raise ValueError('Check cosmology, redshifts and positive background weight')


# PUBLIC FUNCTIONS ************************************************************


def distances(z, omega_m=_OMEGA_M):
    """Return comoving and angular diameter distances in Mpc/h and rho_critical
    in 1e14 h^2 solar masses per cubic Mpc. Redshifts range from 0 to 20000.
    """
    result = ffi.new('cmi_distances_t *')
    _check(lib.cmi_distances(float(_numbers(z, 0)), float(_numbers(omega_m, 0)), result))

    return dict(comoving=result.comoving, angular_diameter=result.angular_diameter,
                rho_critical=result.rho_critical)


def calibrate(lens, redshifts, weights, omega_m=_OMEGA_M, reference=_REFERENCE):
    """Return beta and relative efficiency moments, fg and sigma_critical at reference.

    Supply one nonnegative weight per source redshift, including foregrounds.
    Surface density is in 1e14 h solar masses per square Mpc. Set reference
    to a finite source redshift behind the lens for single-plane densities.
    """
    sources = _numbers(redshifts, 1)
    weights = _numbers(weights, 1)
    if not 0 < len(sources) == len(weights) <= np.iinfo(np.int32).max:
        raise ValueError('Expected equal nonempty redshift and weight vectors')

    result = ffi.new('cmi_calibration_t *')
    _check(lib.cmi_calibrate(float(_numbers(lens, 0)), ffi.from_buffer('double[]', sources),
                             ffi.from_buffer('double[]', weights), len(sources),
                             float(_numbers(omega_m, 0)), float(_numbers(reference, 0)), result))

    return dict(sigma_critical=result.sigma_critical, beta_reference=result.beta_reference,
                beta=result.beta, beta2=result.beta2, w=result.w, w2=result.w2, fg=result.fg)
