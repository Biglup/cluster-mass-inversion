# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Convergence covariance from angular power spectra and intrinsic scatter."""

# INCLUDES ********************************************************************

import numpy as np

from . import _core as core
from ._native import ffi, lib

# INTERNAL FUNCTIONS **********************************************************


def _profile(values, name):
    """Bound the profile length before allocating a square covariance."""
    data = core.numbers(values, name)
    if data.ndim != 1 or not 0 < data.size <= lib.CMI_NFW_MAX_BINS:
        raise ValueError('Invalid radial dimensions for ' + name)
    return data


def _spectrum(values, size, name):
    """Require exactly one angular power per multipole."""
    data = core.numbers(values, name)
    if data.shape != (size,):
        raise ValueError('Check dimensions of ' + name)
    return data


# PUBLIC FUNCTIONS ************************************************************


def lss_covariance(theta, ell, power, *, inner_bins=0, inner_power=None, cross_power=None):
    """Integrate far-background convergence spectra over a disk and annuli.

    Supply outer angles in radians, increasing multipoles and the corresponding
    angular auto spectrum. For two populations also supply the leading bin count
    and both inner auto and signed cross spectra on the same multipole grid.
    Only the tabulated interval contributes, with linear interpolation in ell.
    """
    angles = _profile(theta, 'theta')
    nodes = core.numbers(ell, 'ell')
    if nodes.ndim != 1 or not 2 <= nodes.size <= lib.CMI_MAX_MULTIPOLES:
        raise ValueError('Invalid multipole grid')
    outer = _spectrum(power, nodes.size, 'power')
    if (not isinstance(inner_bins, (int, np.integer))
            or not 0 <= core.scalar(inner_bins, 'inner_bins') < angles.size):
        raise ValueError('Invalid number of inner bins')

    inner_ptr = cross_ptr = ffi.NULL
    if inner_bins:
        inner = _spectrum(inner_power, nodes.size, 'inner_power')
        cross = _spectrum(cross_power, nodes.size, 'cross_power')
        inner_ptr, cross_ptr = core._ptr(inner), core._ptr(cross)
    elif inner_power is not None or cross_power is not None:
        raise ValueError('Specify inner_bins for two populations')

    result = np.empty((angles.size, angles.size))
    status = lib.cmi_lss_covariance(core._ptr(angles), angles.size, core._ptr(nodes),
                                    nodes.size, core._ptr(outer), int(inner_bins),
                                    inner_ptr, cross_ptr, core._ptr(result), result.size)
    if status == lib.CMI_NUMERIC:
        raise ValueError('Nonfinite large-scale structure covariance')
    if status != lib.CMI_OK:
        raise ValueError('Check angular edges, multipoles and positive semidefinite spectra')
    return result


def intrinsic_covariance(kappa, *, fraction):
    """Compute diagonal intrinsic covariance from convergence and fractional scatter."""
    values = _profile(kappa, 'kappa')
    result = np.empty((values.size, values.size))
    status = lib.cmi_intrinsic_covariance(core._ptr(values), values.size,
                                          core.scalar(fraction, 'fraction'),
                                          core._ptr(result), result.size)
    if status == lib.CMI_NUMERIC:
        raise ValueError('Nonfinite intrinsic covariance')
    if status != lib.CMI_OK:
        raise ValueError('Expected nonnegative convergence and fractional scatter')
    return result
