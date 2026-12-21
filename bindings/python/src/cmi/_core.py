# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Buffer management and sampler diagnostics for the simple C ABI."""

# INCLUDES ********************************************************************

from collections import UserString
from collections.abc import Sequence

import numpy as np
from scipy.stats import norm, rankdata

from ._native import ffi, lib

# CONSTANTS *******************************************************************

SEEDS = (19321, 53239, 81929, 114283)
DYNAMICAL_PARAMETERS = ('kappa_ext', 'q', 'depletion')
CALIBRATION_PARAMETERS = ('Wg', 'Wmu', 'n0', 'alpha')
EXTRA_PARAMETERS = len(DYNAMICAL_PARAMETERS) + len(CALIBRATION_PARAMETERS)
_DIMENSION_COUNT = 3
_WEAK_CHANNELS = 2
_DEFAULT_BINS = 15
_SPLITS_PER_CHAIN = 2
_BLOM_OFFSET = .375
_BIWEIGHT_TUNING = 6
MASS_TOLERANCE = 1.e-9
_QUANTILES = (.16, .5, .84)
_ERRORS = {
    lib.CMI_INVALID: 'Invalid profile or parameter vector',
    lib.CMI_INITIALIZATION_FAILED: 'Invalid sampler initialization',
    lib.CMI_CAPACITY: 'Buffer capacity exceeded',
    lib.CMI_NUMERIC: 'Nonfinite response'
}

# INTERNAL FUNCTIONS **********************************************************


def _ptr(buffer):
    """Borrow a contiguous double buffer for a native call."""
    return ffi.from_buffer('double[]', buffer)


def _check(status):
    """Translate a native error code into a Python exception."""
    if status != lib.CMI_OK:
        raise ValueError(_ERRORS.get(status, 'C core error'))


def _width(profile):
    """Count parameters, projected and spherical masses and channel predictions."""
    bins, apertures, velocities = dimensions(profile)
    weak_annuli = bins - apertures - 1
    observations = apertures + _WEAK_CHANNELS * weak_annuli + velocities

    return bins + EXTRA_PARAMETERS + bins + velocities + observations


def _rank_normalize(split):
    """Pool split chains by column and map average tied ranks to Blom normal scores."""
    pooled = split.reshape(-1, split.shape[-1])
    ranks = rankdata(pooled, axis=0)
    probabilities = (ranks - _BLOM_OFFSET) / (len(pooled) + 1 - 2 * _BLOM_OFFSET)

    return norm.ppf(probabilities).reshape(split.shape)


def _split_rhat(scores):
    """Estimate R-hat and retain within-chain and pooled variances for bulk ESS."""
    length = scores.shape[1]
    centered = scores - scores[:, :1, :]
    within = centered.var(axis=1, ddof=1).mean(axis=0)
    between = scores.mean(axis=1).var(axis=0, ddof=1)
    pooled = within * (length - 1) / length + between

    ratio = np.where(pooled == 0, 1., np.inf)
    np.divide(pooled, within, out=ratio, where=within > 0)
    return np.sqrt(ratio), within, pooled


def _autocovariance(scores):
    """Average biased lag covariances across chains, padding to avoid FFT wraparound."""
    length = scores.shape[1]
    centered = scores - scores.mean(axis=1, keepdims=True)
    spectrum = np.fft.rfft(centered, n=2 * length, axis=1)
    products = np.fft.irfft(abs(spectrum)**2, axis=1)

    return products[:, :length].mean(axis=0) / length


def _bulk_ess(scores, within, pooled):
    """Estimate effective draws from the initial positive, monotone lag pairs."""
    chains, length, _ = scores.shape
    correlation = 1 - (within - _autocovariance(scores)) / pooled
    correlation[0] = 1

    pairs = correlation[::2] + correlation[1::2]
    monotone = np.maximum(0, np.minimum.accumulate(pairs, axis=0))
    correlation_time = np.maximum(1, 2 * monotone.sum(axis=0) - 1)

    return chains * length / correlation_time


def _biweight(draws):
    """Use the median when the median absolute deviation vanishes."""
    median = np.median(draws, axis=0)
    deviation = abs(draws - median)
    mad = np.median(deviation, axis=0)

    distance = np.ones_like(deviation)
    np.divide(deviation, _BIWEIGHT_TUNING * mad, out=distance, where=mad > 0)
    weights = np.maximum(0, 1 - distance * distance)**2

    offset = np.sum(weights * (draws - median), axis=0)
    return median + offset / np.where(mad > 0, weights.sum(axis=0), 1.)


def _column_diagnostics(chains, draws):
    """Assign R-hat one and ESS zero to constant output columns."""
    varying = np.ptp(draws, axis=0) > 0
    rhat = np.ones(draws.shape[1])
    bulk_ess = np.zeros(draws.shape[1])

    rhat[varying], bulk_ess[varying] = diagnostics(chains[:, :, varying])
    return rhat, bulk_ess


def _check_numbers(value):
    """Check nested values before NumPy can discard masks, units or boolean types."""
    if np.ma.is_masked(value):
        raise ValueError('Masked values are not supported')

    if (hasattr(value, 'unit') or hasattr(value, 'units')
            or isinstance(value, (bool, np.bool_, str, bytes, UserString))):
        raise ValueError('Expected real numbers in the declared units')

    if isinstance(value, Sequence) and not isinstance(value, memoryview):
        for item in value:
            _check_numbers(item)
    elif np.asarray(value).dtype.kind not in 'iuf':
        raise ValueError('Expected real numbers in the declared units')


# PUBLIC FUNCTIONS ************************************************************


def numbers(value, name):
    """Return finite aligned, contiguous doubles in the declared units."""
    _check_numbers(value)
    data = np.require(np.asarray(value), dtype=float, requirements=['C', 'A'])
    if not np.isfinite(data).all():
        raise ValueError('Nonfinite ' + name)

    return data


def scalar(value, name):
    """Require one physical value rather than a vector of length one."""
    data = numbers(value, name)
    if data.ndim != 0:
        raise ValueError('Expected a scalar for ' + name)
    return float(data)


def dimensions(profile):
    """Read the convergence, aperture and velocity counts from the packed header."""
    return tuple(map(int, profile[:_DIMENSION_COUNT]))


def pack(e, ns, v, cal, obs, sd, fg, sigma):
    """Pack grids, calibration bounds, observations and errors for response preparation."""
    _check_numbers((ns, cal, obs, sd))
    edges = numbers(e, 'edges')
    radii = numbers(v, 'velocity radii')

    if edges.ndim != 1 or radii.ndim != 1:
        raise ValueError('Expected one-dimensional grids')

    header = [len(edges), ns, len(radii), scalar(sigma, 'sigma'), scalar(fg, 'fg')]
    data = np.concatenate((header, edges, cal.ravel(), obs, sd, radii))
    profile = np.zeros(lib.CMI_MAX_INPUT)

    if len(data) > len(profile):
        raise ValueError('Grid exceeds solver capacity')

    profile[:len(data)] = data
    length = ffi.new('int *')
    _check(lib.cmi_prepare(_ptr(profile), len(data), len(profile), length))

    return profile[:length[0]]


def predict(x, z, flags):
    """Evaluate the parameter vector and return the complete native row."""
    _check_numbers(x)
    parameters = numbers(z, 'parameters')
    if parameters.shape != (dimensions(x)[0] + EXTRA_PARAMETERS,):
        raise ValueError('Check parameter vector shape')
    row = np.empty(_width(x))

    _check(lib.cmi_predict(_ptr(x), len(x), _ptr(parameters), parameters.size,
                           flags, _ptr(row), row.size))

    return row


def mass_grid(radii):
    """Check an independent physical grid before allocating buffers or sampling."""
    grid = numbers(radii, 'mass radii')
    if (grid.ndim != 1 or not 1 <= grid.size <= lib.CMI_MAX_RADII
            or grid[0] <= 1.e-8 or grid[-1] >= 20 or np.any(np.diff(grid) <= 0)):
        raise ValueError('Check spherical mass radii')
    return grid.copy()


def spherical(x, parameters, radii):
    """Evaluate complete native rows with a shared grid and one C output workspace."""
    count = dimensions(x)[0] + EXTRA_PARAMETERS
    if parameters.ndim != 2 or parameters.shape[1] < count:
        raise ValueError('Incomplete parameter rows')

    mass = np.empty((len(parameters), len(radii)))
    output = np.empty(2 * len(radii) - 1)
    profile, grid, workspace = _ptr(x), _ptr(radii), _ptr(output)

    for index, row in enumerate(parameters):
        _check(lib.cmi_spherical_mass(profile, len(x), _ptr(row), count, grid, len(radii),
                                      workspace, len(output)))
        mass[index] = output[:len(radii)]

    return mass


def mass_bands(radii, mass):
    """Pool signed masses and count affected draws before taking marginal quantiles."""
    negative = mass < -MASS_TOLERANCE
    drops = np.diff(mass, axis=1) < -MASS_TOLERANCE
    return dict(radii=radii, quantiles=np.quantile(mass, _QUANTILES, axis=0).T,
                negative_fraction=negative.mean(axis=0), drop_fraction=drops.mean(axis=0),
                any_negative_fraction=negative.any(axis=1).mean(),
                any_drop_fraction=drops.any(axis=1).mean())


def run(x, flags, thin):
    """Sample one independent stream per seed, in seed order."""
    _check_numbers(x)
    chains = np.empty((len(SEEDS), lib.CMI_KEEP, _width(x)))

    for stream, seed in enumerate(SEEDS):
        draws = chains[stream]
        _check(lib.cmi_sample(_ptr(x), len(x), flags, seed, stream, thin, _ptr(draws), draws.size))

    if not np.isfinite(chains).all():
        raise ArithmeticError('Nonfinite result')

    return chains


def diagnostics(values):
    """Return the larger rank or folded split R-hat and the rank-based bulk ESS."""
    _check_numbers(values)
    split = values.reshape(len(SEEDS) * _SPLITS_PER_CHAIN, lib.CMI_KEEP // _SPLITS_PER_CHAIN, -1)
    scores = _rank_normalize(split)
    rhat, within, pooled = _split_rhat(scores)

    folded = abs(split - np.median(split, axis=(0, 1)))
    folded_rhat, _, _ = _split_rhat(_rank_normalize(folded))

    return np.maximum(rhat, folded_rhat), _bulk_ess(scores, within, pooled)


def summary(y, k=_DEFAULT_BINS):
    """Summarize all output columns and restrict sample covariance to native parameters."""
    _check_numbers(y)
    draws = y.reshape(-1, y.shape[-1])
    rhat, bulk_ess = _column_diagnostics(y, draws)
    parameters = draws[:, :k + EXTRA_PARAMETERS]
    covariance = np.cov(parameters - parameters[0], rowvar=False)

    return dict(quantiles=np.quantile(draws, _QUANTILES, axis=0).T.tolist(),
                biweight=_biweight(draws).tolist(), rhat=rhat.tolist(),
                bulk_ess=bulk_ess.tolist(), covariance=covariance.tolist())
