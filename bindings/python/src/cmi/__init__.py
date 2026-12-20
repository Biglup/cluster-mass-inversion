# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Local research interface for the Biglup radial inversion prototype."""

# INCLUDES ********************************************************************

import json
from math import hypot, isfinite
from pathlib import Path

import numpy as np

from . import _core as core
from ._native import lib

# CONSTANTS *******************************************************************

CHANNELS = ('aperture', 'shear', 'counts', 'amplitude')
_PROFILE_FIELDS = set(CHANNELS) | {
    'kind', 'source', 'sigma', 'fg', 'edges', 'velocity_radii', 'calibration'
}
_FITS_VERSION = 1
_FITS_UNITS = {
    'RADUNIT': 'Mpc/h',
    'MASSUNIT': '1e14Msun/h',
    'VELUNIT': 'km/s',
    'CNTUNIT': 'arcmin-2',
    'SIGUNIT': '1e14hMsun/Mpc2'
}
_FITS_CALIBRATION = ('WG', 'WM', 'N0', 'ALPHA')
_THINNING = 24
_PROJECTION_SCATTER = .20

# INTERNAL FUNCTIONS **********************************************************


def _fits_header(header):
    """Check profile units and read the ordered calibration intervals."""
    if any(header.get(key) != unit for key, unit in _FITS_UNITS.items()):
        raise ValueError('Check FITS units')

    calibration = [[header[key + 'LO'], header[key + 'HI']] for key in _FITS_CALIBRATION]
    profile = dict(kind=header['KIND'], source=header['SOURCE'], sigma=header['SIGCRIT'],
                   fg=header['FG'], fixed=header['FIXCAL'], edges=[], velocity_radii=[],
                   calibration=calibration)
    profile.update({channel: [] for channel in CHANNELS})

    return profile


def _fits_radii(profile, channel, inner, outer):
    """Build the aperture and shear grid, matching count bins and point velocities."""
    edges = profile['edges']

    if channel == 'aperture':
        if inner != 0:
            raise ValueError('Invalid inner aperture edge')
        edges.append(outer)
    elif channel == 'shear':
        if not profile['shear']:
            edges.append(inner)
        if inner != edges[-1]:
            raise ValueError('Noncontiguous edges')
        edges.append(outer)
    elif channel == 'counts':
        index = len(profile['aperture']) + len(profile['counts'])
        if edges[index:index + 2] != [inner, outer]:
            raise ValueError('Mismatched annuli')
    else:
        if inner != outer:
            raise ValueError('Invalid velocity sample')
        profile['velocity_radii'].append(outer)


def _fits(path):
    """Read channels in native order from the unique supported FITS table."""
    from astropy.io import fits

    with fits.open(path, memmap=False) as catalog:
        tables = [hdu for hdu in catalog if hdu.header.get('LENSPROF') == _FITS_VERSION]
        if len(tables) != 1:
            raise ValueError('Expected exactly one LENSPROF 1 table')
        profile = _fits_header(tables[0].header)
        previous = -1
        for row in tables[0].data:
            channel = row['CHANNEL'].strip().lower()
            index = CHANNELS.index(channel)
            if index < previous:
                raise ValueError('Wrong channel order')
            previous = index
            _fits_radii(profile, channel, float(row['R_LO']), float(row['R_HI']))
            profile[channel].append([float(row['VALUE']), float(row['ERROR'])])
        return profile


def _observations(profile, apertures):
    """Separate measurements and errors in aperture, shear, count and velocity order."""
    weak_annuli = len(profile['edges']) - apertures - 1
    sizes = (apertures, weak_annuli, weak_annuli, len(profile['velocity_radii']))
    rows = []

    for channel, size in zip(CHANNELS, sizes):
        if channel == 'aperture' and size == 0:
            continue
        core.require_unmasked(profile[channel])
        measurements = np.asarray(profile[channel], dtype=float)
        if measurements.shape != (size, 2):
            raise ValueError('Check ' + channel + ' shape')
        rows.extend(measurements)

    return np.asarray(rows).T


def _calibration(intervals):
    """Validate positive efficiencies and count density, allowing a signed slope."""
    core.require_unmasked(intervals)
    bounds = np.asarray(intervals, dtype=float)
    if bounds.shape != (len(core.CALIBRATION_PARAMETERS), 2):
        raise ValueError('Check calibration bounds')

    lower, upper = bounds.T
    shear, counts, density, _ = lower
    shear_limit, count_limit, _, _ = upper

    if (np.any(lower >= upper) or shear <= 0 or counts <= 0 or density <= 0
            or shear_limit > 1 or count_limit > 1):
        raise ValueError('Check calibration bounds')

    return bounds


def _flags(profile, velocities, exact_annuli):
    """Select likelihood channels, annular convention and calibration mode."""
    if not isinstance(exact_annuli, bool):
        raise ValueError('Specify exact_annuli as a boolean')

    flags = lib.CMI_VELOCITIES if velocities else 0
    if not profile.get('fixed', False):
        flags |= lib.CMI_FREE_CALIBRATION
    if exact_annuli:
        flags |= lib.CMI_EXACT_ANNULI

    return flags


def _active_parameters(bins, flags):
    """Map free parameters to native columns, skipping inactive or fixed blocks."""
    indices = list(range(bins))
    names = ['kappa_' + str(index) for index in indices]

    if flags & lib.CMI_VELOCITIES:
        indices.extend(range(bins, bins + len(core.DYNAMICAL_PARAMETERS)))
        names.extend(core.DYNAMICAL_PARAMETERS)
    if flags & lib.CMI_FREE_CALIBRATION:
        indices.extend(range(bins + len(core.DYNAMICAL_PARAMETERS), bins + core.EXTRA_PARAMETERS))
        names.extend(core.CALIBRATION_PARAMETERS)

    return indices, names


def _fit_result(chains, bins, velocities, flags, keep_draws):
    """Extract free parameters, marginal convergence errors and enclosed mass profiles."""
    indices, names = _active_parameters(bins, flags)
    draws = chains[:, :, indices]
    if np.any(np.ptp(draws, axis=(0, 1)) == 0):
        raise ArithmeticError('At least one active parameter did not vary')

    stats = core.summary(chains, bins)
    covariance = np.array(stats['covariance'])[np.ix_(indices, indices)]
    center = np.array(stats['biweight'])

    projected_start = bins + core.EXTRA_PARAMETERS
    spherical_start = projected_start + bins
    spherical_mass = None
    if flags & lib.CMI_VELOCITIES:
        spherical_mass = center[spherical_start:spherical_start + velocities]

    result = dict(names=names, center=center[indices], covariance=covariance,
                  quantiles=np.array(stats['quantiles'])[indices], kappa=center[:bins],
                  sigma=np.sqrt(covariance.diagonal()[:bins]),
                  projected_mass=center[projected_start:spherical_start],
                  spherical_mass=spherical_mass, rhat=np.array(stats['rhat'])[indices],
                  bulk_ess=np.array(stats['bulk_ess'])[indices], seeds=list(core.SEEDS), flags=flags)

    if keep_draws:
        result['draws'] = draws

    return result


# PUBLIC FUNCTIONS ************************************************************


def load(path):
    """Load JSON or one LENSPROF 1 binary table, without guessing unit conversions."""
    path = Path(path)
    return json.loads(path.read_text()) if path.suffix.lower() == '.json' else _fits(path)


def prepare(d):
    """Return the packed float64 buffer for the C11 API."""
    profile = d
    if set(profile) - {'fixed'} != _PROFILE_FIELDS or not isinstance(profile.get('fixed', False), bool):
        raise ValueError('Unexpected profile keys or calibration mode')
    if profile['kind'] not in ('synthetic', 'observed') or not profile['source'].strip():
        raise ValueError('Declare the data source')

    apertures = len(profile['aperture'])
    observations, errors = _observations(profile, apertures)
    calibration = _calibration(profile['calibration'])

    return core.pack(profile['edges'], apertures, profile['velocity_radii'], calibration,
                     observations, errors, profile['fg'], profile['sigma'])


def velocity_error(amplitude, error, *, includes_projection):
    """Return one velocity standard error in km/s, adding 20% of the amplitude if absent."""
    core.require_unmasked((amplitude, error))
    if not isinstance(includes_projection, bool):
        raise ValueError('Specify includes_projection as a boolean')

    for value in (amplitude, error):
        if hasattr(value, 'unit') or np.ndim(value) or np.asarray(value).dtype.kind not in 'iuf':
            raise ValueError('Expected scalar velocities in km/s')

    amplitude, error = float(amplitude), float(error)
    if not isfinite(amplitude) or amplitude < 0 or not isfinite(error) or error <= 0:
        raise ValueError('Check velocity amplitude and standard error')

    total = error if includes_projection else hypot(error, _PROJECTION_SCATTER * amplitude)
    if not isfinite(total):
        raise ValueError('Nonfinite velocity uncertainty')

    return total


def fit(profile, *, velocities=True, keep_draws=False, exact_annuli=False):
    """Fit a profile with final errors and optional exact annular lensing integrals."""
    if not isinstance(profile, dict):
        profile = load(profile)

    packed = prepare(profile)
    bins, _, velocity_count = core.dimensions(packed)
    flags = _flags(profile, velocities, exact_annuli)
    chains = core.run(packed, flags, _THINNING)

    return _fit_result(chains, bins, velocity_count, flags, keep_draws)


def score(fit_result, truth):
    """Equation 40. Requires an independent convergence vector in identical bins."""
    core.require_unmasked((truth, fit_result['kappa'], fit_result['sigma']))
    reference = np.asarray(truth, dtype=float)
    estimate = fit_result['kappa']
    if (reference.shape != estimate.shape or not np.isfinite(reference).all()
            or np.any(reference < 0) or not reference.sum() > 0):
        raise ValueError('Invalid truth profile')

    total = reference.sum()
    return float(np.abs(estimate - reference).sum() / total), float(fit_result['sigma'].sum() / total)


def predict(profile, parameters, *, velocities=True, exact_annuli=False):
    """Return one forward row using discrete lensing by default and continuous dynamics."""
    if not isinstance(profile, dict):
        profile = load(profile)

    flags = _flags(profile, velocities, exact_annuli)
    return core.predict(prepare(profile), parameters, flags)
