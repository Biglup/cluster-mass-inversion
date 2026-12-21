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


def _observations(profile, bins, velocities):
    """Separate measurements and errors in aperture, shear, count and velocity order."""
    rows = [core.numbers(profile[channel], channel) for channel in CHANNELS]
    if rows[0].shape == (0,):
        rows[0] = rows[0].reshape(0, 2)
    if rows[0].ndim != 2:
        raise ValueError('Check aperture shape')

    apertures = len(rows[0])
    weak_annuli = bins - apertures - 1
    sizes = (apertures, weak_annuli, weak_annuli, velocities)
    for channel, measurements, size in zip(CHANNELS, rows, sizes):
        if measurements.shape != (size, 2):
            raise ValueError('Check ' + channel + ' shape')

    observations, errors = np.concatenate(rows).T
    return apertures, observations, errors


def _calibration(intervals):
    """Validate positive efficiencies and count density, allowing a signed slope."""
    bounds = core.numbers(intervals, 'calibration')
    if bounds.shape != (len(core.CALIBRATION_PARAMETERS), 2):
        raise ValueError('Check calibration bounds')

    lower, upper = bounds.T
    shear, counts, density, _ = lower
    shear_limit, count_limit, _, _ = upper

    if (np.any(lower >= upper) or shear <= 0 or counts <= 0 or density <= 0
            or shear_limit > 1 or count_limit > 1):
        raise ValueError('Check calibration bounds')

    return bounds


def _flags(profile, velocities, exact_annuli, physical_only=False, fixed_depletion=False):
    """Select likelihood channels, annular convention and calibration mode."""
    if not all(isinstance(flag, bool) for flag in (velocities, exact_annuli, physical_only, fixed_depletion)):
        raise ValueError('Specify boolean model options')
    if not velocities and (physical_only or fixed_depletion):
        raise ValueError('Dynamical options require velocities')

    flags = lib.CMI_VELOCITIES if velocities else 0
    if not profile.get('fixed', False):
        flags |= lib.CMI_FREE_CALIBRATION
    if exact_annuli:
        flags |= lib.CMI_EXACT_ANNULI
    if physical_only:
        flags |= lib.CMI_PHYSICAL_ONLY
    if fixed_depletion:
        flags |= lib.CMI_FIXED_DEPLETION

    return flags


def _active_parameters(bins, flags):
    """Map free parameters to native columns, skipping inactive or fixed blocks."""
    indices = list(range(bins))
    names = ['kappa_' + str(index) for index in indices]

    if flags & lib.CMI_VELOCITIES:
        dynamics = core.DYNAMICAL_PARAMETERS
        if flags & lib.CMI_FIXED_DEPLETION:
            dynamics = dynamics[:-1]
        indices.extend(range(bins, bins + len(dynamics)))
        names.extend(dynamics)
    if flags & lib.CMI_FREE_CALIBRATION:
        indices.extend(range(bins + len(core.DYNAMICAL_PARAMETERS), bins + core.EXTRA_PARAMETERS))
        names.extend(core.CALIBRATION_PARAMETERS)

    return indices, names


def _fit_result(chains, bins, velocities, flags, keep_draws):
    """Extract free parameters, marginal convergence errors and enclosed mass profiles."""
    indices, names = _active_parameters(bins, flags)
    draws = chains[:, :, indices]
    halves = draws.reshape(-1, lib.CMI_KEEP // 2, len(indices))
    frozen = np.any(np.ptp(halves, axis=1) == 0, axis=0)
    if frozen.any():
        raise ArithmeticError('Constant split chain for ' + names[np.argmax(frozen)])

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
    if (profile['kind'] not in ('synthetic', 'observed') or not isinstance(profile['source'], str)
            or not profile['source'].strip()):
        raise ValueError('Declare the data source')

    edges = core.numbers(profile['edges'], 'edges')
    radii = core.numbers(profile['velocity_radii'], 'velocity radii')
    if edges.ndim != 1 or radii.ndim != 1:
        raise ValueError('Expected one-dimensional grids')

    apertures, observations, errors = _observations(profile, len(edges), len(radii))
    calibration = _calibration(profile['calibration'])

    return core.pack(edges, apertures, radii, calibration,
                     observations, errors, profile['fg'], profile['sigma'])


def velocity_error(amplitude, error, *, includes_projection):
    """Return one velocity standard error in km/s, adding 20% of the amplitude if absent."""
    if not isinstance(includes_projection, bool):
        raise ValueError('Specify includes_projection as a boolean')

    amplitude = core.scalar(amplitude, 'amplitude')
    error = core.scalar(error, 'standard error')
    if amplitude < 0 or error <= 0:
        raise ValueError('Check velocity amplitude and standard error')

    total = error if includes_projection else hypot(error, _PROJECTION_SCATTER * amplitude)
    if not isfinite(total):
        raise ValueError('Nonfinite velocity uncertainty')

    return total


def fit(profile, *, velocities=True, keep_draws=False, exact_annuli=False,
        physical_only=False, fixed_depletion=False, mass_radii=None, ordering='none'):
    """Fit a profile with final errors and optional exact annular lensing integrals.

    With dynamics enabled, physical_only retains positivity checks but omits
    velocity residuals. fixed_depletion holds the depletion factor at seven.
    Experimental ordering='outer' forbids rising convergence at edges above
    2 Mpc/h, 'global' at every edge. Both require velocities. The default
    'none' leaves the original independent priors in place.
    velocity_diagnostics summarizes the sampled masses. Optional mass_radii
    in Mpc/h request separate signed mass_bands at the actual exterior slopes.
    """
    if not isinstance(keep_draws, bool):
        raise ValueError('Specify keep_draws as a boolean')
    if not isinstance(profile, dict):
        profile = load(profile)

    packed = prepare(profile)
    bins, _, velocity_count = core.dimensions(packed)
    flags = _flags(profile, velocities, exact_annuli, physical_only, fixed_depletion)
    priors = {'none': 0, 'outer': lib.CMI_ORDER_OUTER, 'global': lib.CMI_ORDER_GLOBAL}
    if not isinstance(ordering, str) or ordering not in priors:
        raise ValueError('Expected ordering none, outer or global')
    if not velocities and ordering != 'none':
        raise ValueError('Ordered joint priors require velocities')
    flags |= priors[ordering]

    if mass_radii is not None:
        if not velocities:
            raise ValueError('Spherical bands require velocities')
        mass_radii = core.mass_grid(mass_radii)

    chains = core.run(packed, flags, _THINNING)
    result = _fit_result(chains, bins, velocity_count, flags, keep_draws)
    result['velocity_diagnostics'] = None
    result['mass_bands'] = None
    if velocities:
        rows = chains.reshape(-1, chains.shape[-1])
        start = 2 * bins + core.EXTRA_PARAMETERS
        radii = np.array(profile['velocity_radii'], dtype=float)
        result['velocity_diagnostics'] = core.mass_bands(radii, rows[:, start:start + velocity_count])
        if mass_radii is not None:
            mass = core.spherical(packed, rows, mass_radii)
            result['mass_bands'] = core.mass_bands(mass_radii, mass)

    return result


def score(fit_result, truth):
    """Equation 40. Requires an independent convergence vector in identical bins."""
    if not isinstance(fit_result, dict) or not {'kappa', 'sigma'} <= fit_result.keys():
        raise ValueError('Expected convergence and standard deviations')

    reference = core.numbers(truth, 'truth')
    estimate = core.numbers(fit_result['kappa'], 'kappa')
    sigma = core.numbers(fit_result['sigma'], 'sigma')
    if (reference.ndim != 1 or estimate.shape != reference.shape or sigma.shape != reference.shape
            or np.any(reference < 0) or np.any(sigma < 0)):
        raise ValueError('Invalid convergence or uncertainty vectors')

    total = reference.sum()
    if not isfinite(total) or total <= 0:
        raise ValueError('Invalid truth profile')

    error = float(np.abs(estimate - reference).sum() / total)
    width = float(sigma.sum() / total)
    if not isfinite(error) or not isfinite(width):
        raise ValueError('Nonfinite profile score')
    return error, width


def predict(profile, parameters, *, velocities=True, exact_annuli=False):
    """Return one forward row using discrete lensing by default and continuous dynamics."""
    if not isinstance(profile, dict):
        profile = load(profile)

    flags = _flags(profile, velocities, exact_annuli)
    return core.predict(prepare(profile), parameters, flags)


def spherical_mass(profile, parameters, radii):
    """Return signed enclosed and adjacent shell masses in 10^14 solar masses/h.

    Supply the full prediction vector and increasing radii in (1e-8, 20) Mpc/h.
    Negative mass and drop flags use an absolute tolerance of 1e-9.
    """
    if not isinstance(profile, dict):
        profile = load(profile)

    packed = prepare(profile)
    values = core.numbers(parameters, 'parameters')
    if values.shape != (core.dimensions(packed)[0] + core.EXTRA_PARAMETERS,):
        raise ValueError('Check parameter vector shape')

    grid = core.mass_grid(radii)
    mass = core.spherical(packed, values[None, :], grid)[0]
    shell = np.diff(mass)
    return dict(radii=grid, mass=mass, shell_mass=shell,
                negative_mass=mass < -core.MASS_TOLERANCE, drop=shell < -core.MASS_TOLERANCE)
