# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Independent lensing, Abel mass, escape amplitude and profile uncertainty checks."""

# INCLUDES ********************************************************************

import json
from bisect import bisect_left
from math import acos, cos, fsum, pi, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from cmi import fit, load, predict, score, velocity_error
from cmi._native import lib

# CONSTANTS *******************************************************************

_DATA = Path(__file__).resolve().parents[3] / 'testdata'
_TRUTH = json.loads((_DATA / 'truth.json').read_text())
_CUTOFF = 20.
_GRAVITY = 4.30091727003628e5
_DEPLETION = 7.
_LENS_TOLERANCE = 1.e-12
_RESPONSE_TOLERANCE = {1.40: 1.e-9, 1.41: 6.e-6}

# INTERNAL FUNCTIONS **********************************************************


def _lensing(profile, density, calibration, exact):
    """Evaluate the disk, rings and two weak channels independently in array form."""
    edges = np.asarray(profile['edges'])
    inner, outer = edges[:-1], edges[1:]
    area = outer**2 - inner**2
    center = (2 / 3) * (outer**3 - inner**3) / area
    weights = area if exact else 2 * (outer - inner) * center
    cumulative = np.cumsum(np.r_[edges[0]**2, weights] * density)
    if exact:
        mean = (cumulative[:-1] + (center**2 - inner**2) * density[1:]) / center**2
    else:
        mean = (cumulative[:-1] + cumulative[1:]) / (2 * center**2)
    apertures = len(profile['aperture'])
    local = density[apertures + 1:]
    contrast = mean[apertures:] - local
    shear_weight, count_weight, normalization, slope = calibration
    shear = shear_weight * contrast / (1 - profile['fg'] * shear_weight * local)
    inverse = (1 - count_weight * local)**2 - (count_weight * contrast)**2
    projected = pi * profile['sigma'] * cumulative
    return np.r_[projected, projected[:apertures], shear, normalization * inverse**(1 - slope)]


def _dynamics(profile, density, exterior, slope):
    """Integrate Eqs. 24 and 25 with adaptive quadrature split at every radial edge."""
    edges = profile['edges']

    def surface(radius):
        """Extend the piecewise constant convergence by a power law."""
        if radius > edges[-1]:
            return exterior * (radius / edges[-1])**(-slope)
        return density[bisect_left(edges, radius)]

    def mass(radius):
        """Subtract the Abel correction with projected radius R = r sec(angle)."""
        def kernel(angle):
            """Cancel the square-root singularity at the lower integration limit."""
            projected = radius / cos(angle)
            return projected**2 * (1 - tan(angle) * (pi / 2 - angle)) * surface(projected)

        cylinder = quad(lambda x: 2 * pi * x * surface(x), 0, radius,
                        points=[edge for edge in edges if edge < radius], epsrel=1.e-11,
                        epsabs=1.e-12)[0]
        correction = quad(kernel, 0, acos(radius / _CUTOFF),
                          points=[acos(radius / edge) for edge in edges if edge > radius],
                          epsrel=1.e-11, epsabs=1.e-12)[0]
        return profile['sigma'] * (cylinder - 4 * correction)

    def amplitude(radius):
        """Integrate the potential inward with zero depth at the cutoff."""
        integral = quad(lambda x: mass(x) / x**2, radius, _CUTOFF,
                        points=[edge for edge in edges if edge > radius],
                        epsrel=2.e-9, epsabs=2.e-10, limit=150)[0]
        return sqrt(2 * _GRAVITY * integral / _DEPLETION)

    radii = profile['velocity_radii']
    return np.array([mass(r) for r in radii]), np.array([amplitude(r) for r in radii])


def _check_response(name, density, exterior):
    """Compare both estimators at a slope node and halfway to the next node."""
    profile = load(_DATA / (name + '.json'))
    calibration = np.mean(profile['calibration'], axis=1)
    velocities = len(profile['velocity_radii'])
    for slope, tolerance in _RESPONSE_TOLERANCE.items():
        parameters = np.r_[density, exterior, slope, _DEPLETION, calibration]
        mass, amplitude = _dynamics(profile, density, exterior, slope)
        first_mass = len(parameters) + len(density)
        first_channel = first_mass + velocities
        default = predict(profile, parameters)
        for exact in (False, True):
            row = predict(profile, parameters, exact_annuli=exact)
            lensing = np.r_[row[len(parameters):first_mass], row[first_channel:-velocities]]
            expected = _lensing(profile, density, calibration, exact)
            np.testing.assert_allclose(lensing, expected, atol=_LENS_TOLERANCE, rtol=0)
            np.testing.assert_array_equal(row[first_mass:first_channel], default[first_mass:first_channel])
            np.testing.assert_array_equal(row[-velocities:], default[-velocities:])
            if not exact:
                np.testing.assert_array_equal(row, default)
        mass_error = max(abs(default[first_mass:first_channel] / mass - 1))
        amplitude_error = max(abs(default[-velocities:] / amplitude - 1))
        print(name, 'q', slope, 'max relative mass and amplitude errors', mass_error, amplitude_error)
        assert max(mass_error, amplitude_error) < tolerance


def _check_projection():
    """Require an explicit choice and add the 20 percent scatter at most once."""
    assert velocity_error(600., 50., includes_projection=False) == 130.
    assert velocity_error(600., 130., includes_projection=True) == 130.
    with np.testing.assert_raises(TypeError):
        velocity_error(600., 50.)
    for amplitude, error, included in ((-1., 1., True), (600., 0., False), (np.nan, 1., False),
                                       (1., np.inf, True), (600., 50., 1), ([600.], 50., True),
                                       (600., np.ma.masked, False)):
        with np.testing.assert_raises(ValueError):
            velocity_error(amplitude, error, includes_projection=included)


def _check_scores():
    """Check both Eq. 40 ratios by hand and against posterior draws including the disk."""
    result = dict(kappa=np.array([.5, .5, .25]), sigma=np.array([.125, .25, .125]))
    assert score(result, [.75, .25, 0]) == (.75, .5)
    for invalid in ([0, 0, 0], [1, -1, 1], [np.nan, 0, 1], [1, 2]):
        with np.testing.assert_raises(ValueError):
            score(result, invalid)
    profile = load(_DATA / 'weak.json')
    with np.testing.assert_raises(ValueError):
        fit(profile, exact_annuli='false')
    for joint in (False, True):
        result = fit(profile, velocities=joint, exact_annuli=True, keep_draws=True)
        assert result['flags'] == lib.CMI_EXACT_ANNULI | (lib.CMI_VELOCITIES if joint else 0)
        draws = result['draws'][:, :, :len(_TRUTH)].reshape(-1, len(_TRUTH))
        total = fsum(_TRUTH)
        error = fsum(abs(value - truth) for value, truth in zip(result['kappa'], _TRUTH)) / total
        width = fsum(draws.std(axis=0, ddof=1)) / total
        np.testing.assert_allclose(score(result, _TRUTH), [error, width], rtol=1.e-12)
        print('Exact annuli, joint', joint, 'Eq. 40', error, width)


_check_response('weak', np.array(_TRUTH), .0007)
_full_edges = np.asarray(load(_DATA / 'full.json')['edges'])
_check_response('full', .23 / (1 + (_full_edges / .25)**1.7), .003)
_check_projection()
_check_scores()
