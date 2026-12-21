# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check signed masses against equation 25 and compare draw diagnostics across bindings."""

# INCLUDES ********************************************************************

from bisect import bisect_left
import json
from math import acos, cos, pi, tan
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad_vec

from cmi import _flags, core, fit, load, prepare, spherical_mass

# CONSTANTS *******************************************************************

_DATA = Path(__file__).resolve().parents[3] / 'testdata'
_TOLERANCE = 1.e-9
_TOY = dict(kind='synthetic', source='Two-bin signed mass example', sigma=34.2, fg=1.,
            edges=[.3, 3.], velocity_radii=[2.5, 4.], aperture=[], shear=[[.1, .05]],
            counts=[[20, 1]], amplitude=[[900, 100], [800, 100]],
            calibration=[[.75, .85], [.68, .78], [19, 21], [.2, .4]])
_PARAMETERS = [1., 0., .015, 1., 7., .8, .72, 20., .35]

# INTERNAL FUNCTIONS **********************************************************


def _reference(profile, rows, radii):
    """Integrate equation 25 for all draws at once, splitting each integral at every edge."""
    edges = profile['edges']
    bins = len(edges)

    def surface(radius):
        """Use the sampled power law outside the measured annuli."""
        if radius > edges[-1]:
            return rows[:, bins] * (radius / edges[-1])**(-rows[:, bins + 1])
        return rows[:, bisect_left(edges, radius)]

    def mass(radius):
        """Cancel the Abel singularity with the substitution R = r sec(angle)."""
        def correction(angle):
            """Integrate the signed correction in angular coordinates."""
            projected = radius / cos(angle)
            return projected**2 * (1 - tan(angle) * (pi / 2 - angle)) * surface(projected)

        cylinder = quad_vec(lambda x: 2 * pi * x * surface(x), 0, radius, epsrel=1.e-11,
                            points=[edge for edge in edges if edge < radius])[0]
        abel = quad_vec(correction, 0, acos(radius / 20), epsrel=1.e-11,
                        points=[acos(radius / edge) for edge in edges if edge > radius])[0]
        return profile['sigma'] * (cylinder - 4 * abel)

    return np.column_stack([mass(r) for r in radii])


def _check_bands(result, radii, masses):
    """Count draws once per affected shell and once per profile, before marginalizing."""
    np.testing.assert_array_equal(result['radii'], radii)
    quantiles = np.percentile(masses, [16, 50, 84], axis=0).T
    np.testing.assert_allclose(result['quantiles'], quantiles, rtol=1.e-9, atol=1.e-10)
    for key, values in [('negative', masses), ('drop', np.diff(masses, axis=1))]:
        flags = values < -_TOLERANCE
        np.testing.assert_array_equal(result[key + '_fraction'], flags.mean(axis=0))
        assert result['any_' + key + '_fraction'] == flags.any(axis=1).mean()


def _check_posterior(case, wasm):
    """Recover sampled velocity sites independently of the requested exact-slope grid."""
    profile, grid = case['profile'], case['radii']
    velocities = profile['velocity_radii']
    bins = len(profile['edges'])
    flags = _flags(profile, True, False)
    chains = core.run(prepare(profile), flags, 24)
    rows = chains.reshape(-1, chains.shape[-1])
    start = 2 * bins + 7
    sampled = rows[:, start:start + len(velocities)]
    exact = _reference(profile, rows, grid)
    native = fit(profile, mass_radii=grid, keep_draws=True)
    np.testing.assert_array_equal(native['draws'][:, :, :bins], chains[:, :, :bins])
    for result in (native, wasm):
        _check_bands(result['velocity_diagnostics'], velocities, sampled)
        _check_bands(result['mass_bands'], grid, exact)
    count = np.count_nonzero(np.any(np.diff(sampled, axis=1) < -_TOLERANCE, axis=1))
    assert 0 < count < len(rows)
    print(case['name'], 'velocity grid drops', count, 'of', len(rows))


def _check_point(case, wasm):
    """Compare a signed response and its thresholded flags with independent integration."""
    profile, parameters, grid = case['profile'], case['parameters'], case['radii']
    mass = _reference(profile, np.array([parameters]), grid)[0]
    for result in (spherical_mass(profile, parameters, grid), wasm):
        np.testing.assert_array_equal(result['radii'], grid)
        np.testing.assert_allclose(result['mass'], mass, rtol=1.e-10, atol=1.e-12)
        np.testing.assert_allclose(result['shell_mass'], np.diff(mass), rtol=1.e-10, atol=1.e-12)
        np.testing.assert_array_equal(result['negative_mass'], mass < -_TOLERANCE)
        np.testing.assert_array_equal(result['drop'], np.diff(mass) < -_TOLERANCE)


def _check_parity(consumer):
    """Run the installed packages on identical signed examples and synthetic observations."""
    invalid = [[], [1.e-8], [20.], [2., 2.], [2., 1.], [[1.]], [True], ['1'], np.linspace(.1, 10., 1025)]
    for grid in invalid + [[np.nan], [np.inf]]:
        with np.testing.assert_raises(ValueError):
            spherical_mass(_TOY, _PARAMETERS, grid)
        with np.testing.assert_raises(ValueError):
            fit(_TOY, mass_radii=grid)
    for values in [_PARAMETERS[:-1], [_PARAMETERS], [-1.] + _PARAMETERS[1:]]:
        with np.testing.assert_raises(ValueError):
            spherical_mass(_TOY, values, [3.])
    with np.testing.assert_raises(ValueError):
        fit(_TOY, velocities=False, mass_radii=[3.])
    lens = fit(_DATA / 'weak.json', velocities=False)
    assert lens['velocity_diagnostics'] is None and lens['mass_bands'] is None

    points = [
        dict(profile=_TOY, parameters=_PARAMETERS, radii=[2.5, 3., 4.]),
        dict(profile=_TOY, parameters=[1.e-11, 0., 1.5e-13] + _PARAMETERS[3:], radii=[2.5, 3.]),
        dict(profile=dict(_TOY, edges=[.3, 2.5]), radii=[2.5],
             parameters=[.1, .1, .13851240975, 1.01] + _PARAMETERS[4:]),
    ]
    cases = []
    for name in ['weak', 'full']:
        profile = load(_DATA / (name + '.json'))
        grid = [.2, 1., profile['edges'][-1], 6.]
        cases.append(dict(name=name, profile=profile, radii=grid))

    inputs = dict(points=points, cases=cases, invalid=invalid)
    output = subprocess.check_output(['node', consumer], text=True,
                                     input=json.dumps(inputs, default=np.ndarray.tolist, allow_nan=False))
    response = json.loads(output)
    for case, wasm in zip(points, response['points']):
        _check_point(case, wasm)
    for case, wasm in zip(cases, response['cases']):
        _check_posterior(case, wasm)


if __name__ == '__main__':
    _check_parity(sys.argv[1])
