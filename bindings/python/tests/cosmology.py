# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Independent flat cosmology checks with Astropy and closed-form limits."""

# INCLUDES ********************************************************************

import unittest

from astropy import constants as const, units as u
from astropy.cosmology import FlatLambdaCDM
import numpy as np

from cmi.cosmology import _numbers, calibrate, distances

# CONSTANTS *******************************************************************

_H = .6774
_MODEL = FlatLambdaCDM(100 * _H, .3089, Tcmb0=0)
_TOLERANCE = 2.e-11

# TESTS ***********************************************************************


class Cosmology(unittest.TestCase):
    """Exercise the installed native extension through the public Python API."""

    def test_geometry(self):
        """Convert Astropy distances and volume densities to the profile units."""
        for omega_m in (.1, .3089, .8):
            model = FlatLambdaCDM(100 * _H, omega_m, Tcmb0=0)
            for z in (0., .01, .225, 1., 7., 100., 20000.):
                with self.subTest(z=z, omega_m=omega_m):
                    result = distances(z, omega_m)
                    expected = [
                        model.comoving_distance(z).to_value(u.Mpc) * _H,
                        model.angular_diameter_distance(z).to_value(u.Mpc) * _H,
                        model.critical_density(z).to_value(u.Msun / u.Mpc**3) / _H**2 / 1.e14,
                    ]
                    np.testing.assert_allclose(
                        [result['comoving'], result['angular_diameter'], result['rho_critical']],
                        expected, rtol=_TOLERANCE)

    def test_population(self):
        """Compute each moment separately from Astropy's comoving distances."""
        lens = .225
        redshifts = np.array([.1, lens, .7, 1., 2., 5., 20000.])
        weights = np.array([1., 2., 5., 7., 3., 0., 1.])
        comoving = _MODEL.comoving_distance(lens)
        beta = np.maximum(0., 1. - (comoving / _MODEL.comoving_distance(redshifts)).value)
        mean = np.average(beta, weights=weights)
        second = np.average(beta**2, weights=weights)
        for reference in (1., 20000.):
            result = calibrate(lens, redshifts, weights, reference=reference)
            far = 1. - (comoving / _MODEL.comoving_distance(reference)).value
            angular = _MODEL.angular_diameter_distance(lens)
            surface = const.c**2 / (4 * np.pi * const.G * angular * far)
            expected = dict(beta_reference=far, beta=mean, beta2=second, w=mean / far,
                            w2=second / far**2, fg=second / mean**2,
                            sigma_critical=surface.to_value(u.Msun / u.Mpc**2) / _H / 1.e14)
            for key, value in expected.items():
                np.testing.assert_allclose(result[key], value, rtol=_TOLERANCE)

    def test_unaligned_population(self):
        """Align contiguous source and weight buffers before passing them to C."""
        values = np.frombuffer(bytearray(9), dtype=float, count=1, offset=1)
        values[0] = 2.
        self.assertTrue(values.flags.c_contiguous)
        self.assertFalse(values.flags.aligned)
        self.assertTrue(_numbers(values, 1).flags.aligned)
        self.assertEqual(calibrate(1., values, values), calibrate(1., [2.], [2.]))

    def test_masked_population(self):
        """Detect missing source redshifts and weights before numeric conversion."""
        expected = calibrate(.2, [1., 2.], [1., 2.])
        for sequence in (list, tuple):
            values = sequence([1., 2.])
            missing = sequence([1., np.ma.array(2., mask=True)])
            self.assertEqual(calibrate(.2, values, values), expected)
            with self.assertRaisesRegex(ValueError, 'Masked'):
                calibrate(.2, missing, values)
            with self.assertRaisesRegex(ValueError, 'Masked'):
                calibrate(.2, values, missing)

    def test_reference(self):
        """Distinguish the two published A2261 redshifts and a finite source plane."""
        for lens, surface in ((.225, 34.16251683525), (.224, 34.26808425512)):
            result = calibrate(lens, [20000], [1])
            np.testing.assert_allclose(result['sigma_critical'], surface, rtol=_TOLERANCE)
            self.assertAlmostEqual(result['w'], 1.)
            self.assertAlmostEqual(result['fg'], 1.)
        result = calibrate(1., [2.], [1.], omega_m=1.)
        limit = 1. / np.sqrt(2.)
        self.assertLess(result['beta_reference'], limit)
        self.assertAlmostEqual(result['beta_reference'], 1 - (1 - limit) / (1 - 1 / np.sqrt(20001)))

    def test_invalid(self):
        """Reject incomplete populations, masked data and nonphysical geometry."""
        for z in (-.1, 20001., np.nan, np.inf, '1', [1], np.ma.masked, 2. * u.m):
            self.assertRaises(ValueError, distances, z)
        for omega_m in (-1., 1.01, np.nan):
            self.assertRaises(ValueError, distances, 1., omega_m)
        for bins, weights in (([], []), ([1], []), ([[1]], [1]), ([1], [-1]), ([1], [0]),
                              ([1, True], [1, 2]), ([1, 2 * u.one], [1, 2]),
                              ([.1, .2], [1, 1]), ([1], [np.inf]), ([np.nan], [1]),
                              ([20001], [1]), ([1], np.ma.array([1], mask=[True])),
                              (np.ma.array([1], mask=[True]), [1])):
            self.assertRaises(ValueError, calibrate, .2, bins, weights)
        for lens, reference in ((0., 1.), (1., 1.), (.2, np.inf), (np.nan, 1.)):
            self.assertRaises(ValueError, calibrate, lens, [1], [1], reference=reference)
        self.assertRaises(ArithmeticError, calibrate, .2, [0., 1.], [1.e300, 1.e-300])


if __name__ == '__main__':
    unittest.main()
