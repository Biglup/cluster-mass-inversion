# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check the A2261 comparison against published quantities and the installed binding."""

# INCLUDES ********************************************************************

from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import numpy as np
from astropy import units as u

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from examples import reference_data as reference

# TESTS ***********************************************************************


class ApertureTests(unittest.TestCase):
    """Exercise the reported CLASH apertures without a network or profile fit."""

    def test_units(self):
        """Check the physical angular scale and both h70 conversions."""
        radii, masses, errors = reference.apertures()
        np.testing.assert_allclose(radii, .02525840362119 * np.arange(1, 5), rtol=1.e-10)
        np.testing.assert_allclose(masses, [.1337, .3353, .5369, .7294])
        np.testing.assert_allclose(errors, [.0217, .0483, .0882, .1288])
        np.testing.assert_allclose(reference.residuals(radii, masses + errors), 1.)

    def test_projection(self):
        """Check the reported R200c at printed precision and the four signed offsets."""
        self.assertAlmostEqual(reference.radius_200c(), 1.80, places=2)
        radii, _, _ = reference.apertures()
        offsets = reference.residuals(radii, reference.nfw_masses())
        np.testing.assert_allclose(offsets, [-2.0337, -1.0878, .0231, .8470], atol=5.e-5)

    @unittest.skipUnless(find_spec('cmi'), 'Requires the installed Python binding')
    def test_annulus_masses(self):
        """Compare the library disk and ring means to direct spherical shell integration."""
        from cmi.halo import nfw_kappa

        radii, _, _ = reference.apertures()
        kappa = nfw_kappa(radii, reference.MASS_200C, reference.CONCENTRATION_200C,
                          rho_critical=reference.critical_density(),
                          sigma_critical=reference.SIGMA_CRITICAL)
        areas = np.pi * np.diff(radii**2, prepend=0.)
        masses = np.cumsum(areas * reference.SIGMA_CRITICAL * kappa)
        np.testing.assert_allclose(masses, reference.nfw_masses(), rtol=1.e-10, atol=0)

    def test_unsupported_inputs(self):
        """Reject missing values, mismatched angles, wrong shapes and invalid masses."""
        radii, masses, _ = reference.apertures()
        mask = [False, True, False, False]
        for edges, values in [
            (np.ma.array(radii, mask=mask), masses), (radii, np.ma.array(masses, mask=mask)),
            (reference.ANGLES_ARCSEC, masses), (radii[::-1], masses), (radii[:-1], masses[:-1]),
            (radii, masses[:, None]), (radii, masses * u.Msun), (radii, masses[::-1]),
            (radii, [-1., 0., 1., 2.]), (radii, ['1', '2', '3', '4']),
            (radii, [0., 1., 2., np.inf]), (radii * np.nan, masses)
        ]:
            with self.subTest(edges=edges, values=values), self.assertRaises(ValueError):
                reference.residuals(edges, values)


if __name__ == '__main__':
    unittest.main()
