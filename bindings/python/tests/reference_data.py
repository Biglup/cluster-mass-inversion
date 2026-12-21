# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check published controls and the requirements for a radial profile comparison."""

# INCLUDES ********************************************************************

from importlib.util import find_spec
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from astropy import units as u

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from examples import reference_data as reference

# TESTS ***********************************************************************


class PublishedTests(unittest.TestCase):
    """Compare independent computations to the precision of published data."""

    def test_tng(self):
        """Recover the particle masses and overdensity radius of the TNG300-1 example."""
        radius = reference.radius_200c(reference.TNG_MASS_200C, reference.TNG_REDSHIFT)
        self.assertAlmostEqual(radius, 1.07, places=2)
        masses = reference.particle_masses()
        np.testing.assert_allclose(masses / 1.e7, [5.88, 1.10], rtol=0, atol=.005)
        self.assertAlmostEqual(reference.tng_width(.21), 548.3075, places=4)
        estimate = reference.snapshot_redshift()
        self.assertAlmostEqual(estimate, .21, places=2)
        self.assertEqual(round(reference.tng_width(estimate)) + 1, 541)

    def test_clash(self):
        """Use the CLASH cosmology for the published effective redshifts and count slope."""
        beta, alpha = reference.clash_calibration()
        np.testing.assert_allclose(beta, [.70, .77], rtol=0, atol=.005)
        np.testing.assert_allclose(alpha, [.35, .10])
        np.testing.assert_allclose(.7 * np.array([15.65, 3.05]), [11., 2.1], rtol=0, atol=.05)

    def test_a2261(self):
        """Compare far-source geometry and the NFW central pair to the 2025 results."""
        edges, sigma = reference.geometry(reference.REDSHIFT, .9, 16.)
        self.assertAlmostEqual(sigma, 34.2, places=1)
        self.assertAlmostEqual(reference.mass_500c(), 11.443908, places=6)
        self.assertAlmostEqual(reference.mass_500c(), 11.3, delta=2.3)
        np.testing.assert_allclose(edges[[0, -1]], [.13639538, 2.42480675])
        np.testing.assert_allclose(np.diff(np.log(edges)), np.log(16 / .9) / 10)

    @unittest.skipUnless(find_spec('cmi'), 'Requires the installed Python binding')
    def test_tng_geometry(self):
        """Check the synthetic grid and calibration against independent lens geometry."""
        from cmi.cosmology import calibrate
        from examples.compare import inputs

        profile, _ = inputs()
        edges, sigma = reference.geometry(reference.TNG_REDSHIFT, 2., 35.)
        np.testing.assert_allclose(edges, profile['edges'], rtol=1.e-10)
        self.assertAlmostEqual(sigma, profile['sigma'], places=8)
        plane = calibrate(reference.TNG_REDSHIFT, [1.2], [1.])
        self.assertTrue(profile['fixed'])
        self.assertAlmostEqual(profile['fg'], plane['fg'])
        np.testing.assert_allclose(np.mean(profile['calibration'], axis=1),
                                   [plane['w'], plane['w'], 20., 0.], rtol=1.e-10)


@unittest.skipUnless(find_spec('cmi'), 'Requires the installed Python binding')
class ComparisonTests(unittest.TestCase):
    """Require explicitly matched truth for supplied profiles before scoring."""

    def setUp(self):
        """Keep each comparison isolated from the checked-in profile and truth vector."""
        from examples.compare import inputs

        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.profile_path = Path(directory.name) / 'profile.json'
        self.truth_path = Path(directory.name) / 'truth.json'
        self.profile, values = inputs()
        self.profile_path.write_text(json.dumps(self.profile))
        self.truth = {key: self.profile[key] for key in ('source', 'kind', 'edges', 'sigma')}
        self.truth['kappa'] = values

    def test_supplied(self):
        """Separate readiness for fitting from readiness for both Eq. 40 metrics."""
        from cmi import score
        from examples.compare import inputs

        original = Path(__file__).resolve().parents[3] / 'testdata' / 'truth.json'
        self.assertEqual(self.truth['kappa'], json.loads(original.read_text()))
        self.assertIsNone(inputs(self.profile_path)[1])
        self.truth_path.write_text(json.dumps(self.truth))
        _, values = inputs(self.profile_path, self.truth_path)
        truth = np.array(values)
        result = dict(kappa=.75 * truth, sigma=.125 * truth)
        np.testing.assert_allclose(score(result, values), [.25, .125])

    def test_missing(self):
        """Reject absent measurements and malformed rows before sampling."""
        from examples.compare import inputs

        for field in ('shear', 'amplitude', 'calibration', 'velocity_radii', 'counts'):
            partial = self.profile.copy()
            del partial[field]
            self.profile_path.write_text(json.dumps(partial))
            with self.assertRaisesRegex(ValueError, field):
                inputs(self.profile_path)
        self.profile_path.write_text(json.dumps(dict(self.profile, counts=[])))
        with self.assertRaises(ValueError):
            inputs(self.profile_path)

    def test_truth_metadata(self):
        """Reject booleans even where a numeric edge or surface density equals one."""
        from examples.compare import inputs

        edges = self.profile['edges'].copy()
        edges[4] = 1.
        self.profile_path.write_text(json.dumps(dict(self.profile, sigma=1., edges=edges)))
        truth = dict(self.truth, sigma=1, edges=edges)
        self.truth_path.write_text(json.dumps(truth))
        self.assertEqual(inputs(self.profile_path, self.truth_path)[1], truth['kappa'])

        for value in (True, '1', None):
            for replacement in [dict(sigma=value), dict(edges=edges[:4] + [value] + edges[5:])]:
                self.truth_path.write_text(json.dumps(dict(truth, **replacement)))
                with self.subTest(replacement=replacement), self.assertRaises(ValueError):
                    inputs(self.profile_path, self.truth_path)

    def test_mismatched_truth(self):
        """Reject bare, unrelated and invalid truth even with the same bin count."""
        from examples.compare import inputs

        values = self.truth['kappa']
        for replacement in [dict(source='Other projection'), dict(kind='observed'),
                            dict(edges=self.truth['edges'][::-1]), dict(sigma=34.2),
                            dict(kappa=values[:-1]), dict(kappa=[0.] * len(values)),
                            dict(kappa=[-1.] + values[1:]), dict(kappa=[np.nan] + values[1:]),
                            dict(kappa=[True] + values[1:])]:
            self.truth_path.write_text(json.dumps(dict(self.truth, **replacement)))
            with self.subTest(replacement=replacement), self.assertRaises(ValueError):
                inputs(self.profile_path, self.truth_path)
        self.truth_path.write_text(json.dumps(values))
        with self.assertRaises(ValueError):
            inputs(self.profile_path, self.truth_path)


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
