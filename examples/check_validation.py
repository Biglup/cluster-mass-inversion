# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check the synthetic observations, paired statistics and plotted quantities."""

# INCLUDES ********************************************************************

from xml.etree import ElementTree

import numpy as np

from cmi import CHANNELS, fit, load, predict
from cmi.cosmology import distances
from cmi.halo import nfw_kappa
import profile_figure
import validation

# INTERNAL FUNCTIONS **********************************************************


def _check_noise():
    """Recover the first sequence of standard normal deviates from the observed channels."""
    mass, concentration, seed = validation.cases()[0]
    profile, truth = validation.mock(mass, concentration, seed)
    edges = profile['edges']
    geometry = dict(rho_critical=distances(.21)['rho_critical'], sigma_critical=profile['sigma'])
    expected = nfw_kappa(edges, mass, concentration, **geometry)
    np.testing.assert_allclose(truth, expected, rtol=1.e-12)
    outer = nfw_kappa([edges[-1], edges[-1] * 1.001], mass, concentration, **geometry)[1]
    params = [*truth, outer, 1.4, 7., *np.mean(profile['calibration'], axis=1)]
    means = predict(profile, params)[-30:]
    observed, errors = np.array([pair for key in CHANNELS for pair in profile[key]]).T
    np.testing.assert_allclose(errors[-10:], np.hypot(40., .2 * means[-10:]))
    np.testing.assert_allclose((observed - means) / errors, np.random.default_rng(seed).normal(size=30))
    assert validation.mock(mass, concentration, seed)[0] == profile
    assert validation.mock(mass, concentration, seed + 1)[0]['shear'] != profile['shear']


def _check_archive():
    """Recompute paired statistics and compare a fresh triplet to its archived scores."""
    record = load(validation.OUTPUT)
    rows = record['trials']
    assert len(rows) == len({r['seed'] for r in rows}) == 72
    summary = validation.summary(rows)
    with np.testing.assert_raises(ValueError):
        validation.summary(rows[1:])
    for key, method in summary['methods'].items():
        for field, value in method.items():
            np.testing.assert_allclose(value, record['summary']['methods'][key][field])
    for key, pair in summary['comparisons'].items():
        saved = record['summary']['comparisons'][key]
        for metric in ('error', 'width'):
            for field, value in pair[metric].items():
                np.testing.assert_allclose(value, saved[metric][field])
        np.testing.assert_allclose(pair['mean_precision_gain'], saved['mean_precision_gain'])
    paired = summary['comparisons']['joint_minus_lensing']
    assert paired['error']['decreased'] == 36
    np.testing.assert_allclose(paired['error']['standard_error'], .000691368, atol=1.e-9)
    np.testing.assert_allclose(paired['mean_precision_gain'][-1], .06230139)
    fresh = validation.trial(validation.cases()[0])
    for method in validation.METHODS:
        for field in ('error', 'width'):
            np.testing.assert_allclose(fresh[method][field], rows[0][method][field], atol=.015)


def _check_figure():
    """Check both standalone copies and the position of each labeled precision gain."""
    profile = load(profile_figure.DATA / 'weak.json')
    lens = fit(profile, velocities=False)
    joint = fit(profile)
    chart = profile_figure.render(lens, joint)
    for svg in (chart, profile_figure.OUTPUT.read_text()):
        root = ElementTree.fromstring(svg)
        panels = {g.get('id'): g for g in root.findall('.//{*}g[@id]')}
        assert set(panels) == {'convergence', 'residuals', 'precision', 'mass'}
        for key in ('convergence', 'residuals'):
            assert len(panels[key].findall('{*}rect')) == len(panels[key].findall('{*}circle')) == 11
        assert len(panels['precision'].findall('{*}rect')) == 11
        assert panels['mass'].findtext('{*}text') == 'D   Spherical mass (10^14 Msun/h)'
        assert len(panels['mass'].findall('{*}circle')) == 10
        assert len(panels['mass'].find('{*}polygon').get('points').split()) == 20
        assert 'Mass decreases' in svg and 'Biweight' in svg
    labels = [node.text for node in ElementTree.fromstring(chart).findall('.//{*}text')]
    for ratio in lens['sigma'] / joint['sigma']:
        assert f'{100 * (ratio - 1):+.1f}' in labels
    assert f"{joint['velocity_diagnostics']['any_drop_fraction']:.1%}" in chart
    assert '+16.2' in profile_figure.OUTPUT.read_text()


if __name__ == '__main__':
    _check_noise()
    _check_archive()
    _check_figure()
    print('Verified paired measurements, archived statistics and four profile panels')
