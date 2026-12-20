# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Native ABI, profile conversion and posterior summary checks."""

# INCLUDES ********************************************************************

import json
from pathlib import Path

import numpy as np

from cmi import core, fit, load, predict, prepare, score
from cmi._native import ffi, lib

# CONSTANTS *******************************************************************

_DATA = Path(__file__).resolve().parents[3] / 'testdata'
_SCORE_TOLERANCE = .015
_DIAGNOSTIC_TOLERANCE = 1.e-12

# INTERNAL FUNCTIONS **********************************************************


def check_abi():
    """Check the installed entry points and the constants used to size caller buffers."""
    for function, count in ((lib.cmi_prepare, 4), (lib.cmi_predict, 7), (lib.cmi_sample, 8)):
        signature = ffi.typeof(function)
        assert signature.result == ffi.typeof('int')
        assert len(signature.args) == count
        assert signature.args[0] == ffi.typeof('double *')
        assert signature.args[-1] == ffi.typeof('int *' if function == lib.cmi_prepare else 'int')
    assert ffi.typeof(lib.cmi_sample).args[3] == ffi.typeof('uint32_t')
    assert (lib.CMI_MAX_INPUT, lib.CMI_MAX_ROW, lib.CMI_KEEP) == (8192, 327, 1000)
    assert lib.cmi_prepare(ffi.NULL, 0, 0, ffi.NULL) == lib.CMI_INVALID


def _check_diagnostics():
    """Exercise tied ranks, location and scale shifts, zero MAD and fixed columns."""
    draw = np.arange(lib.CMI_KEEP)
    chain = np.arange(len(core.SEEDS))[:, None]
    location = (draw // 3) % 13 + chain
    scale = (draw % 17 - 8) * (chain + 1)
    outliers = np.broadcast_to(np.where(draw % 5, 1, 3), location.shape)
    values = np.stack((location, scale, outliers, np.ones_like(location)), axis=-1)
    stats = core.summary(y=values, k=2)
    rhat = [1.0616236780704753, 1.2036721772968098, .9989994994993742, 1.]
    bulk_ess = [514.1251351464706, 1193.5822999760505, 4000., 0.]
    biweight = [7.352728887749494, -.03804257674705032, 1.3298969072164875, 1.]
    quantiles = [[3, 7, 12], [-14, 0, 14], [1, 1, 3], [1, 1, 1]]
    np.testing.assert_allclose(stats['rhat'], rhat, rtol=_DIAGNOSTIC_TOLERANCE)
    np.testing.assert_allclose(stats['bulk_ess'], bulk_ess, rtol=_DIAGNOSTIC_TOLERANCE)
    np.testing.assert_allclose(stats['biweight'], biweight, rtol=_DIAGNOSTIC_TOLERANCE)
    np.testing.assert_array_equal(stats['quantiles'], quantiles)


def _masked(values):
    """Mask the first entry while preserving its original finite value."""
    mask = np.zeros(np.shape(values), dtype=bool)
    mask.flat[0] = True
    return np.ma.array(values, mask=mask)


def _check_profiles(profile):
    """Check both FITS layouts, invalid profiles and missing measurements."""
    for name in ('weak', 'full'):
        packed = prepare(d=load(path=_DATA / (name + '.json')))
        np.testing.assert_allclose(packed, prepare(load(_DATA / (name + '.fits'))), rtol=1.e-12)
    for invalid in (dict(profile, sigma=0), dict(profile, velocity_radii=[3.] * 10),
                    dict(profile, covariance=[[1]])):
        with np.testing.assert_raises(ValueError):
            prepare(invalid)
    for field in ('edges', 'velocity_radii', 'shear', 'counts', 'amplitude', 'calibration',
                  'fg', 'sigma'):
        with np.testing.assert_raises(ValueError):
            prepare(dict(profile, **{field: _masked(profile[field])}))
    with np.testing.assert_raises(ValueError):
        prepare(dict(profile, shear=[_masked(profile['shear'][0])] + profile['shear'][1:]))


def _check_prediction(profile):
    """Check the forward row and the conversion of unaligned and masked parameters."""
    reference = json.loads((_DATA / 'manifest.json').read_text())['forward']
    parameters = np.array(reference['parameters'], dtype=float)
    row = predict(profile=profile, parameters=parameters)
    np.testing.assert_allclose(row, reference['row'], atol=1.e-9, rtol=1.e-9)
    storage = bytearray(parameters.nbytes + 1)
    unaligned = np.frombuffer(storage, dtype=float, offset=1)
    unaligned[:] = parameters
    assert not unaligned.flags.aligned
    np.testing.assert_array_equal(predict(profile, unaligned), row)
    with np.testing.assert_raises(ValueError):
        predict(profile, _masked(parameters))


def _check_fits(profile):
    """Check active parameters, marginal errors and scores for the synthetic layouts."""
    truth = json.loads((_DATA / 'truth.json').read_text())
    lens = fit(profile=profile, velocities=False)
    joint = fit(_DATA / 'weak.fits', keep_draws=True)
    for result, reference in [(lens, .34309403757), (joint, .33429538187)]:
        delta, width = score(fit_result=result, truth=truth)
        print(len(result['names']), 'parameters, Eq. 40', delta, width, 'max R-hat',
              max(result['rhat']))
        if abs(delta - reference) > _SCORE_TOLERANCE:
            raise AssertionError('Inspect sampling or platform difference')
    with np.testing.assert_raises(ValueError):
        score(lens, _masked(truth))
    assert lens['spherical_mass'] is None and 'draws' not in lens
    assert joint['names'] == lens['names'] + ['kappa_ext', 'q', 'depletion']
    assert joint['draws'].shape == (4, 1000, 14)
    draws = joint['draws'].reshape(-1, len(joint['names']))
    np.testing.assert_allclose(joint['covariance'], np.cov(draws, rowvar=False))
    np.testing.assert_allclose(joint['sigma'], draws[:, :len(truth)].std(axis=0, ddof=1))
    full = fit(_DATA / 'full.fits')
    assert full['covariance'].shape == (22, 22)
    assert full['names'][-4:] == ['Wg', 'Wmu', 'n0', 'alpha']


check_abi()
_check_diagnostics()
_weak = load(_DATA / 'weak.json')
_check_profiles(_weak)
_check_prediction(_weak)
_check_fits(_weak)
