# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare the installed wheel and WebAssembly on identical halo measurements."""

# INCLUDES ********************************************************************

import json
from pathlib import Path
import subprocess
import sys

import numpy as np

import halo_reference
from cmi import fit, load
from cmi.halo import compose_covariance, fit_nfw, nfw_kappa, nfw_profile

# CONSTANTS *******************************************************************

_DATA = Path(__file__).resolve().parents[3] / 'testdata'
_MASS = 16.
_CONCENTRATION = 3.5
_DENSITY = .004

# INTERNAL FUNCTIONS **********************************************************


def _case(result, edges, sigma):
    """Supply signed large-scale correlations and independent intrinsic scatter."""
    size = len(edges)
    mode = np.linspace(-.001, .001, size)
    measured = {name: result[name] for name in ('names', 'kappa', 'covariance')}
    return dict(result=measured, edges=edges, rho_critical=_DENSITY, sigma_critical=sigma,
                lss=np.outer(mode, mode), intrinsic=np.diag((.02 * measured['kappa'])**2))


def _synthetic():
    """Perturb a reference projection with reproducible correlated noise."""
    edges = np.geomspace(.05, 5., 10)
    size = len(edges)
    model = halo_reference.nfw_kappa(edges, _MASS, _CONCENTRATION,
                                     rho_critical=_DENSITY, sigma_critical=35.)
    statistical = np.eye(size) * 1.e-6 + 2.e-7
    noise = np.linalg.cholesky(statistical) @ np.random.default_rng(2261).normal(size=size)
    result = dict(kappa=model + noise, covariance=statistical,
                  names=['kappa_' + str(i) for i in range(size)])
    return _case(result, edges, 35.)


def _invalid(case):
    """Violate ordering, component validity, positive definiteness and radial support."""
    result = case['result']
    zeros = np.zeros_like(case['lss'])
    return [
        dict(case, result=dict(result, names=result['names'][::-1])),
        dict(case, intrinsic=-case['intrinsic']),
        dict(case, result=dict(result, covariance=zeros), lss=zeros, intrinsic=zeros),
        dict(case, edges=case['edges'][::-1]),
    ]


def _compare(wasm, *, result, edges, rho_critical, sigma_critical, lss, intrinsic):
    """Check predictions, the fitted minimum and the full correlated quadratic form."""
    geometry = dict(rho_critical=rho_critical, sigma_critical=sigma_critical)
    scatter = dict(lss=lss, intrinsic=intrinsic)
    profile = nfw_profile(edges[0], _MASS, _CONCENTRATION, rho_critical=rho_critical)
    for key, value in profile.items():
        np.testing.assert_allclose(wasm['profile'][key], value, rtol=1.e-12)
    model = nfw_kappa(edges, _MASS, _CONCENTRATION, **geometry)
    np.testing.assert_allclose(wasm['model'], model, rtol=1.e-10)
    size = len(edges)
    total = result['covariance'][:size, :size] + lss + intrinsic
    np.testing.assert_allclose(compose_covariance(result, **scatter), total, rtol=1.e-12)
    np.testing.assert_allclose(wasm['total'], total, rtol=1.e-12)
    native = fit_nfw(result, edges, **geometry, **scatter)
    reference = halo_reference.fit_nfw(np.asarray(edges), result['kappa'], total, **geometry)
    for actual in (native, wasm['fit']):
        for key in ('mass_200c', 'concentration_200c', 'radius_200c', 'kappa'):
            np.testing.assert_allclose(actual[key], reference[key], rtol=2.e-5, err_msg=key)
        np.testing.assert_allclose(actual['covariance'], total, rtol=1.e-12)
        difference = result['kappa'] - actual['kappa']
        residuals = np.linalg.solve(np.linalg.cholesky(total), difference)
        np.testing.assert_allclose(actual['whitened_residuals'], residuals, atol=1.e-10)
        np.testing.assert_allclose(actual['chi2'], difference @ np.linalg.solve(total, difference))
        np.testing.assert_allclose(actual['chi2'], reference['chi2'], rtol=2.e-8)
        np.testing.assert_array_equal(actual['active_bounds'], reference['active_bounds'])
        assert actual['dof'] == size - 2
        assert isinstance(actual['evaluations'], int) and actual['evaluations'] > 0
    for key in ('mass_200c', 'concentration_200c', 'radius_200c', 'kappa', 'whitened_residuals', 'chi2'):
        np.testing.assert_allclose(wasm['fit'][key], native[key], rtol=1.e-7, atol=1.e-8, err_msg=key)


def _check_parity(consumer):
    """Send the wheel's weak inversion and a synthetic profile to the installed npm package."""
    profile = load(_DATA / 'weak.json')
    weak = _case(fit(profile), profile['edges'], profile['sigma'])
    synthetic = _synthetic()
    invalid = _invalid(synthetic)
    for case in invalid:
        with np.testing.assert_raises(ValueError):
            fit_nfw(**case)
    inputs = dict(weak=profile, mass=_MASS, concentration=_CONCENTRATION,
                  cases=[weak, synthetic], invalid=invalid)
    output = subprocess.check_output(['node', consumer], text=True,
                                     input=json.dumps(inputs, default=np.ndarray.tolist, allow_nan=False))
    response = json.loads(output)
    inversion, correlated = response['results']
    bins = len(profile['edges'])
    statistical = weak['result']['covariance'][:bins, :bins]
    np.testing.assert_allclose(response['covariance'], statistical, rtol=1.e-6, atol=1.e-12)
    _compare(inversion, **weak)
    _compare(correlated, **synthetic)
    print('Weak and correlated NFW chi2', inversion['fit']['chi2'], correlated['fit']['chi2'])


if __name__ == '__main__':
    _check_parity(sys.argv[1])
