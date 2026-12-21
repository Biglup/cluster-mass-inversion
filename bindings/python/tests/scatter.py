# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare radial covariance to independent SciPy quadrature and WebAssembly."""

# INCLUDES ********************************************************************

import json
import subprocess
import sys

import numpy as np
from astropy import units as u
from scipy.integrate import quad_vec
from scipy.special import j1

from cmi.halo import compose_covariance
from cmi.scatter import intrinsic_covariance, lss_covariance

# INTERNAL FUNCTIONS **********************************************************


def _reference(theta, ell, power, inner_bins=0, inner_power=None, cross_power=None):
    """Integrate the Bessel boundary terms with adaptive Gauss-Kronrod quadrature."""
    edges = np.r_[0., theta]

    def integrand(node):
        """Evaluate the source-pair power and signed annulus windows at one multipole."""
        x = node * edges
        window = 2. * np.diff(x * j1(x)) / np.diff(x**2)
        field = np.full((len(theta), len(theta)), np.interp(node, ell, power))
        if inner_bins:
            field[:inner_bins, :inner_bins] = np.interp(node, ell, inner_power)
            cross = np.interp(node, ell, cross_power)
            field[:inner_bins, inner_bins:] = cross
            field[inner_bins:, :inner_bins] = cross
        return node / (2. * np.pi) * field * np.outer(window, window)

    return quad_vec(integrand, ell[0], ell[-1], points=ell, epsrel=1.e-12)[0]


def _oscillations():
    """Recover signed disk windows from narrow spectral bands using area additivity."""
    theta = np.array([1.e-9, .01])
    area = (theta / theta[-1])**2
    weights = np.diff(np.r_[0., area])
    arguments = np.r_[np.geomspace(.001, 9999., 200), 1., 3.8317059702075125, 20., 20.001]
    errors = []
    for x in arguments:
        center = x / theta[-1]
        nodes = center + np.array([-1.e-5, 1.e-5])
        power = np.full(2, 2. * np.pi / (center * (nodes[1] - nodes[0])))
        matrix = lss_covariance(theta, nodes, power)
        disk = matrix[0] @ weights / np.sqrt(matrix[0, 0])
        errors.append(abs(.5 * x * disk - j1(x)))
    print('Maximum absolute J1 error', max(errors))
    assert max(errors) < 1.e-12


def _units(pair):
    """Reject physical units before converting inputs to native doubles."""
    class WithUnits(int):
        """Integer with units that would be lost during conversion."""

        units = 'bins'

    for field in ('theta', 'ell', 'power', 'inner_power', 'cross_power'):
        with np.testing.assert_raises_regex(ValueError, 'declared units'):
            lss_covariance(**dict(pair, **{field: pair[field] * u.deg}))
    with np.testing.assert_raises_regex(ValueError, 'declared units'):
        lss_covariance(**dict(pair, inner_bins=WithUnits(2)))
    with np.testing.assert_raises_regex(ValueError, 'declared units'):
        intrinsic_covariance([.3 * u.percent], fraction=.2)
    with np.testing.assert_raises_regex(ValueError, 'declared units'):
        intrinsic_covariance([.3], fraction=.2 * u.percent)


def _invalid(case):
    """Check shapes, unsupported ranges, population splits and indefinite spectra."""
    for change in [dict(theta=[0.]), dict(theta=[.01, .01001]), dict(theta=[.2]),
                   dict(theta=[1.e-10]), dict(theta=[.01] * 65), dict(power=[.1]),
                   dict(ell=[1.] * 5), dict(ell=[0., 10., 20., 30., 2.e6]),
                   dict(ell=[0., 10., 20., 30., 2.e8], theta=[1.e-9]),
                   dict(ell=np.arange(8193)), dict(ell=[-1., 1., 2., 3., 4.]),
                   dict(power=[-1.] * 5), dict(inner_bins=1), dict(inner_bins=True),
                   dict(inner_power=case['power']), dict(inner_bins=1, inner_power=case['power'],
                                                        cross_power=list(2. * case['power']))]:
        with np.testing.assert_raises(ValueError):
            lss_covariance(**dict(case, **change))
    for profile, fraction in [([], .2), ([-1.], .2), ([.3], -.2), ([.3], np.nan),
                              ([.3], [.2]), (np.ma.array([.3], mask=True), .2)]:
        with np.testing.assert_raises(ValueError):
            intrinsic_covariance(profile, fraction=fraction)


def _compare(consumer):
    """Compare mono- and two-population results in both installed bindings."""
    single = dict(theta=[.00001, .0001, .001, .0098, .01],
                  ell=[0., 75., 450., 1400., 20000.],
                  power=np.array([1., 1.5, 1., .4, .03]) * 1.e-9)
    pair = dict(single, inner_bins=2, inner_power=single['power'] * 4.,
                cross_power=single['power'] * np.array([1., .5, 0., -1., -1.5]))
    kappa = np.array([.6, .3, .1, .05, 0.])
    inputs = dict(single=single, pair=pair, kappa=kappa)
    output = subprocess.check_output(['node', consumer], text=True,
                                     input=json.dumps(inputs, default=np.ndarray.tolist))
    wasm = json.loads(output)
    intrinsic = intrinsic_covariance(kappa, fraction=.2)
    np.testing.assert_allclose(intrinsic, np.diag((.2 * kappa)**2))
    np.testing.assert_allclose(wasm['intrinsic'], intrinsic)
    np.testing.assert_array_equal(intrinsic_covariance(kappa, fraction=0.), np.zeros((5, 5)))
    for name in ('single', 'pair'):
        reference = _reference(**inputs[name])
        matrix = lss_covariance(**inputs[name])
        for result in (matrix, wasm[name]):
            np.testing.assert_allclose(result, reference, rtol=2.e-10, atol=1.e-16)
            np.testing.assert_array_equal(result, np.transpose(result))
            assert np.linalg.eigvalsh(result).min() >= -1.e-16
        fit = dict(kappa=kappa, names=['kappa_' + str(i) for i in range(5)], covariance=np.eye(5))
        total = compose_covariance(fit, lss=matrix, intrinsic=intrinsic)
        np.testing.assert_allclose(total, np.eye(5) + reference + intrinsic, atol=1.e-16)
    _invalid(single)
    _units(pair)


if __name__ == '__main__':
    _oscillations()
    _compare(sys.argv[1])
