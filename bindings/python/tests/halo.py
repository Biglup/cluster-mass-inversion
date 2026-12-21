# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Independent spherical projection and correlated convergence checks."""

# INCLUDES ********************************************************************

from math import cosh, pi, sqrt

import numpy as np
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM
from scipy.integrate import quad

import halo_reference
from cmi.halo import compose_covariance, fit_nfw, nfw_kappa, nfw_profile

# CONSTANTS *******************************************************************

COSMOLOGY = FlatLambdaCDM(H0=70, Om0=.3)
DENSITY = COSMOLOGY.critical_density(.25).to(u.Msun / u.Mpc**3)
MASS = 16.
CONCENTRATION = 3.5
RADIUS = (3 * MASS * 1.e14 * u.Msun / COSMOLOGY.h / (800 * pi * DENSITY)) ** (1 / 3)
SCALE = RADIUS.to_value(u.Mpc) * COSMOLOGY.h / CONCENTRATION
GEOMETRY = dict(rho_critical=DENSITY.value / (1.e14 * COSMOLOGY.h**2), sigma_critical=35.)
FIT_TOLERANCE = 2.e-5
RESIDUAL_TOLERANCE = 2.e-4

# INTERNAL FUNCTIONS **********************************************************


def _shell(x):
    """Return the spherical mass integrand in units of 4 pi rho_s r_s^3."""
    return x / (1 + x)**2


def _reference(edges):
    """Integrate the 3D density along each sight line and over projected area."""
    def sight_line(t, x):
        """Use z = R sinh(t) to resolve the central cusp."""
        return 1 / (1 + x * cosh(t))**2

    def surface(fraction, inner, outer):
        """Sample a radius uniformly in enclosed area and integrate both half lines."""
        x = sqrt(inner**2 + fraction * (outer**2 - inner**2))
        return 2 * quad(sight_line, 0, 60, args=(x,), epsabs=0, epsrel=2.e-12)[0]

    density = MASS / (4 * pi * SCALE**3 * quad(_shell, 0, CONCENTRATION)[0])
    means = []
    inner = 0.
    for outer in edges / SCALE:
        means.append(quad(surface, 0, 1, args=(inner, outer), epsabs=0, epsrel=2.e-11)[0])
        inner = outer
    return density * SCALE * np.array(means) / GEOMETRY['sigma_critical']


def _result(kappa):
    """Include a correlated exterior parameter outside the convergence block."""
    size = len(kappa)
    labels = ['kappa_' + str(i) for i in range(size)] + ['kappa_ext', 'q']
    statistical = np.eye(size + 2) * 1.e-6 + 2.e-7
    return dict(names=labels, covariance=statistical, kappa=kappa)


def _check_covariance():
    """Verify the marginal block, signed correlations and independent component checks."""
    result = _result([.5, .2, .1])
    vector = np.array([.01, -.002, .003])
    cosmic = np.outer(vector, vector)
    intrinsic = np.diag([.001, 0, .002])
    total = compose_covariance(result, lss=cosmic, intrinsic=intrinsic)
    np.testing.assert_allclose(total, np.eye(3) * 1.e-6 + 2.e-7 + cosmic + intrinsic)
    np.testing.assert_allclose(result['covariance'], np.eye(5) * 1.e-6 + 2.e-7)
    for invalid in (np.eye(5), np.ones(3), np.eye(3).ravel(), np.ones((3, 1, 3)),
                    np.eye(3) * np.nan, np.eye(3, dtype=complex),
                    np.ma.masked_equal(np.eye(3), 1),
                    -np.eye(3) * 1.e-16, np.tril(np.ones((3, 3))),
                    [[1, .9, .9], [.9, 1, -.9], [.9, -.9, 1]],
                    [[0, 1.e-30, 0], [1.e-30, 1, 0], [0, 0, 1]]):
        with np.testing.assert_raises(ValueError):
            compose_covariance(result, lss=invalid, intrinsic=intrinsic)
        with np.testing.assert_raises(ValueError):
            compose_covariance(result, lss=cosmic, intrinsic=invalid)
    for invalid in ({}, dict(result, names=result['names'][::-1]),
                    dict(result, names=result['names'] + ['q']), dict(result, kappa=[1, 2]),
                    dict(result, kappa=[1, 2, np.inf]), dict(result, kappa=[[1, 2, 3]]),
                    dict(result, covariance=np.eye(3)), dict(result, covariance=np.eye(5).ravel()),
                    dict(result, covariance=np.diag([1., 1., 1., 1., -1.]))):
        with np.testing.assert_raises(ValueError):
            compose_covariance(invalid, lss=cosmic, intrinsic=intrinsic)


def _check_masked_inputs():
    """Reject missing variances, convergence and radii inside numeric sequences."""
    result = _result([.5, .2, .1])
    matrix = np.eye(3)
    rows = np.ma.array(matrix, mask=np.eye(3, dtype=bool))
    statistical = np.ma.array(result['covariance'], mask=np.eye(5, dtype=bool))
    missing = np.ma.array(.2, mask=True)
    expected = compose_covariance(result, lss=matrix, intrinsic=matrix)
    for sequence in (list, tuple):
        values = sequence(matrix.tolist())
        np.testing.assert_allclose(compose_covariance(result, lss=values, intrinsic=values), expected)
        with np.testing.assert_raises_regex(ValueError, 'Masked'):
            compose_covariance(result, lss=sequence(rows), intrinsic=matrix)
        with np.testing.assert_raises_regex(ValueError, 'Masked'):
            compose_covariance(result, lss=matrix, intrinsic=sequence(rows))
        with np.testing.assert_raises_regex(ValueError, 'Masked'):
            compose_covariance(dict(result, covariance=sequence(statistical)),
                               lss=matrix, intrinsic=matrix)
        with np.testing.assert_raises_regex(ValueError, 'Masked'):
            fit_nfw(_result(sequence([.5, missing, .1])), [.1, .2, .3],
                    lss=matrix, intrinsic=matrix, **GEOMETRY)
        with np.testing.assert_raises_regex(ValueError, 'Masked'):
            nfw_kappa(sequence([.1, missing, .3]), MASS, CONCENTRATION, **GEOMETRY)


def _check_profile():
    """Check the local density and enclosed mass against integrated spherical shells."""
    parameters = dict(mass_200c=MASS, concentration_200c=CONCENTRATION,
                      rho_critical=GEOMETRY['rho_critical'])
    normalization = MASS / quad(_shell, 0, CONCENTRATION)[0]
    for x in (.01, 1., CONCENTRATION, 2 * CONCENTRATION):
        result = nfw_profile(radius=x * SCALE, **parameters)
        density = normalization / (4 * pi * SCALE**3 * x * (1 + x)**2)
        np.testing.assert_allclose(result['density'], density, rtol=1.e-11)
        np.testing.assert_allclose(result['enclosed_mass'], normalization * quad(_shell, 0, x)[0],
                                   rtol=1.e-11)
        np.testing.assert_allclose(result['radius_200c'], CONCENTRATION * SCALE, rtol=1.e-11)
        np.testing.assert_allclose(result['scale_radius'], SCALE, rtol=1.e-11)
    for name in ('radius', 'mass_200c', 'concentration_200c', 'rho_critical'):
        for invalid in (0, [1.], True, np.inf, np.ma.masked, 1. * u.Mpc, 1.e14):
            values = dict(parameters, radius=SCALE)
            values[name] = invalid
            with np.testing.assert_raises(ValueError):
                nfw_profile(**values)
    for radius in (1.e-13, 20.):
        with np.testing.assert_raises(ValueError):
            nfw_profile(radius, **parameters)


def _check_projection():
    """Compare the disk, broad and thin rings, including both sides of the scale radius."""
    edges = SCALE * np.array([1.e-8, .001, .35, .5, 1 - 1.e-10, 1., 1 + 1.e-10, 2., 30.])
    model = nfw_kappa(edges, MASS, CONCENTRATION, **GEOMETRY)
    np.testing.assert_allclose(model, _reference(edges), rtol=1.e-9)
    np.testing.assert_allclose(nfw_kappa(edges, MASS, CONCENTRATION,
                                         rho_critical=GEOMETRY['rho_critical'], sigma_critical=70.),
                               model / 2)
    for invalid in ([], [0], [-1], [1, 1], [1, .5], [np.nan], [[1]], [20],
                    [True, 2.], [1., 2. * u.one], edges * u.Mpc):
        with np.testing.assert_raises(ValueError):
            nfw_kappa(invalid, MASS, CONCENTRATION, **GEOMETRY)
    for name in ('mass_200c', 'concentration_200c', 'rho_critical', 'sigma_critical'):
        for invalid in (0, -1, [1], np.inf, np.nan, 1.e14, True):
            parameters = dict(GEOMETRY, mass_200c=MASS, concentration_200c=CONCENTRATION)
            parameters[name] = invalid
            with np.testing.assert_raises(ValueError):
                nfw_kappa(edges, **parameters)


def _check_projection_limits():
    """Cover the physical endpoints and transitions in the projected mass and ring width."""
    edges = SCALE * np.array([.49999, .5, .50001, .99994, .99996, 1., 1.00004, 1.00006,
                              2., 2.000019, 2.00004])
    edges = np.r_[1.e-12, edges, np.nextafter(20., 0.)]
    for mass, concentration, density, surface in ((MASS, CONCENTRATION, GEOMETRY['rho_critical'], 35.),
                                                  (1., .1, .001, 1.e8), (100., 10., 10., .001)):
        geometry = dict(rho_critical=density, sigma_critical=surface)
        expected = halo_reference.nfw_kappa(edges, mass, concentration, **geometry)
        actual = nfw_kappa(edges, mass, concentration, **geometry)
        np.testing.assert_allclose(actual, expected, rtol=1.e-9)


def _compare_fit(result, edges, *, rho_critical, sigma_critical, lss, intrinsic):
    """Compare the correlated minimum and signed residuals in units of measurement error."""
    size = len(edges)
    covariance = result['covariance'][:size, :size] + lss + intrinsic
    geometry = dict(rho_critical=rho_critical, sigma_critical=sigma_critical)
    expected = halo_reference.fit_nfw(edges, result['kappa'], covariance, **geometry)
    actual = fit_nfw(result, edges, lss=lss, intrinsic=intrinsic, **geometry)
    for key in ('mass_200c', 'concentration_200c', 'radius_200c', 'kappa'):
        np.testing.assert_allclose(actual[key], expected[key], rtol=FIT_TOLERANCE, err_msg=key)
    np.testing.assert_allclose(actual['covariance'], covariance, rtol=1.e-12)
    np.testing.assert_allclose(actual['chi2'], expected['chi2'], rtol=2.e-8, atol=1.e-12)
    np.testing.assert_allclose(actual['whitened_residuals'], expected['whitened_residuals'],
                               atol=RESIDUAL_TOLERANCE, rtol=RESIDUAL_TOLERANCE)
    np.testing.assert_array_equal(actual['active_bounds'], expected['active_bounds'])
    assert actual['dof'] == expected['dof']
    assert actual['evaluations'] > 0
    return actual


def _check_bounded_fits():
    """Project halos beyond each allowed limit to force one active bound at a time."""
    edges = np.geomspace(.03, 12., 15)
    geometry = dict(rho_critical=.004, sigma_critical=90.)
    cosmic = np.full((len(edges), len(edges)), 3.e-7)
    for mass, concentration, bounds in ((.8, 4., [-1, 0]), (120., 4., [1, 0]),
                                        (15., .07, [0, -1]), (15., 12., [0, 1])):
        observed = halo_reference.nfw_kappa(edges, mass, concentration, **geometry)
        intrinsic = np.diag((.02 * observed)**2)
        fitted = _compare_fit(_result(observed), edges, lss=cosmic, intrinsic=intrinsic, **geometry)
        np.testing.assert_array_equal(fitted['active_bounds'], bounds)


def _check_buffers():
    """Project an unaligned grid and fit strided views at the maximum bin count."""
    edges = np.frombuffer(bytearray(65 * np.dtype(float).itemsize + 1), dtype=float, offset=1)
    edges[:] = np.geomspace(.04, 8., len(edges))
    expected = halo_reference.nfw_kappa(edges, MASS, CONCENTRATION, **GEOMETRY)
    np.testing.assert_allclose(nfw_kappa(edges, MASS, CONCENTRATION, **GEOMETRY), expected)
    with np.testing.assert_raises(ValueError):
        compose_covariance(_result(expected), lss=np.eye(65), intrinsic=np.eye(65))
    result = _result(np.repeat(expected[:-1], 2)[::2])
    cosmic = (np.eye(128) * 1.e-7)[::2, ::2]
    inputs = dict(GEOMETRY, lss=cosmic, intrinsic=np.zeros_like(cosmic))
    _compare_fit(result, edges[:-1], **inputs)
    with np.testing.assert_raises(ValueError):
        fit_nfw(result, edges[:-1, None], **inputs)
    names = result['names'] + ['extra_' + str(i) for i in range(6)]
    with np.testing.assert_raises(ValueError):
        compose_covariance(dict(result, names=names, covariance=np.eye(len(names))),
                           lss=cosmic, intrinsic=cosmic)


def _check_numeric_errors():
    """Distinguish an overflowing covariance input from a numerical fit failure."""
    result = _result([5., 5., 5.])
    huge = np.eye(3) * np.finfo(float).max
    with np.testing.assert_raises(ValueError):
        compose_covariance(result, lss=huge, intrinsic=huge)
    result['covariance'] = np.eye(5) * np.finfo(float).tiny
    with np.testing.assert_raises(ArithmeticError):
        fit_nfw(result, [.1, .2, .4], rho_critical=.004, sigma_critical=350.,
                lss=np.zeros((3, 3)), intrinsic=np.zeros((3, 3)))


def _check_fit():
    """Recover known parameters and check the correlated quadratic form with noise."""
    edges = SCALE * np.geomspace(.1, 7, 10)
    truth = _reference(edges)
    result = _result(truth)
    size = len(edges)
    cosmic = 5.e-7 * np.ones((size, size))
    intrinsic = np.diag((.01 * truth)**2)
    inputs = dict(GEOMETRY, lss=cosmic, intrinsic=intrinsic)
    recovered = _compare_fit(result, edges, **inputs)
    actual = [recovered['mass_200c'], recovered['concentration_200c'], recovered['radius_200c']]
    np.testing.assert_allclose(actual, [MASS, CONCENTRATION, SCALE * CONCENTRATION], rtol=1.e-7)
    assert recovered['chi2'] < 1.e-12
    assert recovered['dof'] == size - 2
    covariance = result['covariance'][:size, :size] + cosmic + intrinsic
    noise = np.linalg.cholesky(covariance) @ np.random.default_rng(2261).normal(size=size)
    noisy = _compare_fit(dict(result, kappa=truth + noise), edges, **inputs)
    difference = truth + noise - noisy['kappa']
    chi2 = difference @ np.linalg.solve(covariance, difference)
    np.testing.assert_allclose(noisy['chi2'], chi2)
    np.testing.assert_allclose(noisy['whitened_residuals'] @ noisy['whitened_residuals'], chi2)
    np.testing.assert_allclose([noisy['mass_200c'], noisy['concentration_200c']],
                               [MASS, CONCENTRATION], rtol=.05)
    zeros = np.zeros_like(covariance)
    with np.testing.assert_raises(ValueError):
        fit_nfw(dict(result, covariance=zeros, names=result['names'][:size]), edges,
                lss=zeros, intrinsic=zeros, **GEOMETRY)
    with np.testing.assert_raises(ValueError):
        fit_nfw(result, edges[:-1], **inputs)
    with np.testing.assert_raises(ValueError):
        fit_nfw(_result(truth[:2]), edges[:2], lss=np.eye(2), intrinsic=np.eye(2), **GEOMETRY)
    limited = fit_nfw(dict(result, kappa=truth * .01), edges, **inputs)
    assert limited['active_bounds'][0] == -1
    print('NFW M200c, c200c, R200c', recovered['mass_200c'], recovered['concentration_200c'],
          recovered['radius_200c'], 'noisy chi2', noisy['chi2'])


if __name__ == '__main__':
    _check_covariance()
    _check_masked_inputs()
    _check_profile()
    _check_projection()
    _check_projection_limits()
    _check_buffers()
    _check_numeric_errors()
    _check_fit()
    _check_bounded_fits()
