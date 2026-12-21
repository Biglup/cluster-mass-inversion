# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check published TNG300-1 and A2261 geometry, mass scales and apertures."""

# INCLUDES ********************************************************************

from math import asin, log1p, pi, sqrt

import numpy as np
from astropy import constants as const, units as u
from astropy.cosmology import FlatLambdaCDM
from scipy.integrate import quad
from scipy.optimize import brentq

# CONSTANTS *******************************************************************

COSMOLOGY = FlatLambdaCDM(H0=67.74, Om0=.3089)
CLASH_COSMOLOGY = FlatLambdaCDM(H0=70., Om0=.27)
TNG_REDSHIFT = .21
TNG_MASS_200C = 3.57
TNG_PARTICLE_MASSES = (.00398342749867548, .000743736)
REDSHIFT = .225
MASS_200C = 17.1
CONCENTRATION_200C = 3.43
SIGMA_CRITICAL = 34.2
ANGLES_ARCSEC = (10., 20., 30., 40.)
MASS_H70 = (1.91, 4.79, 7.67, 10.42)
ERROR_H70 = (.31, .69, 1.26, 1.84)

# INTERNAL FUNCTIONS **********************************************************


def _sphere(x):
    """Return NFW mass inside x scale radii in units of 4 pi rho_s r_s cubed."""
    return log1p(x) - x / (1 + x)


def _cylinder(x):
    """Add the polar caps of shells beyond the aperture, using t = R / r."""
    def caps(t):
        """Integrate the fraction of each shell inside the cylinder."""
        return x**2 * t / ((x + t)**2 * (1 + sqrt(1 - t**2)))

    return _sphere(x) + quad(caps, 0, 1, epsabs=0, epsrel=1.e-11)[0]


# PUBLIC FUNCTIONS ************************************************************


def apertures():
    """Return CLASH Table 1 radii in Mpc/h and masses and errors in 1e14 Msun/h."""
    distance = COSMOLOGY.angular_diameter_distance(REDSHIFT).to_value(u.Mpc)
    radii = distance * COSMOLOGY.h * np.deg2rad(np.array(ANGLES_ARCSEC) / 3600)
    factor = .1 * .7
    return radii, factor * np.array(MASS_H70), factor * np.array(ERROR_H70)


def critical_density(z=REDSHIFT):
    """Return the volume density at the cluster in 1e14 h squared Msun/Mpc cubed."""
    density = COSMOLOGY.critical_density(z).to_value(u.Msun / u.Mpc**3)
    return density / (1.e14 * COSMOLOGY.h**2)


def radius_200c(mass=MASS_200C, z=REDSHIFT):
    """Compute the physical overdensity radius in Mpc/h from the reported mass."""
    return (3 * mass / (800 * pi * critical_density(z)))**(1 / 3)


def mass_500c():
    """Solve for the A2261 NFW mass at 500 times the local critical density."""
    def contrast(ratio):
        """Compare enclosed mass fractions at a trial R500c / R200c."""
        enclosed = _sphere(CONCENTRATION_200C * ratio) / _sphere(CONCENTRATION_200C)
        return enclosed - (500 / 200) * ratio**3

    ratio = brentq(contrast, .01, 1.)
    return MASS_200C * (500 / 200) * ratio**3


def clash_calibration():
    """Check the 2014 effective source depths and convert the count slope to alpha."""
    lens = CLASH_COSMOLOGY.comoving_distance(.224)
    sources = CLASH_COSMOLOGY.comoving_distance([.88, 1.26])
    return 1 - (lens / sources).value, 2.5 * np.array([.14, .04])


def geometry(z, inner, outer):
    """Convert ten logarithmic weak rings in arcmin to Mpc/h and compute Sigma_cr,infinity."""
    distance = COSMOLOGY.angular_diameter_distance(z)
    angles = np.geomspace(inner, outer, 11)
    edges = distance.to_value(u.Mpc) * COSMOLOGY.h * np.deg2rad(angles / 60)
    beta = 1 - COSMOLOGY.comoving_distance(z) / COSMOLOGY.comoving_distance(20000.)
    surface = const.c**2 / (4 * pi * const.G * distance * beta)
    return edges, surface.to_value(u.Msun / u.Mpc**2) / (1.e14 * COSMOLOGY.h)


def tng_width(z):
    """Evaluate the Eq. 39 full angular width in units of the adopted pixel size."""
    distance = COSMOLOGY.comoving_distance(z).to_value(u.Mpc)
    return 2 * asin((1 + z) * 10 / distance) / 5.e-5


def snapshot_redshift():
    """Estimate snapshot 83 redshift from the public lookback time in Gyr."""
    return brentq(lambda z: COSMOLOGY.lookback_time(z).to_value(u.Gyr) - 2.665, 0., 1.)


def particle_masses():
    """Return TNG300-1 dark matter particle and mean gas cell masses in Msun."""
    return np.array(TNG_PARTICLE_MASSES) * 1.e10 / COSMOLOGY.h


def nfw_masses():
    """Project the published central mass and concentration at the four apertures."""
    radii, _, _ = apertures()
    scale = radius_200c() / CONCENTRATION_200C
    normalization = MASS_200C / _sphere(CONCENTRATION_200C)
    return normalization * np.array([_cylinder(radius / scale) for radius in radii])


def residuals(radii, projected_mass):
    """Compare cumulative masses in 1e14 Msun/h at the CLASH radii in Mpc/h."""
    edges, observed, errors = apertures()
    for values in (radii, projected_mass):
        data = np.asarray(values)
        if (hasattr(values, 'unit') or np.ma.is_masked(values) or data.dtype.kind not in 'iuf'
                or data.shape != edges.shape or not np.isfinite(data).all()):
            raise ValueError('Expected four finite values in profile units')
    if not np.allclose(radii, edges, rtol=1.e-8, atol=0):
        raise ValueError('Expected the four A2261 aperture radii in Mpc/h')
    masses = np.asarray(projected_mass, dtype=float)
    if masses[0] < 0 or np.any(np.diff(masses) < 0):
        raise ValueError('Expected nonnegative cumulative projected masses')
    return (masses - observed) / errors


def main():
    """Print the independent projection and signed differences in quoted errors."""
    radii, observed, errors = apertures()
    model = nfw_masses()
    estimate = snapshot_redshift()
    beta, alpha = clash_calibration()
    print(f'TNG300-1 map spans {tng_width(TNG_REDSHIFT):.4f} pixel intervals at z = {TNG_REDSHIFT}')
    print(f'At estimated z = {estimate:.6f} the span is {tng_width(estimate):.4f} intervals')
    print('Dark matter particle and mean gas cell masses (Msun)', particle_masses())
    print('CLASH shear and count depths', beta, 'alpha and error', alpha)
    for name, z, mass, inner, outer in [
        ('TNG300-1', TNG_REDSHIFT, TNG_MASS_200C, 2., 35.),
        ('A2261', REDSHIFT, MASS_200C, .9, 16.)
    ]:
        edges, sigma = geometry(z, inner, outer)
        print(f'{name} R200c = {radius_200c(mass, z):.6f} Mpc/h')
        print(f'Sigma_cr,infinity = {sigma:.6f} (1e14 h Msun/Mpc^2)')
        print('Weak lensing edges (Mpc/h)', edges)
    print(f'A2261 spherical NFW M500c = {mass_500c():.6f} (1e14 Msun/h)')
    print('A2261 aperture masses in 1e14 Msun/h')
    print('arcsec   Mpc/h     CLASH    error      NFW    residual')
    for row in zip(ANGLES_ARCSEC, radii, observed, errors, model, residuals(radii, model)):
        print('%6.0f %9.6f %8.4f %8.4f %9.6f %9.4f' % row)


if __name__ == '__main__':
    main()
