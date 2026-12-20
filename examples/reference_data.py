# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare published A2261 aperture constraints with a spherical NFW projection."""

# INCLUDES ********************************************************************

from math import log1p, pi, sqrt

import numpy as np
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM
from scipy.integrate import quad

# CONSTANTS *******************************************************************

COSMOLOGY = FlatLambdaCDM(H0=67.74, Om0=.3089)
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


def critical_density():
    """Return the volume density at the cluster in 1e14 h squared Msun/Mpc cubed."""
    density = COSMOLOGY.critical_density(REDSHIFT).to_value(u.Msun / u.Mpc**3)
    return density / (1.e14 * COSMOLOGY.h**2)


def radius_200c():
    """Compute the physical overdensity radius in Mpc/h from the reported mass."""
    return (3 * MASS_200C / (800 * pi * critical_density()))**(1 / 3)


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
    print(f'R200c = {radius_200c():.6f} Mpc/h')
    print('A2261 aperture masses in 1e14 Msun/h')
    print('arcsec   Mpc/h     CLASH    error      NFW    residual')
    for row in zip(ANGLES_ARCSEC, radii, observed, errors, model, residuals(radii, model)):
        print('%6.0f %9.6f %8.4f %8.4f %9.6f %9.4f' % row)


if __name__ == '__main__':
    main()
