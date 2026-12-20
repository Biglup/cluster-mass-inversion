/**
 * \file nfw.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Density and projection of an untruncated Navarro-Frenk-White halo.
 *
 * \cond LICENSE
 * SPDX-License-Identifier: Apache-2.0
 * Copyright 2026 Biglup Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License").
 * You may obtain a copy at https://www.apache.org/licenses/LICENSE-2.0
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 * \endcond
 */

/* INCLUDES *********************************************************************/

#include "numeric.h"
#include <cmi/halo/profile.h>
#include <stddef.h>

/* CONSTANTS ********************************************************************/

static const double minimum_radius = 1.e-12;
static const double maximum_radius = 20.0;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Check the halo parameters and critical volume density in profile units.
 */
static bool
valid_halo(double mass, double concentration, double rho_critical)
{
  return (mass >= 1.0) && (mass <= 100.0) && (concentration >= 0.1) && (concentration <= 10.0) && (rho_critical >= 1.e-3) &&
    (rho_critical <= 10.0);
}

/**
 * \brief Find the radius at which the mean density equals 200 times the critical density.
 */
static double
halo_radius(double mass, double rho_critical)
{
  static const double overdensity = 200.0;

  return cmi_pow((3.0 * mass) / (4.0 * CMI_PI * overdensity * rho_critical), 1.0 / 3.0);
}

/**
 * \brief Integrate the spherical density, expanding -log(1-y)-y near the cusp.
 */
static double
nfw_mass_integral(double x)
{
  const double y = x / (1.0 + x);
  double       value;

  if (y < 1.e-3)
  {
    value = y * y * (0.5 + (y * ((1.0 / 3.0) + (y * (0.25 + (y * (0.2 + (y / 6.0))))))));
  }
  else
  {
    value = cmi_log1p(x) - y;
  }

  return value;
}

/**
 * \brief Evaluate the dimensionless cylindrical mass and local surface density.
 *
 * Rationalize the logarithmic difference near the origin and expand in x^2 - 1
 * across the removable singularity at the scale radius.
 */
static double
projected_mass(double x, double* surface)
{
  const double offset    = (x - 1.0) * (x + 1.0);
  const double root      = cmi_sqrt((offset < 0.0) ? -offset : offset);
  const double logarithm = cmi_log(2.0 / x);
  double       mass;

  if (x < 0.5)
  {
    const double difference = (x * x) / (1.0 + root);

    mass     = ((difference * logarithm) + cmi_log1p(-difference / 2.0)) / root;
    *surface = (mass + logarithm - 1.0) / (-offset);
  }
  else if ((offset > -1.e-4) && (offset < 1.e-4))
  {
    *surface = (1.0 / 3.0) - (offset * (0.2 - (offset * ((1.0 / 7.0) - (offset / 9.0)))));
    mass     = 1.0 - (offset * (*surface)) - logarithm;
  }
  else
  {
    const double factor = ((x < 1.0) ? cmi_atanh(root) : cmi_atan(root)) / root;

    mass     = factor - logarithm;
    *surface = (1.0 - factor) / offset;
  }

  return mass;
}

/**
 * \brief Divide the difference of cylindrical masses by the ring area.
 * Thin rings use the midpoint surface density to avoid cancellation.
 */
static void
project_annuli(const double* edges, int bins, double scale, double normalization, double* output)
{
  static const double thin_annulus = 1.e-5;

  double lower    = 0.0;
  double previous = 0.0;

  for (int i = 0; i < bins; i++)
  {
    const double upper = edges[i] / scale;
    double       surface;
    const double mass = projected_mass(upper, &surface);

    if ((upper - lower) < (thin_annulus * upper))
    {
      (void)projected_mass((upper + lower) / 2.0, &surface);
    }
    else
    {
      surface = (2.0 * (mass - previous)) / ((upper - lower) * (upper + lower));
    }

    output[i] = normalization * surface;
    lower     = upper;
    previous  = mass;
  }
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_nfw_profile(double radius, double mass, double concentration, double rho_critical, cmi_nfw_profile_t* result)
{
  int status = CMI_INVALID;

  if ((result != NULL) && (radius >= minimum_radius) && (radius < maximum_radius) && valid_halo(mass, concentration, rho_critical))
  {
    const double radius_200c   = halo_radius(mass, rho_critical);
    const double scale         = radius_200c / concentration;
    const double x             = radius / scale;
    const double normalization = mass / nfw_mass_integral(concentration);

    result->density       = normalization / (4.0 * CMI_PI * scale * scale * scale * x * cmi_square(1.0 + x));
    result->enclosed_mass = normalization * nfw_mass_integral(x);
    result->radius_200c   = radius_200c;
    result->scale_radius  = scale;
    status                = CMI_OK;
  }

  return status;
}

int
cmi_nfw_kappa(
  const double* edges,
  int           bins,
  double        mass,
  double        concentration,
  double        rho_critical,
  double        sigma_critical,
  double*       output,
  int           capacity)
{
  int status = CMI_INVALID;

  if (
    (edges != NULL) && (output != NULL) && (output != edges) && (bins > 0) && valid_halo(mass, concentration, rho_critical) &&
    (sigma_critical >= 1.e-3) && (sigma_critical <= 1.e8))
  {
    status          = (capacity < bins) ? CMI_CAPACITY : CMI_OK;
    double previous = 0.0;

    for (int i = 0; (i < bins) && (status == CMI_OK); i++)
    {
      if (!((edges[i] >= minimum_radius) && (edges[i] < maximum_radius) && (edges[i] > previous)))
      {
        status = CMI_INVALID;
      }

      previous = edges[i];
    }

    if (status == CMI_OK)
    {
      const double scale         = halo_radius(mass, rho_critical) / concentration;
      const double normalization = mass / (2.0 * CMI_PI * scale * scale * nfw_mass_integral(concentration) * sigma_critical);

      project_annuli(edges, bins, scale, normalization, output);
    }
  }

  return status;
}
