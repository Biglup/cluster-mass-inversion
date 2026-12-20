/**
 * \file cosmology.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Distances and source calibration following Umetsu et al. (2025), equations 1, 5 to 7 and 37.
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
#include <cmi/cosmology.h>
#include <stddef.h>

/* CONSTANTS ********************************************************************/

static const double speed_km_s            = 299792.458;
static const double hubble_per_h          = 100.0;
static const double gravity_per_mass_unit = 4.30091727003628e5;
static const double cosmology_pi          = 3.14159265358979323846;
static const double max_redshift          = 20000.0;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Evaluate the distance integrand at x = 1 / sqrt(1 + z).
 */
static double
integrand(double x, double omega_m)
{
  const double cube = x * x * x;

  return 2.0 / cmi_sqrt(omega_m + ((1.0 - omega_m) * cube * cube));
}

/**
 * \brief Apply eight-point Gauss-Legendre quadrature on each equal subinterval.
 */
static double
integrate_distance(double lower, double width, double omega_m, int panels)
{
  static const double nodes[4]   = { .1834346424956498, .5255324099163290, .7966664774136267, .9602898564975362 };
  static const double weights[4] = { .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763 };

  const double half = width / (2.0 * (double)panels);
  double       sum  = 0.0;

  for (int i = 0; i < panels; i++)
  {
    const double center = lower + (((2.0 * (double)i) + 1.0) * half);

    for (int j = 0; j < 4; j++)
    {
      const double offset = half * nodes[j];

      sum += weights[j] * (integrand(center - offset, omega_m) + integrand(center + offset, omega_m));
    }
  }

  return half * sum;
}

/**
 * \brief Integrate between two planes in Mpc/h. Rationalize the width for closely spaced planes.
 */
static double
comoving_distance(double start, double end, double omega_m)
{
  static const double relative_tolerance = 1.e-12;
  static const int    max_panels         = 2048;

  const double start_root = cmi_sqrt(1.0 + start);
  const double end_root   = cmi_sqrt(1.0 + end);
  const double width      = (end - start) / (start_root * end_root * (start_root + end_root));

  double previous = integrate_distance(1.0 / end_root, width, omega_m, 1);
  double distance = 0.0;

  for (int panels = 2; panels <= max_panels; panels *= 2)
  {
    const double current   = integrate_distance(1.0 / end_root, width, omega_m, panels);
    const double change    = current - previous;
    const double tolerance = current * relative_tolerance;

    if ((change >= -tolerance) && (change <= tolerance))
    {
      distance = (speed_km_s / hubble_per_h) * current;
      break;
    }

    previous = current;
  }

  return distance;
}

/**
 * \brief Reject invalid bins and find a common weight scale to avoid overflow.
 */
static double
weight_scale(const double* redshifts, const double* weights, int count)
{
  double scale = 0.0;

  for (int i = 0; i < count; i++)
  {
    if (!((redshifts[i] >= 0.0) && (redshifts[i] <= max_redshift) && (weights[i] >= 0.0) && finite_num(weights[i])))
    {
      scale = 0.0;
      break;
    }

    if (weights[i] > scale)
    {
      scale = weights[i];
    }
  }

  return scale;
}

/**
 * \brief Form the distance ratio from a directly integrated lens-source separation.
 */
static double
efficiency(double lens, double source, double omega_m, double comoving)
{
  const double separation = comoving_distance(lens, source, omega_m);

  return separation / (comoving + separation);
}

/**
 * \brief Keep foreground weights in both denominators and identify background sources before rounding.
 */
static int
moments(
  double             lens,
  const double*      redshifts,
  const double*      weights,
  int                count,
  double             omega_m,
  double             comoving,
  cmi_calibration_t* result)
{
  const double scale          = weight_scale(redshifts, weights, count);
  double       total          = 0.0;
  double       first          = 0.0;
  double       second         = 0.0;
  bool         has_background = false;
  int          status         = (scale > 0.0) ? CMI_OK : CMI_INVALID;

  for (int i = 0; (i < count) && (status == CMI_OK); i++)
  {
    const double weight = weights[i] / scale;

    total += weight;

    if ((redshifts[i] > lens) && (weights[i] > 0.0))
    {
      const double beta = efficiency(lens, redshifts[i], omega_m, comoving);

      has_background = true;

      if ((beta <= 0.0) || (weight <= 0.0))
      {
        status = CMI_NUMERIC;
      }

      first  += weight * beta;
      second += weight * beta * beta;
    }
  }

  if (status == CMI_OK)
  {
    status        = has_background ? CMI_OK : CMI_INVALID;
    result->beta  = first / total;
    result->beta2 = second / total;
  }

  return status;
}

/**
 * \brief Normalize both moments and enforce the analytic lower bound on the scatter ratio.
 */
static int
normalize(double angular_diameter, cmi_calibration_t* result)
{
  const double reference     = result->beta_reference;
  const double surface_scale = (speed_km_s * speed_km_s) / (4.0 * cosmology_pi * gravity_per_mass_unit);
  int          status        = CMI_NUMERIC;

  if (((angular_diameter * reference) > (surface_scale / DBL_MAX)) && (result->beta > 0.0) && (result->beta2 >= DBL_MIN))
  {
    const double ratio = (result->beta2 / result->beta) / result->beta;

    result->sigma_critical = surface_scale / (angular_diameter * reference);
    result->w              = result->beta / reference;
    result->w2             = result->beta2 / (reference * reference);
    result->fg             = (ratio > 1.0) ? ratio : 1.0;

    if (finite_num(ratio) && finite_num(result->sigma_critical) && finite_num(result->w2))
    {
      status = CMI_OK;
    }
  }

  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_distances(double z, double omega_m, cmi_distances_t* result)
{
  int status = CMI_INVALID;

  if ((result != NULL) && (z >= 0.0) && (z <= max_redshift) && (omega_m >= 0.0) && (omega_m <= 1.0))
  {
    const double factor            = 1.0 + z;
    const double expansion_squared = (omega_m * factor * factor * factor) + (1.0 - omega_m);

    result->comoving         = comoving_distance(0.0, z, omega_m);
    result->angular_diameter = result->comoving / factor;
    result->rho_critical = (3.0 * hubble_per_h * hubble_per_h * expansion_squared) / (8.0 * cosmology_pi * gravity_per_mass_unit);
    status               = ((z == 0.0) || (result->comoving > 0.0)) ? CMI_OK : CMI_NUMERIC;
  }

  return status;
}

int
cmi_calibrate(
  double             lens,
  const double*      redshifts,
  const double*      weights,
  int                count,
  double             omega_m,
  double             reference,
  cmi_calibration_t* result)
{
  int status = CMI_INVALID;

  if (
    (result != NULL) && (redshifts != NULL) && (weights != NULL) && (count > 0) && (lens > 0.0) && (reference > lens) &&
    (reference <= max_redshift))
  {
    cmi_distances_t geometry;

    status = cmi_distances(lens, omega_m, &geometry);

    if (status == CMI_OK)
    {
      status = moments(lens, redshifts, weights, count, omega_m, geometry.comoving, result);
    }

    if (status == CMI_OK)
    {
      result->beta_reference = efficiency(lens, reference, omega_m, geometry.comoving);
      status                 = normalize(geometry.angular_diameter, result);
    }
  }

  return status;
}
