/**
 * \file scatter.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Cosmic noise and intrinsic scatter in radial convergence.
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
#include <cmi/halo/scatter.h>
#include <stddef.h>

/* CONSTANTS ********************************************************************/

static const double power_scale = 0x1p256;

/* TYPES ************************************************************************/

/**
 * \brief Source spectra sampled on a common multipole grid.
 */
typedef struct
{
    const double* ell;
    const double* outer;
    const double* inner;
    const double* cross;
    int           split;
} spectra_t;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Evaluate the disk window 2 J1(x) / x near its removable singularity.
 */
static double
disk_series(double x)
{
  const double factor = -0.25 * cmi_square(x);
  double       sum    = 1.0;

  for (int k = 10; k > 0; k--)
  {
    sum = 1.0 + ((factor * sum) / ((double)k * ((double)k + 1.0)));
  }

  return sum;
}

/**
 * \brief Evaluate the disk window by Miller recurrence for 1 <= x < 20.
 * Normalize the descending Bessel sequence by J0 + 2 (J2 + J4 + ...) = 1.
 */
static double
disk_recurrence(double x)
{
  double current = 1.0;
  double next    = 0.0;
  double even    = 0.0;

  for (int k = 60; k > 0; k--)
  {
    const double previous = (((2.0 * (double)k) / x) * current) - next;

    if ((k % 2) == 0)
    {
      even += current;
    }

    next    = current;
    current = previous;
  }

  return (2.0 * next) / (x * (current + (2.0 * even)));
}

/**
 * \brief Evaluate the oscillatory disk window with Hankel's expansion for x >= 20.
 * Pair even and odd coefficients of J1, with phase x - 3 pi / 4.
 */
static double
disk_asymptotic(double x)
{
  const double phase = x - (0.75 * CMI_PI);
  double       term  = 1.0;
  double       even  = 1.0;
  double       odd   = 0.0;

  for (int k = 1; k <= 20; k++)
  {
    term *= (4.0 - cmi_square((2.0 * (double)k) - 1.0)) / (8.0 * (double)k * x);

    if ((k % 2) == 0)
    {
      term  = -term;
      even += term;
    }
    else
    {
      odd += term;
    }
  }

  return (2.0 / x) * cmi_sqrt(2.0 / (CMI_PI * x)) * ((even * cmi_cos(phase)) - (odd * cmi_cos(phase - (0.5 * CMI_PI))));
}

/**
 * \brief Difference area-weighted disks to obtain the mean J0 in each annulus.
 */
static void
windows(const double* theta, int bins, double ell, double* values)
{
  double inner    = 0.0;
  double previous = 0.0;

  for (int i = 0; i < bins; i++)
  {
    const double x     = ell * theta[i];
    const double ratio = cmi_square(inner / theta[i]);
    double       disk;

    if (x < 1.0)
    {
      disk = disk_series(x);
    }
    else if (x < 20.0)
    {
      disk = disk_recurrence(x);
    }
    else
    {
      disk = disk_asymptotic(x);
    }

    values[i] = (disk - (ratio * previous)) / (1.0 - ratio);
    previous  = disk;
    inner     = theta[i];
  }
}

/**
 * \brief Require increasing angles and limit cancellation when differencing disks.
 */
static bool
valid_angles(const double* theta, int bins)
{
  double inner = 0.0;
  bool   valid = true;

  for (int i = 0; (i < bins) && valid; i++)
  {
    valid = (theta[i] >= 1.e-9) && (theta[i] <= 0.1) && (inner <= (0.99 * theta[i]));
    inner = theta[i];
  }

  return valid;
}

/**
 * \brief Scale a positive finite power into [1, 2^256) and return its base-2^256 exponent.
 * Five steps cover the full binary64 range, including subnormal powers.
 */
static int
scale_power(double* power)
{
  int exponent = 0;

  for (int step = 0; step < 5; step++)
  {
    if (*power < 1.0)
    {
      *power *= power_scale;
      exponent--;
    }
    else if (*power >= power_scale)
    {
      *power /= power_scale;
      exponent++;
    }
    else
    {
      break;
    }
  }

  return exponent;
}

/**
 * \brief Recover the rounding error of a scaled binary64 product by Dekker splitting.
 * The factor 2^27 + 1 separates each operand into high and low parts.
 */
static double
product_error(double a, double b, double product)
{
  const double split_a = 134217729.0 * a;
  const double split_b = 134217729.0 * b;
  const double high_a  = split_a - (split_a - a);
  const double high_b  = split_b - (split_b - b);
  const double low_a   = a - high_a;
  const double low_b   = b - high_b;

  return ((((high_a * high_b) - product) + (low_a * high_b)) + (high_a * low_b)) + (low_a * low_b);
}

/**
 * \brief Require cross squared to be at most the product of the two auto powers.
 * Scaled products can overlap only for exponents at most one step apart.
 * Compare their residuals when rounding hides the sign of the determinant.
 */
static bool
valid_cross_power(double inner_power, double outer_power, double cross)
{
  double inner     = inner_power;
  double outer     = outer_power;
  double magnitude = (cross < 0.0) ? -cross : cross;
  bool   valid     = magnitude == 0.0;

  if ((magnitude > 0.0) && (inner > 0.0) && (outer > 0.0))
  {
    const int inner_exponent = scale_power(&inner);
    const int outer_exponent = scale_power(&outer);
    const int cross_exponent = scale_power(&magnitude);
    const int difference     = (inner_exponent + outer_exponent) - (2 * cross_exponent);

    valid = difference > 1;

    if ((difference >= -1) && (difference <= 1))
    {
      const double scaled_inner = (difference > 0) ? (inner * power_scale) : inner;
      const double scaled_cross = (difference < 0) ? (magnitude * power_scale) : magnitude;
      const double autos        = scaled_inner * outer;
      const double squared      = scaled_cross * magnitude;

      valid = squared < autos;

      if (squared == autos)
      {
        valid = product_error(scaled_cross, magnitude, squared) <= product_error(scaled_inner, outer, autos);
      }
    }
  }

  return valid;
}

/**
 * \brief Check the multipole interval and the covariance of the source fields at every node.
 */
static bool
valid_spectra(const spectra_t* spectra, int samples, double outer_angle)
{
  double previous = -1.0;
  bool   valid    = spectra->ell[0] >= 0.0;

  for (int i = 0; (i < samples) && valid; i++)
  {
    const double ell   = spectra->ell[i];
    const double outer = spectra->outer[i];

    valid    = (ell > previous) && (ell <= 1.e8) && ((ell * outer_angle) <= 10000.0) && finite_num(outer) && (outer >= 0.0);
    previous = ell;

    if (valid && (spectra->split > 0))
    {
      const double inner = spectra->inner[i];
      const double cross = spectra->cross[i];

      valid = finite_num(inner) && (inner >= 0.0) && finite_num(cross) && valid_cross_power(inner, outer, cross);
    }
  }

  return valid;
}

/**
 * \brief Interpolate an angular spectrum between consecutive samples.
 */
static double
interpolate(const double* values, int index, double t)
{
  return ((1.0 - t) * values[index]) + (t * values[index + 1]);
}

/**
 * \brief Accumulate the lower triangle with a positive quadrature weight.
 */
static void
accumulate(const spectra_t* spectra, int index, double t, double weight, const double* window, int bins, double* output)
{
  const double outer = interpolate(spectra->outer, index, t);
  const double inner = (spectra->split > 0) ? interpolate(spectra->inner, index, t) : outer;
  const double cross = (spectra->split > 0) ? interpolate(spectra->cross, index, t) : outer;

  for (int i = 0; i < bins; i++)
  {
    const double same = (i < spectra->split) ? inner : outer;

    for (int j = 0; j <= i; j++)
    {
      const double power = ((i >= spectra->split) && (j < spectra->split)) ? cross : same;

      output[(i * bins) + j] += (weight * window[i] * window[j]) * power;
    }
  }
}

/**
 * \brief Integrate each linear segment by eight-point Gauss-Legendre panels.
 * Bound the phase advance across each panel by two radians at the last edge.
 */
static int
integrate_spectra(const spectra_t* spectra, int samples, const double* theta, int bins, double* output)
{
  static const double nodes[8] = {
    -0.9602898564975362, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
    0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975362
  };
  static const double weights[8] = {
    0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
    0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763
  };
  double window[CMI_NFW_MAX_BINS];

  for (int i = 0; i < (bins * bins); i++)
  {
    output[i] = 0.0;
  }

  for (int i = 0; i < (samples - 1); i++)
  {
    const double width  = spectra->ell[i + 1] - spectra->ell[i];
    const double phase  = 0.5 * width * theta[bins - 1];
    const int    panels = 1 + (int)phase;
    const double scale  = width / (4.0 * CMI_PI * (double)panels);

    for (int j = 0; j < panels; j++)
    {
      for (int k = 0; k < 8; k++)
      {
        const double t   = ((double)j + (0.5 * (1.0 + nodes[k]))) / (double)panels;
        const double ell = spectra->ell[i] + (width * t);

        windows(theta, bins, ell, window);
        accumulate(spectra, i, t, scale * weights[k] * ell, window, bins, output);
      }
    }
  }

  for (int i = 0; i < bins; i++)
  {
    for (int j = 0; j < i; j++)
    {
      output[(j * bins) + i] = output[(i * bins) + j];
    }
  }

  return cmi_finite_array(output, bins * bins) ? CMI_OK : CMI_NUMERIC;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_lss_covariance(
  const double* theta,
  int           bins,
  const double* ell,
  int           samples,
  const double* power,
  int           inner_bins,
  const double* inner_power,
  const double* cross_power,
  double*       output,
  int           capacity)
{
  int             status  = CMI_INVALID;
  const spectra_t spectra = { ell, power, inner_power, cross_power, inner_bins };
  const bool      single  = (inner_bins == 0) && (inner_power == NULL) && (cross_power == NULL);
  const bool      pair    = (inner_bins > 0) && (inner_bins < bins) && (inner_power != NULL) && (cross_power != NULL);

  if (
    (theta != NULL) && (ell != NULL) && (power != NULL) && (output != NULL) && (output != theta) && (output != ell) &&
    (output != power) && (output != inner_power) && (output != cross_power) && (bins > 0) && (bins <= CMI_NFW_MAX_BINS) &&
    (samples >= 2) && (samples <= CMI_MAX_MULTIPOLES) && (single || pair))
  {
    if (capacity < (bins * bins))
    {
      status = CMI_CAPACITY;
    }
    else if (valid_angles(theta, bins) && valid_spectra(&spectra, samples, theta[bins - 1]))
    {
      status = integrate_spectra(&spectra, samples, theta, bins, output);
    }
    else
    {
      status = CMI_INVALID;
    }
  }

  return status;
}

int
cmi_intrinsic_covariance(const double* kappa, int bins, double fraction, double* output, int capacity)
{
  int status = CMI_INVALID;

  if (
    (kappa != NULL) && (output != NULL) && (output != kappa) && (bins > 0) && (bins <= CMI_NFW_MAX_BINS) && finite_num(fraction) &&
    (fraction >= 0.0))
  {
    if (capacity < (bins * bins))
    {
      status = CMI_CAPACITY;
    }
    else
    {
      status = CMI_OK;

      for (int i = 0; (i < bins) && (status == CMI_OK); i++)
      {
        if (!finite_num(kappa[i]) || (kappa[i] < 0.0))
        {
          status = CMI_INVALID;
        }
        else if (!finite_num(cmi_square(fraction * kappa[i])))
        {
          status = CMI_NUMERIC;
        }
        else
        {
          status = CMI_OK;
        }
      }

      if (status == CMI_OK)
      {
        for (int i = 0; i < bins; i++)
        {
          for (int j = 0; j < bins; j++)
          {
            output[(i * bins) + j] = (i == j) ? cmi_square(fraction * kappa[i]) : 0.0;
          }
        }
      }
    }
  }

  return status;
}
