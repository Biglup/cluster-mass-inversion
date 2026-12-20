/**
 * \file covariance.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Validation, composition and factorization of convergence covariances.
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

#include "cholesky.h"
#include "numeric.h"
#include <cmi/halo/covariance.h>
#include <stddef.h>

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Locate a row in the packed lower triangle.
 */
static int
triangle_offset(int row)
{
  return (row * (row + 1)) / 2;
}

/**
 * \brief Average a symmetric pair without adding two large entries.
 */
static double
symmetric_entry(const double* matrix, int size, int row, int column)
{
  const double a = matrix[(row * size) + column];
  const double b = matrix[(column * size) + row];

  return a + (0.5 * (b - a));
}

/**
 * \brief Apply the relative symmetry tolerance to both entries without an absolute floor.
 */
static bool
symmetric_pair(double a, double b)
{
  static const double symmetry_tolerance = 1.e-12;

  const double first      = (a < 0.0) ? -a : a;
  const double second     = (b < 0.0) ? -b : b;
  const double difference = (a < b) ? (b - a) : (a - b);

  return difference <= (symmetry_tolerance * ((first < second) ? first : second));
}

/**
 * \brief Check all marginal variances and off-diagonal pairs before scaling.
 */
static bool
validate_matrix(const double* matrix, int size, double* deviation)
{
  bool valid = cmi_finite_array(matrix, size * size);

  for (int i = 0; (i < size) && valid; i++)
  {
    const double variance = matrix[(i * size) + i];

    valid = variance >= 0.0;

    if (valid)
    {
      deviation[i] = cmi_sqrt(variance);
    }

    for (int j = 0; (j < i) && valid; j++)
    {
      const double a = matrix[(i * size) + j];
      const double b = matrix[(j * size) + i];

      valid = symmetric_pair(a, b) && (((deviation[i] > 0.0) && (deviation[j] > 0.0)) || (a == 0.0));
    }
  }

  return valid;
}

/**
 * \brief Estimate the roundoff allowance for eigenvalues in correlation units.
 */
static double
eigenvalue_tolerance(int size)
{
  return (32.0 * (double)size) * DBL_EPSILON;
}

/**
 * \brief Factor a correlation matrix in packed storage.
 *
 * A positive diagonal shift permits roundoff in semidefinite components.
 * A negative shift tests that the smallest eigenvalue exceeds roundoff.
 * Whitening uses the unshifted matrix.
 */
static bool
factor(const double* matrix, int size, const double* deviation, double shift, double* lower)
{
  bool valid = true;

  for (int i = 0; (i < size) && valid; i++)
  {
    const int row   = triangle_offset(i);
    double    pivot = ((deviation[i] > 0.0) ? 1.0 : 0.0) + shift;

    for (int j = 0; j < i; j++)
    {
      const int column = triangle_offset(j);
      double    value  = symmetric_entry(matrix, size, i, j);

      if (value != 0.0)
      {
        value = (value / deviation[i]) / deviation[j];
      }

      for (int k = 0; k < j; k++)
      {
        value -= lower[row + k] * lower[column + k];
      }

      lower[row + j]  = value / lower[column + j];
      pivot          -= cmi_square(lower[row + j]);
    }

    valid = pivot > ((double)size * DBL_EPSILON);

    if (valid)
    {
      lower[row + i] = cmi_sqrt(pivot);
    }
  }

  return valid;
}

/**
 * \brief Check the full component to roundoff in correlation units.
 * This test leaves the input and the covariance used for fitting unchanged.
 */
static bool
positive_semidefinite(const double* matrix, int size)
{
  double deviation[CMI_MAX_PARAMETERS];
  bool   valid = validate_matrix(matrix, size, deviation);

  if (valid)
  {
    double lower[(CMI_MAX_PARAMETERS * (CMI_MAX_PARAMETERS + 1)) / 2];

    valid = factor(matrix, size, deviation, eigenvalue_tolerance(size), lower);
  }

  return valid;
}

/**
 * \brief Sum the marginal block and the two convergence covariances in radial order.
 */
static int
add_components(const double* statistical, int parameters, const double* lss, const double* intrinsic, int bins, double* output)
{
  int status = CMI_OK;

  for (int i = 0; i < bins; i++)
  {
    for (int j = 0; j <= i; j++)
    {
      const double total = symmetric_entry(statistical, parameters, i, j) + symmetric_entry(lss, bins, i, j) +
        symmetric_entry(intrinsic, bins, i, j);

      if (!finite_num(total))
      {
        status = CMI_NUMERIC;
      }

      output[(i * bins) + j] = total;
      output[(j * bins) + i] = total;
    }
  }

  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_cholesky(const double* covariance, int bins, double* lower)
{
  int    status = CMI_INVALID;
  double deviation[CMI_NFW_MAX_BINS];
  bool   valid = (covariance != NULL) && (lower != NULL) && (covariance != lower) && (bins > 0) && (bins <= CMI_NFW_MAX_BINS);

  if (valid)
  {
    valid = validate_matrix(covariance, bins, deviation);
  }

  if (valid)
  {
    valid = factor(covariance, bins, deviation, -eigenvalue_tolerance(bins), lower);
  }

  if (valid)
  {
    valid = factor(covariance, bins, deviation, 0.0, lower);
  }

  if (valid)
  {
    for (int i = bins - 1; i >= 0; i--)
    {
      for (int j = bins - 1; j >= 0; j--)
      {
        lower[(i * bins) + j] = (j <= i) ? (deviation[i] * lower[triangle_offset(i) + j]) : 0.0;
      }
    }

    status = CMI_OK;
  }

  return status;
}

int
cmi_compose_covariance(
  const double* statistical,
  int           parameters,
  const double* lss,
  const double* intrinsic,
  int           bins,
  double*       output,
  int           capacity)
{
  int status = CMI_INVALID;

  if (
    (statistical != NULL) && (lss != NULL) && (intrinsic != NULL) && (output != NULL) && (output != statistical) &&
    (output != lss) && (output != intrinsic) && (bins > 0) && (bins <= CMI_NFW_MAX_BINS) && (parameters >= bins) &&
    (parameters <= CMI_MAX_PARAMETERS))
  {
    if (capacity < (bins * bins))
    {
      status = CMI_CAPACITY;
    }
    else if (
      positive_semidefinite(statistical, parameters) && positive_semidefinite(lss, bins) && positive_semidefinite(intrinsic, bins))
    {
      status = add_components(statistical, parameters, lss, intrinsic, bins, output);
    }
    else
    {
      status = CMI_INVALID;
    }
  }

  return status;
}
