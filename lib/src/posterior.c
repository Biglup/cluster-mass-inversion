/**
 * \file posterior.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Joint log-uniform posterior for a spherical NFW halo.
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
#include <cmi/halo/posterior.h>
#include <stddef.h>

/* TYPES ************************************************************************/

/**
 * \brief Midpoint coordinates and the mass conversion at each concentration.
 */
typedef struct
{
    int    size;
    double rho;
    double mass[CMI_NFW_MAX_GRID];
    double concentration[CMI_NFW_MAX_GRID];
    double fraction[CMI_NFW_MAX_GRID];
} grid_t;

/**
 * \brief Next weighted value from a column of increasing masses.
 */
typedef struct
{
    int    row;
    int    column;
    double value;
} point_t;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Require the reconstructed disk and rings to be in the convergence prior.
 */
static bool
valid_observed(const double* observed, int bins)
{
  bool valid = true;

  for (int i = 0; i < bins; i++)
  {
    if (!((observed[i] >= 0.0) && (observed[i] <= 5.0)))
    {
      valid = false;
      break;
    }
  }

  return valid;
}

/**
 * \brief Whiten one observed minus predicted profile in place.
 */
static double
log_likelihood(const double* lower, const double* observed, double* model, int bins)
{
  double chi2 = 0.0;

  for (int i = 0; i < bins; i++)
  {
    double value = observed[i] - model[i];
    for (int j = 0; j < i; j++)
    {
      value -= lower[(i * bins) + j] * model[j];
    }
    model[i]  = value / lower[(i * bins) + i];
    chi2     += cmi_square(model[i]);
  }

  return -0.5 * chi2;
}

/**
 * \brief Normalize relative to the peak, then check support in both conditional directions.
 *
 * A narrow diagonal ridge can span many cells even if neither conditional
 * distribution is resolved. Summing the largest weight per row or column
 * gives the average conditional peak probability in each direction.
 */
static int
normalize_grid(double* weights, int size, double maximum, cmi_nfw_posterior_t* result)
{
  const int count   = size * size;
  double    total   = 0.0;
  double    squares = 0.0;
  double    rows    = 0.0;
  double    columns = 0.0;

  for (int i = 0; i < count; i++)
  {
    weights[i]  = cmi_exp(weights[i] - maximum);
    total      += weights[i];
  }

  for (int i = 0; i < count; i++)
  {
    weights[i] /= total;
    squares    += cmi_square(weights[i]);
  }

  for (int i = 0; i < size; i++)
  {
    double row    = 0.0;
    double column = 0.0;
    for (int j = 0; j < size; j++)
    {
      const double a = weights[(i * size) + j];
      const double b = weights[(j * size) + i];
      row            = (a > row) ? a : row;
      column         = (b > column) ? b : column;
    }
    rows    += row;
    columns += column;
  }

  result->grid_size         = size;
  result->log_normalization = maximum + cmi_log(total / (double)count);
  result->effective_cells   = 1.0 / squares;
  result->peak_fraction     = (rows > columns) ? rows : columns;

  return ((result->effective_cells >= 32.0) && (result->peak_fraction <= 0.25)) ? CMI_OK : CMI_NUMERIC;
}

/**
 * \brief Integrate the likelihood on equally spaced logarithmic midpoints.
 */
static int
integrate_posterior(
  const double*        edges,
  const double*        observed,
  int                  bins,
  double               sigma,
  const double*        lower,
  const grid_t*        grid,
  double*              weights,
  cmi_nfw_posterior_t* result)
{
  int    status  = CMI_OK;
  double maximum = -DBL_MAX;

  for (int i = 0; (i < grid->size) && (status == CMI_OK); i++)
  {
    for (int j = 0; (j < grid->size) && (status == CMI_OK); j++)
    {
      double model[CMI_NFW_MAX_BINS];
      status = cmi_nfw_kappa(edges, bins, grid->mass[i], grid->concentration[j], grid->rho, sigma, model, CMI_NFW_MAX_BINS);

      if (status == CMI_OK)
      {
        const double value            = log_likelihood(lower, observed, model, bins);
        weights[(i * grid->size) + j] = value;
        maximum                       = (value > maximum) ? value : maximum;
        status                        = finite_num(value) ? CMI_OK : CMI_NUMERIC;
      }
    }
  }

  if (status == CMI_OK)
  {
    status = normalize_grid(weights, grid->size, maximum, result);
  }

  return status;
}

/**
 * \brief Record all requested weighted percentiles crossed by the current value.
 */
static int
record(double cumulative, double value, int next, double* interval)
{
  static const double levels[3] = { 0.16, 0.5, 0.84 };
  int                 index     = next;

  while ((index < 3) && (cumulative >= levels[index]))
  {
    interval[index] = value;
    index++;
  }

  return index;
}

/**
 * \brief Integrate along one axis to obtain its marginal interval and edge probabilities.
 */
static void
marginal(const double* weights, int size, const double* coordinate, bool mass, double* interval, double* edges)
{
  double cumulative = 0.0;
  int    next       = 0;

  for (int i = 0; i < size; i++)
  {
    double probability = 0.0;

    for (int j = 0; j < size; j++)
    {
      probability += weights[mass ? ((i * size) + j) : ((j * size) + i)];
    }

    if (i == 0)
    {
      edges[0] = probability;
    }
    if (i == (size - 1))
    {
      edges[1] = probability;
    }

    cumulative += probability;
    next        = record(cumulative, coordinate[i], next, interval);
  }
}

/**
 * \brief Convert a mass percentile to the same radius percentile at fixed overdensity.
 */
static double
radius_at(double mass, double density)
{
  return cmi_pow((3.0 * mass) / (4.0 * CMI_PI * density), 1.0 / 3.0);
}

/**
 * \brief Solve M(<x R200c)/M200c = 2.5 x^3 at unit mass, since x depends only on concentration.
 */
static double
mass_fraction(double concentration, double rho)
{
  const double radius = radius_at(1.0, 200.0 * rho);
  double       low    = 0.0;
  double       high   = 1.0;

  for (int i = 0; i < 50; i++)
  {
    const double      x = 0.5 * (low + high);
    cmi_nfw_profile_t profile;
    (void)cmi_nfw_profile(radius * x, 1.0, concentration, rho, &profile);

    if (profile.enclosed_mass > (2.5 * x * x * x))
    {
      low = x;
    }
    else
    {
      high = x;
    }
  }

  return 2.5 * low * low * low;
}

/**
 * \brief Evaluate M500c for zero radius, otherwise the mass inside a sphere or cylinder.
 */
static double
derived(const grid_t* grid, const point_t* point, double radius, bool cylindrical)
{
  const double mass          = grid->mass[point->row];
  const double concentration = grid->concentration[point->column];
  double       value;

  if (radius == 0.0)
  {
    value = mass * grid->fraction[point->column];
  }
  else if (cylindrical)
  {
    double mean;
    (void)cmi_nfw_kappa(&radius, 1, mass, concentration, grid->rho, 1.0, &mean, 1);
    value = mean * CMI_PI * radius * radius;
  }
  else
  {
    cmi_nfw_profile_t profile;
    (void)cmi_nfw_profile(radius, mass, concentration, grid->rho, &profile);
    value = profile.enclosed_mass;
  }

  return value;
}

/**
 * \brief Restore ascending heap order after replacing a column head.
 */
static void
sift(point_t* heap, int count, int start)
{
  int index = start;

  while (index < (count / 2))
  {
    int child = (2 * index) + 1;
    if (((child + 1) < count) && (heap[child + 1].value < heap[child].value))
    {
      child++;
    }

    if (heap[index].value <= heap[child].value)
    {
      break;
    }

    const point_t previous = heap[index];
    heap[index]            = heap[child];
    heap[child]            = previous;
    index                  = child;
  }
}

/**
 * \brief Merge monotone columns to find weighted percentiles using linear extra space.
 *
 * At fixed concentration increasing M200c increases the scale radius at fixed
 * characteristic density. Every enclosed spherical and cylindrical mass rises.
 */
static void
interval_at(const grid_t* grid, const double* weights, double radius, bool cylindrical, double* interval)
{
  point_t heap[CMI_NFW_MAX_GRID];
  int     count      = grid->size;
  int     next       = 0;
  double  cumulative = 0.0;

  for (int i = count - 1; i >= 0; i--)
  {
    heap[i].row    = 0;
    heap[i].column = i;
    heap[i].value  = derived(grid, &heap[i], radius, cylindrical);
    sift(heap, count, i);
  }

  while ((count > 0) && (next < 3))
  {
    cumulative += weights[(heap[0].row * grid->size) + heap[0].column];
    next        = record(cumulative, heap[0].value, next, interval);

    heap[0].row++;
    if (heap[0].row == grid->size)
    {
      count--;
      heap[0] = heap[count];
    }
    else
    {
      heap[0].value = derived(grid, &heap[0], radius, cylindrical);
    }

    sift(heap, count, 0);
  }
}

/**
 * \brief Propagate each joint weight to the overdensity and radial mass distributions.
 */
static void
summarize(const double* edges, int bins, grid_t* grid, const double* weights, cmi_nfw_posterior_t* result)
{
  marginal(weights, grid->size, grid->mass, true, result->mass_200c, result->edge_probability);
  marginal(weights, grid->size, grid->concentration, false, result->concentration_200c, &result->edge_probability[2]);

  for (int i = 0; i < grid->size; i++)
  {
    grid->fraction[i] = mass_fraction(grid->concentration[i], grid->rho);
  }

  interval_at(grid, weights, 0.0, false, result->mass_500c);

  for (int i = 0; i < 3; i++)
  {
    result->radius_200c[i] = radius_at(result->mass_200c[i], 200.0 * grid->rho);
    result->radius_500c[i] = radius_at(result->mass_500c[i], 500.0 * grid->rho);
  }

  for (int i = 0; i < bins; i++)
  {
    interval_at(grid, weights, edges[i], false, result->enclosed_mass[i]);
    interval_at(grid, weights, edges[i], true, result->projected_mass[i]);
  }
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_nfw_posterior(
  const double*        edges,
  const double*        observed,
  int                  bins,
  double               rho_critical,
  double               sigma_critical,
  const double*        covariance,
  int                  grid_size,
  double*              weights,
  int                  capacity,
  cmi_nfw_posterior_t* result)
{
  int status = CMI_INVALID;

  if (
    (edges != NULL) && (observed != NULL) && (covariance != NULL) && (weights != NULL) && (weights != edges) &&
    (weights != observed) && (weights != covariance) && (result != NULL) && (bins >= 3) && (bins <= CMI_NFW_MAX_BINS) &&
    (grid_size >= CMI_NFW_MIN_GRID) && (grid_size <= CMI_NFW_MAX_GRID))
  {
    if (capacity < (grid_size * grid_size))
    {
      status = CMI_CAPACITY;
    }
    else if (valid_observed(observed, bins))
    {
      double lower[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS];
      status = cmi_cholesky(covariance, bins, lower);

      if (status == CMI_OK)
      {
        grid_t grid;
        grid.size = grid_size;
        grid.rho  = rho_critical;

        for (int i = 0; i < grid_size; i++)
        {
          grid.mass[i]          = cmi_pow(100.0, ((double)i + 0.5) / (double)grid_size);
          grid.concentration[i] = 0.1 * grid.mass[i];
        }

        status = integrate_posterior(edges, observed, bins, sigma_critical, lower, &grid, weights, result);
        if (status == CMI_OK)
        {
          summarize(edges, bins, &grid, weights, result);
        }
      }
    }
    else
    {
      status = CMI_INVALID;
    }
  }

  return status;
}
