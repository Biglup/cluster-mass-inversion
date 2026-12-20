/**
 * \file prepare.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Finite Abel deprojection and potential following Umetsu et al. (2025), equations 24 and 25.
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

#include "grid.h"
#include "validation.h"
#include <cmi/simple/prepare.h>

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Evaluate the Legendre polynomial and its derivative using successive degrees.
 */
static double
legendre(double position, double* derivative)
{
  double previous = 0.0;
  double value    = 1.0;

  for (int degree = 1; degree <= QUADRATURE_ORDER; degree++)
  {
    const double order = (double)degree;
    const double next  = ((((2.0 * order) - 1.0) * position * value) - ((order - 1.0) * previous)) / order;

    previous = value;
    value    = next;
  }

  *derivative = (double)QUADRATURE_ORDER * ((position * value) - previous) / (cmi_square(position) - 1.0);

  return value;
}

/**
 * \brief Refine a Gauss-Legendre root on [-1,1] by Newton iteration.
 */
static double
quadrature_root(int index, double* derivative)
{
  static const int    MAX_ROOT_ITERATIONS = 15;
  static const double ROOT_TOLERANCE      = 1e-16;
  static const double ROOT_PHASE          = 0.25;
  static const double ORDER_SHIFT         = 0.5;

  double root = cmi_cos(CMI_PI * ((double)index - ROOT_PHASE) / ((double)QUADRATURE_ORDER + ORDER_SHIFT));

  for (int iteration = 0; iteration < MAX_ROOT_ITERATIONS; iteration++)
  {
    const double value = legendre(root, derivative);
    const double delta = value / *derivative;

    if ((delta < ROOT_TOLERANCE) && (delta > -ROOT_TOLERANCE))
    {
      break;
    }

    root -= delta;
  }

  return root;
}

/**
 * \brief Map nodes to [0,1] in increasing order. The integration steps scale the original weights.
 */
static void
quadrature(cmi_grid_t* grid)
{
  for (int index = 1; index <= QUADRATURE_ORDER; index++)
  {
    double       derivative = 0.0;
    const double root       = quadrature_root(index, &derivative);

    grid->nodes[QUADRATURE_ORDER - index]   = (1.0 + root) / 2.0;
    grid->weights[QUADRATURE_ORDER - index] = 2.0 / ((1.0 - cmi_square(root)) * derivative * derivative);
  }
}

/**
 * \brief Evaluate the finite Abel primitive, with zero contribution inside the evaluation radius.
 */
static double
abel_primitive(double edge, double radius)
{
  double integral = 0.0;

  if (edge > radius)
  {
    const double distance = cmi_sqrt(cmi_square(edge) - cmi_square(radius));

    integral = 0.5 *
      ((radius * distance) - (cmi_square(distance) * cmi_atan2(radius, distance)) +
       (cmi_square(radius) * cmi_atan2(distance, radius)));
  }

  return integral;
}

/**
 * \brief Subtract the Abel correction from the continuous cylindrical mass of each interior bin.
 * Beyond the last edge the correction vanishes and the full annular area sets the boundary mass.
 */
static void
interior_mass(const cmi_grid_t* grid, double radius, double* coefficients)
{
  double previous      = 0.0;
  double inner_squared = 0.0;

  for (int bin = 0; bin < grid->bins; bin++)
  {
    const double edge          = grid->edges[bin];
    const double primitive     = abel_primitive(edge, radius);
    const double outer_squared = cmi_square((edge < radius) ? edge : radius);
    const double area          = CMI_PI * (outer_squared - inner_squared);

    coefficients[bin] = (area - (4.0 * (primitive - previous))) * grid->critical_density;
    previous          = primitive;
    inner_squared     = outer_squared;
  }
}

/**
 * \brief Integrate the power-law Abel correction using distance = sqrt(R^2 - r^2) to remove the singularity.
 */
static void
exterior_correction(const cmi_grid_t* grid, double radius, double boundary, double* coefficients)
{
  const double start = (boundary > radius) ? cmi_sqrt(cmi_square(boundary) - cmi_square(radius)) : 0.0;
  const double span  = cmi_sqrt(cmi_square(CMI_CUTOFF_RADIUS) - cmi_square(radius)) - start;

  for (int slope = 0; slope < SLOPE_NODES; slope++)
  {
    coefficients[slope] = 0.0;
  }

  for (int node = 0; node < QUADRATURE_ORDER; node++)
  {
    const double distance  = start + (grid->nodes[node] * span);
    const double weight    = (radius - (distance * cmi_atan2(radius, distance))) * grid->weights[node] * span / 2.0;
    const double log_ratio = cmi_log(cmi_hypot(distance, radius) / boundary);

    for (int slope = 0; slope < SLOPE_NODES; slope++)
    {
      coefficients[slope] -= 4.0 * weight * cmi_exp(-CMI_SLOPE_STEP * (double)slope * log_ratio);
    }
  }
}

/**
 * \brief Add the exterior cylinder of equation A7. The slope-two grid endpoint uses the logarithmic limit.
 */
static void
exterior_mass(const cmi_grid_t* grid, double radius, double* coefficients)
{
  const double boundary  = grid->edges[grid->bins - 1];
  const double log_ratio = (radius > boundary) ? cmi_log(radius / boundary) : 0.0;

  exterior_correction(grid, radius, boundary, coefficients);

  for (int slope = 0; slope < SLOPE_NODES; slope++)
  {
    const double exponent = 2.0 - (CMI_SLOPE_STEP * (double)slope);
    const double integral = (slope == SLOPE_INTERVALS) ? log_ratio : cmi_expm1(exponent * log_ratio) / exponent;

    coefficients[slope] = (coefficients[slope] + (2.0 * CMI_PI * boundary * boundary * integral)) * grid->critical_density;
  }
}

/**
 * \brief Fill one response row with a column per convergence bin and exterior slope.
 */
static void
spherical_mass(const cmi_grid_t* grid, double radius, double* coefficients)
{
  interior_mass(grid, radius, coefficients);
  exterior_mass(grid, radius, &coefficients[grid->bins]);
}

/**
 * \brief Accumulate twice the potential drop over a single segment using a quadratic change of radius.
 * Gravity uses masses in 10^14 solar masses/h, radii in Mpc/h and speeds in km/s.
 */
static void
integrate_segment(const cmi_grid_t* grid, double inner, double outer, double* cumulative)
{
  static const double GRAVITY = 4.30091727003628e5;

  double    integral[MAX_RESPONSE_WIDTH] = { 0 };
  const int width                        = grid->bins + SLOPE_NODES;

  for (int node = 0; node < QUADRATURE_ORDER; node++)
  {
    const double position = grid->nodes[node];
    const double radius   = outer - ((outer - inner) * position * position);
    const double weight   = grid->weights[node] * (outer - inner) * position / cmi_square(radius);
    double       mass[MAX_RESPONSE_WIDTH];

    spherical_mass(grid, radius, mass);

    for (int column = 0; column < width; column++)
    {
      integral[column] += weight * mass[column];
    }
  }

  for (int column = 0; column < width; column++)
  {
    cumulative[column] += 2.0 * GRAVITY * integral[column];
  }
}

/**
 * \brief Work inward from the cutoff. Each segment consumes one edge or reaches the requested radius.
 */
static void
integrate(const cmi_grid_t* grid, const double* radii, int count, double* responses)
{
  double    cumulative[MAX_RESPONSE_WIDTH] = { 0 };
  const int width                          = grid->bins + SLOPE_NODES;
  int       edge                           = grid->bins - 1;
  double    outer                          = CMI_CUTOFF_RADIUS;

  for (int index = count - 1; index >= 0; index--)
  {
    const double target = radii[index];

    for (int segment = 0; segment <= grid->bins; segment++)
    {
      if (outer <= target)
      {
        break;
      }

      while ((edge >= 0) && (grid->edges[edge] >= outer))
      {
        edge--;
      }

      const double inner = ((edge >= 0) && (grid->edges[edge] > target)) ? grid->edges[edge] : target;
      integrate_segment(grid, inner, outer, cumulative);
      outer = inner;
    }

    for (int column = 0; column < width; column++)
    {
      responses[(index * width) + column] = cumulative[column];
    }

    spherical_mass(grid, target, &responses[(count + index) * width]);
  }
}

/**
 * \brief Preserve velocity radii before overwriting their storage with response matrices.
 */
static int
expand(double* buffer, const cmi_layout_t* layout)
{
  const int count     = (int)buffer[VELOCITY_COUNT];
  double*   responses = &buffer[layout->offset];
  double    radii[MAX_VELOCITIES];

  for (int index = 0; index < count; index++)
  {
    radii[index] = responses[index];
  }

  cmi_grid_t grid = { .edges = &buffer[HEADER_SIZE], .bins = (int)buffer[BIN_COUNT], .critical_density = buffer[CRITICAL_DENSITY] };

  quadrature(&grid);
  integrate(&grid, radii, count, responses);

  return cmi_finite_array(responses, layout->size - layout->offset) ? CMI_OK : CMI_NUMERIC;
}

/**
 * \brief Check both the input extent and expansion capacity before reading variable-length fields.
 */
static int
validate_profile(const double* buffer, int count, int capacity, cmi_layout_t* layout)
{
  static const double MIN_VELOCITY_RADIUS = 2.0;

  int status = CMI_INVALID;

  if (capacity < count)
  {
    status = CMI_CAPACITY;
  }
  else if (cmi_header(buffer, count, layout) && (count == (layout->offset + (int)buffer[VELOCITY_COUNT])))
  {
    if ((layout->size > CMI_MAX_INPUT) || (capacity < layout->size))
    {
      status = CMI_CAPACITY;
    }
    else if (cmi_body(buffer, layout) && cmi_radii(&buffer[layout->offset], (int)buffer[VELOCITY_COUNT], MIN_VELOCITY_RADIUS))
    {
      status = CMI_OK;
    }
    else
    {
      status = CMI_INVALID;
    }
  }
  else
  {
    status = CMI_INVALID;
  }

  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_prepare(double* buffer, int count, int capacity, int* length)
{
  int status = CMI_INVALID;

  if ((buffer != NULL) && (length != NULL) && (count >= HEADER_SIZE) && (count <= CMI_MAX_INPUT))
  {
    cmi_layout_t layout;

    *length = 0;
    status  = validate_profile(buffer, count, capacity, &layout);

    if (status == CMI_OK)
    {
      status = expand(buffer, &layout);

      if (status == CMI_OK)
      {
        *length = layout.size;
      }
    }
  }

  return status;
}
