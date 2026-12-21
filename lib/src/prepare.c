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
#include "model.h"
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
 * \brief Evaluate r - t atan(r/t). For small r/t the series avoids cancellation of the leading term.
 */
static double
abel_kernel(double radius, double distance)
{
  static const double SERIES_THRESHOLD = 0.1;
  static const int    LAST_POWER       = 17;
  double              kernel;

  if (radius < (SERIES_THRESHOLD * distance))
  {
    const double ratio  = cmi_square(radius / distance);
    double       series = 0.0;

    for (int power = LAST_POWER; power >= 3; power -= 2)
    {
      series = (1.0 / (double)power) - (ratio * series);
    }

    kernel = radius * ratio * series;
  }
  else
  {
    kernel = radius - (distance * cmi_atan2(radius, distance));
  }

  return kernel;
}

/**
 * \brief Equation 25 for a uniform disk. Factoring the square difference resolves radii near an edge.
 */
static double
disk_mass(double edge, double radius)
{
  double mass = CMI_PI * cmi_square(edge);

  if (edge > radius)
  {
    const double distance = cmi_sqrt((edge - radius) * (edge + radius));

    mass = 2.0 * ((cmi_square(radius) * cmi_atan2(radius, distance)) - (distance * abel_kernel(radius, distance)));
  }

  return mass;
}

/**
 * \brief Each constant annulus is the difference of two uniform disks.
 */
static void
interior_mass(const cmi_grid_t* grid, double radius, double* coefficients)
{
  double previous = 0.0;

  for (int bin = 0; bin < grid->bins; bin++)
  {
    const double mass = disk_mass(grid->edges[bin], radius);

    coefficients[bin] = (mass - previous) * grid->critical_density;
    previous          = mass;
  }
}

/**
 * \brief Select the actual power law for a single column or a node of the preparation grid.
 */
static double
exterior_slope(const cmi_grid_t* grid, int column)
{
  return (grid->slopes == 1) ? grid->slope : CMI_SLOPE_STEP * (double)column;
}

/**
 * \brief Integrate in distance t = sqrt(R^2 - r^2). Each full span multiplies radius + t by nine.
 * Ten spans reach the cutoff even at the lower radius limit of 1e-8 Mpc/h.
 */
static void
exterior_correction(const cmi_grid_t* grid, double radius, double boundary, double* coefficients)
{
  static const int    MAX_SPANS      = 10;
  static const double MAX_SPAN_RATIO = 8.0;
  const double        end            = cmi_sqrt((CMI_CUTOFF_RADIUS - radius) * (CMI_CUTOFF_RADIUS + radius));
  double              start          = (boundary > radius) ? cmi_sqrt((boundary - radius) * (boundary + radius)) : 0.0;

  for (int slope = 0; slope < grid->slopes; slope++)
  {
    coefficients[slope] = 0.0;
  }

  for (int segment = 0; segment < MAX_SPANS; segment++)
  {
    if (start >= end)
    {
      break;
    }

    const double limit = start + (MAX_SPAN_RATIO * (radius + start));
    const double stop  = (limit < end) ? limit : end;
    const double span  = stop - start;

    for (int node = 0; node < QUADRATURE_ORDER; node++)
    {
      const double distance  = start + (grid->nodes[node] * span);
      const double weight    = abel_kernel(radius, distance) * grid->weights[node] * span / 2.0;
      const double log_ratio = cmi_log(cmi_hypot(distance, radius) / boundary);

      for (int slope = 0; slope < grid->slopes; slope++)
      {
        coefficients[slope] -= 4.0 * weight * cmi_exp(-exterior_slope(grid, slope) * log_ratio);
      }
    }

    start = stop;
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

  for (int slope = 0; slope < grid->slopes; slope++)
  {
    const double exponent = CMI_SLOPE_LIMIT - exterior_slope(grid, slope);
    const double integral = (exponent == 0.0) ? log_ratio : cmi_expm1(exponent * log_ratio) / exponent;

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
  double    integral[MAX_RESPONSE_WIDTH] = { 0 };
  const int width                        = grid->bins + grid->slopes;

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
    cumulative[column] += 2.0 * CMI_GRAVITY * integral[column];
  }
}

/**
 * \brief Work inward from the cutoff. Each segment consumes one edge or reaches the requested radius.
 */
static void
integrate(const cmi_grid_t* grid, const double* radii, int count, double* responses)
{
  double    cumulative[MAX_RESPONSE_WIDTH] = { 0 };
  const int width                          = grid->bins + grid->slopes;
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
 * \brief Use the central disk column for radii. A negative sign distinguishes them from disk coefficients.
 */
static int
expand(double* buffer, const cmi_layout_t* layout)
{
  const int  count     = (int)buffer[VELOCITY_COUNT];
  double*    responses = &buffer[layout->offset];
  double     radii[MAX_VELOCITIES];
  cmi_grid_t grid = {
    .edges            = &buffer[HEADER_SIZE],
    .bins             = (int)buffer[BIN_COUNT],
    .critical_density = buffer[CRITICAL_DENSITY],
    .slopes           = SLOPE_NODES
  };

  for (int index = 0; index < count; index++)
  {
    radii[index] = responses[index];
  }

  quadrature(&grid);
  integrate(&grid, radii, count, responses);

  const bool valid = cmi_finite_array(responses, layout->size - layout->offset);

  for (int index = 0; index < count; index++)
  {
    responses[(count + index) * (grid.bins + grid.slopes)] = -radii[index];
  }

  return valid ? CMI_OK : CMI_NUMERIC;
}

/**
 * \brief Check both the input extent and expansion capacity before reading variable-length fields.
 */
static int
validate_profile(const double* buffer, int count, int capacity, cmi_layout_t* layout)
{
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
    else if (cmi_body(buffer, layout) && cmi_radii(&buffer[layout->offset], (int)buffer[VELOCITY_COUNT], CMI_MIN_VELOCITY_RADIUS))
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

/* INTERNAL FUNCTIONS ***********************************************************/

bool
cmi_read_radii(cmi_model_t* model)
{
  for (int index = 0; index < model->velocities; index++)
  {
    model->radii[index] = -model->mass[index * (model->bins + SLOPE_NODES)];
  }

  bool valid = cmi_radii(model->radii, model->velocities, CMI_MIN_VELOCITY_RADIUS);

  if (valid)
  {
    for (int index = 0; index < model->velocities; index++)
    {
      model->disk[index] = disk_mass(model->edges[0], model->radii[index]) * model->critical_density;
    }

    valid = cmi_finite_array(model->disk, model->velocities);
  }

  return valid;
}

void
cmi_direct_response(
  const cmi_model_t* model,
  const double*      parameters,
  const double*      radii,
  int                size,
  bool               potential,
  double*            output)
{
  cmi_grid_t grid = {
    .edges            = model->edges,
    .bins             = model->bins,
    .critical_density = model->critical_density,
    .slopes           = 1,
    .slope            = parameters[model->bins + EXTERIOR_SLOPE]
  };

  quadrature(&grid);

  for (int index = 0; index < size; index++)
  {
    double coefficients[2 * (MAX_BINS + 1)];

    if (potential)
    {
      integrate(&grid, &radii[index], 1, coefficients);
    }
    else
    {
      spherical_mass(&grid, radii[index], coefficients);
    }

    double total = coefficients[model->bins] * parameters[model->bins + EXTERIOR_DENSITY];

    for (int bin = 0; bin < model->bins; bin++)
    {
      total += coefficients[bin] * parameters[bin];
    }

    output[index] = total;
  }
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
