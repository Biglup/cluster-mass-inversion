/**
 * \file model.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Forward lensing and dynamics model following Umetsu et al. (2025), section IV.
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

#include "model.h"
#include "validation.h"
#include <cmi/simple/predict.h>
#include <cmi/simple/spherical.h>

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Check the disk and annular priors before using any densities.
 */
static bool
valid_convergence(const cmi_model_t* model, const double* convergence)
{
  static const double MAX_INNER_CONVERGENCE = 5.0;
  static const double MAX_WEAK_CONVERGENCE  = 1.0;

  bool valid = true;

  for (int bin = 0; bin < model->bins; bin++)
  {
    const double upper = (bin <= model->apertures) ? MAX_INNER_CONVERGENCE : MAX_WEAK_CONVERGENCE;

    if (!((convergence[bin] >= 0.0) && (convergence[bin] <= upper)))
    {
      valid = false;
      break;
    }
  }

  return valid;
}

/**
 * \brief Calibration priors include both endpoints of each measured interval.
 */
static bool
valid_calibration(const double* calibration, const double* bounds)
{
  bool valid = true;

  for (int index = 0; index < CALIBRATION_COUNT; index++)
  {
    const int lower = BOUNDS_PER_INTERVAL * index;

    if (!((calibration[index] >= bounds[lower]) && (calibration[index] <= bounds[lower + 1])))
    {
      valid = false;
      break;
    }
  }

  return valid;
}

/**
 * \brief Enforce all priors, including the open slope interval required for interpolation.
 */
static bool
valid_parameters(const cmi_model_t* model, const double* parameters)
{
  static const double MAX_EXTERIOR_CONVERGENCE = 1.0;
  static const double MIN_DEPLETION            = 2.0;
  static const double MAX_DEPLETION            = 15.0;

  const double* exterior = &parameters[model->bins];

  return valid_convergence(model, parameters) && (exterior[EXTERIOR_DENSITY] >= 0.0) &&
    (exterior[EXTERIOR_DENSITY] <= MAX_EXTERIOR_CONVERGENCE) && (exterior[EXTERIOR_SLOPE] > 0.0) &&
    (exterior[EXTERIOR_SLOPE] < CMI_SLOPE_LIMIT) && (exterior[DEPLETION] >= MIN_DEPLETION) &&
    (exterior[DEPLETION] <= MAX_DEPLETION) && valid_calibration(&exterior[CALIBRATION_START], model->bounds);
}

/**
 * \brief Area-weighted radius of a ring with positive, strictly ordered edges.
 */
static double
annular_center(double inner, double outer)
{
  return (2.0 / 3.0) * (cmi_square(inner) + (inner * outer) + cmi_square(outer)) / (inner + outer);
}

/**
 * \brief Increment in enclosed convergence times radius squared, per unit local convergence.
 * Equation A1 uses the discrete radial width. Exact integration uses the annular area divided by pi.
 */
static double
annular_weight(double inner, double outer, double center, bool exact)
{
  return exact ? (outer - inner) * (outer + inner) : 2.0 * (outer - inner) * center;
}

/**
 * \brief Evaluate the mean inside the center using the same convention as the boundary.
 * Equation A4 averages the two edge integrals. Exact integration adds only the partial ring.
 */
static double
mean_at_center(double inner, double center, double local, double enclosed, double next, bool exact)
{
  const double integral = exact ? (enclosed + ((center - inner) * (center + inner) * local)) : (0.5 * (enclosed + next));

  return integral / cmi_square(center);
}

/**
 * \brief Predict reduced shear and counts only on the subcritical branch.
 */
static bool
weak_lensing(const cmi_model_t* model, const double* calibration, double local, double mean, double* prediction)
{
  const double contrast    = mean - local;
  const double shear       = calibration[SHEAR_EFFICIENCY] * contrast;
  const double denominator = 1.0 - (model->shear_moment * calibration[SHEAR_EFFICIENCY] * local);

  const double efficiency            = calibration[COUNT_EFFICIENCY];
  const double inverse_magnification = cmi_square(1.0 - (efficiency * local)) - cmi_square(efficiency * contrast);

  const bool valid = (denominator > 0.0) && (inverse_magnification > 0.0) && (shear < denominator) && (shear > -denominator);

  if (valid)
  {
    prediction[0]                = shear / denominator;
    prediction[model->weak_bins] = calibration[UNLENSED_COUNT] * cmi_pow(inverse_magnification, 1.0 - calibration[COUNT_SLOPE]);
  }

  return valid;
}

/**
 * \brief Accumulate masses at the edges, sampling apertures at inner edges and weak observables at centers.
 */
static bool
predict_lensing(const cmi_model_t* model, const double* parameters, bool exact, double* aperture_mass, double* predictions)
{
  const double* calibration = &parameters[model->bins + CALIBRATION_START];
  const double  mass_scale  = CMI_PI * model->critical_density;
  double        enclosed    = cmi_square(model->edges[0]) * parameters[0];

  aperture_mass[0] = mass_scale * enclosed;

  bool valid = true;

  for (int bin = 1; bin < model->bins; bin++)
  {
    const double inner  = model->edges[bin - 1];
    const double outer  = model->edges[bin];
    const double local  = parameters[bin];
    const double center = annular_center(inner, outer);

    const double next  = enclosed + (annular_weight(inner, outer, center, exact) * local);
    aperture_mass[bin] = mass_scale * next;

    if (bin <= model->apertures)
    {
      predictions[bin - 1] = aperture_mass[bin - 1];
    }
    else
    {
      const double mean = mean_at_center(inner, center, local, enclosed, next, exact);

      valid = weak_lensing(model, calibration, local, mean, &predictions[bin - 1]);

      if (!valid)
      {
        break;
      }
    }

    enclosed = next;
  }

  return valid;
}

/**
 * \brief Linearly interpolate the power-law response and add the continuous-area bin contributions.
 */
static double
response(const double* coefficients, double disk, const double* parameters, int bins)
{
  const double position = parameters[bins + EXTERIOR_SLOPE] * (1.0 / CMI_SLOPE_STEP);
  const int    lower    = (position >= (double)SLOPE_INTERVALS) ? (SLOPE_INTERVALS - 1) : (int)position;

  const double* slopes    = &coefficients[bins];
  const double  increment = (position - (double)lower) * (slopes[lower + 1] - slopes[lower]);
  double        total     = parameters[bins + EXTERIOR_DENSITY] * (slopes[lower] + increment);

  total += disk * parameters[0];

  for (int bin = 1; bin < bins; bin++)
  {
    total += coefficients[bin] * parameters[bin];
  }

  return total;
}

/**
 * \brief Bound the linear interpolation error by step squared times the maximum second derivative over eight.
 * Differentiating twice introduces log(R/boundary)^2. The positive cylinder and subtracted Abel
 * correction are each bounded by pi r^2 per unit surface density. The potential integrates this
 * bound against 2 G / r^2 from the velocity radius to the cutoff.
 */
static double
interpolation_bound(const cmi_model_t* model)
{
  const double boundary  = model->edges[model->bins - 1];
  const double log_ratio = cmi_log(CMI_CUTOFF_RADIUS / boundary);

  return CMI_PI * model->critical_density * cmi_square(CMI_SLOPE_STEP * log_ratio) / 8.0;
}

/**
 * \brief Recompute an ambiguous sign at the actual exterior slope before testing support.
 */
static double
supported_response(const cmi_model_t* model, const double* parameters, int index, bool potential)
{
  const int     offset       = index * (model->bins + SLOPE_NODES);
  const double* coefficients = potential ? &model->potential[offset] : &model->mass[offset];
  const double  disk         = potential ? coefficients[0] : model->disk[index];
  const double  radius       = model->radii[index];
  const double  scale        = potential ? 2.0 * CMI_GRAVITY * (CMI_CUTOFF_RADIUS - radius) : cmi_square(radius);
  const double  bound        = model->interpolation_bound * parameters[model->bins + EXTERIOR_DENSITY] * scale;
  double        total        = response(coefficients, disk, parameters, model->bins);

  if ((bound > 0.0) && (total >= -bound) && (total <= bound))
  {
    cmi_direct_response(model, parameters, &model->radii[index], 1, potential, &total);
  }

  return total;
}

/**
 * \brief Compute spherical mass and amplitude from positive responses, or zero both unused channels.
 */
static bool
predict_dynamics(const cmi_model_t* model, const double* parameters, bool velocities, double* spherical, double* amplitudes)
{
  bool valid = true;

  for (int radius = 0; radius < model->velocities; radius++)
  {
    if (!velocities)
    {
      spherical[radius]  = 0.0;
      amplitudes[radius] = 0.0;
      continue;
    }

    const double depth = supported_response(model, parameters, radius, true);

    spherical[radius] = supported_response(model, parameters, radius, false);

    if (!((depth > 0.0) && (spherical[radius] > 0.0)))
    {
      valid = false;
      break;
    }

    amplitudes[radius] = cmi_sqrt(depth / parameters[model->bins + DEPLETION]);
  }

  return valid;
}

/* INTERNAL FUNCTIONS ***********************************************************/

bool
cmi_read_model(cmi_model_t* model, const double* input, int length, int flags)
{
  static const int ALL_FLAGS = CMI_VELOCITIES + CMI_FREE_CALIBRATION + CMI_EXACT_ANNULI + CMI_FIXED_DEPLETION + CMI_PHYSICAL_ONLY;

  cmi_layout_t layout;
  bool         valid = (flags >= 0) && (flags <= ALL_FLAGS) && cmi_header(input, length, &layout) && (length == layout.size) &&
    cmi_body(input, &layout);

  if (valid)
  {
    model->bins       = (int)input[BIN_COUNT];
    model->apertures  = (int)input[APERTURE_COUNT];
    model->velocities = (int)input[VELOCITY_COUNT];

    model->critical_density = input[CRITICAL_DENSITY];
    model->shear_moment     = input[SHEAR_MOMENT];

    model->weak_bins    = cmi_weak_bins(model->bins, model->apertures);
    model->observations = layout.data;
    model->parameters   = model->bins + EXTRA_PARAMETERS;
    model->width        = layout.width;

    model->edges    = &input[HEADER_SIZE];
    model->bounds   = &model->edges[model->bins];
    model->observed = &model->bounds[BOUNDS_PER_INTERVAL * (int)CALIBRATION_COUNT];
    model->errors   = &model->observed[layout.data];

    model->interpolation_bound = interpolation_bound(model);
    model->potential           = &input[layout.offset];
    model->mass                = &model->potential[model->velocities * (model->bins + SLOPE_NODES)];
    valid                      = cmi_read_radii(model);
  }

  return valid;
}

bool
cmi_evaluate(const cmi_model_t* model, const double* parameters, int flags, double* row)
{
  bool valid = valid_parameters(model, parameters);

  if (valid)
  {
    for (int index = 0; index < model->parameters; index++)
    {
      row[index] = parameters[index];
    }

    double* aperture_mass = &row[model->parameters];
    double* spherical     = &aperture_mass[model->bins];
    double* predictions   = &spherical[model->velocities];
    double* amplitudes    = &predictions[model->observations - model->velocities];

    const bool lensing  = predict_lensing(model, parameters, enabled(flags, CMI_EXACT_ANNULI), aperture_mass, predictions);
    const bool dynamics = predict_dynamics(model, parameters, enabled(flags, CMI_VELOCITIES), spherical, amplitudes);

    valid = lensing && dynamics && cmi_finite_array(aperture_mass, model->width - model->parameters);
  }

  return valid;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_predict(const double* input, int length, const double* parameters, int count, int flags, double* row, int capacity)
{
  cmi_model_t model;
  int         status = CMI_INVALID;

  if ((parameters != NULL) && (row != NULL) && cmi_read_model(&model, input, length, flags) && (count == model.parameters))
  {
    status = CMI_CAPACITY;

    if (capacity >= model.width)
    {
      status = cmi_evaluate(&model, parameters, flags, row) ? CMI_OK : CMI_INVALID;
    }
  }

  return status;
}

int
cmi_spherical_mass(
  const double* input,
  int           length,
  const double* parameters,
  int           count,
  const double* radii,
  int           size,
  double*       output,
  int           capacity)
{
  static const double MIN_RADIUS = 1e-8;
  cmi_model_t         model;
  int                 status = CMI_INVALID;

  if (
    (parameters != NULL) && (radii != NULL) && (output != NULL) && (size > 0) && (size <= CMI_MAX_RADII) &&
    cmi_read_model(&model, input, length, 0) && (count == model.parameters) && valid_parameters(&model, parameters) &&
    cmi_radii(radii, size, MIN_RADIUS))
  {
    const int required = (2 * size) - 1;

    status = CMI_CAPACITY;

    if (capacity >= required)
    {
      cmi_direct_response(&model, parameters, radii, size, false, output);

      for (int index = 1; index < size; index++)
      {
        output[size + index - 1] = output[index] - output[index - 1];
      }

      status = cmi_finite_array(output, required) ? CMI_OK : CMI_NUMERIC;
    }
  }

  return status;
}
