/**
 * \file fit.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Bounded least-squares estimation of spherical NFW halos.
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
#include <cmi/halo/fit.h>
#include <stddef.h>

/* TYPES ************************************************************************/

/**
 * \brief Fixed observations, physical scales and triangular covariance factor.
 */
typedef struct
{
    const double* edges;
    const double* observed;
    int           bins;
    double        rho_critical;
    double        sigma_critical;
    const double* lower;
} fit_data_t;

/**
 * \brief One physical parameter with its bounds and local least-squares coefficients.
 *
 * The scale is the norm of the whitened derivative with respect to its logarithm.
 * The projection is the residual component along that unit derivative.
 */
typedef struct
{
    double value;
    double minimum;
    double maximum;
    double scale;
    double projection;
} coordinate_t;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Require a physically supported convergence in every bin.
 */
static bool
valid_observations(const double* observed, int bins)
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
 * \brief Solve L x = b in place and accumulate the norm without squaring large or small entries.
 */
static double
whiten(const fit_data_t* data, double* values)
{
  double norm = 0.0;

  for (int i = 0; i < data->bins; i++)
  {
    const int row = i * data->bins;

    for (int j = 0; j < i; j++)
    {
      values[i] -= data->lower[row + j] * values[j];
    }

    values[i] /= data->lower[row + i];
    norm       = cmi_hypot(norm, values[i]);
  }

  return norm;
}

/**
 * \brief Evaluate the disk and annuli for one trial or finite difference.
 */
static int
predict(const fit_data_t* data, double mass, double concentration, double* model)
{
  return cmi_nfw_kappa(
    data->edges, data->bins, mass, concentration, data->rho_critical, data->sigma_critical, model, CMI_NFW_MAX_BINS);
}

/**
 * \brief Compute the objective norm and retain all residuals for the next linearization.
 */
static int
evaluate(const fit_data_t* data, cmi_nfw_fit_t* result, double* norm)
{
  int status = predict(data, result->mass_200c, result->concentration_200c, result->kappa);
  result->evaluations++;

  if (status == CMI_OK)
  {
    for (int i = 0; i < data->bins; i++)
    {
      result->whitened_residuals[i] = data->observed[i] - result->kappa[i];
    }

    *norm = whiten(data, result->whitened_residuals);

    if (!finite_num(*norm))
    {
      status = CMI_NUMERIC;
    }
  }

  return status;
}

/**
 * \brief Clip a logarithmic displacement before exponentiating, retaining exact endpoints.
 */
static double
project(const coordinate_t* parameter, double step)
{
  static const double endpoint_tolerance = 1.e-11;

  double value;

  if (step <= (cmi_log(parameter->minimum / parameter->value) + endpoint_tolerance))
  {
    value = parameter->minimum;
  }
  else if (step >= (cmi_log(parameter->maximum / parameter->value) - endpoint_tolerance))
  {
    value = parameter->maximum;
  }
  else
  {
    value = parameter->value * cmi_exp(step);
  }

  return value;
}

/**
 * \brief Form a unit Jacobian column by differencing bounded model predictions before whitening.
 */
static int
derivative(const fit_data_t* data, const cmi_nfw_fit_t* result, bool vary_mass, coordinate_t* parameter, double* column)
{
  static const double increment = 1.e-5;

  const double low   = project(parameter, -increment);
  const double high  = project(parameter, increment);
  const double width = cmi_log(high / low);
  double       previous[CMI_NFW_MAX_BINS];

  int status = predict(data, vary_mass ? low : result->mass_200c, vary_mass ? result->concentration_200c : low, previous);

  if (status == CMI_OK)
  {
    status = predict(data, vary_mass ? high : result->mass_200c, vary_mass ? result->concentration_200c : high, column);
  }

  if (status == CMI_OK)
  {
    for (int i = 0; i < data->bins; i++)
    {
      column[i] = (column[i] - previous[i]) / width;
    }

    parameter->scale = whiten(data, column);
    status           = CMI_NUMERIC;

    if ((parameter->scale > 0.0) && finite_num(parameter->scale))
    {
      parameter->projection = 0.0;

      for (int i = 0; i < data->bins; i++)
      {
        column[i]             /= parameter->scale;
        parameter->projection += column[i] * result->whitened_residuals[i];
      }

      status = finite_num(parameter->projection) ? CMI_OK : CMI_NUMERIC;
    }
  }

  return status;
}

/**
 * \brief Test first-order stationarity on feasible directions only.
 *
 * The tolerances scale with the whitening transform. For a nearly exact fit,
 * rounding the model can change chi squared by order epsilon times the norm
 * times the column scale. The squared projection is the predicted reduction
 * from adjusting this coordinate alone.
 */
static bool
stationary(const coordinate_t* parameter, double norm)
{
  static const double relative_step     = 1.e-12;
  static const double angular_tolerance = 1.e-7;

  const double roundoff  = 8.0 * cmi_sqrt(DBL_EPSILON * norm) * cmi_sqrt(parameter->scale);
  const double tolerance = (relative_step * parameter->scale) + (angular_tolerance * norm) + roundoff;

  return ((parameter->value <= parameter->minimum) || (parameter->projection >= -tolerance)) &&
    ((parameter->value >= parameter->maximum) || (parameter->projection <= tolerance));
}

/**
 * \brief Solve the two-variable Levenberg-Marquardt subproblem with box constraints.
 *
 * In units of the column norms both diagonal entries are 1 + damping.
 * First constrain mass with concentration free. Clamp its conditional
 * concentration optimum, then minimize along the resulting face in mass.
 */
static int
trial(
  const fit_data_t*   data,
  const coordinate_t* mass,
  const coordinate_t* concentration,
  double              correlation,
  double              damping,
  cmi_nfw_fit_t*      result,
  double*             norm)
{
  const double diagonal    = 1.0 + damping;
  const double determinant = (diagonal - correlation) * (diagonal + correlation);

  const double free_mass    = ((diagonal * mass->projection) - (correlation * concentration->projection)) / determinant;
  const double bounded_mass = project(mass, free_mass / mass->scale);

  const double mass_step     = mass->scale * cmi_log(bounded_mass / mass->value);
  const double conditional   = (concentration->projection - (correlation * mass_step)) / diagonal;
  result->concentration_200c = project(concentration, conditional / concentration->scale);

  const double concentration_step = concentration->scale * cmi_log(result->concentration_200c / concentration->value);
  const double adjusted           = (mass->projection - (correlation * concentration_step)) / diagonal;
  result->mass_200c               = project(mass, adjusted / mass->scale);

  return evaluate(data, result, norm);
}

/**
 * \brief Accept only a strict reduction, increasing damping on each rejected step.
 */
static int
advance(
  const fit_data_t*   data,
  const coordinate_t* mass,
  const coordinate_t* concentration,
  double              correlation,
  double*             damping,
  cmi_nfw_fit_t*      result,
  double*             norm)
{
  static const double minimum_damping = 1.e-10;
  static const int    max_trials      = 24;

  int status = CMI_NUMERIC;

  for (int i = 0; i < max_trials; i++)
  {
    double candidate = 0.0;
    status           = trial(data, mass, concentration, correlation, *damping, result, &candidate);

    if ((status != CMI_OK) || (candidate < *norm))
    {
      *norm    = candidate;
      *damping = ((*damping * 0.1) > minimum_damping) ? (*damping * 0.1) : minimum_damping;
      break;
    }

    status    = CMI_NUMERIC;
    *damping *= 10.0;
  }

  return status;
}

/**
 * \brief Identify an accepted physical endpoint in the public diagnostic convention.
 */
static int
active_bound(const coordinate_t* parameter)
{
  int active = 0;

  if (parameter->value <= parameter->minimum)
  {
    active = -1;
  }

  if (parameter->value >= parameter->maximum)
  {
    active = 1;
  }

  return active;
}

/**
 * \brief Iterate to a constrained stationary point or report failure on exhaustion.
 */
static int
minimize(const fit_data_t* data, cmi_nfw_fit_t* result, double* norm)
{
  static const int max_iterations = 200;

  coordinate_t mass          = { 10.0, 1.0, 100.0, 0.0, 0.0 };
  coordinate_t concentration = { 4.0, 0.1, 10.0, 0.0, 0.0 };
  double       damping       = 1.e-3;

  result->mass_200c          = mass.value;
  result->concentration_200c = concentration.value;
  result->evaluations        = 0;

  int  status    = evaluate(data, result, norm);
  bool converged = false;

  for (int i = 0; (i < max_iterations) && (status == CMI_OK); i++)
  {
    double first[CMI_NFW_MAX_BINS];
    double second[CMI_NFW_MAX_BINS];

    mass.value          = result->mass_200c;
    concentration.value = result->concentration_200c;

    status = derivative(data, result, true, &mass, first);

    if (status == CMI_OK)
    {
      status = derivative(data, result, false, &concentration, second);
    }

    if (status == CMI_OK)
    {
      double correlation = 0.0;

      result->evaluations += 4;

      if (stationary(&mass, *norm) && stationary(&concentration, *norm))
      {
        converged = true;
        break;
      }

      for (int j = 0; j < data->bins; j++)
      {
        correlation += first[j] * second[j];
      }

      status = advance(data, &mass, &concentration, correlation, &damping, result, norm);
    }
  }

  if (converged)
  {
    result->active_bounds[0] = active_bound(&mass);
    result->active_bounds[1] = active_bound(&concentration);
  }
  else
  {
    status = (status == CMI_OK) ? CMI_NUMERIC : status;
  }

  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_fit_nfw(
  const double*  edges,
  const double*  observed,
  int            bins,
  double         rho_critical,
  double         sigma_critical,
  const double*  covariance,
  cmi_nfw_fit_t* result)
{
  int status = CMI_INVALID;

  if (
    (edges != NULL) && (observed != NULL) && (covariance != NULL) && (result != NULL) && (bins >= 3) &&
    (bins <= CMI_NFW_MAX_BINS) && valid_observations(observed, bins))
  {
    double           lower[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS];
    const fit_data_t data = { edges, observed, bins, rho_critical, sigma_critical, lower };
    double           norm = 0.0;

    status = cmi_cholesky(covariance, bins, lower);

    if (status == CMI_OK)
    {
      status = minimize(&data, result, &norm);
    }

    if (status == CMI_OK)
    {
      cmi_nfw_profile_t profile;

      status = cmi_nfw_profile(edges[0], result->mass_200c, result->concentration_200c, rho_critical, &profile);

      if (status == CMI_OK)
      {
        result->radius_200c = profile.radius_200c;
        result->dof         = bins - 2;
        result->chi2        = cmi_square(norm);
        status              = finite_num(result->chi2) ? CMI_OK : CMI_NUMERIC;
      }
    }
  }

  return status;
}
