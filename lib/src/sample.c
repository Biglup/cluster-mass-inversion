/**
 * \file sample.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Metropolis proposals and log likelihood for a single radial profile.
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
#include "sampling.h"
#include "validation.h"
#include <cmi/simple/sample.h>

/* TYPES ************************************************************************/

/**
 * \brief One chain retains its accepted prediction row, including the current parameters.
 */
typedef struct
{
    const cmi_model_t* model;
    int                flags;
    uint32_t           seed;
    double             jump[MAX_PARAMETERS];
    double             row[MAX_ROW];
    double             log_likelihood;
} cmi_chain_t;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Check the optional joint prior and return the remaining forward model bits.
 */
static int
prediction_flags(int flags)
{
  int result = -1;

  if ((flags >= 0) && (flags < (CMI_ORDER_OUTER + CMI_ORDER_GLOBAL)))
  {
    if ((flags < CMI_ORDER_OUTER) || enabled(flags, CMI_VELOCITIES))
    {
      result = flags % CMI_ORDER_OUTER;
    }
  }

  return result;
}

/**
 * \brief Test the actual bin edges, including the jump to the exterior power law.
 * Posterior support is independent of the requested output grid.
 */
static bool
ordered_convergence(const cmi_model_t* model, const double* parameters, int flags)
{
  static const double INFALL_RADIUS = 2.0;
  bool                valid         = true;

  if (flags >= CMI_ORDER_OUTER)
  {
    const double lower = enabled(flags, CMI_ORDER_GLOBAL) ? 0.0 : INFALL_RADIUS;

    for (int bin = 0; bin < model->bins; bin++)
    {
      if ((model->edges[bin] > lower) && (parameters[bin + 1] > parameters[bin]))
      {
        valid = false;
        break;
      }
    }
  }

  return valid;
}

/**
 * \brief Return negative half chi-square, or negative infinity for an inadmissible state.
 */
static double
likelihood(const cmi_model_t* model, const double* parameters, int flags, double* row)
{
  double result = -CMI_INFINITY;

  if (ordered_convergence(model, parameters, flags) && cmi_evaluate(model, parameters, flags, row))
  {
    double        chi_squared    = 0.0;
    const double* predicted      = &row[model->width - model->observations];
    const bool    fit_velocities = enabled(flags, CMI_VELOCITIES) && !enabled(flags, CMI_PHYSICAL_ONLY);
    const int     used           = model->observations - (fit_velocities ? 0 : model->velocities);

    for (int index = 0; index < used; index++)
    {
      chi_squared += cmi_square((predicted[index] - model->observed[index]) / model->errors[index]);
    }

    result = -0.5 * chi_squared;
  }

  return result;
}

/**
 * \brief Advance the simulation state and map a 32-bit word to the open unit interval.
 */
static double
uniform(uint32_t* seed)
{
  const double word_range = 4294967296.0;

  *seed = cmi_next(*seed);

  return ((double)*seed + 0.5) / word_range;
}

/**
 * \brief Copy a parameter vector or prediction row between nonoverlapping workspaces.
 */
static void
copy_values(double* destination, const double* source, int count)
{
  for (int index = 0; index < count; index++)
  {
    destination[index] = source[index];
  }
}

/**
 * \brief Choose a decreasing initial profile and radial proposal widths independently of the data values.
 */
static void
initialize_profile(const cmi_model_t* model, int stream, double* parameters, double* jump)
{
  static const double INITIAL_PROFILE    = 0.065;
  static const double FIRST_SCALE        = 0.65;
  static const double SCALE_INCREMENT    = 0.18;
  static const double INNER_CAP          = 3.0;
  static const double WEAK_CAP           = 0.45;
  static const double INNER_JUMP         = 0.4;
  static const double WEAK_JUMP          = 0.015;
  static const double WEAK_RADIUS_OFFSET = 0.06;

  const double scale = FIRST_SCALE + (SCALE_INCREMENT * (double)stream);

  for (int bin = 0; bin < model->bins; bin++)
  {
    const double radius  = model->edges[bin];
    const bool   inner   = bin <= model->apertures;
    const double maximum = inner ? INNER_CAP : WEAK_CAP;
    const double initial = scale * INITIAL_PROFILE / (radius * (1.0 + radius));

    parameters[bin] = (initial > maximum) ? maximum : initial;
    jump[bin]       = inner ? (INNER_JUMP / ((double)bin + 1.0)) : (WEAK_JUMP / (radius + WEAK_RADIUS_OFFSET));
  }
}

/**
 * \brief Use fixed nuisance values when velocities are absent.
 */
static void
initialize_exterior(int flags, int stream, double* parameters, double* jump)
{
  static const double EXTERIOR_INCREMENT  = 0.001;
  static const double FIRST_SLOPE         = 0.6;
  static const double SLOPE_INCREMENT     = 0.4;
  static const double INACTIVE_SLOPE      = 1.0;
  static const double FIRST_DEPLETION     = 4.0;
  static const double DEPLETION_INCREMENT = 3.0;
  static const double FIXED_DEPLETION     = 7.0;
  static const double EXTERIOR_JUMP       = 0.01;
  static const double SLOPE_JUMP          = 0.85;
  static const double DEPLETION_JUMP      = 4.0;

  const bool velocities = enabled(flags, CMI_VELOCITIES);
  const bool fixed      = !velocities || enabled(flags, CMI_FIXED_DEPLETION);

  parameters[EXTERIOR_DENSITY] = velocities ? EXTERIOR_INCREMENT * (1.0 + (double)stream) : 0.0;
  parameters[EXTERIOR_SLOPE]   = velocities ? FIRST_SLOPE + (SLOPE_INCREMENT * (double)stream) : INACTIVE_SLOPE;
  parameters[DEPLETION]        = fixed ? FIXED_DEPLETION : (FIRST_DEPLETION + (DEPLETION_INCREMENT * (double)stream));
  jump[EXTERIOR_DENSITY]       = EXTERIOR_JUMP;
  jump[EXTERIOR_SLOPE]         = SLOPE_JUMP;
  jump[DEPLETION]              = DEPLETION_JUMP;
}

/**
 * \brief Locate each calibration in its interval and scale proposals by that interval's width.
 */
static void
initialize_calibration(const double* bounds, int flags, int stream, double* parameters, double* jump)
{
  static const double FIRST_FRACTION     = 0.2;
  static const double FRACTION_INCREMENT = 0.2;
  static const double MIDPOINT           = 0.5;
  static const double CALIBRATION_JUMP   = 0.55;

  const double fraction = enabled(flags, CMI_FREE_CALIBRATION) ? FIRST_FRACTION + (FRACTION_INCREMENT * (double)stream) : MIDPOINT;

  for (int index = 0; index < CALIBRATION_COUNT; index++)
  {
    const double lower = bounds[BOUNDS_PER_INTERVAL * index];
    const double width = bounds[(BOUNDS_PER_INTERVAL * index) + 1] - lower;

    parameters[index] = lower + (width * fraction);
    jump[index]       = CALIBRATION_JUMP * width;
  }
}

/**
 * \brief Try the original profile first. Lower its normalization deterministically if it lies outside support.
 */
static bool
initialize_chain(cmi_chain_t* chain, int stream)
{
  static const int MAX_REDUCTIONS = 12;

  const cmi_model_t* model       = chain->model;
  const int          calibration = model->bins + CALIBRATION_START;
  double             parameters[MAX_PARAMETERS];

  initialize_profile(model, stream, parameters, chain->jump);
  initialize_exterior(chain->flags, stream, &parameters[model->bins], &chain->jump[model->bins]);
  initialize_calibration(model->bounds, chain->flags, stream, &parameters[calibration], &chain->jump[calibration]);

  chain->log_likelihood = likelihood(model, parameters, chain->flags, chain->row);

  for (int attempt = 0; (attempt < MAX_REDUCTIONS) && !finite_num(chain->log_likelihood); attempt++)
  {
    for (int bin = 0; bin < model->bins; bin++)
    {
      parameters[bin] *= 0.5;
    }

    parameters[model->bins + EXTERIOR_DENSITY] = 0.0;
    chain->log_likelihood                      = likelihood(model, parameters, chain->flags, chain->row);
  }

  return finite_num(chain->log_likelihood);
}

/**
 * \brief A fixed coordinate consumes no random numbers in the local sweep.
 */
static bool
free_coordinate(const cmi_chain_t* chain, int index)
{
  const int offset = index - chain->model->bins;
  bool      active = true;

  if (offset >= CALIBRATION_START)
  {
    active = enabled(chain->flags, CMI_FREE_CALIBRATION);
  }
  else if (offset >= EXTERIOR_DENSITY)
  {
    active = enabled(chain->flags, CMI_VELOCITIES) && ((offset != DEPLETION) || !enabled(chain->flags, CMI_FIXED_DEPLETION));
  }
  else
  {
    active = true;
  }

  return active;
}

/**
 * \brief Select a small, standard or large symmetric local proposal.
 */
static double
local_scale(double choice)
{
  static const double SMALL_THRESHOLD = 0.25;
  static const double LARGE_THRESHOLD = 0.87;
  static const double SMALL_SCALE     = 0.25;
  static const double LARGE_SCALE     = 3.0;

  return (choice < SMALL_THRESHOLD) ? SMALL_SCALE : ((choice > LARGE_THRESHOLD) ? LARGE_SCALE : 1.0);
}

/**
 * \brief Translate all interior densities together along the approximate mass-sheet degeneracy.
 */
static void
shift_sheet(double* trial, int bins, double direction, bool free_depletion)
{
  static const double SHEET_JUMP     = 0.006;
  static const double SHEET_COUPLING = 330.0;

  const double shift = SHEET_JUMP * direction;

  for (int bin = 0; bin < bins; bin++)
  {
    trial[bin] += shift;
  }

  if (free_depletion)
  {
    trial[bins + DEPLETION] += shift * SHEET_COUPLING;
  }
}

/**
 * \brief Move two adjacent bins at fixed continuous enclosed mass.
 */
static void
redistribute_pair(const cmi_chain_t* chain, double* trial, double direction, double choice)
{
  const double selection = choice * ((double)chain->model->bins - 1.0);
  const int    first     = (int)selection;

  const double* edges  = chain->model->edges;
  const double  inner  = (first != 0) ? edges[first - 1] : 0.0;
  const double  middle = edges[first];
  const double  outer  = edges[first + 1];

  const double ratio = (cmi_square(middle) - cmi_square(inner)) / (cmi_square(outer) - cmi_square(middle));

  trial[first]     += direction * chain->jump[first];
  trial[first + 1] -= direction * chain->jump[first] * ratio;
}

/**
 * \brief Accept improvements immediately. Draw a threshold only for downhill or unsupported moves.
 */
static void
metropolis(cmi_chain_t* chain, const double* trial)
{
  double       candidate[MAX_ROW];
  const double proposed = likelihood(chain->model, trial, chain->flags, candidate);
  bool         accept   = proposed >= chain->log_likelihood;

  if (!accept)
  {
    accept = cmi_log(uniform(&chain->seed)) < (proposed - chain->log_likelihood);
  }

  if (accept)
  {
    chain->log_likelihood = proposed;
    copy_values(chain->row, candidate, chain->model->width);
  }
}

/**
 * \brief Visit free coordinates in storage order before the three correlated proposals.
 * The exterior move always draws a direction, including when depletion is fixed.
 */
static void
sweep(cmi_chain_t* chain)
{
  static const double JOINT_EXTERIOR_JUMP  = 0.006;
  static const double JOINT_DEPLETION_JUMP = 2.5;

  const int  count          = chain->model->parameters;
  const int  bins           = chain->model->bins;
  const bool free_depletion = free_coordinate(chain, bins + DEPLETION);
  double     trial[MAX_PARAMETERS];

  for (int index = 0; index < count; index++)
  {
    if (free_coordinate(chain, index))
    {
      copy_values(trial, chain->row, count);
      const double direction  = (2.0 * uniform(&chain->seed)) - 1.0;
      trial[index]           += direction * chain->jump[index] * local_scale(uniform(&chain->seed));
      metropolis(chain, trial);
    }
  }

  copy_values(trial, chain->row, count);
  shift_sheet(trial, bins, (2.0 * uniform(&chain->seed)) - 1.0, free_depletion);
  metropolis(chain, trial);

  copy_values(trial, chain->row, count);
  const double direction = (2.0 * uniform(&chain->seed)) - 1.0;
  redistribute_pair(chain, trial, direction, uniform(&chain->seed));
  metropolis(chain, trial);

  const double exterior_direction = (2.0 * uniform(&chain->seed)) - 1.0;

  if (free_depletion)
  {
    copy_values(trial, chain->row, count);
    trial[bins + EXTERIOR_DENSITY] += JOINT_EXTERIOR_JUMP * exterior_direction;
    trial[bins + DEPLETION]        += JOINT_DEPLETION_JUMP * exterior_direction;
    metropolis(chain, trial);
  }
}

/**
 * \brief Discard warmup and retain one complete state every thin sweeps.
 */
static int
sample_chain(const cmi_model_t* model, int flags, uint32_t seed, int stream, int thin, double* rows)
{
  cmi_chain_t chain;

  chain.model = model;
  chain.flags = flags;
  chain.seed  = seed;

  int status = CMI_INITIALIZATION_FAILED;

  if (initialize_chain(&chain, stream))
  {
    const int sweeps = thin * (WARMUP_DRAWS + (int)CMI_KEEP);

    for (int step = 0; step < sweeps; step++)
    {
      sweep(&chain);

      const int retained = cmi_retained(step, thin);

      if (retained >= 0)
      {
        copy_values(&rows[retained * model->width], chain.row, model->width);
      }
    }

    status = CMI_OK;
  }

  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_sample(const double* input, int length, int flags, uint32_t seed, int stream, int thin, double* rows, int capacity)
{
  cmi_model_t model;
  int         status       = CMI_INVALID;
  const bool  valid_stream = (stream >= 0) && (stream < STREAM_COUNT) && (seed != 0U);

  if (
    (rows != NULL) && valid_stream && (thin >= 1) && (thin <= MAX_THIN) &&
    cmi_read_model(&model, input, length, prediction_flags(flags)))
  {
    status = CMI_CAPACITY;

    if (capacity >= (model.width * CMI_KEEP))
    {
      status = sample_chain(&model, flags, seed, stream, thin, rows);
    }
  }

  return status;
}
