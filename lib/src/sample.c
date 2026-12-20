/**
 * \file sample.c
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

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Return negative half chi-square, or negative infinity for an inadmissible state.
 */
static double
likelihood(const cmi_model_t* m, const double* z, int f, double* out)
{
  double result = -CMI_INFINITY;
  if (cmi_evaluate(m, z, f, out))
  {
    double chi = 0.0;
    const double* pred = &out[m->width - m->d];
    const int used = m->d - (enabled(f, CMI_VELOCITIES) && !enabled(f, CMI_PHYSICAL_ONLY) ? 0 : m->nv);
    for (int j = 0; j < used; j++)
    {
      chi += sq((pred[j] - m->obs[j]) / m->sd[j]);
    }
    result = -.5 * chi;
  }
  return result;
}

/**
 * \brief Advance the simulation state and return an open-unit-interval variate.
 */
static double
uniform(uint32_t* s)
{
  const uint32_t v = cmi_next(*s);
  *s = v;
  return ((double)v + .5) / 4294967296.;
}

/**
 * \brief Copy n doubles between nonoverlapping sampler workspaces.
 */
static void
copy(double* to, const double* from, int n)
{
  for (int i = 0; i < n; i++)
  {
    to[i] = from[i];
  }
}

/**
 * \brief Initialize a stream, propose local and correlated moves and retain thinned states.
 */
static int
sample_chain(const cmi_model_t* m, int f, uint32_t initial, int stream, int thin, double* rows)
{
  uint32_t seed = initial;
  int status = CMI_INITIALIZATION_FAILED;
  int k = m->k;
  double z[MAX_P];
  double jump[MAX_P];
  double state[MAX_ROW];
  for (int j = 0; j < k; j++)
  {
    // Broad scale-dependent initialization independent of the simulated truth.
    z[j] = (.65 + (.18 * (double)stream)) * .065 / (m->r[j] * (1.0 + m->r[j]));
    if (z[j] > ((j <= m->ns) ? 3.0 : .45))
    {
      z[j] = (j <= m->ns) ? 3.0 : .45;
    }
    jump[j] = (j <= m->ns) ? (.4 / ((double)j + 1.0)) : (.015 / (m->r[j] + .06));
  }
  z[k] = .001 * (1.0 + (double)stream);
  z[k + 1] = .6 + (.4 * (double)stream);
  z[k + 2] = enabled(f, CMI_FIXED_DEPLETION) ? 7.0 : (4.0 + (3.0 * (double)stream));
  if (!enabled(f, CMI_VELOCITIES))
  {
    z[k] = 0;
    z[k + 1] = 1;
    z[k + 2] = 7;
  } // nuisance block integrated out
  jump[k] = .01;
  jump[k + 1] = .85;
  jump[k + 2] = 4;
  for (int j = 0; j < 4; j++)
  {
    double a = m->bounds[2 * j];
    double b = m->bounds[(2 * j) + 1];
    z[k + 3 + j] = a + ((b - a) * (enabled(f, CMI_FREE_CALIBRATION) ? .2 + (.2 * (double)stream) : .5));
    jump[k + 3 + j] = .55 * (b - a);
  }
  double ll = likelihood(m, z, f, state);
  if (finite_num(ll))
  {
    double trial[MAX_P];
    double candidate[MAX_ROW];
    const int burn = thin * 300;
    for (int step = 0; step < (burn + (thin * KEEP)); step++)
    {
      for (int j = 0; j < (m->p + 3); j++)
      {
        if (((j >= k) && (j < (k + 3)) && !enabled(f, CMI_VELOCITIES)) || ((j == (k + 2)) && enabled(f, CMI_FIXED_DEPLETION)) || ((j >= (k + 3)) && (j < m->p) && !enabled(f, CMI_FREE_CALIBRATION)))
        {
          continue;
        }
        copy(trial, z, m->p);
        double dx = (2.0 * uniform(&seed)) - 1.0;
        if (j < m->p)
        {
          double u = uniform(&seed);
          trial[j] += dx * jump[j] * ((u < .25) ? .25 : ((u > .87) ? 3.0 : 1.0));
        }
        else if (j == m->p)
        {
          // Translate all interior densities together along the near-sheet degeneracy.
          double d = .006 * dx;
          for (int i = 0; i < k; i++)
          {
            trial[i] += d;
          }
          if (enabled(f, CMI_VELOCITIES) && !enabled(f, CMI_FIXED_DEPLETION))
          {
            trial[k + 2] += d * 330.0;
          }
        }
        else if (j == (m->p + 1))
        {
          // Move an adjacent pair at constant area-weighted enclosed mass.
          const double selection = uniform(&seed) * ((double)k - 1.0);
          const int a = (int)selection;
          double low = (a != 0) ? m->r[a - 1] : 0.0;
          double mid = m->r[a];
          double high = m->r[a + 1];
          double r = (sq(mid) - sq(low)) / (sq(high) - sq(mid));
          trial[a] += dx * jump[a];
          trial[a + 1] -= dx * jump[a] * r;
        }
        else
        {
          if (!enabled(f, CMI_VELOCITIES) || enabled(f, CMI_FIXED_DEPLETION))
          {
            continue;
          }
          trial[k] += .006 * dx;
          trial[k + 2] += 2.5 * dx;
        }
        double proposed = likelihood(m, trial, f, candidate);
        if ((proposed >= ll) || (cmi_log(uniform(&seed)) < (proposed - ll)))
        {
          ll = proposed;
          copy(z, trial, m->p);
          copy(state, candidate, m->width);
        }
      }
      const int kept = cmi_retained(step, thin);
      if (kept >= 0)
      {
        copy(&rows[kept * m->width], state, m->width);
      }
    }
    status = CMI_OK;
  }
  return status;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_sample(const double* x, int n, int f, uint32_t seed, int stream, int thin, double* rows, int cap)
{
  cmi_model_t m;
  int status = CMI_INVALID;
  if ((rows != NULL) && (stream >= 0) && (stream <= 3) && (thin >= 1) && (thin <= 128) && (seed != 0U) && cmi_read_model(&m, x, n, f))
  {
    status = CMI_CAPACITY;
    if (cap >= (m.width * KEEP))
    {
      status = sample_chain(&m, f, seed, stream, thin, rows);
    }
  }
  return status;
}
