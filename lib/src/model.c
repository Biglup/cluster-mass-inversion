/**
 * \file model.c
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

/* INTERNAL FUNCTIONS ***********************************************************/

bool
cmi_read_model(cmi_model_t* m, const double* x, int len, int flags)
{
  cmi_layout_t layout;
  const bool valid = (x != NULL) && (len >= 5) && (len <= MAX_INPUT) && (flags >= 0) && (flags <= 31) && cmi_header(x, len, &layout) && (len == layout.size) && cmi_body(x, &layout);
  if (valid)
  {
    m->k = (int)x[0];
    m->ns = (int)x[1];
    m->nv = (int)x[2];
    m->sigma = x[3];
    m->fg = x[4];
    m->nw = m->k - 1 - m->ns;
    m->d = layout.data;
    m->p = m->k + 7;
    m->width = layout.width;
    m->r = &x[5];
    m->bounds = &m->r[m->k];
    m->obs = &m->bounds[8];
    m->sd = &m->obs[m->d];
    m->potential = &m->sd[m->d];
    m->mass = &m->potential[m->nv * (m->k + NQ)];
  }
  return valid;
}

/* FORWARD MODEL *************************************************************/

/**
 * \brief Combine interior bins and linearly interpolate the exterior slope response.
 */
static double
response(const double* a, const double* z, int k)
{
  double t = z[k + 1] * 50.0;
  int i = (t >= 100.0) ? 99 : (int)t;
  double s = z[k] * (a[k + i] + ((t - (double)i) * (a[k + i + 1] - a[k + i])));
  for (int j = 0; j < k; j++)
  {
    s += a[j] * z[j];
  }
  return s;
}

/**
 * \brief Check prior support and calibration bounds before evaluating the observables.
 */
static bool
valid_parameters(const cmi_model_t* m, const double* z)
{
  const int k = m->k;
  const int ns = m->ns;
  bool ok = true;
  for (int j = 0; j < k; j++)
  {
    if (!((z[j] >= 0.0) && (z[j] <= ((j <= ns) ? 5.0 : 1.0))))
    {
      ok = false;
    }
  }
  if (!((z[k] >= 0.0) && (z[k] <= 1.0) && (z[k + 1] > 0.0) && (z[k + 1] < 2.0) && (z[k + 2] >= 2.0) && (z[k + 2] <= 15.0)))
  {
    ok = false;
  }
  for (int j = 0; j < 4; j++)
  {
    if (!((z[k + 3 + j] >= m->bounds[2 * j]) && (z[k + 3 + j] <= m->bounds[(2 * j) + 1])))
    {
      ok = false;
    }
  }
  return ok;
}

/**
 * \brief Write projected masses, dynamical masses and channel predictions into a single row.
 */
static bool
forward(const cmi_model_t* m, const double* z, int flags, double* row)
{
  bool ok = true;
  const double pi = 3.14159265358979323846;
  const int k = m->k;
  const int ns = m->ns;
  for (int j = 0; j < m->p; j++)
  {
    row[j] = z[j];
  }
  double* ap = &row[m->p];
  double* spherical = &ap[k];
  double* pred = &spherical[m->nv];
  const double wg = z[k + 3];
  const double wm = z[k + 4];
  const double n0 = z[k + 5];
  const double alpha = z[k + 6];
  double accu = sq(m->r[0]) * z[0];
  ap[0] = pi * m->sigma * accu;
  for (int j = 1; j < k; j++)
  {
    double a = m->r[j - 1];
    double b = m->r[j];
    double v = z[j];
    double t = (2. / 3.) * ((a * a) + (a * b) + (b * b)) / (a + b);
    double next = accu + ((enabled(flags, CMI_EXACT_ANNULI) ? (b - a) * (b + a) : 2.0 * (b - a) * t) * v);
    ap[j] = pi * m->sigma * next;
    if (j <= ns)
    {
      pred[j - 1] = ap[j - 1];
    }
    else
    {
      double mean = (enabled(flags, CMI_EXACT_ANNULI) ? (accu + ((t - a) * (t + a) * v)) : (.5 * (accu + next))) / (t * t);
      double delta = mean - v;
      double den = 1.0 - (m->fg * wg * v);
      double inv = sq(1.0 - (wm * v)) - sq(wm * delta);
      if (!((den > 0.0) && (inv > 0.0) && ((wg * delta) < den) && ((wg * delta) > -den)))
      {
        ok = false;
        break;
      }
      pred[j - 1] = wg * delta / den;
      pred[j - 1 + m->nw] = n0 * cmi_pow(inv, 1.0 - alpha);
    }
    accu = next;
  }
  for (int i = 0; i < m->nv; i++)
  {
    if (!enabled(flags, CMI_VELOCITIES))
    {
      spherical[i] = 0;
      pred[m->d - m->nv + i] = 0;
      continue;
    }
    int offset = i * (k + NQ);
    double depth = response(&m->potential[offset], z, k);
    spherical[i] = response(&m->mass[offset], z, k);
    if (!((depth > 0.0) && (spherical[i] > 0.0)))
    {
      ok = false;
      break;
    }
    pred[m->d - m->nv + i] = cmi_sqrt(depth / z[k + 2]);
  }
  return ok;
}

bool
cmi_evaluate(const cmi_model_t* m, const double* z, int flags, double* row)
{
  bool ok = valid_parameters(m, z);
  if (ok)
  {
    ok = forward(m, z, flags, row);
  }
  return ok && cmi_finite_array(&row[m->p], m->width - m->p);
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_predict(const double* x, int n, const double* z, int p, int flags, double* out, int cap)
{
  cmi_model_t m;
  int status = CMI_INVALID;
  if ((z != NULL) && (out != NULL) && cmi_read_model(&m, x, n, flags) && (p == m.p))
  {
    status = CMI_CAPACITY;
    if (cap >= m.width)
    {
      status = cmi_evaluate(&m, z, flags, out) ? CMI_OK : CMI_INVALID;
    }
  }
  return status;
}
