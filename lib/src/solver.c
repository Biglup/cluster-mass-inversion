// SPDX-License-Identifier: BSD-3-Clause
// Umetsu et al. 2025 sections IV and A. No host-supplied likelihoods.
#include "internal.h"
#include "sampling.h"

typedef struct
{
    int k;
    int ns;
    int nv;
    int nw;
    int d;
    int p;
    int width;
    double sigma;
    double fg;
    const double* r;
    const double* bounds;
    const double* obs;
    const double* sd;
    const double* potential;
    const double* mass;
} model;

static bool
enabled(int flags, unsigned int bit)
{
  return ((unsigned int)flags & bit) != 0U;
}

static double
sq(double a)
{
  return a * a;
}

static bool
read_model(model* m, const double* x, int len, int flags)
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

static bool
valid_parameters(const model* m, const double* z)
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

static bool
forward(const model* m, const double* z, int flags, double* row)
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
    double next = accu + ((enabled(flags, 4U) ? (b - a) * (b + a) : 2.0 * (b - a) * t) * v);
    ap[j] = pi * m->sigma * next;
    if (j <= ns)
    {
      pred[j - 1] = ap[j - 1];
    }
    else
    {
      double mean = (enabled(flags, 4U) ? (accu + ((t - a) * (t + a) * v)) : (.5 * (accu + next))) / (t * t);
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
    if (!enabled(flags, 1U))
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

static bool
evaluate(const model* m, const double* z, int flags, double* row)
{
  bool ok = valid_parameters(m, z);
  if (ok)
  {
    ok = forward(m, z, flags, row);
  }
  return ok && cmi_finite_array(&row[m->p], m->width - m->p);
}

int
cmi_predict(const double* x, int n, const double* z, int p, int flags, double* out, int cap)
{
  model m;
  int status = CMI_INVALID;
  if ((z != NULL) && (out != NULL) && read_model(&m, x, n, flags) && (p == m.p))
  {
    status = CMI_CAPACITY;
    if (cap >= m.width)
    {
      status = evaluate(&m, z, flags, out) ? CMI_OK : CMI_INVALID;
    }
  }
  return status;
}

/* METROPOLIS SAMPLER *******************************************************/

static double
likelihood(const model* m, const double* z, int f, double* out)
{
  double result = -CMI_INFINITY;
  if (evaluate(m, z, f, out))
  {
    double chi = 0.0;
    const double* pred = &out[m->width - m->d];
    const int used = m->d - (enabled(f, 1U) && !enabled(f, 16U) ? 0 : m->nv);
    for (int j = 0; j < used; j++)
    {
      chi += sq((pred[j] - m->obs[j]) / m->sd[j]);
    }
    result = -.5 * chi;
  }
  return result;
}

static double
uniform(uint32_t* s)
{
  const uint32_t v = cmi_next(*s);
  *s = v;
  return ((double)v + .5) / 4294967296.;
}

static void
copy(double* to, const double* from, int n)
{
  for (int i = 0; i < n; i++)
  {
    to[i] = from[i];
  }
}

static int
sample_chain(const model* m, int f, uint32_t initial, int stream, int thin, double* rows)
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
  z[k + 2] = enabled(f, 8U) ? 7.0 : (4.0 + (3.0 * (double)stream));
  if (!enabled(f, 1U))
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
    z[k + 3 + j] = a + ((b - a) * (enabled(f, 2U) ? .2 + (.2 * (double)stream) : .5));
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
        if (((j >= k) && (j < (k + 3)) && !enabled(f, 1U)) || ((j == (k + 2)) && enabled(f, 8U)) || ((j >= (k + 3)) && (j < m->p) && !enabled(f, 2U)))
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
          if (enabled(f, 1U) && !enabled(f, 8U))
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
          if (!enabled(f, 1U) || enabled(f, 8U))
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

int
cmi_sample(const double* x, int n, int f, uint32_t seed, int stream, int thin, double* rows, int cap)
{
  model m;
  int status = CMI_INVALID;
  if ((rows != NULL) && (stream >= 0) && (stream <= 3) && (thin >= 1) && (thin <= 128) && (seed != 0U) && read_model(&m, x, n, f))
  {
    status = CMI_CAPACITY;
    if (cap >= (m.width * KEEP))
    {
      status = sample_chain(&m, f, seed, stream, thin, rows);
    }
  }
  return status;
}
