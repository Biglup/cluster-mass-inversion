// SPDX-License-Identifier: BSD-3-Clause
#ifndef CMI_INTERNAL_H
#define CMI_INTERNAL_H
#include "layout.h"
#include <float.h>
#include <stddef.h>
#ifndef __wasm__
#include <math.h>
#endif

/* A freestanding wasm32 module imports these from the embedding application. */
#ifdef __wasm__
extern double cmi_pow(double x, double y);
extern double cmi_log(double x);
extern double cmi_exp(double x);
extern double cmi_expm1(double x);
extern double cmi_atan2(double y, double x);
extern double cmi_hypot(double x, double y);
extern double cmi_cos(double x);
#define cmi_sqrt     __builtin_sqrt
#define CMI_INFINITY __builtin_inf()
#else
#define cmi_pow      pow
#define cmi_log      log
#define cmi_exp      exp
#define cmi_expm1    expm1
#define cmi_atan2    atan2
#define cmi_hypot    hypot
#define cmi_cos      cos
#define cmi_sqrt     sqrt
#define CMI_INFINITY HUGE_VAL
#endif

static inline bool
finite_num(double value)
{
  return (value >= -DBL_MAX) && (value <= DBL_MAX);
}

static inline bool
cmi_finite_array(const double* x, int n)
{
  bool ok = true;
  for (int i = 0; i < n; i++)
  {
    if (!finite_num(x[i]))
    {
      ok = false;
      break;
    }
  }
  return ok;
}

static inline bool
cmi_count(double value, int minimum, int maximum)
{
  return (value >= (double)minimum) && (value <= (double)maximum) && (value == (double)(int)value);
}

/* Caller has checked pointers, capacity and a minimum of five elements. */
static inline bool
cmi_header(const double* x, int n, cmi_layout_t* layout)
{
  bool ok = cmi_finite_array(x, n) && cmi_count(x[0], 2, MAX_K) && cmi_count(x[1], 0, MAX_K) && cmi_count(x[2], 1, MAX_V) && (x[3] > 0.0) && (x[4] >= 1.0);
  if (ok)
  {
    ok = cmi_layout((int)x[0], (int)x[1], (int)x[2], layout);
  }
  return ok;
}

static inline bool
cmi_radii(const double* x, int n, double lower)
{
  bool ok = true;
  double previous = lower;
  for (int i = 0; i < n; i++)
  {
    if ((x[i] <= previous) || (x[i] >= 20.0))
    {
      ok = false;
      break;
    }
    previous = x[i];
  }
  return ok;
}

/* Only inspect the body once the derived compact or expanded size matches. */
static inline bool
cmi_body(const double* x, const cmi_layout_t* layout)
{
  const int k = (int)x[0];
  bool ok = cmi_radii(&x[5], k, 0.0);
  for (int i = 0; i < 4; i++)
  {
    const double low = x[5 + k + (2 * i)];
    const double high = x[6 + k + (2 * i)];
    if ((low >= high) || ((i < 3) && (low <= 0.0)) || ((i < 2) && (high > 1.0)))
    {
      ok = false;
    }
  }
  for (int i = layout->offset - layout->data; i < layout->offset; i++)
  {
    if (x[i] <= 0.0)
    {
      ok = false;
    }
  }
  return ok;
}
#endif
