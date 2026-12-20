/**
 * \file prepare.c
 * \brief Finite Abel deprojection and potential following Umetsu et al. (2025), equations 24 and 25.
 *
 * \cond LICENSE
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026, Biglup Labs
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from
 *    this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * SERVICES, LOSS OF USE, DATA, OR PROFITS, OR BUSINESS INTERRUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
 * OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 * OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 * \endcond
 */

/* INCLUDES *********************************************************************/

#include "grid.h"
#include "validation.h"
#include <cmi/simple/prepare.h>

/* CONSTANTS ********************************************************************/

static const double pi = 3.14159265358979323846;

static const double limit = 20.0;

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Generate Gauss–Legendre roots and weights once for the current response grid.
 */
static void
quadrature(cmi_grid_t* g)
{
  // Legendre roots on [-1,1]. Store abscissas mapped to [0,1], unscaled weights.
  for (int j = 1; j <= ORDER; j++)
  {
    double x = cmi_cos(pi * ((double)j - .25) / ((double)ORDER + .5));
    double derivative = 0.0;
    for (int i = 0; i < 15; i++)
    {
      double a = 0.0;
      double b = 1.0;
      for (int m = 1; m <= ORDER; m++)
      {
        double next = (((2.0 * (double)m - 1.0) * x * b) - (((double)m - 1.0) * a)) / (double)m;
        a = b;
        b = next;
      }
      derivative = (double)ORDER * ((x * b) - a) / ((x * x) - 1.0);
      const double delta = b / derivative;
      if ((delta < 1e-16) && (delta > -1e-16))
      {
        break;
      }
      x -= delta;
    }
    g->s[ORDER - j] = (1.0 + x) / 2.0;
    g->w[ORDER - j] = 2.0 / ((1.0 - (x * x)) * derivative * derivative);
  }
}

/**
 * \brief Evaluate the finite Abel primitive, with zero contribution inside the evaluation radius.
 */
static double
primitive(double x, double r)
{
  double result = 0.0;
  if (x > r)
  {
    const double u = cmi_sqrt((x * x) - (r * r));
    result = .5 * ((r * u) - (u * u * cmi_atan2(r, u)) + (r * r * cmi_atan2(u, r)));
  }
  return result;
}

/**
 * \brief Fill one spherical mass response row for the physical radius r in Mpc/h.
 */
static void
mass(const cmi_grid_t* g, double r, double* out)
{
  const double top = g->edge[g->k - 1];
  double previous = 0.0;
  double area = 0.0;
  for (int j = 0; j < g->k; j++)
  {
    const double edge = g->edge[j];
    const double next = primitive(edge, r);
    const double end = (edge < r) ? edge : r;
    out[j] = ((pi * ((end * end) - area)) - (4.0 * (next - previous))) * g->sigma;
    previous = next;
    area = end * end;
  }
  // u=cmi_sqrt(R^2-r^2) removes the singularity at R=r.
  const double lo = (top > r) ? cmi_sqrt((top * top) - (r * r)) : 0.0;
  const double du = cmi_sqrt((limit * limit) - (r * r)) - lo;
  const double t = (r > top) ? cmi_log(r / top) : 0.0;
  for (int j = 0; j < NQ; j++)
  {
    out[g->k + j] = 0.0;
  }
  for (int i = 0; i < ORDER; i++)
  {
    const double u = lo + (g->s[i] * du);
    const double weight = (r - (u * cmi_atan2(r, u))) * g->w[i] * du / 2.0;
    const double scale = cmi_log(cmi_hypot(u, r) / top);
    for (int j = 0; j < NQ; j++)
    {
      out[g->k + j] -= 4.0 * weight * cmi_exp(-.02 * (double)j * scale);
    }
  }
  for (int j = 0; j < NQ; j++)
  {
    const double h = 2.0 - (.02 * (double)j);
    const double tail = (j == (NQ - 1)) ? t : cmi_expm1(h * t) / h;
    out[g->k + j] = (out[g->k + j] + (2.0 * pi * top * top * tail)) * g->sigma;
  }
}

/**
 * \brief Integrate potential inward from 20 Mpc/h, splitting segments at each bin edge.
 */
static void
integrate(const cmi_grid_t* g, const double* v, int nv, double* dest)
{
  // Work inward from the truncation radius, splitting at every ring boundary.
  const double gravity = 4.30091727003628e5;
  double cumulative[STRIDE] = { 0 };
  const int width = g->k + NQ;
  int edge = g->k - 1;
  double b = limit;
  for (int j = nv - 1; j >= 0; j--)
  {
    // Each segment consumes one edge or reaches the requested radius.
    for (int segment = 0; segment <= g->k; segment++)
    {
      if (b <= v[j])
      {
        break;
      }
      while ((edge >= 0) && (g->edge[edge] >= b))
      {
        edge--;
      }
      const double a = ((edge >= 0) && (g->edge[edge] > v[j])) ? g->edge[edge] : v[j];
      double add[STRIDE] = { 0 };
      for (int i = 0; i < ORDER; i++)
      {
        const double s = g->s[i];
        const double r = b - ((b - a) * s * s);
        const double weight = g->w[i] * (b - a) * s / (r * r);
        double values[STRIDE];
        mass(g, r, values);
        for (int k = 0; k < width; k++)
        {
          add[k] += weight * values[k];
        }
      }
      for (int k = 0; k < width; k++)
      {
        cumulative[k] += 2.0 * gravity * add[k];
      }
      b = a;
    }
    for (int k = 0; k < width; k++)
    {
      dest[(j * width) + k] = cumulative[k];
    }
    mass(g, v[j], &dest[(nv + j) * width]);
  }
}

/**
 * \brief Preserve velocity radii before overwriting their storage with response matrices.
 */
static int
expand(double* x, const cmi_layout_t* layout)
{
  const int nv = (int)x[2];
  const int offset = layout->offset;
  double v[MAX_V];
  for (int i = 0; i < nv; i++)
  {
    v[i] = x[offset + i];
  }
  cmi_grid_t grid = { .edge = &x[5], .k = (int)x[0], .sigma = x[3] };
  quadrature(&grid);
  integrate(&grid, v, nv, &x[offset]);
  return cmi_finite_array(&x[offset], layout->size - offset) ? CMI_OK : CMI_NUMERIC;
}

/* PUBLIC FUNCTIONS *************************************************************/

int
cmi_prepare(double* x, int count, int capacity, int* length)
{
  int status = CMI_INVALID;
  if ((x != NULL) && (length != NULL) && (count >= 5) && (count <= MAX_INPUT))
  {
    cmi_layout_t layout;
    *length = 0;
    if (capacity < count)
    {
      status = CMI_CAPACITY;
    }
    else if (cmi_header(x, count, &layout) && (count == (layout.offset + (int)x[2])))
    {
      if ((layout.size > MAX_INPUT) || (capacity < layout.size))
      {
        status = CMI_CAPACITY;
      }
      else if (cmi_body(x, &layout) && cmi_radii(&x[layout.offset], (int)x[2], 2.0))
      {
        status = expand(x, &layout);
        if (status == CMI_OK)
        {
          *length = layout.size;
        }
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
  }
  return status;
}
