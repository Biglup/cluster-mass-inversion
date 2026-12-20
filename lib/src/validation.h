/**
 * \file validation.h
 * \brief Validate compact and expanded buffers before indexing their fields.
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

#ifndef BIGLUP_LABS_LIB_SRC_VALIDATION_H
#define BIGLUP_LABS_LIB_SRC_VALIDATION_H

/* INCLUDES *********************************************************************/

#include "layout.h"
#include "numeric.h"
#include <stddef.h>

/* FUNCTIONS ********************************************************************/

/**
 * \brief Range-check an encoded count before converting it to an integer.
 */
static inline bool
cmi_count(double value, int minimum, int maximum)
{
  return (value >= (double)minimum) && (value <= (double)maximum) && (value == (double)(int)value);
}

/**
 * \brief Check the first five values and derive the layout after verifying the supplied span.
 */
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

/**
 * \brief Check strict ordering above lower and below the truncation radius of 20 Mpc/h.
 */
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

/**
 * \brief Check radial edges, calibration intervals and positive errors after length validation.
 */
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

#endif // BIGLUP_LABS_LIB_SRC_VALIDATION_H
