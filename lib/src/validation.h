/**
 * \file validation.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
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

/* INLINE FUNCTIONS *************************************************************/

/**
 * \brief Range-check an encoded count before converting it to an integer.
 */
static inline bool
cmi_count(double value, int minimum, int maximum)
{
  return (value >= (double)minimum) && (value <= (double)maximum) && (value == (double)(int)value);
}

/**
 * \brief Verify the input span and numeric domain before interpreting the header.
 */
static inline bool
cmi_header(const double* input, int length, cmi_layout_t* layout)
{
  bool valid = (input != NULL) && (length >= HEADER_SIZE) && (length <= CMI_MAX_INPUT) && cmi_finite_array(input, length);

  if (valid)
  {
    valid = cmi_count(input[BIN_COUNT], MIN_BINS, MAX_BINS) && cmi_count(input[APERTURE_COUNT], 0, MAX_BINS) &&
      cmi_count(input[VELOCITY_COUNT], 1, MAX_VELOCITIES) && (input[CRITICAL_DENSITY] > 0.0) && (input[SHEAR_MOMENT] >= 1.0);
  }

  if (valid)
  {
    valid = cmi_layout((int)input[BIN_COUNT], (int)input[APERTURE_COUNT], (int)input[VELOCITY_COUNT], layout);
  }

  return valid;
}

/**
 * \brief Require strictly increasing radii between the lower bound and cutoff.
 */
static inline bool
cmi_radii(const double* radii, int count, double lower)
{
  bool   valid    = true;
  double previous = lower;

  for (int i = 0; i < count; i++)
  {
    if (!((radii[i] > previous) && (radii[i] < CMI_CUTOFF_RADIUS)))
    {
      valid = false;
      break;
    }

    previous = radii[i];
  }

  return valid;
}

/**
 * \brief Efficiencies lie in (0,1], unlensed counts are positive and slopes may have either sign.
 */
static inline bool
cmi_calibration_bounds(const double* bounds)
{
  bool valid = true;

  for (int index = 0; index < CALIBRATION_COUNT; index++)
  {
    const double low        = bounds[BOUNDS_PER_INTERVAL * index];
    const double high       = bounds[(BOUNDS_PER_INTERVAL * index) + 1];
    const bool   efficiency = (index == SHEAR_EFFICIENCY) || (index == COUNT_EFFICIENCY);

    if ((low >= high) || ((index != COUNT_SLOPE) && (low <= 0.0)) || (efficiency && (high > 1.0)))
    {
      valid = false;
      break;
    }
  }

  return valid;
}

/**
 * \brief Check radial edges, calibration intervals and positive errors after length validation.
 */
static inline bool
cmi_body(const double* input, const cmi_layout_t* layout)
{
  const int     bins  = (int)input[BIN_COUNT];
  const double* edges = &input[HEADER_SIZE];
  bool          valid = cmi_radii(edges, bins, 0.0) && cmi_calibration_bounds(&edges[bins]);

  for (int index = layout->offset - layout->data; index < layout->offset; index++)
  {
    if (input[index] <= 0.0)
    {
      valid = false;
      break;
    }
  }

  return valid;
}

#endif // BIGLUP_LABS_LIB_SRC_VALIDATION_H
