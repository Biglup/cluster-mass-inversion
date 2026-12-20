/**
 * \file layout.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Checked profile and output dimensions.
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

#ifndef BIGLUP_LABS_LIB_SRC_LAYOUT_H
#define BIGLUP_LABS_LIB_SRC_LAYOUT_H

/* INCLUDES *********************************************************************/

#include "dimensions.h"
#include <stdbool.h>

/* TYPES ************************************************************************/

/**
 * \brief Element counts for one validated dimension triple.
 */
typedef struct
{
    /**
     * \brief Total aperture, shear, count and velocity measurements.
     */
    int data;

    /**
     * \brief First velocity radius before expansion and first matrix element afterwards.
     */
    int offset;

    /**
     * \brief Expanded length including both response matrices.
     */
    int size;

    /**
     * \brief Doubles per output row, including predictions.
     */
    int width;
} cmi_layout_t;

/* INLINE FUNCTIONS *************************************************************/

/**
 * \brief Count the weak annuli after removing the disk and strong annuli.
 */
static inline int
cmi_weak_bins(int bins, int apertures)
{
  return bins - 1 - apertures;
}

/**
 * \brief Validate counts before multiplying dimensions. Leave layout unchanged on failure.
 */
static inline bool
cmi_layout(int bins, int apertures, int velocities, cmi_layout_t* layout)
{
  const bool valid_bins       = (bins >= MIN_BINS) && (bins <= MAX_BINS);
  const bool valid_velocities = (velocities >= 1) && (velocities <= MAX_VELOCITIES);
  const bool valid            = valid_bins && valid_velocities && (apertures >= 0) && (apertures <= (bins - MIN_BINS));

  if (valid)
  {
    const int intervals  = BOUNDS_PER_INTERVAL * (int)CALIBRATION_COUNT;
    const int parameters = bins + EXTRA_PARAMETERS;

    layout->data   = apertures + (WEAK_CHANNELS * cmi_weak_bins(bins, apertures)) + velocities;
    layout->offset = HEADER_SIZE + bins + intervals + layout->data + layout->data;
    layout->size   = layout->offset + (RESPONSE_MATRICES * velocities * (bins + SLOPE_NODES));
    layout->width  = parameters + bins + velocities + layout->data;
  }

  return valid;
}

#endif // BIGLUP_LABS_LIB_SRC_LAYOUT_H
