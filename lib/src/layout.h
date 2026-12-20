/**
 * \file layout.h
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

/* FUNCTIONS ********************************************************************/

/**
 * \brief Validate counts before multiplying dimensions. Leave out unchanged on failure.
 */
static inline bool
cmi_layout(int k, int ns, int nv, cmi_layout_t* out)
{
  bool valid = (k >= 2) && (k <= MAX_K) && (ns >= 0) && (ns <= (k - 2)) && (nv >= 1) && (nv <= MAX_V);
  if (valid)
  {
    out->data = ns + (2 * (k - ns - 1)) + nv;
    out->offset = 13 + k + (2 * out->data);
    out->size = out->offset + (2 * nv * (k + NQ));
    out->width = (2 * k) + 7 + nv + out->data;
  }
  return valid;
}

#endif // BIGLUP_LABS_LIB_SRC_LAYOUT_H
