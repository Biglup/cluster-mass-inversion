/**
 * \file layout.h
 * \brief Checked profile and output dimensions.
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
