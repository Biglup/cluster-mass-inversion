/**
 * \file sampling.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Reproducible random state and retained row arithmetic.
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

#ifndef BIGLUP_LABS_LIB_SRC_SAMPLING_H
#define BIGLUP_LABS_LIB_SRC_SAMPLING_H

/* INCLUDES *********************************************************************/

#include "layout.h"
#include <stdint.h>

/* CONSTANTS ********************************************************************/

/**
 * \brief Sampling controls expressed in streams and sweeps per retained draw.
 */
enum
{
  STREAM_COUNT = 4,
  MAX_THIN     = 128,
  WARMUP_DRAWS = 300
};

/* INLINE FUNCTIONS *************************************************************/

/**
 * \brief Advance the xorshift state for simulation only.
 */
static inline uint32_t
cmi_next(uint32_t state)
{
  uint32_t next = state;

  next ^= next << 13U;
  next ^= next >> 17U;
  next ^= next << 5U;

  return next;
}

/**
 * \brief Return minus one for a skipped sweep, otherwise a zero-based retained row index.
 */
static inline int
cmi_retained(int step, int thin)
{
  const int burn  = thin * WARMUP_DRAWS;
  int       index = -1;

  if ((step >= burn) && (((step - burn) % thin) == 0))
  {
    index = (step - burn) / thin;
  }

  return index;
}

#endif // BIGLUP_LABS_LIB_SRC_SAMPLING_H
