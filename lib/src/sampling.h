/**
 * \file sampling.h
 * \brief Reproducible random state and retained row arithmetic.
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

#ifndef BIGLUP_LABS_LIB_SRC_SAMPLING_H
#define BIGLUP_LABS_LIB_SRC_SAMPLING_H

/* INCLUDES *********************************************************************/

#include "layout.h"
#include <stdint.h>

/* FUNCTIONS ********************************************************************/

/**
 * \brief Advance the xorshift state for simulation only.
 */

static inline uint32_t
cmi_next(uint32_t state)
{
  uint32_t v = state;
  v ^= v << 13U;
  v ^= v >> 17U;
  v ^= v << 5U;
  return v;
}

/**
 * \brief Return minus one for a skipped sweep, otherwise a zero-based retained row index.
 */

static inline int
cmi_retained(int step, int thin)
{
  const int burn = thin * 300;
  int index = -1;
  if ((step >= burn) && (((step - burn) % thin) == 0))
  {
    index = (step - burn) / thin;
  }
  return index;
}

#endif // BIGLUP_LABS_LIB_SRC_SAMPLING_H
