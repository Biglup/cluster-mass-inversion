/**
 * \file dimensions.h
 * \brief Compile-time dimensions of the inversion workspace.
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

#ifndef BIGLUP_LABS_LIB_SRC_DIMENSIONS_H
#define BIGLUP_LABS_LIB_SRC_DIMENSIONS_H

/* INCLUDES *********************************************************************/

#include <cmi/simple/limits.h>

/* CONSTANTS ********************************************************************/

enum
{
  /**
   * \brief Convergence bins.
   */
  MAX_K = 64,
  /**
   * \brief Velocity radii.
   */
  MAX_V = 32,
  /**
   * \brief Exterior slopes from zero through two at increments of 0.02.
   */
  NQ = 101,
  /**
   * \brief Upper bound on the measurement count.
   */
  MAX_D = (2 * MAX_K) + MAX_V,
  /**
   * \brief Upper bound on the number of model parameters.
   */
  MAX_P = MAX_K + 7,
  /**
   * \brief Maximum storage for one complete output row.
   */
  MAX_ROW = MAX_P + MAX_K + MAX_D + MAX_V,
  /**
   * \brief Expanded profile capacity.
   */
  MAX_INPUT = CMI_MAX_INPUT,
  /**
   * \brief Retained draws per chain.
   */
  KEEP = CMI_KEEP
};

_Static_assert((int)MAX_ROW == (int)CMI_MAX_ROW, "Check public row size");

#endif // BIGLUP_LABS_LIB_SRC_DIMENSIONS_H
