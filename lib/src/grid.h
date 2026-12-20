/**
 * \file grid.h
 * \brief Gauss–Legendre workspace and radial response grid.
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

#ifndef BIGLUP_LABS_LIB_SRC_GRID_H
#define BIGLUP_LABS_LIB_SRC_GRID_H

/* INCLUDES *********************************************************************/

#include "dimensions.h"

/* CONSTANTS ********************************************************************/

/**
 * \brief Quadrature order and maximum response stride.
 */
enum
{
  /**
   * \brief Nodes per integration segment.
   */
  ORDER = 40,
  /**
   * \brief Maximum number of response coefficients per radius.
   */
  STRIDE = MAX_K + NQ
};

/* TYPES ************************************************************************/

/**
 * \brief Quadrature state valid only for the duration of preparation.
 */
typedef struct
{
    /**
     * \brief Quadrature nodes mapped to the unit interval.
     */
    double s[ORDER];

    /**
     * \brief Weights on the original interval from minus one to one.
     */
    double w[ORDER];

    /**
     * \brief Borrowed outer radii in increasing physical Mpc/h.
     */
    const double* edge;

    /**
     * \brief Number of convergence bins.
     */
    int k;

    /**
     * \brief Critical density in units of 10^14 h solar masses per square Mpc.
     */
    double sigma;
} cmi_grid_t;

#endif // BIGLUP_LABS_LIB_SRC_GRID_H
