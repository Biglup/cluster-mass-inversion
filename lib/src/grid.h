/**
 * \file grid.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Gauss-Legendre workspace and radial response grid.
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
  QUADRATURE_ORDER = 40,
  /**
   * \brief Maximum number of response coefficients per radius.
   */
  MAX_RESPONSE_WIDTH = MAX_BINS + SLOPE_NODES
};

/* TYPES ************************************************************************/

/**
 * \brief Quadrature state valid only for the duration of one response evaluation.
 */
typedef struct
{
    /**
     * \brief Quadrature nodes mapped to the unit interval.
     */
    double nodes[QUADRATURE_ORDER];

    /**
     * \brief Weights on the original interval from minus one to one.
     */
    double weights[QUADRATURE_ORDER];

    /**
     * \brief Borrowed outer radii in increasing physical Mpc/h.
     */
    const double* edges;

    /**
     * \brief Number of convergence bins.
     */
    int bins;

    /**
     * \brief Critical density in units of 10^14 h solar masses per square Mpc.
     */
    double critical_density;

    /**
     * \brief One column for a direct response or all nodes for interpolation.
     */
    int slopes;

    /**
     * \brief Requested exterior slope for a direct evaluation.
     */
    double slope;
} cmi_grid_t;

#endif // BIGLUP_LABS_LIB_SRC_GRID_H
