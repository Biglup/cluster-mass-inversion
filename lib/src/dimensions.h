/**
 * \file dimensions.h
 * \brief Compile-time dimensions of the inversion workspace.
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
