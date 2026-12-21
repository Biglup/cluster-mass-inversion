/**
 * \file limits.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Capacities measured in doubles and retained draws.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_LIMITS_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_LIMITS_H

/* CONSTANTS ********************************************************************/

/**
 * \brief Capacities measured in doubles and retained draws.
 */
enum
{
  /**
   * \brief Largest expanded profile including both response matrices.
   */
  CMI_MAX_INPUT = 8192,

  /**
   * \brief Maximum number of convergence, dynamical and calibration parameters.
   */
  CMI_MAX_PARAMETERS = 71,

  /**
   * \brief Upper bound for the number of doubles in one prediction or draw.
   */
  CMI_MAX_ROW = 327,

  /**
   * \brief Number of rows returned by one successful sampling call.
   */
  CMI_KEEP = 1000,

  /**
   * \brief Maximum number of independent spherical mass evaluation radii.
   */
  CMI_MAX_RADII = 1024
};

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_LIMITS_H
