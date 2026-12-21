/**
 * \file dimensions.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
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

/**
 * \brief Compact profile header, followed by bin edges and calibration bounds.
 */
enum
{
  BIN_COUNT = 0,
  APERTURE_COUNT,
  VELOCITY_COUNT,
  CRITICAL_DENSITY,
  SHEAR_MOMENT,
  HEADER_SIZE
};

/**
 * \brief Calibration intervals and coordinates share the same order.
 */
enum
{
  SHEAR_EFFICIENCY = 0,
  COUNT_EFFICIENCY,
  UNLENSED_COUNT,
  COUNT_SLOPE,
  CALIBRATION_COUNT
};

/**
 * \brief Parameter offsets relative to the end of the convergence block.
 */
enum
{
  EXTERIOR_DENSITY = 0,
  EXTERIOR_SLOPE,
  DEPLETION,
  CALIBRATION_START,
  EXTRA_PARAMETERS = CALIBRATION_START + (int)CALIBRATION_COUNT
};

/**
 * \brief Workspace dimensions for at least a central disk and one weak annulus.
 */
enum
{
  MIN_BINS            = 2,
  MAX_BINS            = 64,
  MAX_VELOCITIES      = 32,
  BOUNDS_PER_INTERVAL = 2,
  WEAK_CHANNELS       = 2,
  RESPONSE_MATRICES   = 2,
  SLOPE_INTERVALS     = 100,
  SLOPE_NODES         = SLOPE_INTERVALS + 1,
  MAX_OBSERVATIONS    = (WEAK_CHANNELS * MAX_BINS) + MAX_VELOCITIES,
  MAX_PARAMETERS      = MAX_BINS + (int)EXTRA_PARAMETERS,
  MAX_ROW             = MAX_PARAMETERS + MAX_BINS + MAX_OBSERVATIONS + MAX_VELOCITIES
};

_Static_assert((int)MAX_PARAMETERS == (int)CMI_MAX_PARAMETERS, "Check public parameter capacity");
_Static_assert((int)MAX_ROW == (int)CMI_MAX_ROW, "Check public row size");

/**
 * \brief Exterior responses include both endpoints of the open slope prior.
 */
#define CMI_SLOPE_LIMIT 2.0
#define CMI_SLOPE_STEP  (CMI_SLOPE_LIMIT / (double)SLOPE_INTERVALS)

/**
 * \brief Outer integration radius in physical Mpc/h.
 */
#define CMI_CUTOFF_RADIUS 20.0

/**
 * \brief Lower endpoint of the velocity grid in physical Mpc/h.
 */
#define CMI_MIN_VELOCITY_RADIUS 2.0

/**
 * \brief Gravity in units of Mpc/h, 10^14 solar masses/h and km/s.
 */
#define CMI_GRAVITY 4.30091727003628e5

#endif // BIGLUP_LABS_LIB_SRC_DIMENSIONS_H
