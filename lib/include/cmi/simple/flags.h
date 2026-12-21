/**
 * \file flags.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Independent option bits for prediction and sampling.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H

/* CONSTANTS ********************************************************************/

/**
 * \brief Independent option bits for prediction and sampling.
 */
enum
{
  /**
   * \brief Compute dynamical predictions and require positive mass and potential depth.
   */
  CMI_VELOCITIES = 1,

  /**
   * \brief Sample all four calibration coordinates instead of using interval midpoints.
   */
  CMI_FREE_CALIBRATION = 2,

  /**
   * \brief Use exact annular areas in the lensing estimator.
   */
  CMI_EXACT_ANNULI = 4,

  /**
   * \brief Hold the sampled depletion factor at seven when using velocities.
   */
  CMI_FIXED_DEPLETION = 8,

  /**
   * \brief Keep dynamical positivity checks while omitting velocity residuals from the likelihood.
   */
  CMI_PHYSICAL_ONLY = 16,

  /**
   * \brief Experimental sampling prior forbidding outward convergence rises at edges above 2 Mpc/h.
   */
  CMI_ORDER_OUTER = 32,

  /**
   * \brief Experimental sampling prior forbidding outward convergence rises at every edge.
   */
  CMI_ORDER_GLOBAL = 64
};

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H
