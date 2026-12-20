/**
 * \file flags.h
 * \brief Independent option bits for prediction and sampling.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H

/* CONSTANTS ********************************************************************/

/* BEGIN ABI */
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
  CMI_PHYSICAL_ONLY = 16
};

/* END ABI */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_FLAGS_H
