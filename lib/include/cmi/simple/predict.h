/**
 * \file predict.h
 * \brief Compute one forward prediction for a prepared profile.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREDICT_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREDICT_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>
#include <cmi/simple/flags.h>
#include <cmi/simple/limits.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/* BEGIN ABI */
/**
 * \brief Compute one forward prediction for a prepared profile.
 * \param[in] input Expanded profile produced by cmi_prepare.
 * \param[in] length Number of doubles reported by preparation.
 * \param[in] parameters K densities, exterior normalization and slope, depletion and four calibrations.
 * \param[in] count Number of parameters, exactly K + 7.
 * \param[in] flags Bitwise combination of options from flags.h.
 * \param[out] row Parameters, projected masses, spherical masses and predicted observables.
 * \param[in] capacity Available doubles in row. CMI_MAX_ROW is sufficient.
 * \return CMI_OK, CMI_INVALID or CMI_CAPACITY. Only read row on success.
 */
int cmi_predict(const double* input, int length, const double* parameters, int count, int flags, double* row, int capacity);
/* END ABI */

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREDICT_H
