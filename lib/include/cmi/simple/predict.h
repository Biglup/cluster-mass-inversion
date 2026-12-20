/**
 * \file predict.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Compute one forward prediction for a prepared profile.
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

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREDICT_H
