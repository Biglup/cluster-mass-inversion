/**
 * \file sample.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Draw one deterministic Metropolis chain from a prepared profile.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SAMPLE_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SAMPLE_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>
#include <cmi/simple/flags.h>
#include <cmi/simple/limits.h>
#include <stdint.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Draw one deterministic Metropolis chain from a prepared profile.
 * \param[in] input Read-only expanded profile produced by cmi_prepare.
 * \param[in] length Expanded length in doubles.
 * \param[in] flags Bitwise combination of options from flags.h. CMI_ORDER_OUTER and
 * CMI_ORDER_GLOBAL are mutually exclusive, require CMI_VELOCITIES and apply only to
 * sampling. Both compare the final annulus with the exterior amplitude if its edge
 * is in the selected range. Omitting both preserves the original prior.
 * \param[in] seed Nonzero simulation seed. Use a distinct seed per chain.
 * \param[in] stream Initialization index from zero through three.
 * \param[in] thin Sweeps per retained draw, from one through 128. Warmup takes 300 times thin sweeps.
 * \param[out] rows CMI_KEEP consecutive rows in the same order as a prediction.
 * \param[in] capacity Total writable doubles. CMI_KEEP times CMI_MAX_ROW is sufficient.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_INITIALIZATION_FAILED.
 * \warning Check convergence across independent chains before interpreting estimates.
 */
int cmi_sample(const double* input, int length, int flags, uint32_t seed, int stream, int thin, double* rows, int capacity);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SAMPLE_H
