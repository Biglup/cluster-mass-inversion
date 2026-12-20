/**
 * \file prepare.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Expand a compact radial profile into two response matrices in place.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>
#include <cmi/simple/limits.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Expand a compact radial profile into two response matrices in place.
 * \param[in,out] buffer Compact profile followed by writable workspace. Radii are physical Mpc/h.
 * \param[in] count Number of initialized doubles, including the velocity radii.
 * \param[in] capacity Total writable doubles, usually CMI_MAX_INPUT.
 * \param[out] length Expanded count on success. Store separately from buffer.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_NUMERIC.
 * \warning Discard the entire buffer after failure. Expansion overwrites the velocity radii.
 */
int cmi_prepare(double* buffer, int count, int capacity, int* length);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H
