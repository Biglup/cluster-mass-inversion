/**
 * \file prepare.h
 * \brief Expand a compact radial profile into two response matrices in place.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>
#include <cmi/simple/limits.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/* BEGIN ABI */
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
/* END ABI */

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_PREPARE_H
