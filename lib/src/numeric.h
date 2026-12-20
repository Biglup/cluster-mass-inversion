/**
 * \file numeric.h
 * \brief Native and freestanding WebAssembly math operations.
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

#ifndef BIGLUP_LABS_LIB_SRC_NUMERIC_H
#define BIGLUP_LABS_LIB_SRC_NUMERIC_H

/* INCLUDES *********************************************************************/

#include <float.h>
#include <stdbool.h>

#ifndef __wasm__
#include <math.h>
#endif

/* MATH ADAPTERS ****************************************************************/

/* A freestanding wasm32 module imports these from the embedding application. */
#ifdef __wasm__
extern double cmi_pow(double x, double y);
extern double cmi_log(double x);
extern double cmi_exp(double x);
extern double cmi_expm1(double x);
extern double cmi_atan2(double y, double x);
extern double cmi_hypot(double x, double y);
extern double cmi_cos(double x);
#define cmi_sqrt     __builtin_sqrt
#define CMI_INFINITY __builtin_inf()
#else
#define cmi_pow      pow
#define cmi_log      log
#define cmi_exp      exp
#define cmi_expm1    expm1
#define cmi_atan2    atan2
#define cmi_hypot    hypot
#define cmi_cos      cos
#define cmi_sqrt     sqrt
#define CMI_INFINITY HUGE_VAL
#endif

/* FUNCTIONS ********************************************************************/

/**
 * \brief Reject infinities and NaNs without requiring a WebAssembly math runtime.
 */
static inline bool
finite_num(double value)
{
  return (value >= -DBL_MAX) && (value <= DBL_MAX);
}

/**
 * \brief Check all n elements of an accessible buffer for finite values.
 */
static inline bool
cmi_finite_array(const double* x, int n)
{
  bool ok = true;
  for (int i = 0; i < n; i++)
  {
    if (!finite_num(x[i]))
    {
      ok = false;
      break;
    }
  }
  return ok;
}

#endif // BIGLUP_LABS_LIB_SRC_NUMERIC_H
