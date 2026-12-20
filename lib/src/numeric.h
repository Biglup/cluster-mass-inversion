/**
 * \file numeric.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Native and freestanding WebAssembly math operations.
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

#ifndef BIGLUP_LABS_LIB_SRC_NUMERIC_H
#define BIGLUP_LABS_LIB_SRC_NUMERIC_H

/* INCLUDES *********************************************************************/

#include <float.h>
#include <stdbool.h>

#ifndef __wasm__
#include <math.h>
#endif

/* MATH ADAPTERS ****************************************************************/

/**
 * \brief A freestanding wasm32 module imports these operations from its host.
 */
#ifdef __wasm__
extern double cmi_pow(double x, double y);
extern double cmi_log(double x);
extern double cmi_log1p(double x);
extern double cmi_atan(double x);
extern double cmi_atanh(double x);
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
#define cmi_log1p    log1p
#define cmi_atan     atan
#define cmi_atanh    atanh
#define cmi_exp      exp
#define cmi_expm1    expm1
#define cmi_atan2    atan2
#define cmi_hypot    hypot
#define cmi_cos      cos
#define cmi_sqrt     sqrt
#define CMI_INFINITY HUGE_VAL
#endif

/* CONSTANTS ********************************************************************/

/**
 * \brief Circle constant for projected masses and integration angles.
 */
#define CMI_PI 3.14159265358979323846

/* INLINE FUNCTIONS *************************************************************/

/**
 * \brief Square a scalar without invoking the platform power function.
 */
static inline double
cmi_square(double value)
{
  return value * value;
}

/**
 * \brief Reject infinities and NaNs without requiring a WebAssembly math runtime.
 */
static inline bool
finite_num(double value)
{
  return (value >= -DBL_MAX) && (value <= DBL_MAX);
}

/**
 * \brief Check all elements of an accessible buffer for finite values.
 */
static inline bool
cmi_finite_array(const double* values, int count)
{
  bool finite = true;

  for (int i = 0; i < count; i++)
  {
    if (!finite_num(values[i]))
    {
      finite = false;
      break;
    }
  }

  return finite;
}

#endif // BIGLUP_LABS_LIB_SRC_NUMERIC_H
