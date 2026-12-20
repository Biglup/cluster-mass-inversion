/**
 * \file model.h
 * \brief Borrowed view of a prepared profile and its forward model.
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

#ifndef BIGLUP_LABS_LIB_SRC_MODEL_H
#define BIGLUP_LABS_LIB_SRC_MODEL_H

/* INCLUDES *********************************************************************/

#include <stdbool.h>

/* TYPES ************************************************************************/

/**
 * \brief The expanded input must remain alive and unchanged while this view is in use.
 */
typedef struct
{
    /**
     * \brief Convergence bin count.
     */
    int k;

    /**
     * \brief Aperture measurement count.
     */
    int ns;

    /**
     * \brief Velocity measurement count.
     */
    int nv;

    /**
     * \brief Weak-lensing bin count.
     */
    int nw;

    /**
     * \brief Total observable count.
     */
    int d;

    /**
     * \brief Model parameter count.
     */
    int p;

    /**
     * \brief Output row stride in doubles.
     */
    int width;

    /**
     * \brief Critical surface density in units of 10^14 h solar masses per square Mpc.
     */
    double sigma;

    /**
     * \brief Dimensionless shear efficiency ratio.
     */
    double fg;

    /**
     * \brief Physical bin edges in Mpc/h.
     */
    const double* r;

    /**
     * \brief Four calibration intervals stored as low and high pairs.
     */
    const double* bounds;

    /**
     * \brief Observed values in channel order.
     */
    const double* obs;

    /**
     * \brief Positive standard errors matching the observations.
     */
    const double* sd;

    /**
     * \brief Potential response coefficients by velocity radius.
     */
    const double* potential;

    /**
     * \brief Spherical mass response coefficients by velocity radius.
     */
    const double* mass;
} cmi_model_t;

/* INLINE FUNCTIONS *************************************************************/

/**
 * \brief Check whether the validated option mask contains a requested bit.
 */
static inline bool
enabled(int flags, unsigned int bit)
{
  return ((unsigned int)flags & bit) != 0U;
}

/**
 * \brief Square a scalar without invoking the platform power function.
 */
static inline double
sq(double a)
{
  return a * a;
}

/* DECLARATIONS *****************************************************************/

/**
 * \brief Validate dimensions, option bits and body before binding the model to the input.
 */
bool cmi_read_model(cmi_model_t* m, const double* x, int len, int flags);

/**
 * \brief Test parameter support and populate a row of at least m->width doubles on success.
 */
bool cmi_evaluate(const cmi_model_t* m, const double* z, int flags, double* row);

#endif // BIGLUP_LABS_LIB_SRC_MODEL_H
