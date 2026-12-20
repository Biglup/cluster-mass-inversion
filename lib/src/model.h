/**
 * \file model.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Borrowed view of a prepared profile and its forward model.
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
    int bins;

    /**
     * \brief Aperture measurement count.
     */
    int apertures;

    /**
     * \brief Velocity measurement count.
     */
    int velocities;

    /**
     * \brief Weak-lensing bin count.
     */
    int weak_bins;

    /**
     * \brief Total observable count.
     */
    int observations;

    /**
     * \brief Model parameter count.
     */
    int parameters;

    /**
     * \brief Output row stride in doubles.
     */
    int width;

    /**
     * \brief Critical surface density in units of 10^14 h solar masses per square Mpc.
     */
    double critical_density;

    /**
     * \brief Dimensionless shear efficiency ratio.
     */
    double shear_moment;

    /**
     * \brief Physical bin edges in Mpc/h.
     */
    const double* edges;

    /**
     * \brief Four calibration intervals stored as low and high pairs.
     */
    const double* bounds;

    /**
     * \brief Observed values in channel order.
     */
    const double* observed;

    /**
     * \brief Positive standard errors matching the observations.
     */
    const double* errors;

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

/* DECLARATIONS *****************************************************************/

/**
 * \brief Validate dimensions, options and body before binding the model to the input.
 */
bool cmi_read_model(cmi_model_t* model, const double* input, int length, int flags);

/**
 * \brief Test parameter support and populate a complete prediction row on success.
 */
bool cmi_evaluate(const cmi_model_t* model, const double* parameters, int flags, double* row);

#endif // BIGLUP_LABS_LIB_SRC_MODEL_H
