/**
 * \file distances.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Distances and critical volume density in a flat matter and Lambda universe.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_DISTANCES_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_DISTANCES_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>

/* TYPES ************************************************************************/

/**
 * \brief Observer distances and critical volume density at one redshift.
 */
typedef struct
{
    /**
     * \brief Radial comoving distance in Mpc/h.
     */
    double comoving;

    /**
     * \brief Angular diameter distance in Mpc/h.
     */
    double angular_diameter;

    /**
     * \brief Critical density in units of 10^14 h^2 solar masses per cubic Mpc.
     */
    double rho_critical;
} cmi_distances_t;

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Evaluate distances and critical density without radiation or curvature.
 * \param[in] z Redshift from 0 through 20000.
 * \param[in] omega_m Present matter density fraction from 0 through 1.
 * \param[out] result Distances and density on success.
 * \return CMI_OK, CMI_INVALID or CMI_NUMERIC on integration or range failure.
 */
int cmi_distances(double z, double omega_m, cmi_distances_t* result);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_DISTANCES_H
