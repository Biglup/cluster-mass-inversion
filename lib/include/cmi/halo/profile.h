/**
 * \file profile.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Spherical and projected Navarro-Frenk-White profiles.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_PROFILE_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_PROFILE_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>

/* CONSTANTS ********************************************************************/

/**
 * \brief Limits on joint convergence measurements.
 */
enum
{
  /**
   * \brief Maximum number of bins for covariance composition and fitting.
   */
  CMI_NFW_MAX_BINS = 64
};

/* TYPES ************************************************************************/

/**
 * \brief Spherical halo properties at a physical radius.
 */
typedef struct
{
    /**
     * \brief Local density in units of 10^14 h^2 solar masses per cubic Mpc.
     */
    double density;

    /**
     * \brief Mass interior to the radius in units of 10^14 solar masses/h.
     */
    double enclosed_mass;

    /**
     * \brief Radius enclosing a mean density of 200 times the critical density in Mpc/h.
     */
    double radius_200c;

    /**
     * \brief Scale radius in Mpc/h.
     */
    double scale_radius;
} cmi_nfw_profile_t;

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Evaluate the spherical density and enclosed mass of an untruncated halo.
 * \param[in] radius Physical radius in [1e-12, 20) Mpc/h.
 * \param[in] mass Mass M200c in [1, 100] units of 10^14 solar masses/h.
 * \param[in] concentration Ratio R200c to scale radius in [0.1, 10].
 * \param[in] rho_critical Critical density in [0.001, 10] units of 10^14 h^2 solar masses per cubic Mpc.
 * \param[out] result Spherical profile on success.
 * \return CMI_OK or CMI_INVALID for an invalid argument.
 */
int cmi_nfw_profile(double radius, double mass, double concentration, double rho_critical, cmi_nfw_profile_t* result);

/**
 * \brief Average the projected convergence over a central disk and successive annuli.
 * \param[in] edges Strictly increasing physical outer radii in [1e-12, 20) Mpc/h.
 * \param[in] bins Positive number of radii. Prediction alone has no fit limit.
 * \param[in] mass Mass M200c in [1, 100] units of 10^14 solar masses/h.
 * \param[in] concentration Ratio R200c to scale radius in [0.1, 10].
 * \param[in] rho_critical Critical density in [0.001, 10] units of 10^14 h^2 solar masses per cubic Mpc.
 * \param[in] sigma_critical Critical surface density in [0.001, 1e8] units of 10^14 h solar masses per square Mpc.
 * \param[out] output One dimensionless convergence per radius, separate from edges.
 * \param[in] capacity Number of doubles available in output.
 * \return CMI_OK, CMI_INVALID for invalid inputs or CMI_CAPACITY for insufficient output.
 */
int cmi_nfw_kappa(
  const double* edges,
  int           bins,
  double        mass,
  double        concentration,
  double        rho_critical,
  double        sigma_critical,
  double*       output,
  int           capacity);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_PROFILE_H
