/**
 * \file fit.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Conditional least-squares fits of spherical halos.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_FIT_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_FIT_H

/* INCLUDES *********************************************************************/

#include <cmi/halo/profile.h>

/* TYPES ************************************************************************/

/**
 * \brief Bounded halo estimate and diagnostics for a fixed convergence covariance.
 */
typedef struct
{
    /**
     * \brief Mass in units of 10^14 solar masses/h.
     */
    double mass_200c;

    /**
     * \brief Ratio of the overdensity radius to the scale radius.
     */
    double concentration_200c;

    /**
     * \brief Physical overdensity radius in Mpc/h.
     */
    double radius_200c;

    /**
     * \brief Squared norm of the whitened residuals.
     */
    double chi2;

    /**
     * \brief Fitted convergence in disk and annulus order for the supplied bins.
     */
    double kappa[CMI_NFW_MAX_BINS];

    /**
     * \brief Observed minus fitted convergence solved against the lower Cholesky factor.
     */
    double whitened_residuals[CMI_NFW_MAX_BINS];

    /**
     * \brief Nominal degrees of freedom, equal to the bin count minus two.
     */
    int dof;

    /**
     * \brief Number of projected profiles evaluated, including derivative estimates.
     */
    int evaluations;

    /**
     * \brief Mass and concentration limits, each -1 for lower, 0 for interior or 1 for upper.
     */
    int active_bounds[2];
} cmi_nfw_fit_t;

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Fit a spherical NFW halo to convergence with fixed positive definite covariance.
 *
 * The damped Gauss-Newton iteration starts at mass 10 and concentration 4.
 * It varies their logarithms within the physical ranges [1, 100] and [0.1, 10].
 * For numerically stable whitening, the correlation matrix must remain positive
 * definite after subtracting 32 times bins times DBL_EPSILON from its diagonal.
 * The objective uses the original covariance.
 *
 * \param[in] edges Strictly increasing physical outer radii in [1e-12, 20) Mpc/h.
 * \param[in] observed Reconstructed convergence in [0, 5] for each disk or annulus.
 * \param[in] bins Number of convergence bins from 3 through CMI_NFW_MAX_BINS.
 * \param[in] rho_critical Critical density in [0.001, 10] units of 10^14 h^2 solar masses per cubic Mpc.
 * \param[in] sigma_critical Critical surface density in [0.001, 1e8] units of 10^14 h solar masses per square Mpc.
 * \param[in] covariance Finite square row-major convergence covariance, symmetric to relative tolerance 1e-12.
 * \param[out] result Estimate and diagnostics on success, separate from all inputs.
 * \return CMI_OK, CMI_INVALID for invalid inputs or CMI_NUMERIC for nonfinite arithmetic or lack of convergence.
 */
int cmi_fit_nfw(
  const double*  edges,
  const double*  observed,
  int            bins,
  double         rho_critical,
  double         sigma_critical,
  const double*  covariance,
  cmi_nfw_fit_t* result);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_FIT_H
