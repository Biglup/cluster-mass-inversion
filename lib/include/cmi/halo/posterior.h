/**
 * \file posterior.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Marginalized NFW parameters and enclosed mass intervals.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_POSTERIOR_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_POSTERIOR_H

/* INCLUDES *********************************************************************/

#include <cmi/halo/profile.h>

/* CONSTANTS ********************************************************************/

/**
 * \brief Quadrature limits per logarithmic coordinate.
 */
enum
{
  CMI_NFW_MIN_GRID = 32,
  CMI_NFW_MAX_GRID = 512
};

/* TYPES ************************************************************************/

/**
 * \brief Marginal 16th, 50th and 84th percentiles in ascending order and grid diagnostics.
 */
typedef struct
{
    /** \brief Mass at overdensity 200 in units of 10^14 solar masses/h. */
    double mass_200c[3];

    /** \brief Dimensionless concentration at overdensity 200. */
    double concentration_200c[3];

    /** \brief Physical radius at overdensity 200 in Mpc/h. */
    double radius_200c[3];

    /** \brief Mass at overdensity 500 in units of 10^14 solar masses/h. */
    double mass_500c[3];

    /** \brief Physical radius at overdensity 500 in Mpc/h. */
    double radius_500c[3];

    /** \brief Spherical mass in units of 10^14 solar masses/h at each input edge. */
    double enclosed_mass[CMI_NFW_MAX_BINS][3];

    /** \brief Cylindrical mass in units of 10^14 solar masses/h at each input edge. */
    double projected_mass[CMI_NFW_MAX_BINS][3];

    /** \brief Cells per axis, each of width 2/grid_size dex. */
    int grid_size;

    /** \brief Natural log of the prior average of exp(-chi2/2). */
    double log_normalization;

    /** \brief Reciprocal sum of squared cell probabilities. */
    double effective_cells;

    /** \brief Larger of the sums of row maxima and column maxima. */
    double peak_fraction;

    /** \brief Probability in the first and last mass cells, then first and last concentration cells. */
    double edge_probability[4];
} cmi_nfw_posterior_t;

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Integrate the Gaussian convergence likelihood with independent log-uniform priors.
 *
 * Grid indices i and j select M200c = 100^((i+0.5)/grid_size) and
 * c200c = 0.1 * 100^((j+0.5)/grid_size). Each pair carries its joint
 * probability into all derived quantities. Use separate input and output buffers.
 *
 * \param[in] edges Increasing physical outer radii in [1e-12, 20) Mpc/h.
 * \param[in] observed Reconstructed convergence in [0, 5] in disk and annulus order.
 * \param[in] bins Number of measurements from 3 through CMI_NFW_MAX_BINS.
 * \param[in] rho_critical Critical density in units of 10^14 h^2 solar masses per cubic Mpc.
 * \param[in] sigma_critical Critical surface density in units of 10^14 h solar masses per square Mpc.
 * \param[in] covariance Row-major fixed positive definite covariance as for cmi_fit_nfw.
 * \param[in] grid_size Number of cells per axis from CMI_NFW_MIN_GRID through CMI_NFW_MAX_GRID.
 * \param[out] weights Normalized cell probabilities in row-major mass by concentration order.
 * \param[in] capacity Available doubles in weights, at least grid_size squared.
 * \param[out] result Marginal intervals and diagnostics on success.
 * \return CMI_OK, CMI_INVALID for invalid inputs, CMI_CAPACITY for short storage or
 * CMI_NUMERIC for nonfinite arithmetic or insufficient grid resolution.
 */
int cmi_nfw_posterior(
  const double*        edges,
  const double*        observed,
  int                  bins,
  double               rho_critical,
  double               sigma_critical,
  const double*        covariance,
  int                  grid_size,
  double*              weights,
  int                  capacity,
  cmi_nfw_posterior_t* result);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_POSTERIOR_H
