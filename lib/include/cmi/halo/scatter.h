/**
 * \file scatter.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Cosmic noise and intrinsic scatter in radial convergence.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_SCATTER_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_SCATTER_H

/* INCLUDES *********************************************************************/

#include <cmi/halo/profile.h>

/* CONSTANTS ********************************************************************/

/**
 * \brief Maximum number of angular power spectrum samples.
 */
enum
{
  CMI_MAX_MULTIPOLES = 8192
};

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Integrate convergence spectra over a central disk and contiguous annuli.
 *
 * Supply finite, piecewise linear spectra in the same far-background normalization.
 * For a single population set inner_bins to zero and pass NULL for both optional
 * spectra. Otherwise require 0 < inner_bins < bins and positive semidefinite
 * two-population power at every node. The largest ell times theta must be at
 * most 10000. Only the supplied multipole interval contributes.
 *
 * \param[in] theta Increasing outer edges in radians from 1e-9 through 0.1,
 * each bin at least one percent of its outer radius in width.
 * \param[in] bins Number of edges from 1 through CMI_NFW_MAX_BINS.
 * \param[in] ell Increasing angular multipoles in [0, 1e8].
 * \param[in] samples Number of nodes from 2 through CMI_MAX_MULTIPOLES.
 * \param[in] power Auto spectrum for the outer or sole population, one value per node.
 * \param[in] inner_bins Number of leading bins assigned to a second population.
 * \param[in] inner_power Optional inner auto spectrum on the same nodes.
 * \param[in] cross_power Optional signed cross spectrum on the same nodes.
 * \param[out] output Separate square row-major matrix in convergence squared.
 * \param[in] capacity Number of doubles available in output, at least bins squared.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_NUMERIC for nonfinite results.
 */
int cmi_lss_covariance(
  const double* theta,
  int           bins,
  const double* ell,
  int           samples,
  const double* power,
  int           inner_bins,
  const double* inner_power,
  const double* cross_power,
  double*       output,
  int           capacity);

/**
 * \brief Approximate intrinsic variance by independent fractional scatter per bin.
 *
 * \param[in] kappa Representative nonnegative convergence in disk and annulus order.
 * \param[in] bins Number of entries from 1 through CMI_NFW_MAX_BINS.
 * \param[in] fraction Nonnegative fractional standard deviation.
 * \param[out] output Separate square row-major matrix in convergence squared.
 * \param[in] capacity Number of doubles available in output, at least bins squared.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_NUMERIC for nonfinite results.
 */
int cmi_intrinsic_covariance(const double* kappa, int bins, double fraction, double* output, int capacity);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_SCATTER_H
