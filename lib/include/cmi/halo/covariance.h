/**
 * \file covariance.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Composition of convergence covariance matrices.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_COVARIANCE_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_COVARIANCE_H

/* INCLUDES *********************************************************************/

#include <cmi/halo/profile.h>
#include <cmi/simple/limits.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Add the leading convergence block and two independent sources of scatter.
 *
 * All three matrices must be finite, symmetric to relative tolerance 1e-12
 * and positive semidefinite, including any nuisance parameters. Zero variances
 * require zero rows and columns. Singular components and sums are permitted.
 *
 * \param[in] statistical Full square row-major parameter covariance with convergence first.
 * \param[in] parameters Number of parameters from bins through CMI_MAX_PARAMETERS.
 * \param[in] lss Square row-major large-scale structure covariance in convergence squared.
 * \param[in] intrinsic Square row-major intrinsic covariance in convergence squared.
 * \param[in] bins Number of convergence bins from 1 through CMI_NFW_MAX_BINS.
 * \param[out] output Square row-major convergence covariance, separate from the inputs.
 * \param[in] capacity Number of doubles available in output, at least bins squared.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_NUMERIC for a nonfinite sum.
 */
int cmi_compose_covariance(
  const double* statistical,
  int           parameters,
  const double* lss,
  const double* intrinsic,
  int           bins,
  double*       output,
  int           capacity);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_HALO_COVARIANCE_H
