/**
 * \file cholesky.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Cholesky factorization for whitening convergence residuals.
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

#ifndef BIGLUP_LABS_LIB_SRC_CHOLESKY_H
#define BIGLUP_LABS_LIB_SRC_CHOLESKY_H

/* INCLUDES *********************************************************************/

#include <cmi/halo/profile.h>

/* DECLARATIONS *****************************************************************/

/**
 * \brief Factor a finite, symmetric positive definite covariance without regularization.
 *
 * The correlation matrix must remain positive definite after subtracting
 * 32 times bins times DBL_EPSILON from its diagonal. The returned factor
 * uses the original covariance.
 *
 * \param[in] covariance Square row-major convergence covariance.
 * \param[in] bins Number of convergence bins from 1 through CMI_NFW_MAX_BINS.
 * \param[out] lower Separate square row-major lower triangular factor.
 * \return CMI_OK on success or CMI_INVALID for invalid arguments or a failed pivot.
 */
int cmi_cholesky(const double* covariance, int bins, double* lower);

#endif // BIGLUP_LABS_LIB_SRC_CHOLESKY_H
