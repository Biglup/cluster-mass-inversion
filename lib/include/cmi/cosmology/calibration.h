/**
 * \file calibration.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Lensing calibration in a flat matter and Lambda universe.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_CALIBRATION_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_CALIBRATION_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>

/* TYPES ************************************************************************/

/**
 * \brief Lensing calibration of one weighted population relative to a finite source plane.
 */
typedef struct
{
    /**
     * \brief Critical surface density at the reference plane in 10^14 h solar masses per square Mpc.
     */
    double sigma_critical;

    /**
     * \brief Lens-source to observer-source angular diameter distance ratio at the reference plane.
     */
    double beta_reference;

    /**
     * \brief Weighted mean lensing efficiency.
     */
    double beta;

    /**
     * \brief Weighted mean squared lensing efficiency.
     */
    double beta2;

    /**
     * \brief Relative mean efficiency for shear or magnification.
     */
    double w;

    /**
     * \brief Second moment of the relative efficiency.
     */
    double w2;

    /**
     * \brief Ratio of the second moment to the square of the first moment.
     */
    double fg;
} cmi_calibration_t;

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Average efficiencies over discrete source bins, retaining foreground weight.
 * \param[in] lens Positive lens redshift below the reference.
 * \param[in] redshifts Array of count source redshifts from 0 through 20000.
 * \param[in] weights Array of count nonnegative finite weights with positive background weight.
 * \param[in] count Positive number of bins.
 * \param[in] omega_m Present matter density fraction from 0 through 1.
 * \param[in] reference Background redshift for critical density and normalization, at most 20000.
 * \param[out] result Calibration on success.
 * \return CMI_OK, CMI_INVALID or CMI_NUMERIC on integration or range failure.
 */
int cmi_calibrate(
  double             lens,
  const double*      redshifts,
  const double*      weights,
  int                count,
  double             omega_m,
  double             reference,
  cmi_calibration_t* result);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_COSMOLOGY_CALIBRATION_H
