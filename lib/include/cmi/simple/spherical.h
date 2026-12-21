/**
 * \file spherical.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Evaluate signed spherical masses and adjacent shell masses on an independent grid.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SPHERICAL_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SPHERICAL_H

/* INCLUDES *********************************************************************/

#include <cmi/error.h>
#include <cmi/simple/limits.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Evaluate signed spherical masses and adjacent shell masses on an independent grid.
 * Equation 25 uses the continuous cylinder and the supplied exterior slope. Only the
 * parameter priors apply. Neither lensing nor dynamical support is required.
 * \param[in] input Expanded profile produced by cmi_prepare.
 * \param[in] length Number of doubles reported by preparation.
 * \param[in] parameters K densities, exterior normalization and slope, depletion and four calibrations.
 * \param[in] count Number of parameters, exactly K + 7.
 * \param[in] radii Strictly increasing physical radii in (1e-8, 20) Mpc/h.
 * \param[in] size Number of radii, from one through CMI_MAX_RADII.
 * \param[out] output Size enclosed masses followed by size minus one successive differences,
 * all in 10^14 solar masses/h. A negative difference indicates a drop in enclosed mass.
 * \param[in] capacity Writable doubles in output, at least 2 * size - 1.
 * \return CMI_OK, CMI_INVALID, CMI_CAPACITY or CMI_NUMERIC. Only read output on success.
 */
int cmi_spherical_mass(
  const double* input,
  int           length,
  const double* parameters,
  int           count,
  const double* radii,
  int           size,
  double*       output,
  int           capacity);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_SIMPLE_SPHERICAL_H
