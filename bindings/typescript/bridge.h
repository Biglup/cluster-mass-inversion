/**
 * \file bridge.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief WebAssembly exports backed by instance-local storage.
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

#ifndef BIGLUP_LABS_BINDINGS_TYPESCRIPT_BRIDGE_H
#define BIGLUP_LABS_BINDINGS_TYPESCRIPT_BRIDGE_H

/* INCLUDES *********************************************************************/

#include <stdint.h>

/* DECLARATIONS *****************************************************************/

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \brief Address of the compact input workspace in this WebAssembly instance.
 */
double* input_buffer(void);
/**
 * \brief Address of the output rows, overwritten on the next computation.
 */
double* draw_buffer(void);
/**
 * \brief Address of the parameter vector for one forward prediction.
 */
double* parameter_buffer(void);
/**
 * \brief Expand the compact profile and retain its length in doubles.
 */
int prepare(int input_length);
/**
 * \brief Predict one row for the supplied parameter count and model flags.
 */
int projected(int parameter_count, int flags);
/**
 * \brief Address of the independent spherical mass grid in Mpc/h.
 */
double* radius_buffer(void);
/**
 * \brief Write signed enclosed masses followed by adjacent shell masses.
 */
int evaluate_spherical(int parameter_count, int size);
/**
 * \brief Fill the output workspace with a single seeded chain.
 */
int solve(int flags, uint32_t seed, int stream, int thin);

/**
 * \brief Write comoving distance, angular diameter distance and critical density to the output.
 */
int distances(double z, double omega_m);
/**
 * \brief Read count redshifts then count weights and write the calibration to the output.
 */
int calibrate(double lens, int count, double omega_m, double reference);

/**
 * \brief Address of the angular edges and sampled power spectra.
 */
double* scatter_buffer(void);
/**
 * \brief Integrate one or two populations using the supplied leading bin count.
 */
int lss_covariance(int bins, int samples, int inner_bins);
/**
 * \brief Use representative convergence and fractional intrinsic scatter.
 */
int intrinsic_covariance(int bins, double fraction);

/**
 * \brief Write density, enclosed mass, overdensity radius and scale radius.
 */
int nfw_profile(double radius, double mass, double concentration, double rho_critical);
/**
 * \brief Read physical outer radii and write mean convergence for each bin.
 */
int nfw_kappa(int bins, double mass, double concentration, double rho_critical, double sigma_critical);
/**
 * \brief Read statistical, large-scale structure and intrinsic matrices in row-major order.
 */
int compose_covariance(int parameter_count, int bins);
/**
 * \brief Read edges, convergence and total covariance and write diagnostics and both model vectors.
 */
int fit_nfw(int bins, double rho_critical, double sigma_critical);
/**
 * \brief Read the fit inputs and write marginal intervals followed by joint cell probabilities.
 */
int nfw_posterior(int bins, double rho_critical, double sigma_critical, int grid_size);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#endif // BIGLUP_LABS_BINDINGS_TYPESCRIPT_BRIDGE_H
