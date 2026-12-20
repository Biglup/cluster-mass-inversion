/**
 * \file halo.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Profile normalization, projection and covariance checks.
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

/* INCLUDES *********************************************************************/

#include "../src/cholesky.h"
#include <cmi/cmi.h>
#include <float.h>
#include <math.h>
#include <stdio.h>

/* MACROS ***********************************************************************/

#define CHECK(test)                                                \
  do                                                               \
  {                                                                \
    if (!(test))                                                   \
    {                                                              \
      fprintf(stderr, "Failed at line %d: %s\n", __LINE__, #test); \
      return 1;                                                    \
    }                                                              \
  }                                                                \
  while (0)

/* FUNCTIONS ********************************************************************/

/**
 * \brief Choose R200c and the scale radius equal to one in profile units.
 */
static int
check_spherical(void)
{
  const double      pi            = acos(-1.);
  const double      density       = 3. / (80. * pi);
  const double      normalization = 10. / (log(2.) - .5);
  cmi_nfw_profile_t profile;

  CHECK(cmi_nfw_profile(1., 10., 1., density, &profile) == CMI_OK);
  CHECK(fabs(profile.radius_200c - 1.) < 1.e-14);
  CHECK(fabs(profile.scale_radius - 1.) < 1.e-14);
  CHECK(fabs(profile.enclosed_mass - 10.) < 1.e-13);
  CHECK(fabs(profile.density * 16. * pi / normalization - 1.) < 1.e-14);

  CHECK(cmi_nfw_profile(1.e-12, 10., 1., density, &profile) == CMI_OK);
  CHECK(fabs(profile.enclosed_mass / (normalization * 5.e-25) - 1.) < 2.e-12);

  CHECK(cmi_nfw_profile(1., 100., 10., 10., &profile) == CMI_OK);
  CHECK(fabs(profile.scale_radius * 10. - profile.radius_200c) < 1.e-14);
  CHECK(cmi_nfw_profile(1., 1., .1, .001, &profile) == CMI_OK);

  CHECK(cmi_nfw_profile(0., 10., 1., density, &profile) == CMI_INVALID);
  CHECK(cmi_nfw_profile(20., 10., 1., density, &profile) == CMI_INVALID);
  CHECK(cmi_nfw_profile(1., NAN, 1., density, &profile) == CMI_INVALID);
  CHECK(cmi_nfw_profile(1., 10., .09, density, &profile) == CMI_INVALID);
  CHECK(cmi_nfw_profile(1., 10., 1., INFINITY, &profile) == CMI_INVALID);
  CHECK(cmi_nfw_profile(1., 10., 1., density, NULL) == CMI_INVALID);

  return 0;
}

/**
 * \brief Compare the projected cusp and scale-radius limits and recover the disk from rings.
 */
static int
check_projection(void)
{
  const double pi            = acos(-1.);
  const double density       = 3. / (80. * pi);
  const double normalization = 10. / (2. * pi * (log(2.) - .5) * 35.);
  const double edges[]       = { 1.e-12, .1, .5, 1. - 1.e-10, 1., 1. + 1.e-10, 2., 10. };
  double       output[8];
  double       disk;

  CHECK(cmi_nfw_kappa(edges, 8, 10., 1., density, 35., output, 8) == CMI_OK);
  CHECK(fabs(output[0] / normalization - (log(2.e12) - .5)) < 1.e-12);
  CHECK(fabs(output[4] / normalization - 1. / 3.) < 1.e-10);
  CHECK(fabs(output[5] / normalization - 1. / 3.) < 1.e-10);
  CHECK(cmi_nfw_kappa(&edges[4], 1, 10., 1., density, 35., &disk, 1) == CMI_OK);
  CHECK(fabs(disk / normalization - 2. * (1. - log(2.))) < 1.e-13);

  double sum      = 0.;
  double previous = 0.;

  for (int i = 0; i < 8; i++)
  {
    const double area = edges[i] * edges[i];

    sum      += (area - previous) * output[i];
    previous  = area;
    CHECK(cmi_nfw_kappa(&edges[i], 1, 10., 1., density, 35., &disk, 1) == CMI_OK);
    CHECK(fabs(sum / (disk * area) - 1.) < 1.e-13);
  }

  const double invalid[] = { .5, .5, .1, NAN };

  CHECK(cmi_nfw_kappa(invalid, 2, 10., 1., density, 35., output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(&invalid[1], 2, 10., 1., density, 35., output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(&invalid[2], 2, 10., 1., density, 35., output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(edges, 8, 10., 1., density, 35., output, 7) == CMI_CAPACITY);
  CHECK(cmi_nfw_kappa(edges, 0, 10., 1., density, 35., output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(edges, 8, 10., 1., density, 1.e9, output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(NULL, 8, 10., 1., density, 35., output, 8) == CMI_INVALID);
  CHECK(cmi_nfw_kappa(edges, 8, 10., 1., density, 35., NULL, 8) == CMI_INVALID);

  return 0;
}

/**
 * \brief Include signed rank-one scatter and a nuisance parameter in the full check.
 */
static int
check_composition(void)
{
  const double statistical[]  = { 4., 1., .2, 1., 2., -.5, .2, -.5, 1. };
  const double rank_one[]     = { 1., -2., -2., 4. };
  const double zero[4]        = { 0. };
  const double indefinite[]   = { 1., .9, .9, .9, 1., -.9, .9, -.9, 1. };
  const double inconsistent[] = { 1., 1.e-30, 1.e-30, 0. };
  const double nonfinite[]    = { 1., 0., NAN, 1. };
  const double asymmetric[]   = { 1., 1.e-30, 0., 1. };
  const double rounded[]      = { 1., .5, .5 + 1.e-14, 1. };
  const double large[]        = { DBL_MAX };
  double       output[4];

  CHECK(cmi_compose_covariance(statistical, 3, rank_one, zero, 2, output, 4) == CMI_OK);
  CHECK(output[0] == 5. && output[1] == -1. && output[2] == -1. && output[3] == 6.);

  CHECK(cmi_compose_covariance(zero, 2, zero, rounded, 2, output, 4) == CMI_OK);
  CHECK(output[1] == output[2] && output[1] > rounded[1] && output[1] < rounded[2]);

  CHECK(cmi_compose_covariance(indefinite, 3, zero, zero, 2, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, inconsistent, zero, 2, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, zero, nonfinite, 2, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, zero, asymmetric, 2, output, 4) == CMI_INVALID);

  CHECK(cmi_compose_covariance(statistical, 3, zero, zero, 2, output, 3) == CMI_CAPACITY);
  CHECK(cmi_compose_covariance(statistical, 1, zero, zero, 2, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, zero, zero, 0, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, NULL, zero, 2, output, 4) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, 3, zero, zero, 2, NULL, 4) == CMI_INVALID);

  CHECK(cmi_compose_covariance(large, 1, large, zero, 1, output, 1) == CMI_NUMERIC);

  return 0;
}

/**
 * \brief Recover a known triangular factor and reject a singular sum without regularization.
 */
static int
check_factor(void)
{
  const double covariance[] = { 4., -2., 2., -2., 10., 5., 2., 5., 21. };
  const double expected[]   = { 2., 0., 0., -1., 3., 0., 1., 2., 4. };
  const double scaled[]     = { 1.e-300, .5, .5, 1.e300 };
  const double singular[]   = { 2., 2., 2., 2. };
  const double indefinite[] = { 1.e-300, 1.01, 1.01, 1.e300 };
  const double invalid[]    = { 1., -1., 0., 1. };
  const double nonfinite[]  = { INFINITY };
  double       lower[9];

  CHECK(cmi_cholesky(covariance, 3, lower) == CMI_OK);

  for (int i = 0; i < 9; i++)
  {
    CHECK(fabs(lower[i] - expected[i]) < 1.e-14);
  }

  CHECK(cmi_cholesky(scaled, 2, lower) == CMI_OK);
  CHECK(fabs(lower[0] * lower[2] - .5) < 1.e-14);

  CHECK(cmi_cholesky(singular, 2, lower) == CMI_INVALID);
  CHECK(cmi_cholesky(indefinite, 2, lower) == CMI_INVALID);
  CHECK(cmi_cholesky(invalid, 2, lower) == CMI_INVALID);
  CHECK(cmi_cholesky(nonfinite, 1, lower) == CMI_INVALID);

  CHECK(cmi_cholesky(covariance, 0, lower) == CMI_INVALID);
  CHECK(cmi_cholesky(NULL, 3, lower) == CMI_INVALID);
  CHECK(cmi_cholesky(covariance, 3, NULL) == CMI_INVALID);
  CHECK(cmi_cholesky(lower, 3, lower) == CMI_INVALID);

  return 0;
}

/**
 * \brief Allow a dependent second row in composition and require independent variance for whitening.
 */
static int
check_dependent_rows(void)
{
  double       covariance[] = { 1., 1., 0., 1., 1. + 0x1p-30, 0x1p-15, 0., 0x1p-15, 1. };
  const double zero[9]      = { 0. };
  double       output[9];
  double       lower[9];

  CHECK(cmi_compose_covariance(covariance, 3, zero, zero, 3, output, 9) == CMI_OK);
  CHECK(cmi_cholesky(output, 3, lower) == CMI_INVALID);
  covariance[4] += 0x1p-30;
  CHECK(cmi_cholesky(covariance, 3, lower) == CMI_OK);
  CHECK(lower[0] == 1.);
  CHECK(fabs(lower[3] * lower[3] + lower[4] * lower[4] - covariance[4]) < 1.e-14);

  return 0;
}

/**
 * \brief Exercise the full parameter matrix and a prediction grid beyond the fit limit.
 */
static int
check_limits(void)
{
  const int    bins                                                 = CMI_NFW_MAX_BINS;
  const int    parameters                                           = CMI_MAX_PARAMETERS;
  const double zero[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS]            = { 0. };
  double       statistical[CMI_MAX_PARAMETERS * CMI_MAX_PARAMETERS] = { 0. };
  double       output[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS];
  double       lower[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS];
  double       edges[CMI_NFW_MAX_BINS + 1];

  for (int i = 0; i < parameters; i++)
  {
    statistical[(parameters * i) + i] = 1.;
  }

  CHECK(cmi_compose_covariance(statistical, parameters, zero, zero, bins, output, bins * bins) == CMI_OK);
  CHECK(cmi_cholesky(output, bins, lower) == CMI_OK);
  CHECK(lower[(bins * bins) - 1] == 1.);
  CHECK(cmi_cholesky(output, bins + 1, lower) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, parameters + 1, zero, zero, bins, output, bins * bins) == CMI_INVALID);
  CHECK(cmi_compose_covariance(statistical, parameters, zero, zero, bins + 1, output, bins * bins) == CMI_INVALID);
  statistical[(parameters * parameters) - 1] = -DBL_MIN;
  CHECK(cmi_compose_covariance(statistical, parameters, zero, zero, bins, output, bins * bins) == CMI_INVALID);

  for (int i = 0; i <= bins; i++)
  {
    edges[i] = .1 * (i + 1);
  }

  CHECK(cmi_nfw_kappa(edges, bins + 1, 1., .1, .001, 1.e8, output, bins + 1) == CMI_OK);
  CHECK(output[bins] > 0.);

  return 0;
}

/**
 * \brief Verify halo predictions and covariance algebra.
 */
int
main(void)
{
  CHECK(check_spherical() == 0);
  CHECK(check_projection() == 0);
  CHECK(check_composition() == 0);
  CHECK(check_factor() == 0);
  CHECK(check_dependent_rows() == 0);
  CHECK(check_limits() == 0);

  return 0;
}
