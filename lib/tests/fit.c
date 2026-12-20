/**
 * \file fit.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Spherical halo recovery, correlated residuals and active limits.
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
 * \brief Recover a known halo at maximum dimension across different covariance scales.
 */
static int
recovery(double variance)
{
  const int     bins                                            = CMI_NFW_MAX_BINS;
  double        covariance[CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS] = { 0. };
  double        edges[CMI_NFW_MAX_BINS];
  double        observed[CMI_NFW_MAX_BINS];
  cmi_nfw_fit_t result;

  for (int i = 0; i < bins; i++)
  {
    edges[i]                 = .04 * (i + 1);
    covariance[i * bins + i] = variance;
  }

  CHECK(cmi_nfw_kappa(edges, bins, 38., 2.2, .004, 35., observed, bins) == CMI_OK);
  CHECK(cmi_fit_nfw(edges, observed, bins, .004, 35., covariance, &result) == CMI_OK);

  CHECK(fabs(result.mass_200c / 38. - 1.) < 1.e-8);
  CHECK(fabs(result.concentration_200c / 2.2 - 1.) < 1.e-8);
  CHECK(fabs(result.radius_200c - cbrt(3. * 38. / (800. * acos(-1.) * .004))) < 1.e-8);
  CHECK(result.chi2 * variance < 1.e-18);
  CHECK(result.dof == bins - 2 && result.evaluations > 1);
  CHECK(result.active_bounds[0] == 0 && result.active_bounds[1] == 0);

  return 0;
}

/**
 * \brief Reconstruct residuals using a known bidiagonal Cholesky factor.
 */
static int
correlated(void)
{
  const double  edges[] = { .06, .12, .24, .48, .96, 1.92 };
  const double  noise[] = { .001, -.002, .003, .001, -.001, .002 };
  double        observed[6];
  double        prediction[6];
  double        covariance[36] = { 0. };
  cmi_nfw_fit_t result;

  CHECK(cmi_nfw_kappa(edges, 6, 16., 3.5, .004, 35., observed, 6) == CMI_OK);

  for (int i = 0; i < 6; i++)
  {
    observed[i]           += noise[i];
    covariance[i * 6 + i]  = (i == 0) ? 4.e-6 : 5.e-6;

    if (i > 0)
    {
      covariance[i * 6 + i - 1]   = -2.e-6;
      covariance[(i - 1) * 6 + i] = -2.e-6;
    }
  }

  CHECK(cmi_fit_nfw(edges, observed, 6, .004, 35., covariance, &result) == CMI_OK);
  CHECK(fabs(result.mass_200c / 16. - 1.) < .05 && fabs(result.concentration_200c / 3.5 - 1.) < .05);
  CHECK(cmi_nfw_kappa(edges, 6, result.mass_200c, result.concentration_200c, .004, 35., prediction, 6) == CMI_OK);

  double previous = 0.;
  double chi2     = 0.;

  for (int i = 0; i < 6; i++)
  {
    const double residual = (observed[i] - prediction[i] + .001 * previous) / .002;

    CHECK(result.kappa[i] == prediction[i]);
    CHECK(fabs(residual - result.whitened_residuals[i]) < 1.e-12);
    chi2     += residual * residual;
    previous  = residual;
  }

  CHECK(chi2 > 0. && fabs(chi2 - result.chi2) < 1.e-11);

  return 0;
}

/**
 * \brief Enforce the lower mass limit while leaving the concentration free.
 */
static int
mass_limit(void)
{
  const double  edges[]      = { .05, .15, .5, 1. };
  const double  covariance[] = { 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1. };
  double        observed[4];
  cmi_nfw_fit_t result;

  CHECK(cmi_nfw_kappa(edges, 4, 1., 4., .004, 40., observed, 4) == CMI_OK);
  CHECK(cmi_fit_nfw(edges, observed, 4, .004, 35., covariance, &result) == CMI_OK);
  CHECK(result.mass_200c == 1. && result.active_bounds[0] == -1);
  CHECK(result.concentration_200c > .1 && result.concentration_200c < 4. && result.active_bounds[1] == 0);

  return 0;
}

/**
 * \brief Extreme central convergences constrain both parameters at the same time.
 */
static int
corners(void)
{
  const double  edges[]      = { .00005, .0001, .0002 };
  const double  low[]        = { 0., 0., 0. };
  const double  high[]       = { 5., 5., 5. };
  const double  covariance[] = { 1., 0., 0., 0., 1., 0., 0., 0., 1. };
  cmi_nfw_fit_t result;

  CHECK(cmi_fit_nfw(edges, low, 3, .004, 350., covariance, &result) == CMI_OK);
  CHECK(result.mass_200c == 1. && result.concentration_200c == .1);
  CHECK(result.active_bounds[0] == -1 && result.active_bounds[1] == -1);
  CHECK(cmi_fit_nfw(edges, high, 3, .004, 350., covariance, &result) == CMI_OK);
  CHECK(result.mass_200c == 100. && result.concentration_200c == 10.);
  CHECK(result.active_bounds[0] == 1 && result.active_bounds[1] == 1);

  return 0;
}

/**
 * \brief Reject invalid input, singular covariance and unrepresentable chi squared.
 */
static int
invalid_inputs(void)
{
  const double  edges[]      = { .1, .2, .4 };
  const double  unordered[]  = { .1, .1, .4 };
  double        observed[]   = { 5., 5., 5. };
  double        covariance[] = { 1., 0., 0., 0., 1., 0., 0., 0., 1. };
  cmi_nfw_fit_t result;

  CHECK(cmi_fit_nfw(NULL, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(edges, NULL, 3, .004, 35., covariance, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., NULL, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, NULL) == CMI_INVALID);

  CHECK(cmi_fit_nfw(edges, observed, 2, .004, 35., covariance, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(edges, observed, CMI_NFW_MAX_BINS + 1, .004, 35., covariance, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(unordered, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  CHECK(cmi_fit_nfw(edges, observed, 3, INFINITY, 35., covariance, &result) == CMI_INVALID);
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 0., covariance, &result) == CMI_INVALID);

  observed[2] = -1.;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  observed[2] = NAN;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  observed[2] = 5.1;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  observed[2]   = 5.;
  covariance[2] = NAN;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  covariance[2] = 1.;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  covariance[6] = 1.;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  covariance[2] = covariance[6] = 2.;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 35., covariance, &result) == CMI_INVALID);

  covariance[2] = covariance[6] = 0.;
  covariance[0] = covariance[4] = covariance[8] = DBL_MIN;
  CHECK(cmi_fit_nfw(edges, observed, 3, .004, 350., covariance, &result) == CMI_NUMERIC);

  return 0;
}

/**
 * \brief Check bounded spherical fits and diagnostics.
 */
int
main(void)
{
  CHECK(recovery(1.e240) == 0);
  CHECK(recovery(1.e-240) == 0);
  CHECK(correlated() == 0);
  CHECK(mass_limit() == 0);
  CHECK(corners() == 0);
  CHECK(invalid_inputs() == 0);

  return 0;
}
