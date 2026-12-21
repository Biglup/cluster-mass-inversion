/**
 * \file posterior.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Quadrature, overdensity and resolution checks for NFW posteriors.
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
 * \brief Recover the uniform log prior with negligible model sensitivity.
 */
static int
prior(void)
{
  const double        edges[]      = { .1, .3, 1. };
  const double        observed[]   = { 5., 5., 5. };
  const double        covariance[] = { .01, 0., 0., 0., .01, 0., 0., 0., .01 };
  const int           size         = CMI_NFW_MIN_GRID;
  double              weights[CMI_NFW_MIN_GRID * CMI_NFW_MIN_GRID];
  cmi_nfw_posterior_t result;

  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 1.e8, covariance, size, weights, size * size, &result) == CMI_OK);
  CHECK(result.grid_size == size);
  CHECK(fabs(result.log_normalization + 3750.) < .01);
  CHECK(result.effective_cells > .999 * size * size);
  CHECK(fabs(result.peak_fraction * size - 1.) < .01);

  for (int i = 0; i < size * size; i++)
  {
    CHECK(fabs(weights[i] * size * size - 1.) < .01);
  }
  for (int i = 0; i < 4; i++)
  {
    CHECK(fabs(result.edge_probability[i] * size - 1.) < .01);
  }

  for (int i = 0; i < 3; i++)
  {
    const double quantile = .16 + .34 * i;
    CHECK(fabs(log10(result.mass_200c[i]) - 2. * quantile) <= 1. / size);
    CHECK(fabs(log10(result.concentration_200c[i]) + 1. - 2. * quantile) <= 1. / size);
    CHECK(result.mass_500c[i] < result.mass_200c[i]);
    CHECK(result.radius_500c[i] < result.radius_200c[i]);
    CHECK(fabs(4. * acos(-1.) * 500. * .004 * pow(result.radius_500c[i], 3.) / (3. * result.mass_500c[i]) - 1.) < 1.e-12);
    CHECK(result.enclosed_mass[0][i] < result.enclosed_mass[1][i]);
    CHECK(result.enclosed_mass[1][i] < result.enclosed_mass[2][i]);
    CHECK(result.projected_mass[2][i] > result.enclosed_mass[2][i]);
  }

  return 0;
}

/**
 * \brief Reject invalid physics, short storage, unresolved peaks and overflow.
 */
static int
invalid(void)
{
  const double        edges[]      = { .1, .3, 1. };
  double              observed[]   = { .45, .25, .08 };
  double              covariance[] = { 1.e-10, 0., 0., 0., 1.e-10, 0., 0., 0., 1.e-10 };
  double              weights[1024];
  cmi_nfw_posterior_t result;

  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, NULL, 1024, &result) == CMI_INVALID);
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1024, NULL) == CMI_INVALID);
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1023, &result) == CMI_CAPACITY);
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 31, weights, 1024, &result) == CMI_INVALID);
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 513, weights, 1024, &result) == CMI_INVALID);
  CHECK(cmi_nfw_posterior(edges, observed, 3, NAN, 35., covariance, 32, weights, 1024, &result) == CMI_INVALID);
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1024, &result) == CMI_NUMERIC);
  covariance[0] = DBL_MIN;
  observed[0]   = 5.;
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1024, &result) == CMI_NUMERIC);
  covariance[0] = 0.;
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1024, &result) == CMI_INVALID);
  covariance[0] = 1.e-10;
  observed[0]   = NAN;
  CHECK(cmi_nfw_posterior(edges, observed, 3, .004, 35., covariance, 32, weights, 1024, &result) == CMI_INVALID);

  return 0;
}

/**
 * \brief Check normalization in the underflow regime and input guards.
 */
int
main(void)
{
  CHECK(prior() == 0);
  CHECK(invalid() == 0);
  return 0;
}
