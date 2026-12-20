/**
 * \file cosmology.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Analytic distance limits and source population checks.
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
 * \brief Check analytic distances, exact weighted moments and invalid geometry.
 */
int
main(void)
{
  cmi_distances_t   distances;
  cmi_calibration_t result;
  const double      sources[]       = { 0., 1., 2., 3. };
  const double      weights[]       = { DBL_MAX, DBL_MAX, DBL_MAX, 0. };
  const double      limit           = 20000.;
  const double      hubble_distance = 2997.92458;

  CHECK(cmi_distances(0., .3089, &distances) == CMI_OK);
  CHECK(distances.comoving == 0. && distances.angular_diameter == 0.);

  CHECK(cmi_distances(limit, 1., &distances) == CMI_OK);
  CHECK(fabs(distances.comoving / hubble_distance - 2. * (1. - 1. / sqrt(1. + limit))) < 1.e-13);

  CHECK(cmi_distances(limit, 0., &distances) == CMI_OK);
  CHECK(fabs(distances.comoving / (limit * hubble_distance) - 1.) < 1.e-12);

  CHECK(cmi_distances(1.e-18, .3089, &distances) == CMI_OK);
  CHECK(fabs(distances.comoving / 1.e-18 - hubble_distance) < 1.e-11);

  CHECK(cmi_calibrate(1., sources, weights, 4, 0., 2., &result) == CMI_OK);
  CHECK(fabs(result.beta_reference - .5) < 1.e-13);
  CHECK(fabs(result.beta - 1. / 6.) < 1.e-13);
  CHECK(fabs(result.beta2 - 1. / 12.) < 1.e-13);
  CHECK(fabs(result.w - 1. / 3.) < 1.e-13);
  CHECK(fabs(result.w2 - 1. / 3.) < 1.e-13);
  CHECK(fabs(result.fg - 3.) < 1.e-13);

  const double nearby[] = { nextafter(1., 2.) };

  CHECK(cmi_calibrate(1., nearby, weights, 1, 0., nearby[0], &result) == CMI_OK);
  CHECK(fabs(result.beta / DBL_EPSILON - 1.) < 1.e-13 && result.w == 1.);
  CHECK(cmi_distances(1., 1., NULL) == CMI_INVALID);
  CHECK(cmi_calibrate(1., NULL, weights, 4, 0., 2., &result) == CMI_INVALID);
  CHECK(cmi_calibrate(1., sources, NULL, 4, 0., 2., &result) == CMI_INVALID);
  CHECK(cmi_calibrate(1., sources, weights, 4, 0., 2., NULL) == CMI_INVALID);
  CHECK(cmi_calibrate(1., sources, weights, 0, 0., 2., &result) == CMI_INVALID);
  CHECK(cmi_calibrate(1., sources, weights, 2, 0., 2., &result) == CMI_INVALID);

  const double mixed[]        = { 0., 1.25 };
  const double tiny_weights[] = { 1., DBL_TRUE_MIN };

  CHECK(cmi_calibrate(1., mixed, tiny_weights, 2, 0., 2., &result) == CMI_NUMERIC);
  CHECK(cmi_calibrate(1.5, mixed, tiny_weights, 2, 0., 2., &result) == CMI_INVALID);
  CHECK(cmi_calibrate(1., sources, weights, 4, 0., 1., &result) == CMI_INVALID);
  CHECK(cmi_calibrate(DBL_MIN, sources, weights, 4, 0., 2., &result) == CMI_NUMERIC);

  return 0;
}
