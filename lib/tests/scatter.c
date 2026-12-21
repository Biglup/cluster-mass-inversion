/**
 * \file scatter.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Source covariance and radial integration checks.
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
 * \brief Check the unit-window limit, spectral signs and composition.
 */
static int
check_sources(void)
{
  const double theta[] = { 1.e-9, 2.e-9 };
  const double ell[]   = { 0., 1., 3. };
  const double outer[] = { 1., 1., 1. };
  const double inner[] = { 4., 4., 4. };
  const double cross[] = { -2., -2., -2. };
  const double kappa[] = { .5, .25 };
  const double zero[4] = { 0. };
  const double area    = 9. / (4. * acos(-1.));
  double       lss[4], intrinsic[4], total[4];

  CHECK(cmi_lss_covariance(theta, 2, ell, 3, outer, 0, NULL, NULL, lss, 4) == CMI_OK);
  for (int i = 0; i < 4; i++)
  {
    CHECK(fabs(lss[i] - area) < 1.e-14);
  }
  CHECK(cmi_lss_covariance(theta, 2, ell, 3, outer, 1, inner, cross, lss, 4) == CMI_OK);
  CHECK(fabs(lss[0] - (4. * area)) < 1.e-14);
  CHECK(fabs(lss[1] + (2. * area)) < 1.e-14);
  CHECK(lss[1] == lss[2]);
  CHECK(fabs(lss[3] - area) < 1.e-14);
  CHECK(cmi_intrinsic_covariance(kappa, 2, .2, intrinsic, 4) == CMI_OK);
  CHECK(fabs(intrinsic[0] - .01) < 1.e-16 && fabs(intrinsic[3] - .0025) < 1.e-16);
  CHECK(intrinsic[1] == 0. && intrinsic[2] == 0.);
  CHECK(cmi_compose_covariance(zero, 2, lss, intrinsic, 2, total, 4) == CMI_OK);
  CHECK(total[0] == lss[0] + intrinsic[0] && total[1] == lss[1]);
  return 0;
}

/**
 * \brief Accept either sign of a rank-one cross power and reject the next magnitude.
 */
static int
check_boundary(double a, double b, double limit)
{
  const double theta[] = { .01, .02 };
  const double ell[]   = { 0., 1. };
  const double outer[] = { a, b };
  const double inner[] = { b, a };
  double       cross[] = { limit, -limit };
  double       output[4];

  CHECK(cmi_lss_covariance(theta, 2, ell, 2, outer, 1, inner, cross, output, 4) == CMI_OK);
  cross[0] = nextafter(limit, INFINITY);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, outer, 1, inner, cross, output, 4) == CMI_INVALID);
  cross[0] = limit;
  cross[1] = nextafter(-limit, -INFINITY);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, outer, 1, inner, cross, output, 4) == CMI_INVALID);
  return 0;
}

/**
 * \brief Check dimensions, component support, overflow and output capacity.
 */
static int
check_invalid(void)
{
  const double theta[]    = { .01, .02 };
  const double ell[]      = { 0., 1000. };
  const double power[]    = { 1., 0. };
  const double cross[]    = { 0., 1.e-30 };
  const double invalid[]  = { .1, NAN };
  const double infinite[] = { INFINITY, 0. };
  const double near[]     = { 1. - DBL_EPSILON, 1. + DBL_EPSILON };
  const double reverse[]  = { near[1], near[0] };
  const double unit[]     = { 1., 1. };
  const double large[]    = { DBL_MAX, DBL_MAX };
  double       output[4]  = { 7. };

  CHECK(cmi_intrinsic_covariance(theta, 2, .2, output, 3) == CMI_CAPACITY);
  CHECK(cmi_intrinsic_covariance(theta, 2, -1., output, 4) == CMI_INVALID);
  CHECK(cmi_intrinsic_covariance(invalid, 2, .2, output, 4) == CMI_INVALID);
  CHECK(cmi_intrinsic_covariance(large, 2, .2, output, 4) == CMI_NUMERIC);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, power, 0, NULL, NULL, output, 3) == CMI_CAPACITY);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, power, 1, power, cross, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, near, 1, reverse, unit, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, unit, 1, unit, invalid, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, unit, 1, unit, infinite, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, power, 1, power, NULL, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, power, 2, power, power, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, power, 0, power, power, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 1, power, 0, NULL, NULL, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, invalid, 2, power, 0, NULL, NULL, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, invalid, 0, NULL, NULL, output, 4) == CMI_INVALID);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, output, 0, NULL, NULL, output, 4) == CMI_INVALID);
  CHECK(output[0] == 7.);
  CHECK(cmi_lss_covariance(theta, 2, ell, 2, large, 0, NULL, NULL, output, 4) == CMI_NUMERIC);
  return 0;
}

/**
 * \brief Exercise source covariance construction and guard paths.
 */
int
main(void)
{
  CHECK(check_sources() == 0);
  CHECK(check_boundary(3., 12., 6.) == 0);
  CHECK(check_boundary(3. * DBL_TRUE_MIN, 12. * DBL_TRUE_MIN, 6. * DBL_TRUE_MIN) == 0);
  CHECK(check_boundary(3. * 0x1p1020, 12. * 0x1p1020, 6. * 0x1p1020) == 0);
  CHECK(check_boundary(DBL_TRUE_MIN, 0x1p1022, 0x1p-26) == 0);
  CHECK(check_invalid() == 0);
  return 0;
}
