/**
 * \file boundaries.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Analytic lensing and dynamics checks for a central disk and one annulus.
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

#include <cmi/simple/simple.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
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

/* CONSTANTS ********************************************************************/

enum
{
  PARAMETERS = 9,
  DISK_MASS  = PARAMETERS,
  EDGE_MASS,
  SPHERICAL_MASS,
  SHEAR,
  COUNTS,
  AMPLITUDE,
  WIDTH
};

static const double profile[]    = { 2, 0, 1, 34.2, 1, .3, .7, .75, .85, .68, .78, 19, 21, .2, .4, .1, 20, 900, .05, 1, 100, 2.5 };
static const double parameters[] = { .25, .15, .001, 1.3, 7, .8, .72, 20, .35 };

/* STATIC FUNCTIONS *************************************************************/

/**
 * \brief Evaluate reduced shear and magnification counts directly from the expected contrast.
 */
static int
check_weak_lensing(const double* row, double contrast)
{
  const double shear   = .8 * contrast / (1.0 - .8 * .15);
  const double inverse = pow(1.0 - .72 * .15, 2) - pow(.72 * contrast, 2);

  CHECK(fabs(row[SHEAR] - shear) < 1e-12);
  CHECK(fabs(row[COUNTS] - 20.0 * pow(inverse, .65)) < 1e-12);

  return 0;
}

/**
 * \brief At edges 0.3 and 0.7 the area-weighted center is 79/150.
 * A1 weights the ring by 158/375, while direct area integration gives 2/5.
 * With the same nonzero exterior both choices must yield identical dynamics.
 */
static int
check_annuli(const double* input, int length)
{
  double    discrete[WIDTH];
  double    exact[WIDTH];
  const int flags = CMI_VELOCITIES | CMI_EXACT_ANNULI;

  CHECK(cmi_predict(input, length, parameters, PARAMETERS, CMI_VELOCITIES, discrete, WIDTH) == CMI_OK);
  CHECK(cmi_predict(input, length, parameters, PARAMETERS, flags, exact, WIDTH) == CMI_OK);

  const double area_scale     = acos(-1.0) * 34.2;
  const double disk           = .09 * .25;
  const double ring           = (158.0 / 375.0) * .15;
  const double center_squared = pow(79.0 / 150.0, 2);

  CHECK(fabs(discrete[DISK_MASS] - area_scale * disk) < 1e-12);
  CHECK(exact[DISK_MASS] == discrete[DISK_MASS]);
  CHECK(fabs(discrete[EDGE_MASS] - area_scale * (disk + ring)) < 1e-12);
  CHECK(fabs(exact[EDGE_MASS] - area_scale * (disk + .40 * .15)) < 1e-12);
  CHECK(discrete[EDGE_MASS] > exact[EDGE_MASS]);

  CHECK(check_weak_lensing(discrete, (disk + .5 * ring) / center_squared - .15) == 0);
  CHECK(check_weak_lensing(exact, .09 * (.25 - .15) / center_squared) == 0);
  CHECK(discrete[SHEAR] > exact[SHEAR]);

  CHECK(exact[SPHERICAL_MASS] == discrete[SPHERICAL_MASS]);
  CHECK(exact[AMPLITUDE] == discrete[AMPLITUDE]);

  double control[PARAMETERS];

  memcpy(control, parameters, sizeof(control));
  control[0] = control[1];

  double uniform[WIDTH];

  CHECK(cmi_predict(input, length, control, PARAMETERS, flags, uniform, WIDTH) == CMI_OK);
  CHECK(fabs(uniform[SHEAR]) < 1e-12);
  CHECK(fabs(uniform[EDGE_MASS] - area_scale * .49 * .15) < 1e-12);
  CHECK(fabs(exact[SPHERICAL_MASS] - uniform[SPHERICAL_MASS] - area_scale * .09 * (.25 - .15)) < 1e-12);

  control[0] = parameters[0];
  control[2] = 0.0;

  double truncated[WIDTH];

  CHECK(cmi_predict(input, length, control, PARAMETERS, flags, truncated, WIDTH) == CMI_OK);
  CHECK(truncated[EDGE_MASS] == exact[EDGE_MASS]);
  CHECK(truncated[SHEAR] == exact[SHEAR] && truncated[COUNTS] == exact[COUNTS]);
  CHECK(truncated[SPHERICAL_MASS] != exact[SPHERICAL_MASS]);
  CHECK(truncated[AMPLITUDE] != exact[AMPLITUDE]);

  const double enclosed  = area_scale * (disk + .40 * .15);
  const double amplitude = sqrt(2.0 * 4.30091727003628e5 * enclosed * (1.0 / 2.5 - 1.0 / 20.0) / 7.0);

  CHECK(fabs(truncated[SPHERICAL_MASS] - enclosed) < 1e-12);
  CHECK(fabs(truncated[AMPLITUDE] - amplitude) < 1e-8);

  return 0;
}

/**
 * \brief Check the first and last retained densities with skipped and active correlated proposals.
 */
static int
check_sampling(const double* input, int length)
{
  static double rows[CMI_KEEP * WIDTH];

  CHECK(cmi_sample(input, length, 0, 12345, 0, 1, rows, CMI_KEEP * WIDTH) == CMI_OK);
  CHECK(fabs(rows[0] - .19143019196934424) < 1e-12);
  CHECK(fabs(rows[(CMI_KEEP - 1) * WIDTH] - .44601874524665369) < 1e-12);

  const int flags = CMI_VELOCITIES | CMI_FREE_CALIBRATION | CMI_EXACT_ANNULI;

  CHECK(cmi_sample(input, length, flags, 12345, 0, 1, rows, CMI_KEEP * WIDTH) == CMI_OK);
  CHECK(fabs(rows[0] - .34784539590946612) < 1e-12);
  CHECK(fabs(rows[(CMI_KEEP - 1) * WIDTH] - .031445227311765633) < 1e-12);

  return 0;
}

/**
 * \brief Check malformed and undersized compact profiles before expanding a valid profile.
 */
static int
check_preparation(double* input, int* length)
{
  const int count = sizeof(profile) / sizeof(profile[0]);

  memcpy(input, profile, sizeof(profile));
  CHECK(cmi_prepare(input, count, count - 1, length) == CMI_CAPACITY && *length == 0);
  CHECK(cmi_prepare(input, count, 226, length) == CMI_CAPACITY);
  CHECK(cmi_prepare(input, count - 1, CMI_MAX_INPUT, length) == CMI_INVALID);
  CHECK(cmi_prepare(input, count, CMI_MAX_INPUT, NULL) == CMI_INVALID);

  const double bad[] = { -1., 0., 1.5, 2.5, 65., INFINITY, NAN };

  for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++)
  {
    input[0] = bad[i];
    CHECK(cmi_prepare(input, count, CMI_MAX_INPUT, length) == CMI_INVALID);
  }

  const int    indices[] = { 5, 6, 6, 7, 8, 11, 18, 21, 21 };
  const double invalid[] = { 0, .3, 20, .85, 1.1, 0, 0, 2, 20 };

  for (size_t i = 0; i < sizeof(indices) / sizeof(indices[0]); i++)
  {
    memcpy(input, profile, sizeof(profile));
    input[indices[i]] = invalid[i];
    CHECK(cmi_prepare(input, count, CMI_MAX_INPUT, length) == CMI_INVALID);
  }

  memcpy(input, profile, sizeof(profile));
  input[227] = 42;
  CHECK(cmi_prepare(input, count, 227, length) == CMI_OK && *length == 227 && input[227] == 42);

  return 0;
}

/* PUBLIC FUNCTIONS *************************************************************/

/**
 * \brief Verify capacity, parameter domains and conventions for the smallest supported profile.
 */
int
main(void)
{
  double input[CMI_MAX_INPUT];
  int    length = -1;

  CHECK(check_preparation(input, &length) == 0);
  CHECK(check_annuli(input, length) == 0);
  CHECK(check_sampling(input, length) == 0);

  double trial[PARAMETERS];

  memcpy(trial, parameters, sizeof(trial));
  double row[WIDTH + 1] = { 0 };

  CHECK(cmi_predict(input, length - 1, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);
  CHECK(cmi_predict(input, length, trial, PARAMETERS - 1, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);
  CHECK(cmi_predict(input, length, trial, PARAMETERS, 32, row, WIDTH) == CMI_INVALID);
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, NULL, WIDTH) == CMI_INVALID);
  CHECK(cmi_predict(input, length, NULL, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);

  CHECK(cmi_sample(input, length, CMI_VELOCITIES, 42, 4, 1, row, WIDTH) == CMI_INVALID);
  CHECK(cmi_sample(input, length, CMI_VELOCITIES, 42, 0, 0, row, WIDTH) == CMI_INVALID);
  CHECK(cmi_sample(input, length, CMI_VELOCITIES, 42, 0, 129, row, WIDTH) == CMI_INVALID);

  row[WIDTH] = 123;
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_EXACT_ANNULI, row, WIDTH) == CMI_OK);
  CHECK(row[SPHERICAL_MASS] == 0 && row[AMPLITUDE] == 0 && row[WIDTH] == 123);

  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_OK);
  CHECK(row[SPHERICAL_MASS] > 0 && row[AMPLITUDE] > 0 && row[WIDTH] == 123);

  const double slopes[] = { 0, 2, NAN };

  for (size_t i = 0; i < sizeof(slopes) / sizeof(slopes[0]); i++)
  {
    trial[3] = slopes[i];
    CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);
  }

  trial[3] = nextafter(2.0, 0.0);
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_OK);
  trial[5] = NAN;
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);

  return 0;
}
