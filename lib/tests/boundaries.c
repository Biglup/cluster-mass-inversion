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

#include <cmi/cmi.h>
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
 * \brief Both edges in this fixture lie inside the outer prior's radius threshold.
 */
static int
check_ordering(const double* input, int length)
{
  static double rows[CMI_KEEP * WIDTH];
  static double baseline[CMI_KEEP * WIDTH];
  const int     capacity = CMI_KEEP * WIDTH;
  const int     outer    = CMI_VELOCITIES | CMI_ORDER_OUTER;
  const int     global   = CMI_VELOCITIES | CMI_ORDER_GLOBAL;

  CHECK(cmi_sample(input, length, CMI_ORDER_OUTER, 42, 0, 1, rows, capacity) == CMI_INVALID);
  CHECK(cmi_sample(input, length, CMI_ORDER_GLOBAL, 42, 0, 1, rows, capacity) == CMI_INVALID);
  CHECK(cmi_sample(input, length, outer | global, 42, 0, 1, rows, capacity) == CMI_INVALID);
  CHECK(cmi_sample(input, length, 129, 42, 0, 1, rows, capacity) == CMI_INVALID);
  CHECK(cmi_sample(input, length, CMI_VELOCITIES, 42, 0, 1, baseline, capacity) == CMI_OK);
  CHECK(cmi_sample(input, length, outer, 42, 0, 1, rows, capacity) == CMI_OK);
  CHECK(memcmp(rows, baseline, sizeof(rows)) == 0);
  CHECK(cmi_sample(input, length, global, 42, 0, 1, rows, capacity) == CMI_OK);

  for (int draw = 0; draw < CMI_KEEP; draw++)
  {
    const double* density = &rows[draw * WIDTH];

    CHECK(density[0] >= density[1]);
    CHECK(density[1] >= density[2]);
  }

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

/**
 * \brief A 28-bin profile with nine apertures and 31 velocity sites fits with one spare double.
 * Compare the recovered disk response inside, at and beyond the first bin edge.
 */
static int
check_capacity(void)
{
  enum
  {
    BINS       = 28,
    VELOCITIES = 31,
    DATA       = 76,
    OFFSET     = 13 + BINS + (2 * DATA),
    COUNT      = BINS + 7
  };

  double input[CMI_MAX_INPUT] = { BINS, 9, VELOCITIES, 34.2, 1 };
  double trial[COUNT]         = { .25 };
  double radii[VELOCITIES];
  double row[CMI_MAX_ROW];
  double masses[(2 * VELOCITIES) - 1];
  int    length = 0;

  for (int bin = 0; bin < BINS; bin++)
  {
    input[5 + bin] = 3.0 + (.1 * bin);
  }

  memcpy(&input[5 + BINS], &profile[7], 8 * sizeof(double));
  memcpy(&trial[BINS + 1], &parameters[3], 6 * sizeof(double));

  for (int index = 0; index < DATA; index++)
  {
    input[OFFSET - DATA + index] = 1.0;
  }

  for (int index = 0; index < VELOCITIES; index++)
  {
    radii[index]          = 2.5 + (.5 * index);
    input[OFFSET + index] = radii[index];
  }

  input[8191] = 42;
  CHECK(cmi_prepare(input, 224, 8190, &length) == CMI_CAPACITY && length == 0);
  CHECK(cmi_prepare(input, 224, 8191, &length) == CMI_OK && length == 8191 && input[8191] == 42);
  CHECK(cmi_predict(input, length, trial, COUNT, CMI_VELOCITIES, row, CMI_MAX_ROW) == CMI_OK);
  CHECK(cmi_spherical_mass(input, length, trial, COUNT, radii, VELOCITIES, masses, (2 * VELOCITIES) - 1) == CMI_OK);

  for (int index = 0; index < VELOCITIES; index++)
  {
    CHECK(row[COUNT + BINS + index] == masses[index]);
  }

  CHECK(masses[0] < masses[1] && masses[1] == masses[VELOCITIES - 1]);

  return 0;
}

/**
 * \brief Compare a uniform disk with the small-radius limit, the exact half-radius integral and the total disk mass.
 */
static int
check_disk(const double* input, int length)
{
  const double radii[]    = { nextafter(1e-8, 1.0), .35, nextafter(.7, 0), .7, nextafter(.7, 1), nextafter(20., 0) };
  const double disk[]     = { .15, .15, 0, 1.3, 7, .8, .72, 20, .35 };
  const double factor     = .15 * 34.2;
  const double pi         = acos(-1.0);
  double       output[12] = { 0 };

  CHECK(cmi_spherical_mass(input, length, disk, PARAMETERS, radii, 6, output, 11) == CMI_OK);
  CHECK(fabs(output[0] / (factor * 4.0 * pow(radii[0], 3) / (3.0 * .7)) - 1.0) < 1e-12);
  CHECK(fabs(output[1] - factor * .49 * (pi / 3.0 - sqrt(3.0) / 2.0)) < 1e-12);
  CHECK(output[2] < output[3] && fabs(output[3] - factor * pi * .49) < 1e-12);
  CHECK(output[3] == output[4] && output[4] == output[5]);
  CHECK(output[9] == 0.0 && output[10] == 0.0 && output[11] == 0.0);

  return 0;
}

/**
 * \brief A power law approaching slope zero extends a constant sheet to the cutoff.
 */
static int
check_sheet(const double* input, int length)
{
  const double sheet[] = { .15, .15, .15, nextafter(0, 1), 7, .8, .72, 20, .35 };
  const double radii[] = { 1.1e-8, .35, .7, 10 };
  const double factor  = .15 * 34.2;
  double       output[7];

  CHECK(cmi_spherical_mass(input, length, sheet, PARAMETERS, radii, 4, output, 7) == CMI_OK);
  CHECK(fabs(output[0] / (factor * 4.0 * pow(radii[0], 3) / 60.0) - 1.0) < 1e-11);
  CHECK(fabs(output[3] - factor * 400.0 * (acos(-1.0) / 3.0 - sqrt(3.0) / 2.0)) < 1e-10);

  return 0;
}

/**
 * \brief Reject malformed grids, lengths and priors without touching the result.
 */
static int
check_mass_limits(const double* input, int length)
{
  const double invalid[] = { -1., 0., 1e-8, 20., INFINITY, NAN };
  const double radii[]   = { .3, .7 };
  double       trial[PARAMETERS];
  double       output[3] = { 42.0 };

  memcpy(trial, parameters, sizeof(trial));

  for (size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); i++)
  {
    CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, &invalid[i], 1, output, 1) == CMI_INVALID);
  }

  const double repeated[] = { .3, .3 };
  const double reversed[] = { .7, .3 };

  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, repeated, 2, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, reversed, 2, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, 0, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, CMI_MAX_RADII + 1, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, 2, output, 2) == CMI_CAPACITY);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, NULL, 2, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length - 1, trial, PARAMETERS, radii, 2, output, 3) == CMI_INVALID);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS - 1, radii, 2, output, 3) == CMI_INVALID);

  trial[3] = 2.0;
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, 2, output, 3) == CMI_INVALID);
  trial[3] = NAN;
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, 2, output, 3) == CMI_INVALID);
  CHECK(output[0] == 42.0);

  return 0;
}

/**
 * \brief Positive mass at two velocity sites can bracket a negative mass at an intervening bin edge.
 */
static int
check_shells(void)
{
  double input[CMI_MAX_INPUT] = {
    2, 0, 2, 34.2, 1, .3, 3, .75, .85, .68, .78, 19, 21, .2, .4, .1, 20, 900, 800, .05, 1, 100, 100, 2.5, 4
  };
  const double trial[] = { 1, 0, .015, 1, 7, .8, .72, 20, .35 };
  const double radii[] = { 2.5, 3, 4 };
  double       row[CMI_MAX_ROW];
  double       output[5];
  int          length = 0;

  CHECK(cmi_prepare(input, 25, CMI_MAX_INPUT, &length) == CMI_OK);
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, CMI_MAX_ROW) == CMI_OK);
  CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, radii, 3, output, 5) == CMI_OK);
  CHECK(fabs(output[0] - 6.9071588144801055) < 1e-11);
  CHECK(fabs(output[1] + .8016786312331844) < 1e-11);
  CHECK(fabs(output[2] - 5.4515428322067505) < 1e-11);
  CHECK(output[3] == output[1] - output[0] && output[3] < 0);
  CHECK(output[4] == output[2] - output[1] && output[4] > 0);
  CHECK(row[SPHERICAL_MASS] == output[0] && row[SPHERICAL_MASS + 1] == output[2]);

  return 0;
}

/**
 * \brief Locate the zero of the linear density response at several off-node slopes and test both sides.
 */
static int
check_interpolation(void)
{
  const double radius   = 2.5;
  const double slopes[] = { .01, .59, 1.01, 1.99, nextafter(2., 0.) };
  double       trial[]  = { .1, .1, .13851240975, 1.01, 7, .8, .72, 20, .35 };
  double       input[CMI_MAX_INPUT];
  double       row[WIDTH];
  double       mass   = 0.0;
  int          length = 0;

  memcpy(input, profile, sizeof(profile));
  input[6] = radius;
  CHECK(cmi_prepare(input, sizeof(profile) / sizeof(double), CMI_MAX_INPUT, &length) == CMI_OK);
  CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_OK);
  CHECK(fabs(row[SPHERICAL_MASS] - .00023214118405037178) < 1e-11);

  for (size_t i = 0; i < sizeof(slopes) / sizeof(slopes[0]); i++)
  {
    trial[3] = slopes[i];
    trial[2] = 1;
    CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, &radius, 1, &mass, 1) == CMI_OK);

    const double disk = .1 * acos(-1.) * radius * radius * 34.2;
    const double zero = disk / (disk - mass);

    trial[2] = zero - 1e-10;
    CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, &radius, 1, &mass, 1) == CMI_OK && mass > 0);
    CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_OK);
    CHECK(row[SPHERICAL_MASS] == mass);

    trial[2] = zero + 1e-10;
    CHECK(cmi_spherical_mass(input, length, trial, PARAMETERS, &radius, 1, &mass, 1) == CMI_OK && mass < 0);
    CHECK(cmi_predict(input, length, trial, PARAMETERS, CMI_VELOCITIES, row, WIDTH) == CMI_INVALID);
  }

  return 0;
}

/**
 * \brief Compact lensing profiles can require a smaller start on every stream. Repeating a seed reproduces all rows.
 */
static int
check_compact_starts(void)
{
  static double rows[CMI_KEEP * WIDTH];
  static double repeated[CMI_KEEP * WIDTH];
  double        input[CMI_MAX_INPUT];
  int           length = 0;

  memcpy(input, profile, sizeof(profile));
  input[5] = .02;
  input[6] = .03;
  CHECK(cmi_prepare(input, sizeof(profile) / sizeof(double), CMI_MAX_INPUT, &length) == CMI_OK);
  CHECK(cmi_predict(input, length, parameters, PARAMETERS, 0, rows, WIDTH) == CMI_OK);
  CHECK(fabs(rows[SHEAR] - .059116) < 1e-6 && fabs(rows[COUNTS] - 17.2078) < 1e-4);

  for (int stream = 0; stream < 4; stream++)
  {
    CHECK(cmi_sample(input, length, 0, 12345, stream, 2, rows, CMI_KEEP * WIDTH) == CMI_OK);
    CHECK(cmi_sample(input, length, 0, 12345, stream, 2, repeated, CMI_KEEP * WIDTH) == CMI_OK);
    CHECK(memcmp(rows, repeated, sizeof(rows)) == 0);
  }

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

  CHECK(check_capacity() == 0);
  CHECK(check_preparation(input, &length) == 0);
  CHECK(check_annuli(input, length) == 0);
  CHECK(check_sampling(input, length) == 0);
  CHECK(check_ordering(input, length) == 0);
  CHECK(check_disk(input, length) == 0);
  CHECK(check_sheet(input, length) == 0);
  CHECK(check_mass_limits(input, length) == 0);
  CHECK(check_shells() == 0);
  CHECK(check_interpolation() == 0);
  CHECK(check_compact_starts() == 0);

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
