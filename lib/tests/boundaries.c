// SPDX-License-Identifier: Apache-2.0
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

int
main(void)
{
  const double compact[] = { 2, 0, 1, 34.2, 1, .3, .7, .75, .85, .68, .78, 19, 21, .2, .4, .1, 20, 900, .05, 1, 100, 2.5 };
  double z[] = { .25, .15, .001, 1.3, 7, .8, .72, 20, .35 };
  double x[CMI_MAX_INPUT];
  double row[16] = { 0 };
  int size = -1;
  const int n = 22;
  memcpy(x, compact, sizeof(compact));
  CHECK(cmi_prepare(x, n, n - 1, &size) == CMI_CAPACITY && size == 0);
  CHECK(cmi_prepare(x, n, 226, &size) == CMI_CAPACITY);
  CHECK(cmi_prepare(x, n - 1, CMI_MAX_INPUT, &size) == CMI_INVALID);
  CHECK(cmi_prepare(x, n, CMI_MAX_INPUT, NULL) == CMI_INVALID);
  const double bad[] = { -1., 0., 1.5, 2.5, 65., INFINITY, NAN };
  for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++)
  {
    x[0] = bad[i];
    CHECK(cmi_prepare(x, n, CMI_MAX_INPUT, &size) == CMI_INVALID);
  }
  x[0] = 2;
  x[227] = 42;
  CHECK(cmi_prepare(x, n, 227, &size) == CMI_OK && size == 227 && x[227] == 42);
  CHECK(cmi_predict(x, size - 1, z, 9, 1, row, 15) == CMI_INVALID);
  CHECK(cmi_predict(x, size, z, 8, 1, row, 15) == CMI_INVALID);
  CHECK(cmi_predict(x, size, z, 9, 32, row, 15) == CMI_INVALID);
  CHECK(cmi_predict(x, size, z, 9, 1, NULL, 15) == CMI_INVALID);
  CHECK(cmi_predict(x, size, NULL, 9, 1, row, 15) == CMI_INVALID);
  CHECK(cmi_sample(x, size, 1, 42, 4, 1, row, 15) == CMI_INVALID);
  CHECK(cmi_sample(x, size, 1, 42, 0, 0, row, 15) == CMI_INVALID);
  CHECK(cmi_sample(x, size, 1, 42, 0, 129, row, 15) == CMI_INVALID);
  row[15] = 123;
  CHECK(cmi_predict(x, size, z, 9, CMI_EXACT_ANNULI, row, 15) == CMI_OK);
  // A constant-density disk and ring have analytically known projected masses.
  const double area_scale = acos(-1.0) * 34.2;
  CHECK(fabs(row[9] - area_scale * .09 * .25) < 1e-12);
  CHECK(fabs(row[10] - area_scale * (.09 * .25 + .40 * .15)) < 1e-12);
  CHECK(row[11] == 0 && row[14] == 0 && row[15] == 123);
  CHECK(cmi_predict(x, size, z, 9, CMI_VELOCITIES, row, 15) == CMI_OK);
  CHECK(row[11] > 0 && row[14] > 0 && row[15] == 123);
  // Outside a truncated spherical profile the enclosed mass is constant.
  // Integrating G M/r² from the velocity radius to 20 Mpc/h gives the potential drop.
  z[2] = 0.0;
  CHECK(cmi_predict(x, size, z, 9, CMI_EXACT_ANNULI | CMI_VELOCITIES, row, 15) == CMI_OK);
  const double enclosed = area_scale * (.09 * .25 + .40 * .15);
  const double amplitude = sqrt(2.0 * 4.30091727003628e5 * enclosed * (1.0 / 2.5 - 1.0 / 20.0) / 7.0);
  CHECK(fabs(row[11] - enclosed) < 1e-12);
  CHECK(fabs(row[14] - amplitude) < 1e-8);
  z[3] = 2.0;
  CHECK(cmi_predict(x, size, z, 9, 1, row, 15) == CMI_INVALID);
  z[3] = NAN;
  CHECK(cmi_predict(x, size, z, 9, 1, row, 15) == CMI_INVALID);
  return 0;
}
