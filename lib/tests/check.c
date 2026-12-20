/**
 * \file check.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Reference profile predictions and sampler input checks.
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

#include "fixture.h"
#include <cmi/simple/simple.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(test)                                           \
  do                                                          \
  {                                                           \
    if (!(test))                                              \
    {                                                         \
      fprintf(stderr, "Check failed on line %d\n", __LINE__); \
      return 1;                                               \
    }                                                         \
  }                                                           \
  while (0)
static double input[CMI_MAX_INPUT];
static double draws[CMI_MAX_ROW * CMI_KEEP];

/**
 * \brief Check every output against the stored profile before fitting it.
 */
int
main(void)
{
  int       length = 0;
  const int n      = sizeof(compact) / sizeof(double);
  const int count  = sizeof(parameters) / sizeof(double);
  const int width  = sizeof(expected) / sizeof(double);

  memcpy(input, compact, sizeof(compact));
  CHECK(cmi_prepare(NULL, n, CMI_MAX_INPUT, &length) == CMI_INVALID);
  CHECK(cmi_prepare(input, n, n, &length) == CMI_CAPACITY);

  input[n - 1] = input[n - 2];
  CHECK(cmi_prepare(input, n, CMI_MAX_INPUT, &length) == CMI_INVALID);

  input[n - 1] = NAN;
  CHECK(cmi_prepare(input, n, CMI_MAX_INPUT, &length) == CMI_INVALID);

  memcpy(input, compact, sizeof(compact));
  CHECK(cmi_prepare(input, n, CMI_MAX_INPUT, &length) == CMI_OK);

  CHECK(cmi_predict(input, length, parameters, count, 1, draws, width - 1) == CMI_CAPACITY);
  CHECK(cmi_predict(input, length, parameters, count, 1, draws, width) == CMI_OK);

  for (int i = 0; i < width; i++)
  {
    CHECK(fabs(draws[i] - expected[i]) <= 1e-9 * (1 + fabs(expected[i])));
  }

  CHECK(cmi_sample(input, length, 1, 0, 0, 24, draws, width * CMI_KEEP) == CMI_INVALID);
  CHECK(cmi_sample(input, length, 1, 19321, 0, 24, draws, width * CMI_KEEP - 1) == CMI_CAPACITY);
  CHECK(cmi_sample(input, length, 1, 19321, 0, 24, draws, width * CMI_KEEP) == CMI_OK);
  CHECK(isfinite(draws[0]) && draws[0] > 0 && draws[0] < 5);

  return 0;
}
