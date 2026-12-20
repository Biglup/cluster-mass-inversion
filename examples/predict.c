/**
 * \file predict.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include <cmi/cmi.h>
#include <stdio.h>

/* Synthetic two-bin example. All dimensions and units are in docs/architecture.md. */
int
main(void)
{
  // clang-format off
  double input[CMI_MAX_INPUT] = {
    2, 0, 1, 34.2, 1,                     // dimensions, critical density, shear efficiency ratio
    .3, .7,                               // radial edges
    .75, .85, .68, .78, 19, 21, .2, .4,   // calibration intervals
    .1, 20, 900,                          // reduced shear, counts, velocity amplitude
    .05, 1, 100,                          // corresponding standard errors
    2.5                                   // velocity radius
  };
  // clang-format on

  const double parameters[] = { .25, .15, .001, 1.3, 7, .8, .72, 20, .35 };
  double       row[CMI_MAX_ROW];
  int          n = 0;

  int status = cmi_prepare(input, 22, CMI_MAX_INPUT, &n);

  if (status == CMI_OK)
  {
    status = cmi_predict(input, n, parameters, 9, CMI_VELOCITIES, row, CMI_MAX_ROW);
  }

  if (status == CMI_OK)
  {
    printf("Predicted escape amplitude at 2.5 Mpc/h: %.3f km/s\n", row[14]);
  }

  return status;
}
