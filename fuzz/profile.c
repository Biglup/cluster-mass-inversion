/**
 * \file profile.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include <cmi/simple/simple.h>
#include <stddef.h>
#include <string.h>

/* Mutate a dimension, sample, radius or parameter while keeping most inputs well-formed. */
int
LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
  double x[CMI_MAX_INPUT] = { 2, 0, 1, 34.2, 1, .3, .7, .75, .85, .68, .78, 19, 21, .2, .4, .1, 20, 900, .05, 1, 100, 2.5 };
  double z[]              = { .25, .15, .001, 1.3, 7, .8, .72, 20, .35 };
  double row[CMI_MAX_ROW];
  int    length = 0;

  if (size > 0)
  {
    unsigned index  = data[0] % 31U;
    double*  target = index < 22U ? &x[index] : &z[index - 22U];

    memcpy(target, data + 1, size > sizeof(double) ? sizeof(double) : size - 1);
  }

  if (cmi_prepare(x, 22, CMI_MAX_INPUT, &length) == CMI_OK)
  {
    (void)cmi_predict(x, length, z, 9, CMI_VELOCITIES, row, CMI_MAX_ROW);
  }

  return 0;
}
