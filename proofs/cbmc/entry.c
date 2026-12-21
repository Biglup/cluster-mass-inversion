/**
 * \file entry.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include <assert.h>
#include <cmi/simple/simple.h>
#include <stddef.h>
extern int      nondet_int(void);
extern uint32_t nondet_u32(void);

int
main(void)
{
  const int      n = nondet_int(), f = nondet_int(), cap = nondet_int();
  const int      stream = nondet_int(), thin = nondet_int(), p = nondet_int();
  const uint32_t seed  = nondet_u32();
  double         input = 11.0, parameter = 2.0, output = 3.0;

  const int size = nondet_int();

  assert(cmi_spherical_mass(NULL, n, &parameter, p, &input, size, &output, cap) == CMI_INVALID);
  assert(cmi_spherical_mass(&input, n, NULL, p, &input, size, &output, cap) == CMI_INVALID);
  assert(cmi_spherical_mass(&input, n, &parameter, p, NULL, size, &output, cap) == CMI_INVALID);
  assert(cmi_spherical_mass(&input, n, &parameter, p, &input, size, NULL, cap) == CMI_INVALID);

  if (size < 1 || size > CMI_MAX_RADII || n < 5 || n > CMI_MAX_INPUT)
  {
    assert(cmi_spherical_mass(&input, n, &parameter, p, &input, size, &output, cap) == CMI_INVALID);
  }

  assert(cmi_predict(NULL, n, &parameter, p, f, &output, cap) == CMI_INVALID);
  assert(cmi_predict(&input, n, NULL, p, f, &output, cap) == CMI_INVALID);
  assert(cmi_predict(&input, n, &parameter, p, f, NULL, cap) == CMI_INVALID);
  assert(cmi_sample(NULL, n, f, seed, stream, thin, &output, cap) == CMI_INVALID);
  assert(cmi_sample(&input, n, f, seed, stream, thin, NULL, cap) == CMI_INVALID);

  if (n < 5 || n > CMI_MAX_INPUT || f < 0 || f > 31)
  {
    assert(cmi_predict(&input, n, &parameter, p, f, &output, cap) == CMI_INVALID);
  }

  if (n < 5 || n > CMI_MAX_INPUT || f < 0 || f >= 96 || (f >= 32 && f % 2 == 0))
  {
    assert(cmi_sample(&input, n, f, seed, stream, thin, &output, cap) == CMI_INVALID);
  }

  if (stream < 0 || stream > 3 || thin < 1 || thin > 128 || seed == 0U)
  {
    assert(cmi_sample(&input, n, f, seed, stream, thin, &output, cap) == CMI_INVALID);
  }

  assert(output == 3.0);
}
