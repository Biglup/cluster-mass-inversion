/**
 * \file sampling.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include "sampling.h"
#include <assert.h>
extern int      nondet_int(void);
extern uint32_t nondet_u32(void);

int
main(void)
{
  uint32_t seed = nondet_u32();

  assert((seed == 0U) == (cmi_next(seed) == 0U));

  int thin = nondet_int(), step = nondet_int();

  __CPROVER_assume(thin >= 1 && thin <= 128);
  __CPROVER_assume(step >= 0 && step < thin * (300 + CMI_KEEP));
  int index = cmi_retained(step, thin);

  assert(index >= -1 && index < CMI_KEEP);

  if (index >= 0)
  {
    assert(step == (300 + index) * thin);
    assert((index + 1) * CMI_MAX_ROW <= CMI_KEEP * CMI_MAX_ROW);
  }

  assert(cmi_retained(thin * 300, thin) == 0);
  assert(cmi_retained(thin * (299 + CMI_KEEP), thin) == CMI_KEEP - 1);
}
