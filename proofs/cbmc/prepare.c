/**
 * \file prepare.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include <assert.h>
#include <cmi/simple/simple.h>
#include <stddef.h>
extern int nondet_int(void);

int
main(void)
{
  int    n = nondet_int(), capacity = nondet_int(), length = -1;
  double sentinel = 7.0;

  assert(cmi_prepare(NULL, n, capacity, &length) == CMI_INVALID);
  assert(cmi_prepare(&sentinel, n, capacity, NULL) == CMI_INVALID);

  if (n < 5 || n > CMI_MAX_INPUT)
  {
    assert(cmi_prepare(&sentinel, n, capacity, &length) == CMI_INVALID);
    assert(length == -1);
  }
  else if (capacity < n)
  {
    assert(cmi_prepare(&sentinel, n, capacity, &length) == CMI_CAPACITY);
    assert(length == 0);
  }

  assert(sentinel == 7.0);
}
