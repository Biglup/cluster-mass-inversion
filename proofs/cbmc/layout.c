/**
 * \file layout.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

#include "layout.h"
#include <assert.h>
extern int nondet_int(void);

int
main(void)
{
  const int    k = nondet_int(), s = nondet_int(), v = nondet_int();
  cmi_layout_t x     = { 0 };
  const bool   valid = cmi_layout(k, s, v, &x);

  assert(valid == (k >= 2 && k <= 64 && s >= 0 && s + (long long)1 < k && v >= 1 && v <= 32));

  if (valid)
  {
    const int w = k - 1 - s;

    assert(w >= 1 && x.data == s + 2 * w + v && x.data <= MAX_OBSERVATIONS);
    assert(x.offset == 5 + k + 8 + 2 * x.data);
    assert(x.offset + v < x.size);
    assert(x.size == x.offset + 2 * v * (k + 101));
    assert(x.width == k + 7 + k + v + x.data);
    assert(x.width > 0 && x.width <= CMI_MAX_ROW);
    assert(x.width * CMI_KEEP <= CMI_MAX_ROW * CMI_KEEP);

    int i = nondet_int(), col = nondet_int();

    if (x.size <= CMI_MAX_INPUT && i >= 0 && i < v)
    {
      const int radius = x.offset + (v + i) * (k + 101);

      assert(i < MAX_VELOCITIES && radius >= x.offset + v && radius < x.size);
    }

    if (x.size <= CMI_MAX_INPUT && i >= 0 && i < 2 * v && col >= 0 && col < k + 101)
    {
      const int index = x.offset + i * (k + 101) + col;

      assert(index >= x.offset && index < x.size && index < CMI_MAX_INPUT);
    }
  }
  else
  {
    assert(x.size == 0 && x.width == 0 && x.data == 0 && x.offset == 0);
  }
}
