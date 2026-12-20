// SPDX-License-Identifier: BSD-3-Clause
#ifndef CMI_SAMPLING_H
#define CMI_SAMPLING_H
#include "layout.h"

/** Transition for reproducible simulation only. */
static inline uint32_t
cmi_next(uint32_t state)
{
  uint32_t v = state;
  v ^= v << 13U;
  v ^= v >> 17U;
  v ^= v << 5U;
  return v;
}

/** Returns -1 for a warmup or skipped sweep, otherwise a zero-based retained index. */
static inline int
cmi_retained(int step, int thin)
{
  const int burn = thin * 300;
  int index = -1;
  if ((step >= burn) && (((step - burn) % thin) == 0))
  {
    index = (step - burn) / thin;
  }
  return index;
}
#endif
