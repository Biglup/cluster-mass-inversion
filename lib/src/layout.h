// SPDX-License-Identifier: BSD-3-Clause
#ifndef CMI_LAYOUT_H
#define CMI_LAYOUT_H
#include <cmi/simple/simple.h>
#include <stdbool.h>

enum
{
  MAX_K = 64,
  MAX_V = 32,
  NQ = 101,
  MAX_D = (2 * MAX_K) + MAX_V,
  MAX_P = MAX_K + 7,
  MAX_ROW = MAX_P + MAX_K + MAX_D + MAX_V,
  MAX_INPUT = CMI_MAX_INPUT,
  KEEP = CMI_KEEP
};

_Static_assert((int)MAX_ROW == (int)CMI_MAX_ROW, "Check public row size");

typedef struct
{
    int data;
    int offset;
    int size;
    int width;
} cmi_layout_t;

/** All dimension products occur after range checks. Both profile forms use this layout. */
static inline bool
cmi_layout(int k, int ns, int nv, cmi_layout_t* out)
{
  bool valid = (k >= 2) && (k <= MAX_K) && (ns >= 0) && (ns <= (k - 2)) && (nv >= 1) && (nv <= MAX_V);
  if (valid)
  {
    out->data = ns + (2 * (k - ns - 1)) + nv;
    out->offset = 13 + k + (2 * out->data);
    out->size = out->offset + (2 * nv * (k + NQ));
    out->width = (2 * k) + 7 + nv + out->data;
  }
  return valid;
}
#endif
