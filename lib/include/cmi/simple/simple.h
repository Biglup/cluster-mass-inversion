// SPDX-License-Identifier: BSD-3-Clause
/** @file simple.h
 *  Public C11 boundary. All lengths count doubles. See docs/architecture.md.
 *  Output buffers belong to the caller. Keep distinct buffers disjoint.
 */
#ifndef CMI_SIMPLE_H
#define CMI_SIMPLE_H

#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* BEGIN ABI */
enum
{
  CMI_OK = 0,
  CMI_INVALID = 1,
  CMI_INITIALIZATION_FAILED = 2,
  CMI_CAPACITY = 3,
  CMI_NUMERIC = 4,
  CMI_MAX_INPUT = 8192,
  CMI_MAX_ROW = 327,
  CMI_KEEP = 1000,
  CMI_VELOCITIES = 1,
  CMI_FREE_CALIBRATION = 2,
  CMI_EXACT_ANNULI = 4,
  CMI_FIXED_DEPLETION = 8,
  CMI_PHYSICAL_ONLY = 16
};

/** Build the response matrices in place from the compact input and velocity radii.
 *  On success length holds the expanded size. Discard the buffer on any error. */
int cmi_prepare(double* buffer, int count, int capacity, int* length);

/** Predict a full output row for one parameter vector. */
int cmi_predict(const double* input, int length, const double* parameters, int count, int flags, double* row, int capacity);

/** Run a single deterministic chain. stream in [0,3], thin in [1,128], seed nonzero. */
int cmi_sample(const double* input, int length, int flags, uint32_t seed, int stream, int thin, double* rows, int capacity);
/* END ABI */

#ifdef __cplusplus
}
#endif
#endif
