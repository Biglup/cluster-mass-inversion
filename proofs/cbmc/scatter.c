/**
 * \file scatter.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Check rejection before reading scatter arrays or writing estimates.
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

/* INCLUDES *********************************************************************/

#include <assert.h>
#include <cmi/halo.h>
#include <stddef.h>

/* DECLARATIONS *****************************************************************/

/**
 * \brief Select an arbitrary signed dimension or capacity.
 */
extern int nondet_int(void);

/* PUBLIC FUNCTIONS *************************************************************/

/**
 * \brief Require invalid calls to preserve the output sentinels.
 */
int
main(void)
{
  const int    bins = nondet_int(), samples = nondet_int(), capacity = nondet_int();
  const double theta = 0.1, ell = 1.0, power = 0.2;
  double       output = 7.0;

  assert(cmi_intrinsic_covariance(NULL, bins, 0.2, &output, capacity) == CMI_INVALID);
  assert(cmi_intrinsic_covariance(&power, bins, 0.2, NULL, capacity) == CMI_INVALID);
  assert(cmi_lss_covariance(NULL, bins, &ell, samples, &power, 0, NULL, NULL, &output, capacity) == CMI_INVALID);
  assert(cmi_lss_covariance(&theta, bins, NULL, samples, &power, 0, NULL, NULL, &output, capacity) == CMI_INVALID);
  assert(cmi_lss_covariance(&theta, bins, &ell, samples, NULL, 0, NULL, NULL, &output, capacity) == CMI_INVALID);
  assert(cmi_lss_covariance(&theta, bins, &ell, samples, &power, 1, NULL, NULL, &output, capacity) == CMI_INVALID);

  if (bins < 1 || bins > CMI_NFW_MAX_BINS)
  {
    assert(cmi_intrinsic_covariance(&power, bins, 0.2, &output, capacity) == CMI_INVALID);
  }
  else if (capacity < bins * bins)
  {
    assert(cmi_intrinsic_covariance(&power, bins, 0.2, &output, capacity) == CMI_CAPACITY);
  }

  if (bins < 1 || bins > CMI_NFW_MAX_BINS || samples < 2 || samples > CMI_MAX_MULTIPOLES)
  {
    assert(cmi_lss_covariance(&theta, bins, &ell, samples, &power, 0, NULL, NULL, &output, capacity) == CMI_INVALID);
  }
  else if (capacity < bins * bins)
  {
    assert(cmi_lss_covariance(&theta, bins, &ell, samples, &power, 0, NULL, NULL, &output, capacity) == CMI_CAPACITY);
  }

  assert(output == 7.0);
}
