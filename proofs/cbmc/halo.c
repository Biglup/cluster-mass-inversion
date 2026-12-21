/**
 * \file halo.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Check rejection before reading halo arrays or writing estimates.
 *
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

/* INCLUDES *********************************************************************/

#include "cholesky.h"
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
  const int           bins = nondet_int(), parameters = nondet_int(), capacity = nondet_int();
  const double        edge = 0.1, observed = 0.2, statistical = 1.0, lss = 2.0, intrinsic = 3.0;
  double              output = 7.0;
  cmi_nfw_profile_t   profile;
  cmi_nfw_fit_t       fit;
  cmi_nfw_posterior_t posterior;
  const int           grid = nondet_int();
  posterior.mass_200c[0]   = 10.0;

  profile.density = 8.0;
  fit.mass_200c   = 9.0;
  assert(cmi_nfw_profile(edge, 10.0, 4.0, 0.004, NULL) == CMI_INVALID);
  assert(cmi_nfw_profile(0.0, 10.0, 4.0, 0.004, &profile) == CMI_INVALID);
  assert(cmi_nfw_kappa(NULL, bins, 10.0, 4.0, 0.004, 35.0, &output, capacity) == CMI_INVALID);
  assert(cmi_nfw_kappa(&edge, bins, 10.0, 4.0, 0.004, 35.0, NULL, capacity) == CMI_INVALID);

  if (bins <= 0)
  {
    assert(cmi_nfw_kappa(&edge, bins, 10.0, 4.0, 0.004, 35.0, &output, capacity) == CMI_INVALID);
  }
  else if (capacity < bins)
  {
    assert(cmi_nfw_kappa(&edge, bins, 10.0, 4.0, 0.004, 35.0, &output, capacity) == CMI_CAPACITY);
  }

  assert(cmi_compose_covariance(NULL, parameters, &lss, &intrinsic, bins, &output, capacity) == CMI_INVALID);
  assert(cmi_compose_covariance(&statistical, parameters, NULL, &intrinsic, bins, &output, capacity) == CMI_INVALID);
  assert(cmi_compose_covariance(&statistical, parameters, &lss, NULL, bins, &output, capacity) == CMI_INVALID);
  assert(cmi_compose_covariance(&statistical, parameters, &lss, &intrinsic, bins, NULL, capacity) == CMI_INVALID);

  if (bins < 1 || bins > CMI_NFW_MAX_BINS || parameters < bins || parameters > CMI_MAX_PARAMETERS)
  {
    assert(cmi_compose_covariance(&statistical, parameters, &lss, &intrinsic, bins, &output, capacity) == CMI_INVALID);
  }
  else if (capacity < bins * bins)
  {
    assert(cmi_compose_covariance(&statistical, parameters, &lss, &intrinsic, bins, &output, capacity) == CMI_CAPACITY);
  }

  assert(cmi_cholesky(NULL, bins, &output) == CMI_INVALID);
  assert(cmi_cholesky(&statistical, bins, NULL) == CMI_INVALID);

  if (bins < 1 || bins > CMI_NFW_MAX_BINS)
  {
    assert(cmi_cholesky(&statistical, bins, &output) == CMI_INVALID);
  }

  assert(cmi_fit_nfw(NULL, &observed, bins, 0.004, 35.0, &statistical, &fit) == CMI_INVALID);
  assert(cmi_fit_nfw(&edge, NULL, bins, 0.004, 35.0, &statistical, &fit) == CMI_INVALID);
  assert(cmi_fit_nfw(&edge, &observed, bins, 0.004, 35.0, NULL, &fit) == CMI_INVALID);
  assert(cmi_fit_nfw(&edge, &observed, bins, 0.004, 35.0, &statistical, NULL) == CMI_INVALID);

  if (bins < 3 || bins > CMI_NFW_MAX_BINS)
  {
    assert(cmi_fit_nfw(&edge, &observed, bins, 0.004, 35.0, &statistical, &fit) == CMI_INVALID);
  }

  if (bins < 3 || bins > CMI_NFW_MAX_BINS || grid < CMI_NFW_MIN_GRID || grid > CMI_NFW_MAX_GRID)
  {
    assert(cmi_nfw_posterior(&edge, &observed, bins, 0.004, 35., &statistical, grid, &output, capacity, &posterior) == CMI_INVALID);
  }
  else if (capacity < grid * grid)
  {
    assert(
      cmi_nfw_posterior(&edge, &observed, bins, 0.004, 35., &statistical, grid, &output, capacity, &posterior) == CMI_CAPACITY);
  }
  assert(posterior.mass_200c[0] == 10.0);
  assert(output == 7.0);
  assert(profile.density == 8.0);
  assert(fit.mass_200c == 9.0);
}
