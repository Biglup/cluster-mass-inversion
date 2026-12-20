/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import {
  composeCovariance, fit, fitNfw, nfwKappa, nfwProfile,
  type CovarianceOptions, type NfwFit, type Profile,
} from '@biglup/cluster-mass-inversion';

/** A ratio above one means lower posterior spread in the joint fit. */
export async function compare(profile: Profile): Promise<number[]> {
  const { lens, joint } = await fit(profile);
  return lens.density.map((bin, i) => bin.sd / joint.density[i].sd);
}

/** Fit the joint inversion with the original reference surface density. */
export async function halo(
  profile: Profile,
  rhoCritical: number,
  scatter: CovarianceOptions,
): Promise<NfwFit> {
  const { joint } = await fit(profile);
  const geometry = { rhoCritical, sigmaCritical: profile.sigma };
  return fitNfw(joint, profile.edges, { ...geometry, ...scatter });
}

/** Compare spherical and projected predictions with an independently measured covariance. */
export async function model(
  profile: Profile,
  rhoCritical: number,
  covariance: number[][],
  scatter: CovarianceOptions,
) {
  const geometry = { rhoCritical, sigmaCritical: profile.sigma };
  const spherical = await nfwProfile(profile.edges[0], 16, 3.5, geometry);
  const kappa = await nfwKappa(profile.edges, 16, 3.5, geometry);
  const total = await composeCovariance({ kappa, covariance }, scatter);
  return { spherical, kappa, total };
}
