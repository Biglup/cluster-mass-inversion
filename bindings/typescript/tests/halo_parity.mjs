/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'assert';
import fs from 'fs';
import { composeCovariance, fit, fitNfw, nfwKappa, nfwProfile } from '@biglup/cluster-mass-inversion';

if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');

const { mass, concentration, weak, cases, invalid } = JSON.parse(fs.readFileSync(0, 'utf8'));

/** Preserve the physical units and matrix order of the supplied measurements. */
function options({ rho_critical, sigma_critical, lss, intrinsic }) {
  return { rhoCritical: rho_critical, sigmaCritical: sigma_critical, lss, intrinsic };
}

/** Return each public halo result with typed vectors converted to JSON arrays. */
async function evaluate(input) {
  const { result, edges } = input;
  const parameters = options(input);
  const profile = await nfwProfile(edges[0], mass, concentration, parameters);
  const model = await nfwKappa(edges, mass, concentration, parameters);
  const total = await composeCovariance(result, parameters);
  const fit = await fitNfw(result, edges, parameters);
  return {
    profile, model: Array.from(model), total,
    fit: { ...fit, kappa: Array.from(fit.kappa), whitened_residuals: Array.from(fit.whitened_residuals) },
  };
}

for (const input of invalid) {
  await assert.rejects(() => fitNfw(input.result, input.edges, options(input)), RangeError);
}
const { joint } = await fit(weak);
const results = await Promise.all(cases.map(evaluate));
process.stdout.write(JSON.stringify({ results, covariance: joint.covariance }));
