/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'assert';
import fs from 'fs';
import { nfwPosterior } from '@biglup/cluster-mass-inversion';

const cases = JSON.parse(fs.readFileSync(0, 'utf8'));

/** Preserve physical scales and the two independent scatter matrices. */
function options({ rho_critical, sigma_critical, lss, intrinsic, grid_size }) {
  return { rhoCritical: rho_critical, sigmaCritical: sigma_critical, lss, intrinsic, gridSize: grid_size };
}

/** Expose the normalized matrix for comparison with independently computed cell probabilities. */
async function evaluate(input) {
  const posterior = await nfwPosterior(input.result, input.edges, options(input));
  return { ...posterior, weights: Array.from(posterior.weights) };
}

const { result, edges } = cases[0];
const config = options(cases[0]);
for (const gridSize of [31, 513, 32.5, 2 ** 32 + 64, NaN, null]) {
  await assert.rejects(() => nfwPosterior(result, edges, { ...config, gridSize }), RangeError);
}
await assert.rejects(() => nfwPosterior(result, edges.slice(1), config), RangeError);
await assert.rejects(() => nfwPosterior(result, [...edges].reverse(), config), RangeError);

const zero = edges.map(() => edges.map(() => 0));
const covariance = edges.map((_, i) => edges.map((_, j) => i === j ? 1.e-12 : 0));
await assert.rejects(() => nfwPosterior({ ...result, covariance }, edges, {
  ...config, intrinsic: zero, lss: zero,
}), /unresolved/);
const large = await nfwPosterior(result, edges, { ...config, gridSize: 512 });
assert.equal(large.weights.length, 512 ** 2);
process.stdout.write(JSON.stringify(await Promise.all(cases.map(evaluate))));
