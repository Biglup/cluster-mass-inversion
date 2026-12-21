/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'assert';
import fs from 'fs';
import { fit, sphericalMass } from '@biglup/cluster-mass-inversion';

if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');

const { points, cases, invalid } = JSON.parse(fs.readFileSync(0, 'utf8'));
const { profile, parameters } = points[0];

for (const grid of [...invalid, [NaN], [Infinity], Array(1)]) {
  await assert.rejects(() => sphericalMass(profile, parameters, grid), RangeError);
  await assert.rejects(() => fit(profile, undefined, { massRadii: grid }), RangeError);
}
for (const values of [parameters.slice(1), [parameters], [-1, ...parameters.slice(1)]]) {
  await assert.rejects(() => sphericalMass(profile, values, [3]), RangeError);
}

/** Exercise typed grids and preserve the fitted velocity-site summaries. */
async function posterior({ profile, radii }) {
  const massRadii = Float64Array.from(radii);
  const { lens, joint } = await fit(profile, undefined, { massRadii });
  assert.strictEqual(lens.mass_bands, null);
  assert.strictEqual(lens.velocity_diagnostics, null);
  const { mass_bands, velocity_diagnostics } = joint;

  for (const [index, estimate] of joint.sphere.entries()) {
    const [lo, , hi] = velocity_diagnostics.quantiles[index];
    assert.strictEqual(estimate.lo, lo);
    assert.strictEqual(estimate.hi, hi);
  }
  return { mass_bands, velocity_diagnostics };
}

const results = { points: [], cases: [] };
for (const { profile, parameters, radii } of points) {
  results.points.push(await sphericalMass(profile, parameters, radii));
}
for (const entry of cases) results.cases.push(await posterior(entry));
process.stdout.write(JSON.stringify(results));
