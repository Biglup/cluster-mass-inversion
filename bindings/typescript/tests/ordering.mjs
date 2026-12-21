/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'node:assert/strict';
import fs from 'node:fs';
import { fit } from '@biglup/cluster-mass-inversion';

const profiles = JSON.parse(fs.readFileSync(0, 'utf8'));
for (const ordering of [null, false, [], 'off']) {
  await assert.rejects(() => fit(profiles[0], undefined, { ordering }), TypeError);
}

const results = [];
for (const profile of profiles) {
  const modes = {};
  let baseline;
  for (const ordering of ['none', 'outer', 'global']) {
    const { lens, joint } = await fit(profile, undefined, { ordering, massRadii: profile.velocity_radii });
    baseline ??= lens;
    assert.deepEqual(lens, baseline);
    const { density, velocity_diagnostics, mass_bands } = joint;
    modes[ordering] = { centers: density.map((bin) => bin.center), velocity_diagnostics, mass_bands };
  }
  results.push(modes);
}
process.stdout.write(JSON.stringify(results));
