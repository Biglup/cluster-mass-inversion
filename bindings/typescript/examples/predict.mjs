/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'node:assert/strict';
import { predict } from '@biglup/cluster-mass-inversion';

const profile = {
  kind: 'synthetic',
  source: 'Two-bin installation example',
  sigma: 34.2,
  fg: 1,
  edges: [0.3, 0.7],
  velocity_radii: [2.5],
  calibration: [[0.75, 0.85], [0.68, 0.78], [19, 21], [0.2, 0.4]],
  aperture: [],
  shear: [[0.1, 0.05]],
  counts: [[20, 1]],
  amplitude: [[900, 100]],
};
const parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35];
const row = await predict(profile, parameters);
assert(Math.abs(row.at(-1) - 629.627) < 0.001);
console.log(`Predicted escape amplitude at 2.5 Mpc/h = ${row.at(-1).toFixed(3)} km/s`);
