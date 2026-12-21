/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import assert from 'assert';
import fs from 'fs';
import { intrinsicCovariance, lssCovariance } from '@biglup/cluster-mass-inversion';

if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');

const { single, pair, kappa } = JSON.parse(fs.readFileSync(0, 'utf8'));
const { theta, ell, power } = single;
const inner = {
  innerBins: pair.inner_bins,
  innerPower: pair.inner_power,
  crossPower: pair.cross_power,
};

for (const options of [
  { ...inner, innerBins: 0 }, { ...inner, innerBins: 1.5 }, { ...inner, innerBins: theta.length },
  { ...inner, innerPower: [] }, { ...inner, crossPower: power.map((x) => 3 * x) },
  { ...inner, crossPower: undefined },
]) {
  await assert.rejects(() => lssCovariance(theta, ell, power, options), RangeError);
}
await assert.rejects(() => lssCovariance(theta, ell, power.slice(1)), RangeError);
await assert.rejects(() => lssCovariance(theta, ell.toString(), power), RangeError);
await assert.rejects(() => lssCovariance(theta, [...ell].reverse(), power), RangeError);
await assert.rejects(() => lssCovariance([.01, .01001], ell, power), RangeError);
await assert.rejects(() => intrinsicCovariance(kappa, -.1), RangeError);
await assert.rejects(() => intrinsicCovariance(kappa, '.2'), RangeError);
await assert.rejects(() => intrinsicCovariance([NaN], .2), RangeError);

process.stdout.write(JSON.stringify({
  single: await lssCovariance(theta, ell, power),
  pair: await lssCovariance(theta, ell, power, inner),
  intrinsic: await intrinsicCovariance(Float64Array.from(kappa), .2),
}));
