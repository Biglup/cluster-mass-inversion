/**
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import fs from 'fs';
import assert from 'assert';
import { calibrate, distances, fit, predict, velocityError } from '@biglup/cluster-mass-inversion';
if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');

/** Read shared synthetic data from the consumer tree. */
const read = (name) =>
  JSON.parse(fs.readFileSync(new URL('../../../testdata/' + name, import.meta.url)));

/** Check the packaged WebAssembly against A2261 and an analytic foreground mixture. */
async function cosmology() {
  const lens = await distances(0.225);
  assert(Math.abs(lens.comoving - 638.2151668069) < 1e-9);
  assert(Math.abs(lens.angular_diameter - 520.9919729036) < 1e-9);
  assert(Math.abs(lens.rho_critical - 0.003494020313227) < 1e-14);
  const far = await calibrate(0.225, [20000], [1]);
  assert(Math.abs(far.beta_reference - 0.9343069131105) < 1e-12);
  assert(Math.abs(far.sigma_critical - 34.16251683525) < 1e-10);
  const bins = await calibrate(1, [0, 1, 2], [1, 2, 1], 0, 2);
  assert(Math.abs(bins.beta - 0.125) < 1e-12);
  assert(Math.abs(bins.beta2 - 0.0625) < 1e-12);
  assert(Math.abs(bins.w - 0.25) < 1e-12);
  assert(Math.abs(bins.w2 - 0.25) < 1e-12);
  assert(Math.abs(bins.fg - 4) < 1e-12);
  await assert.rejects(() => distances(NaN));
  await assert.rejects(() => distances(0.2, -1));
  await assert.rejects(() => calibrate(0.2, [1], []));
  await assert.rejects(() => calibrate(0.2, [0.2], [1]));
  await assert.rejects(() => calibrate(0.2, [1], [Infinity]));
  await assert.rejects(() => calibrate(0.2, [1], [-1]));
  const many = Array(4097).fill(1);
  await assert.rejects(() => calibrate(0.2, many, many));
}

/** Require an explicit choice and check the projection term in km/s. */
function projection() {
  assert.strictEqual(velocityError(600, 50, false), 130);
  assert.strictEqual(velocityError(600, 130, true), 130);
  assert.throws(() => velocityError(600, 50));
  assert.throws(() => velocityError(600, 50, 0));
  assert.throws(() => velocityError(600, 0, false));
  assert.throws(() => velocityError(-1, 1, true));
  assert.throws(() => velocityError(NaN, 1, false));
  assert.throws(() => velocityError(600, Infinity, true));
}

/** Compare annular areas and verify that changing the flag preserves the dynamical response. */
async function predictions(profile, reference) {
  const { parameters, row } = reference;
  const discrete = await predict(profile, parameters);
  assert.strictEqual(discrete.length, row.length);
  row.forEach((value, index) => assert(Math.abs(discrete[index] - value) <= 1e-9 * (1 + Math.abs(value))));
  const exact = await predict(profile, parameters, true, { exactAnnuli: true });
  const bins = profile.edges.length;
  const velocities = profile.velocity_radii.length;
  const massStart = parameters.length + bins;
  const shearStart = massStart + velocities;
  assert.deepStrictEqual(exact.slice(massStart, shearStart), discrete.slice(massStart, shearStart));
  assert.deepStrictEqual(exact.slice(-velocities), discrete.slice(-velocities));
  let integral = 0;
  let inner = 0;
  for (const [index, outer] of profile.edges.entries()) {
    const density = parameters[index];
    if (index > 0) {
      const center = (2 / 3) * (outer ** 3 - inner ** 3) / (outer ** 2 - inner ** 2);
      const contrast = (integral - inner ** 2 * density) / center ** 2;
      const efficiency = parameters[bins + 3];
      const shear = efficiency * contrast / (1 - profile.fg * efficiency * density);
      assert(Math.abs(exact[shearStart + index - 1] - shear) < 1e-12);
    }
    integral += (outer ** 2 - inner ** 2) * density;
    assert(Math.abs(exact[parameters.length + index] - Math.PI * profile.sigma * integral) < 1e-12);
    inner = outer;
  }
  await assert.rejects(() => predict(profile, parameters, true, { exactAnnuli: 'false' }));
  await assert.rejects(() => predict(profile, parameters.slice(1)));
}

/** Exercise the largest parameter vector through the packaged WebAssembly bridge. */
async function capacity(profile, parameters) {
  const bins = 64;
  const input = {
    ...profile,
    edges: Array.from({ length: bins }, (_, index) => (index + 1) / bins),
    shear: Array(bins - 1).fill([0, 0.01]),
    counts: Array(bins - 1).fill([20, 1]),
  };
  const vector = [...Array(bins).fill(0.1), ...parameters.slice(profile.edges.length)];
  const row = await predict(input, vector, false, { exactAnnuli: true });
  assert.deepStrictEqual(Array.from(row.slice(0, vector.length)), vector);
  await assert.rejects(() => predict(input, vector.concat(1)));
}

/** Compare both Eq. 40 ratios with the native synthetic regressions. */
function scores(label, result, truth, error, width) {
  const total = truth.reduce((sum, value) => sum + value, 0);
  const delta = result.density.reduce(
    (sum, bin, index) => sum + Math.abs(bin.center - truth[index]), 0,
  ) / total;
  const uncertainty = result.density.reduce((sum, bin) => sum + bin.sd, 0) / total;
  assert(Math.abs(delta - error) < 0.015);
  assert(Math.abs(uncertainty - width) < 0.015);
  console.log(label, 'Eq. 40', delta, uncertainty);
}

/** Check the callback sequence and both fit branches with the opt-in convention. */
async function annuli(profile, truth, discrete) {
  const progress = [];
  const exact = await fit(profile, (done) => progress.push(done), { exactAnnuli: true });
  assert.deepStrictEqual(progress, [1, 2, 3, 4, 5, 6, 7, 8]);
  for (const key of ['lens', 'joint']) {
    assert.notDeepStrictEqual(exact[key].density, discrete[key].density);
    assert.strictEqual(exact[key].parameters, discrete[key].parameters);
    assert.strictEqual(exact[key].predicted.length, discrete[key].predicted.length);
    assert(Number.isFinite(exact[key].maxSplit));
  }
  scores('exact lensing', exact.lens, truth, 0.3434211113, 0.2913562407);
  scores('exact joint', exact.joint, truth, 0.3357252218, 0.2858083561);
  await assert.rejects(() => fit(profile, undefined, { exactAnnuli: 1 }));
}

/** Check installed exports, default fits and malformed inputs. */
async function main() {
  await cosmology();
  projection();
  const reference = read('manifest.json');
  const weak = read('weak.json');
  const truth = read('truth.json');
  await predictions(weak, reference.forward);
  await capacity(weak, reference.forward.parameters);
  for (const invalid of [{ sigma: 0 }, { covariance: [[1]] }, { velocity_radii: Array(10).fill(3) }]) {
    await assert.rejects(() => fit({ ...weak, ...invalid }));
  }
  for (const entry of reference.examples) {
    const result = await fit(read(entry.file));
    assert.strictEqual(result.joint.parameters, entry.parameters);
    if (entry.file === 'weak.json') {
      scores('lensing', result.lens, truth, reference.eq40.lensing, 0.2887082207);
      scores('joint', result.joint, truth, reference.eq40.joint, 0.2855113546);
      await annuli(weak, truth, result);
    }
  }
}

main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
