/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

import fs from 'fs';
import assert from 'assert';
import { createRequire } from 'module';
import { pathToFileURL } from 'url';
import {
  calibrate, composeCovariance, distances, fit, fitNfw, nfwKappa, nfwProfile, predict, score, velocityError,
} from '@biglup/cluster-mass-inversion';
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
  assert.deepStrictEqual(await predict(profile, parameters, true, { exactAnnuli: undefined }), discrete);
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
  const hidden = Object.defineProperty({}, 'exactAnnuli', { value: 1 });
  await assert.rejects(() => predict(profile, parameters, true, hidden), TypeError);
  await assert.rejects(() => predict(profile, parameters, true, Object.create({ exactAnnuli: 1 })), TypeError);
  await assert.rejects(() => predict(profile, parameters.slice(1)));
  await assert.rejects(() => predict(profile, parameters, 'false'));
  await assert.rejects(() => predict(profile, parameters, 1));
  await assert.rejects(() => predict(profile, parameters, true, { physicalOnly: true }));
  await assert.rejects(() => predict(profile, [parameters]));
  await assert.rejects(() => predict(profile, Array(parameters.length)));
  await assert.rejects(() => predict(profile, [true, ...parameters.slice(1)]));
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
  assert.deepStrictEqual(score(result, truth), [delta, uncertainty]);
  assert(Math.abs(delta - error) < 0.015);
  assert(Math.abs(uncertainty - width) < 0.015);
  console.log(label, 'Eq. 40', delta, uncertainty);
}

/** Reject inconsistent convergence estimates and standard errors. */
function invalidScores() {
  const bin = { center: 1, sd: 0.1 };
  const result = { density: [bin, bin] };
  assert.deepStrictEqual(score(result, [1, 1]), [0, 0.1]);
  for (const truth of [[1], [0, 0], [-1, 1], [NaN, 1], [true, 1], [[1, 1]]]) {
    assert.throws(() => score(result, truth));
  }
  for (const invalid of [{ sd: -1 }, { sd: NaN }, { sd: false }, { center: Infinity }]) {
    assert.throws(() => score({ density: [bin, { ...bin, ...invalid }] }, [1, 1]));
  }
}

/** Check degenerate and nearly constant columns in the installed estimator. */
async function diagnostics() {
  const entry = createRequire(import.meta.url).resolve('@biglup/cluster-mass-inversion');
  const { summarize, sampleCovariance } = await import(new URL('diagnostics.js', pathToFileURL(entry)));
  for (const value of [3, 0.1]) {
    const series = new Float64Array(4000).fill(value);
    const estimate = summarize(series, 1, 0);
    assert.strictEqual(estimate.split, null);
    assert.strictEqual(estimate.sd, 0);
    assert.strictEqual(sampleCovariance(series, 1, 1)[0][0], 0);
    series[0] += 1;
    assert.strictEqual(summarize(series, 1, 0).split, null);
  }
  for (const scale of [1, 10]) {
    const values = Float64Array.from({ length: 4000 }, (_, i) => scale * (i % 5 ? 1 : 3));
    assert.strictEqual(summarize(values, 1, 0).center, scale);
  }
  const shifted = Float64Array.from({ length: 4000 }, (_, i) => 1e12 + i % 2);
  const variance = 1000 / 3999;
  assert.strictEqual(sampleCovariance(shifted, 1, 1)[0][0], variance);
  assert.strictEqual(summarize(shifted, 1, 0).sd, Math.sqrt(variance));
}

/** A very precise aperture can freeze an active density at three. */
async function frozen() {
  const profile = {
    kind: 'synthetic', source: 'concentrated likelihood', sigma: 34.2, fg: 1,
    edges: [0.01, 0.3, 0.7], velocity_radii: [2.5],
    calibration: [[0.75, 0.85], [0.68, 0.78], [19, 21], [0.2, 0.4]],
    aperture: [[Math.PI * 34.2 * (0.01 * 0.01 * 3), 1e-17]],
    shear: [[0.1, 0.05]], counts: [[20, 1]], amplitude: [[900, 100]],
  };
  await assert.rejects(() => fit(profile), /constant sampled parameter/);
}

/** Check that only the dynamical branch uses the selected controls. */
async function controls(profile, truth, discrete) {
  const invalid = [
    { keepDraws: 1 }, { fixedDepletion: 1 }, { physicalOnly: 'false' }, { unknown: true }, { unknown: undefined },
    Object.create({ physicalOnly: 'false' }), Object.defineProperty({}, 'fixedDepletion', { value: 1 }),
  ];
  for (const options of invalid) {
    await assert.rejects(() => fit(profile, undefined, options), TypeError);
  }
  const control = await fit(profile, undefined, { physicalOnly: true });
  assert.deepStrictEqual(control.lens, discrete.lens);
  assert.strictEqual(control.joint.parameters, discrete.joint.parameters);
  assert.strictEqual(control.joint.sphere.length, profile.velocity_radii.length);
  assert.notDeepStrictEqual(control.joint.density, discrete.joint.density);
  scores('dynamical support', control.joint, truth, 0.343356, 0.291169);
  const changed = { ...profile, amplitude: profile.amplitude.map(() => [100, 1]) };
  const repeated = await fit(changed, undefined, {
    physicalOnly: true, fixedDepletion: undefined, exactAnnuli: undefined,
  });
  assert.deepStrictEqual(repeated.joint, control.joint);

  const fixed = await fit(profile, undefined, { fixedDepletion: true });
  assert.deepStrictEqual(fixed.lens, discrete.lens);
  assert.strictEqual(fixed.joint.parameters, discrete.joint.parameters - 1);
  assert.deepStrictEqual(fixed.joint.F, { center: 7, sd: 0, lo: 7, hi: 7, split: null });
  assert(Number.isFinite(fixed.joint.maxSplit));
}

/** Check the callback sequence and both fit branches with the opt-in convention. */
async function annuli(profile, truth, discrete) {
  const progress = [];
  const exact = await fit(profile, (done) => progress.push(done), { exactAnnuli: true, keepDraws: true });
  assert.deepStrictEqual(progress, [1, 2, 3, 4, 5, 6, 7, 8]);
  for (const key of ['lens', 'joint']) {
    assert.strictEqual(discrete[key].draws, undefined);
    const { width, draws, density } = exact[key];
    assert.strictEqual(draws.length, width * 4000);
    const series = draws.filter((_, i) => i % width === 0);
    const mean = series.reduce((s, x) => s + x, 0) / series.length;
    const variance = series.reduce((s, x) => s + (x - mean) ** 2, 0) / (series.length - 1);
    assert(Math.abs(density[0].sd - Math.sqrt(variance)) < 1e-12);
    assert.notDeepStrictEqual(exact[key].density, discrete[key].density);
    assert.strictEqual(exact[key].parameters, discrete[key].parameters);
    assert.strictEqual(exact[key].predicted.length, discrete[key].predicted.length);
    assert(Number.isFinite(exact[key].maxSplit));
  }
  scores('exact lensing', exact.lens, truth, 0.3434211113, 0.2913562407);
  scores('exact joint', exact.joint, truth, 0.3357252218, 0.2858083561);
  await assert.rejects(() => fit(profile, undefined, { exactAnnuli: 1 }));
}

/** Construct a diagonal covariance plus a shared variance. */
function matrix(size, diagonal, shared = 0) {
  return Array.from({ length: size }, (_, i) =>
    Array.from({ length: size }, (_, j) => shared + (i === j ? diagonal : 0)),
  );
}

/** Compare a spherical normalization, independent projected means and a correlated SciPy fit. */
async function halos() {
  const geometry = { rhoCritical: 0.004, sigmaCritical: 35 };
  const edges = [0.08, 0.2, 0.4, 0.8, 1.5, 3];
  const radius = Math.cbrt(3 * 16 / (800 * Math.PI * geometry.rhoCritical));
  const profile = await nfwProfile(radius, 16, 3.5, geometry);
  assert(Math.abs(profile.radius_200c - radius) < 1e-13);
  assert(Math.abs(profile.scale_radius - radius / 3.5) < 1e-13);
  assert(Math.abs(profile.enclosed_mass - 16) < 1e-12);
  const volume = 4 * Math.PI * profile.scale_radius ** 3 * 3.5 * 4.5 ** 2;
  assert(Math.abs(profile.density * volume * (Math.log(4.5) - 3.5 / 4.5) - 16) < 1e-12);
  const truth = [
    0.8775069986725377, 0.46134379738534675, 0.2410259695706349,
    0.10947537753484493, 0.04396203081117854, 0.014865458269978477,
  ];
  const kappa = await nfwKappa(edges, 16, 3.5, geometry);
  truth.forEach((value, i) => assert(Math.abs(value - kappa[i]) < 1e-12));
  const options = { ...geometry, lss: matrix(6, 0, 2e-7), intrinsic: matrix(6, 0) };
  const covariance = matrix(6, 1e-6);
  const recovered = await fitNfw({ kappa, covariance }, edges, options);
  assert(Math.abs(recovered.mass_200c - 16) < 1e-6);
  assert(Math.abs(recovered.concentration_200c - 3.5) < 1e-7);
  assert(Math.abs(recovered.radius_200c - radius) < 1e-7);
  assert(recovered.chi2 < 1e-12);
  assert.strictEqual(recovered.dof, 4);
  assert(recovered.evaluations > 0);
  assert.deepStrictEqual(recovered.active_bounds, [0, 0]);
  assert.deepStrictEqual(recovered.covariance, matrix(6, 1e-6, 2e-7));
  const noise = [0.001, -0.002, 0.001, 0.002, -0.001, 0.001];
  const observed = truth.map((value, i) => value + noise[i]);
  const noisy = await fitNfw({ kappa: observed, covariance }, edges, options);
  assert(Math.abs(noisy.mass_200c - 15.9767775788) < 1e-5);
  assert(Math.abs(noisy.concentration_200c - 3.5043498016) < 1e-5);
  assert(Math.abs(noisy.chi2 - 11.5539505238) < 1e-7);
  assert(Math.abs(noisy.whitened_residuals[1] + 1.85694817) < 1e-5);
  assert(Math.abs(noisy.kappa[5] - 0.01483601) < 1e-7);
  assert.deepStrictEqual(covariance, matrix(6, 1e-6));
  await assert.rejects(() => nfwProfile(0, 16, 3.5, geometry));
  await assert.rejects(() => nfwProfile(radius, '16', 3.5, geometry));
  await assert.rejects(() => nfwKappa([1, 1], 16, 3.5, geometry));
  await assert.rejects(() => nfwKappa([1, NaN], 16, 3.5, geometry));
  await assert.rejects(() => nfwKappa(edges, 16, 3.5, { rhoCritical: 0.004 }));
  await assert.rejects(() => fitNfw({ kappa, covariance: matrix(6, 0) }, edges, options));
  await assert.rejects(() => fitNfw({ kappa, covariance }, edges.slice(1), options));
  await assert.rejects(() => fitNfw({ kappa, covariance }, edges.slice(0, 2), options));
}

/** Verify signed correlations and reject incomplete, invalid or ambiguous covariance inputs. */
async function composition() {
  const data = {
    kappa: [0.5, 0.25],
    names: ['kappa_0', 'kappa_1', 'kappa_ext'],
    covariance: [[4, 1, 0], [1, 2, 0], [0, 0, 1]],
  };
  const lss = [[1, -2], [-2, 4]];
  const intrinsic = matrix(2, 1);
  const options = { lss, intrinsic };
  assert.deepStrictEqual(await composeCovariance(data, options), [[6, -1], [-1, 7]]);
  for (const invalid of [
    undefined, [[1]], [[1, 0], [0]], [[1, 0], Array(2)], [[1, 1], [0, 1]],
    [[1, 2], [2, 1]], [[NaN, 0], [0, 1]], [['1', 0], [0, 1]],
  ]) {
    await assert.rejects(() => composeCovariance(data, { lss, intrinsic: invalid }));
    await assert.rejects(() => composeCovariance(data, { lss: invalid, intrinsic }));
  }
  for (const invalid of [
    { names: undefined }, { names: data.names.slice().reverse() },
    { names: ['kappa_0', 'kappa_1', 'kappa_2'] }, { covariance: matrix(72, 1) },
    { kappa: [0.5, 6] }, { kappa: [0.5, NaN] }, { covariance: undefined },
  ]) {
    await assert.rejects(() => composeCovariance({ ...data, ...invalid }, options));
  }
}

/** Exercise all 71 statistical rows and both 64-bin scatter terms through the fit. */
async function haloCapacity() {
  const edges = Array.from({ length: 64 }, (_, i) => (i + 1) / 16);
  const geometry = { rhoCritical: 0.004, sigmaCritical: 35 };
  const options = { ...geometry, lss: matrix(64, 2e-6), intrinsic: matrix(64, 3e-6) };
  const kappa = await nfwKappa(edges, 16, 3.5, geometry);
  const names = Array.from({ length: 71 }, (_, i) => (i < 64 ? 'kappa_' : 'extra_') + i);
  const data = { kappa, covariance: matrix(71, 1e-6), names };
  const recovered = await fitNfw(data, edges, options);
  assert.strictEqual(recovered.dof, 62);
  assert.strictEqual(recovered.whitened_residuals.length, 64);
  assert(Math.abs(recovered.covariance[63][63] - 6e-6) < 1e-18);
  assert(Math.abs(recovered.mass_200c - 16) < 1e-6);
  assert(Math.abs(recovered.kappa[63] - kappa[63]) < 1e-8);
  await assert.rejects(() => fitNfw(data, [...edges, 5], options));
  await assert.rejects(() => composeCovariance({ ...data, kappa: Array(65).fill(1) }, options));
  const many = Array.from({ length: 8192 }, (_, i) => (i + 1) / 8192);
  assert.strictEqual((await nfwKappa(many, 16, 3.5, geometry)).length, many.length);
  await assert.rejects(() => nfwKappa([...many, 2], 16, 3.5, geometry));
}

/** Use both measured convergence blocks directly and compare with their marginal spreads. */
async function invertedHalo(profile, result) {
  const bins = profile.edges.length;
  const options = {
    rhoCritical: 0.004, sigmaCritical: profile.sigma,
    lss: matrix(bins, 0, 1e-6), intrinsic: matrix(bins, 2e-6),
  };
  for (const fit of [result.lens, result.joint]) {
    fit.density.forEach((bin, i) => assert(Math.abs(bin.sd ** 2 - fit.covariance[i][i]) < 1e-14));
    assert(fit.covariance[0][1] < 0);
    const halo = await fitNfw(fit, profile.edges, options);
    assert.strictEqual(halo.covariance[0][1], fit.covariance[0][1] + 1e-6);
    assert(Number.isFinite(halo.chi2));
    await assert.rejects(() => fitNfw({ ...fit, covariance: undefined }, profile.edges, options));
  }
}

/** Check installed exports, default fits and malformed inputs. */
async function main() {
  await cosmology();
  await halos();
  await composition();
  await haloCapacity();
  projection();
  invalidScores();
  await diagnostics();
  await frozen();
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
      assert.strictEqual(result.joint.rhat.length, result.joint.parameters);
      assert.strictEqual(result.joint.bulkEss.length, result.joint.parameters);
      assert(result.joint.bulkEss.every(value => value > 0 && value <= 4000));
      console.log('Rank diagnostics', Math.max(...result.joint.rhat), Math.min(...result.joint.bulkEss));
      await invertedHalo(weak, result);
      await annuli(weak, truth, result);
      await controls(weak, truth, result);
    }
  }
}

main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
