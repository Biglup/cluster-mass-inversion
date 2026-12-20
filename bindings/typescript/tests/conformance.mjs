import fs from 'fs';
import assert from 'assert';
import { calibrate, distances, fit, predict } from '@biglup/cluster-mass-inversion';
if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');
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
async function main() {
  await cosmology();
  const ref = read('manifest.json'),
    weak = read('weak.json'),
    t = read('truth.json');
  const y = await predict(weak, ref.forward.parameters);
  assert.strictEqual(y.length, ref.forward.row.length);
  ref.forward.row.forEach((x, i) => assert(Math.abs(y[i] - x) <= 1e-9 * (1 + Math.abs(x))));
  for (const d of [{ sigma: 0 }, { covariance: [[1]] }, { velocity_radii: Array(10).fill(3) }]) {
    await assert.rejects(() => fit({ ...weak, ...d }));
  }
  for (const entry of ref.examples) {
    const result = await fit(read(entry.file));
    assert.strictEqual(result.joint.parameters, entry.parameters);
    if (entry.file === 'weak.json') {
      for (const [key, r] of [
        ['lensing', result.lens],
        ['joint', result.joint],
      ]) {
        const err =
          r.density.reduce((s, v, i) => s + Math.abs(v.center - t[i]), 0) /
          t.reduce((s, v) => s + v, 0);
        assert(Math.abs(err - ref.eq40[key]) < 0.015);
        console.log(key, 'Eq. 40', err);
      }
    }
  }
}
main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
