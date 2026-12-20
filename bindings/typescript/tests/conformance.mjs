import fs from 'fs';
import assert from 'assert';
import { fit, predict } from '@biglup/cluster-mass-inversion';
if (!globalThis.atob) globalThis.atob = (s) => Buffer.from(s, 'base64').toString('binary');
const read = (name) =>
  JSON.parse(fs.readFileSync(new URL('../../../testdata/' + name, import.meta.url)));
async function main() {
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
