"""Run after installation, from a clean environment."""
import json
from pathlib import Path
import numpy as np
from cmi import fit, load, prepare, score

root = Path(__file__).resolve().parents[3] / 'testdata'
truth = json.loads((root / 'truth.json').read_text())
profile = load(root / 'weak.json')
lens = fit(profile, velocities=False)
joint = fit(root / 'weak.fits', keep_draws=True)
np.testing.assert_allclose(prepare(profile), prepare(load(root / 'weak.fits')), rtol=1e-12)
for result, reference in [(lens, 0.34309403757), (joint, 0.33429538187)]:
    delta, width = score(result, truth)
    print(len(result['names']), 'parameters, Eq. 40', delta, width, 'max R-hat',
          max(result['rhat']))
    if abs(delta - reference) > .015:
        raise AssertionError('Inspect sampling or platform difference')
assert joint['draws'].shape == (4, 1000, 14)
assert fit(root / 'full.fits')['covariance'].shape == (22, 22)
try:
    prepare(dict(profile, covariance=[[1]]))
except ValueError:
    pass
else:
    raise AssertionError('Unsupported covariance was silently accepted')
from cmi import predict

ref = json.loads((root / 'manifest.json').read_text())['forward']
np.testing.assert_allclose(predict(profile, ref['parameters']), ref['row'], atol=1e-9, rtol=1e-9)
for invalid in (dict(profile, sigma=0), dict(profile, velocity_radii=[3.] * 10)):
    try:
        prepare(invalid)
    except ValueError:
        continue
    raise AssertionError('Invalid compact profile accepted')
