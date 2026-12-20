"""Run after installation, from a clean environment."""
import json
from pathlib import Path
import numpy as np
from cmi import fit, load, prepare, score
from cmi._native import ffi, lib


def check_abi():
    """Check the installed entry points and the constants used to size caller buffers."""
    for function, count in ((lib.cmi_prepare, 4), (lib.cmi_predict, 7), (lib.cmi_sample, 8)):
        signature = ffi.typeof(function)
        assert signature.result == ffi.typeof('int')
        assert len(signature.args) == count
        assert signature.args[0] == ffi.typeof('double *')
        assert signature.args[-1] == ffi.typeof('int *' if function == lib.cmi_prepare else 'int')
    assert ffi.typeof(lib.cmi_sample).args[3] == ffi.typeof('uint32_t')
    assert (lib.CMI_MAX_INPUT, lib.CMI_MAX_ROW, lib.CMI_KEEP) == (8192, 327, 1000)
    assert lib.cmi_prepare(ffi.NULL, 0, 0, ffi.NULL) == lib.CMI_INVALID


check_abi()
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
