# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare joint prior support and public summaries in the two installed packages."""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from cmi import fit, load, score

_DATA = Path(__file__).resolve().parents[3] / 'testdata'
_MODES = ('none', 'outer', 'global')


def check(profile, truth, wasm):
    """Check jumps before marginalizing and compare diagnostics with the WASM build."""
    edges = np.asarray(profile['edges'])
    sites = profile['velocity_radii']
    for mode in _MODES:
        result = fit(profile, ordering=mode, mass_radii=sites, keep_draws=True)
        samples = result['draws'][:, :, :len(edges) + 1]
        rises = np.diff(samples, axis=2) > 0
        if mode == 'none':
            assert rises[:, :, edges > 2].any()
        else:
            assert not rises[:, :, edges > (2 if mode == 'outer' else 0)].any()
            if mode == 'outer':
                assert rises[:, :, edges <= 2].any()
            assert result['velocity_diagnostics']['any_drop_fraction'] == 0

        reference = wasm[mode]
        np.testing.assert_allclose(result['kappa'], reference['centers'], rtol=1.e-8, atol=1.e-10)
        for key in ('mass_bands', 'velocity_diagnostics'):
            for name, values in result[key].items():
                np.testing.assert_allclose(values, reference[key][name], rtol=1.e-8, atol=1.e-10)
        error = score(result, truth) if truth is not None else 'no reference'
        print(mode, 'Eq 40', error, 'drops', result['velocity_diagnostics']['any_drop_fraction'])


if __name__ == '__main__':
    profiles = [load(_DATA / name) for name in ('weak.json', 'full.json')]
    for invalid in (None, False, [], 'off'):
        with np.testing.assert_raises(ValueError):
            fit(profiles[0], ordering=invalid)
    for mode in ('outer', 'global'):
        with np.testing.assert_raises(ValueError):
            fit(profiles[0], ordering=mode, velocities=False)

    output = subprocess.check_output(['node', sys.argv[1]], input=json.dumps(profiles), text=True)
    results = json.loads(output)
    assert len(results) == len(profiles)
    truths = [load(_DATA / 'weak-truth.json')['kappa'], None]
    for profile, truth, wasm in zip(profiles, truths, results):
        check(profile, truth, wasm)
