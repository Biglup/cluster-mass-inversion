# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare both fits to the same synthetic data. Run after installing the Python package."""
import json
from pathlib import Path
from cmi import load, fit, score

root = Path(__file__).resolve().parents[1] / 'testdata'
profile = load(root / 'weak.json')
truth = json.loads((root / 'truth.json').read_text())
lens = fit(profile, velocities=False)
joint = fit(profile)
print('Lensing and joint profile errors', score(lens, truth)[0], score(joint, truth)[0])
print('Precision ratios', lens['sigma'] / joint['sigma'])
