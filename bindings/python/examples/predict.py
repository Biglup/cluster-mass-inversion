# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Predict one synthetic velocity amplitude using the installed package."""
from math import isclose

from cmi import predict

profile = {
    "kind": "synthetic",
    "source": "Two-bin installation example",
    "sigma": 34.2,
    "fg": 1.0,
    "edges": [0.3, 0.7],
    "velocity_radii": [2.5],
    "calibration": [[0.75, 0.85], [0.68, 0.78], [19, 21], [0.2, 0.4]],
    "aperture": [],
    "shear": [[0.1, 0.05]],
    "counts": [[20, 1]],
    "amplitude": [[900, 100]],
}

parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35]
row = predict(profile, parameters)
assert isclose(row[-1], 629.627, abs_tol=0.001)
print(f"Predicted escape amplitude at 2.5 Mpc/h = {row[-1]:.3f} km/s")
