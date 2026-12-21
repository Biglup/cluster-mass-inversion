# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Write the shared profiles and forward reference as plain rows for Julia."""

import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[3] / "testdata"


def profile(name):
    """Keep measurement and calibration pairs together in input order."""
    data = json.loads((DATA / name).read_text())
    print(data["kind"])
    print(data["source"])
    print(json.dumps(data.get("fixed", False)))
    print(data["sigma"], data["fg"])
    print(*data["edges"])
    print(*data["velocity_radii"])
    for field in ("calibration", "aperture", "shear", "counts", "amplitude"):
        print(*(value for pair in data[field] for value in pair))


profile("weak.json")
profile("full.json")
forward = json.loads((DATA / "manifest.json").read_text())["forward"]
print(*forward["parameters"])
print(*forward["row"])
print(*json.loads((DATA / "weak-truth.json").read_text())["kappa"])
errors = json.loads((DATA / "manifest.json").read_text())["eq40"]
print(errors["lensing"], errors["joint"])
