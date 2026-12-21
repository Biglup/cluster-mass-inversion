# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Export a calibrated JSON or LENSPROF 1 FITS profile to a new local directory."""
import argparse
import json
from pathlib import Path

from cmi import load, prepare


def export(source, destination):
    """Validate once, keeping source, units and calibration mode with the numeric buffer."""
    data = load(source)
    prepare(data)
    channels = ("aperture", "shear", "counts", "amplitude")
    pairs = [pair for key in channels for pair in data[key]]
    rows = [
        [len(data["edges"]), len(data["aperture"]), len(data["velocity_radii"]),
         data["sigma"], data["fg"]],
        data["edges"],
        [value for pair in data["calibration"] for value in pair],
        [value for value, _ in pairs],
        [error for _, error in pairs],
        data["velocity_radii"],
    ]
    compact = "".join(" ".join(format(value, ".17g") for value in row) + "\n" for row in rows)
    document = json.dumps(data, allow_nan=False, indent=2) + "\n"
    destination.mkdir(mode=0o700, parents=True, exist_ok=False)
    (destination / "profile.json").write_text(document, encoding="utf-8")
    (destination / "profile.txt").write_text(compact, encoding="utf-8")
    print("fixed =", json.dumps(data.get("fixed", False)), "kind =", data["kind"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path, help="new directory for profile.json and profile.txt")
    args = parser.parse_args()
    export(args.source, args.destination)
