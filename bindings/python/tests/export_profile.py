# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check numeric interchange against both input formats and native predictions."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import cmi
from cmi._native import ffi, lib

ROOT = Path(__file__).resolve().parents[3]
with TemporaryDirectory() as folder:
    for name in ("weak", "full"):
        expected = cmi.load(ROOT / "testdata" / (name + ".json"))
        for suffix in (".json", ".fits"):
            source = ROOT / "testdata" / (name + suffix)
            output = Path(folder) / source.name
            subprocess.run([sys.executable, ROOT / "examples/export_profile.py", source, output],
                           env=os.environ, check=True)
            data = cmi.load(output / "profile.json")
            assert data.get("fixed", False) == expected.get("fixed", False)
            assert data["source"] == expected["source"] and data["kind"] == expected["kind"]
            reference = cmi.prepare(expected)
            compact = np.fromstring((output / "profile.txt").read_text(), sep=" ")
            buffer = np.zeros(lib.CMI_MAX_INPUT)
            buffer[:len(compact)] = compact
            length = ffi.new("int *")
            assert lib.cmi_prepare(ffi.from_buffer("double[]", buffer), len(compact),
                                   len(buffer), length) == lib.CMI_OK
            np.testing.assert_allclose(buffer[:length[0]], reference, atol=1e-12, rtol=1e-12)
            np.testing.assert_allclose(cmi.prepare(data), reference, atol=1e-12, rtol=1e-12)
