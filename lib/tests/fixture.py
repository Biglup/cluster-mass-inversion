# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Convert the same unprocessed JSON profile used in the bindings to C literals."""
from pathlib import Path
import json
import sys

root = Path(__file__).resolve().parents[2] / 'testdata'
data = json.loads((root / 'weak.json').read_text())
expected = json.loads((root / 'manifest.json').read_text())['forward']
rows = sum((data[k] for k in ('aperture', 'shear', 'counts', 'amplitude')), [])
obs, sd = zip(*rows)
compact = [
    len(data['edges']),
    len(data['aperture']),
    len(data['velocity_radii']), data['sigma'], data['fg'], *data['edges'],
    *sum(data['calibration'], []), *obs, *sd, *data['velocity_radii']
]


def array(name, values):
    return 'static const double ' + name + '[] = {\n' + ',\n'.join(float(v).hex()
                                                                   for v in values) + '\n};\n'


Path(sys.argv[1]).write_text(
    array('compact', compact) + array('parameters', expected['parameters']) +
    array('expected', expected['row']))
