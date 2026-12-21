# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Convert the shared synthetic profile and reference row to a Rust integration test."""

import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[3] / 'testdata'
profile = json.loads((DATA / 'weak.json').read_text(), parse_int=float)
forward = json.loads((DATA / 'manifest.json').read_text(), parse_int=float)['forward']
assert profile['kind'] == 'synthetic'

print(f"""
use cluster_mass_inversion::{{prepare, Kind, Options, Profile}};

/** Compare every value of the weak forward prediction at the shared tolerances. */
#[test]
fn weak_prediction() {{
    let profile = Profile {{
        kind: Kind::Synthetic,
        source: {json.dumps(profile['source'])},
        sigma: {profile['sigma']},
        fg: {profile['fg']},
        edges: &{profile['edges']},
        velocity_radii: &{profile['velocity_radii']},
        calibration: {profile['calibration']},
        fixed: {json.dumps(profile['fixed'])},
        aperture: &{profile['aperture']},
        shear: &{profile['shear']},
        counts: &{profile['counts']},
        amplitude: &{profile['amplitude']},
    }};
    let expected: &[f64] = &{forward['row']};
    let model = prepare(&profile).unwrap();
    let row = model.predict(&{forward['parameters']}, Options::default()).unwrap();
    assert_eq!(row.len(), expected.len());
    for (i, (value, reference)) in row.iter().zip(expected).enumerate() {{
        assert!((value - reference).abs() <= 1e-9 + 1e-9 * reference.abs(),
                "column {{i}}: {{value}} vs {{reference}}");
    }}
}}
""")
