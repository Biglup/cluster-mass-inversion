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

truth = json.loads((DATA / 'weak-truth.json').read_text())['kappa']
errors = json.loads((DATA / 'manifest.json').read_text())['eq40']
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
    let truth = &{truth};
    use cluster_mass_inversion::{{FitOptions, score}};
    let baseline = model.fit(FitOptions::default()).unwrap();
    let joint = model.fit(FitOptions {{ velocities:true, keep_draws:true,
        mass_radii: Some(&[0.1, 0.3, 3.]), ..Default::default() }}).unwrap();
    // Use the shared Python and WebAssembly tolerance for the pre-migration fixture.
    let lens_score = score(&baseline,truth).unwrap();
    let joint_score = score(&joint,truth).unwrap();
    println!("Eq40 {{lens_score:?}} {{joint_score:?}}");
    assert!((lens_score.0 - {errors["lensing"]}).abs() < 0.015);
    assert!((joint_score.0 - {errors["joint"]}).abs() < 0.015);
    let draws = joint.draws.as_ref().unwrap();
    for i in 0..truth.len() {{
        let mean = draws.chunks_exact(joint.width).map(|r|r[i]).sum::<f64>()/4000.;
        let variance = draws.chunks_exact(joint.width).map(|r|(r[i]-mean).powi(2)).sum::<f64>()/3999.;
        assert!((joint.density[i].sd-variance.sqrt()).abs()<1e-12);
        assert!((joint.covariance[i*truth.len()+i]-variance).abs()<1e-12);
    }}
    assert_eq!(joint.draws.as_ref().unwrap().len(),4000*joint.width);
    assert_eq!(joint.parameters,14);
    assert_eq!(joint.rhat.len(),14);
    assert_eq!(joint.bulk_ess.len(),14);
    assert!(joint.bulk_ess.iter().all(|&x|x>0. && x<=4000.));
    println!("Rank diagnostics {{}} {{}}",joint.rhat.iter().copied().fold(0.,f64::max),
        joint.bulk_ess.iter().copied().fold(4000.,f64::min));
    assert_eq!(joint.covariance.len(),121);
    assert_eq!(joint.mass_bands.unwrap().quantiles.len(),3);
    let offset = truth.len()*2+7;
    let drops = draws.chunks_exact(joint.width)
        .filter(|r|r[offset..offset+profile.velocity_radii.len()].windows(2).any(|p|p[1]-p[0] < -1e-9)).count();
    assert_eq!(joint.velocity_diagnostics.unwrap().any_drop_fraction,drops as f64/4000.);
    assert!(model.fit(FitOptions {{physical_only:true,..Default::default()}}).is_err());
    let control = model.fit(FitOptions {{velocities:true, exact_annuli:true,
        fixed_depletion:true, physical_only:true,..Default::default()}}).unwrap();
    assert_eq!(control.parameters,13);
    assert_eq!(control.depletion.unwrap().center,7.);
    assert!(control.draws.is_none());
    assert!(model.fit(FitOptions {{velocities:true, mass_radii:Some(&[2.,1.]),..Default::default()}}).is_err());
    let row = model.predict(&{forward['parameters']}, Options::default()).unwrap();
    assert_eq!(row.len(), expected.len());
    for (i, (value, reference)) in row.iter().zip(expected).enumerate() {{
        assert!((value - reference).abs() <= 1e-9 + 1e-9 * reference.abs(),
                "column {{i}}: {{value}} vs {{reference}}");
    }}
}}
""")
