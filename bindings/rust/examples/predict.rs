// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use cluster_mass_inversion::{Error, Kind, Options, Profile, prepare};

/** Predict a single escape amplitude for a synthetic two-bin profile. */
fn main() -> Result<(), Error> {
    let profile = Profile {
        kind: Kind::Synthetic,
        source: "Two-bin installation example",
        sigma: 34.2,
        fg: 1.0,
        edges: &[0.3, 0.7],
        velocity_radii: &[2.5],
        calibration: [[0.75, 0.85], [0.68, 0.78], [19., 21.], [0.2, 0.4]],
        fixed: false,
        aperture: &[],
        shear: &[[0.1, 0.05]],
        counts: &[[20., 1.]],
        amplitude: &[[900., 100.]],
    };
    let parameters = [0.25, 0.15, 0.001, 1.3, 7., 0.8, 0.72, 20., 0.35];
    let model = prepare(&profile)?;
    let row = model.predict(&parameters, Options::default())?;
    let amplitude = row.last().unwrap();
    assert!((amplitude - 629.627).abs() < 0.001);
    println!("Predicted escape amplitude at 2.5 Mpc/h = {amplitude:.3} km/s");
    Ok(())
}
