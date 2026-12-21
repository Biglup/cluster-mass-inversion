// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use cluster_mass_inversion::{Error, Kind, Options, Profile, distances, prepare};

const PARAMETERS: [f64; 9] = [1., 0., 0.015, 1., 7., 0.8, 0.72, 20., 0.35];

/** Two velocity samples bracket a bin edge with negative enclosed mass. */
fn profile() -> Profile<'static> {
    Profile {
        kind: Kind::Synthetic,
        source: "Two-bin signed mass example",
        sigma: 34.2,
        fg: 1.0,
        edges: &[0.3, 3.],
        velocity_radii: &[2.5, 4.],
        calibration: [[0.75, 0.85], [0.68, 0.78], [19., 21.], [0.2, 0.4]],
        fixed: false,
        aperture: &[],
        shear: &[[0.1, 0.05]],
        counts: &[[20., 1.]],
        amplitude: &[[900., 100.], [800., 100.]],
    }
}

/** Preserve signed values and the direction of each shell difference. */
#[test]
fn signed_masses() {
    let model = prepare(&profile()).unwrap();
    let row = model.predict(&PARAMETERS, Options::default()).unwrap();
    let result = model.spherical_mass(&PARAMETERS, &[2.5, 3., 4.]).unwrap();
    let expected = [6.9071588144801055, -0.8016786312331844, 5.4515428322067505];
    let mass = result.mass;
    assert_eq!(mass.len(), expected.len());
    for (value, reference) in mass.iter().zip(expected) {
        assert!((value - reference).abs() < 1e-11);
    }
    assert_eq!(result.shell_mass, [mass[1] - mass[0], mass[2] - mass[1]]);
    assert_eq!(row[11..13], [mass[0], mass[2]]);
    let single = model.spherical_mass(&PARAMETERS, &[3.]).unwrap();
    assert_eq!(single.mass, [mass[1]]);
    assert!(single.shell_mass.is_empty());
}

/** Lensing alone zeros both velocity blocks and accepts the exact-area estimator. */
#[test]
fn lensing_only() {
    let model = prepare(&profile()).unwrap();
    let mut parameters = PARAMETERS;
    parameters[1] = 0.1;
    let options = Options {
        velocities: false,
        exact_annuli: true,
    };
    let row = model.predict(&parameters, options).unwrap();
    assert_eq!(row.len(), 17);
    assert_eq!(row[11..13], [0., 0.]);
    assert_eq!(row[15..], [0., 0.]);
    assert_ne!(
        row[13],
        model.predict(&parameters, Options::default()).unwrap()[13]
    );
}

/** Reject empty provenance and inconsistent channel lengths before packing. */
#[test]
fn invalid_profile() {
    let mut input = profile();
    input.source = "  ";
    assert_eq!(prepare(&input).unwrap_err(), Error::MissingSource);
    for input in [
        Profile {
            edges: &[],
            ..profile()
        },
        Profile {
            aperture: &[[1., 1.]],
            ..profile()
        },
        Profile {
            shear: &[],
            ..profile()
        },
        Profile {
            counts: &[],
            ..profile()
        },
        Profile {
            amplitude: &[],
            ..profile()
        },
    ] {
        assert_eq!(prepare(&input).unwrap_err(), Error::Dimensions);
    }
}

/** Propagate domain and workspace failures from native preparation. */
#[test]
fn native_errors() {
    for input in [
        Profile {
            sigma: 0.,
            ..profile()
        },
        Profile {
            edges: &[0.3, 0.3],
            ..profile()
        },
        Profile {
            shear: &[[f64::NAN, 1.]],
            ..profile()
        },
        Profile {
            counts: &[[20., 0.]],
            ..profile()
        },
    ] {
        assert_eq!(prepare(&input).unwrap_err(), Error::Invalid);
    }
    let edges: Vec<_> = (1..=64).map(|i| f64::from(i) / 10.).collect();
    let radii: Vec<_> = (1..=32).map(|i| 2. + f64::from(i) / 10.).collect();
    let large = Profile {
        edges: &edges,
        velocity_radii: &radii,
        shear: &[[0.1, 0.05]; 63],
        counts: &[[20., 1.]; 63],
        amplitude: &[[900., 100.]; 32],
        ..profile()
    };
    assert_eq!(prepare(&large).unwrap_err(), Error::Capacity);
}

/** Discard invalid parameter and radial evaluations without changing the model. */
#[test]
fn invalid_predictions() {
    let model = prepare(&profile()).unwrap();
    let options = Options::default();
    assert_eq!(
        model.predict(&PARAMETERS[..8], options),
        Err(Error::Dimensions)
    );
    let mut invalid = PARAMETERS;
    invalid[3] = 2.;
    assert_eq!(model.predict(&invalid, options), Err(Error::Invalid));
    assert_eq!(
        model.spherical_mass(&PARAMETERS[..8], &[3.]).unwrap_err(),
        Error::Dimensions
    );
    for grid in [&[][..], &[1.; 1025]] {
        assert_eq!(
            model.spherical_mass(&PARAMETERS, grid).unwrap_err(),
            Error::Dimensions
        );
    }
    for grid in [&[1e-8][..], &[20.], &[2., 2.], &[f64::INFINITY]] {
        assert_eq!(
            model.spherical_mass(&PARAMETERS, grid).unwrap_err(),
            Error::Invalid
        );
    }
    assert!(model.predict(&PARAMETERS, options).is_ok());
}

/** Check the analytic distance in a flat universe with zero matter density. */
#[test]
fn geometry() {
    let result = distances(1., 0.).unwrap();
    assert!((result.comoving - 2997.92458).abs() < 1e-9);
    assert_eq!(result.angular_diameter, result.comoving / 2.);
    assert!(result.rho_critical > 0.);
    assert_eq!(distances(-1., 0.3).unwrap_err(), Error::Invalid);
    assert_eq!(distances(1., f64::NAN).unwrap_err(), Error::Invalid);
}
