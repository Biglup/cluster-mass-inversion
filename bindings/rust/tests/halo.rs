// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use cluster_mass_inversion::*;

#[test]
fn calibration_and_errors() {
    let c = calibrate(0.225, &[0.1, 1., 2.], &[1., 2., 1.], 0.3089, 20000.).unwrap();
    assert!(c.fg > 1. && c.sigma_critical > 0.);
    assert!(calibrate(0.2, &[1.], &[], 0.3, 20000.).is_err());
    assert_eq!(
        velocity_error(500., 100., false).unwrap(),
        100_f64.hypot(100.)
    );
    assert!(velocity_error(500., -1., true).is_err());
    assert!(prepare_compact(&[0.; 10], false).is_err());
}

#[test]
fn covariance_and_posterior() {
    let g = Geometry {
        rho_critical: 0.004,
        sigma_critical: 35.,
    };
    let edges = [0.1, 0.3, 0.7, 1.4];
    let k = nfw_kappa(&edges, 16., 3.5, g).unwrap();
    let intrinsic = intrinsic_covariance(&k, 0.05).unwrap();
    let power = [1e-10, 2e-10, 1e-10];
    let angles = [0.0001, 0.0003, 0.0007, 0.0014];
    let ell = [10., 100., 1000.];
    let lss = lss_covariance(&angles, &ell, &power, None).unwrap();
    let split = lss_covariance(
        &angles,
        &ell,
        &power,
        Some(InnerSpectrum {
            bins: 2,
            power: &power,
            cross: &power,
        }),
    )
    .unwrap();
    assert_eq!(split, lss);
    let mut stat = [0.0002; 16];
    for i in 0..4 {
        stat[5 * i] += 0.004;
    }
    let cov = compose_covariance(&stat, &lss, &intrinsic).unwrap();
    assert!((cov[0] - stat[0] - lss[0] - intrinsic[0]).abs() < 1e-14);
    let fit = fit_nfw(&edges, &k, &cov, g).unwrap();
    assert!((fit.mass_200c - 16.).abs() < 1e-4 && (fit.concentration_200c - 3.5).abs() < 1e-4);
    let sphere = nfw_profile(fit.radius_200c, 16., 3.5, g.rho_critical).unwrap();
    assert!((sphere.enclosed_mass - 16.).abs() < 1e-4);
    let p = nfw_posterior(&edges, &k, &cov, g, 96).unwrap();
    assert!((p.weights.iter().sum::<f64>() - 1.).abs() < 1e-10);
    assert!(p.mass_500c[1] < p.mass_200c[1] && p.mass_500c[1] > 0.);
    assert!(p.projected_mass[3][1] > p.enclosed_mass[3][1]);
    assert!(nfw_posterior(&edges, &k, &cov, g, 513).is_err());
    assert!(fit_nfw(&edges, &k, &cov[1..], g).is_err());
    assert!(lss_covariance(&angles, &ell, &power[..2], None).is_err());
    assert!(compose_covariance(&[1., 2.], &[], &[]).is_err());
}
