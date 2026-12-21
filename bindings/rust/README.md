# Cluster Mass Inversion for Rust

Evaluate calibrated radial lensing and escape velocity profiles with the C11 model. This release supports point predictions, signed spherical masses and flat-universe distances. Sampling, FITS and JSON readers, and observational covariance are outside its scope.

## Run a prediction

Use Rust 1.85 or newer on Linux or macOS with a native C11 compiler and archiver. The crate has no Cargo dependencies. Set `CC` and `AR` to override the `cc` and `ar` executables.

In an existing Cargo project, run `cargo add cluster-mass-inversion@=0.1.0` to use the [crates.io release](https://crates.io/crates/cluster-mass-inversion/0.1.0). To try the [two-bin example](examples/predict.rs) from a checkout, run the following command in `bindings/rust`.

```sh
cargo run --offline --example predict
```

The example predicts an escape amplitude of 629.627 km/s at 2.5 Mpc/h. To use a checkout from another Cargo project, add a path dependency pointing to `bindings/rust`. For a standalone archive, point to the extracted crate directory.

## Inputs and results

Construct a `Profile` with a `Kind::Synthetic` or `Kind::Observed` origin and a nonempty source. Convert measurements to the units below before calling `prepare(&profile)`. Use finite values and independent `[measurement, standard error]` pairs with positive final errors.

| Field | Meaning |
| --- | --- |
| `sigma`, `fg` | Positive critical surface density in 10^14 h solar masses/Mpc² and shear efficiency moment ratio at least one |
| `edges` | K increasing outer radii in (0, 20) physical Mpc/h |
| `velocity_radii` | V increasing radii in (2, 20) physical Mpc/h |
| `calibration` | Four lower and upper bounds for Wg, Wmu, n0 and alpha |
| `aperture` | S enclosed masses at the first S edges in 10^14 solar masses/h |
| `shear`, `counts` | W = K - S - 1 reduced shears and counts per square arcminute |
| `amplitude` | V projected escape amplitudes in km/s |

Use 2 to 64 bins, at least one weak annulus and 1 to 32 velocity sites, including for lensing alone. The expanded profile must fit in 8192 doubles. See the [layout and limits](https://github.com/Biglup/cluster-mass-inversion/blob/main/docs/architecture.md#simple-c-interface). Retain the original profile to label outputs and prepare it again after upgrading.

`prepare` returns an owned model. Pass K convergences followed by exterior convergence, slope, depletion, Wg, Wmu, n0 and alpha to both methods. Supply all coordinates even for fixed calibration.

- `model.predict(&parameters, Options::default())` returns the parameters, K projected masses, V spherical masses, S aperture masses, W shears, W counts and V amplitudes. Set `exact_annuli` for continuous areas or disable `velocities` to zero the spherical and amplitude blocks.
- `model.spherical_mass(&parameters, &radii)` returns signed enclosed `mass` and successive differences `shell_mass` in 10^14 solar masses/h. Supply 1 to 1024 increasing physical radii in (1e-8, 20) Mpc/h. This evaluates the actual exterior slope. Positive masses at measured sites can bracket a negative estimate.

`distances(z, omega_m)` returns comoving and angular diameter distances in Mpc/h and critical density in 10^14 h² solar masses/Mpc³. The model assumes a flat universe with matter and a cosmological constant.

## Source distribution

A checkout builds the native sources in place. Run `bash check.sh` in a checkout with Python 3, rustfmt and Clippy to check the crate, package it offline and compare every forward column in a clean consumer at absolute and relative tolerances of 1e-9.

For a standalone package, run `bash vendor.sh` from a clean checkout, then `cargo package --offline --allow-dirty`. The generated `vendor/` takes precedence over checkout sources. Remove that generated directory before returning to checkout development. The archive includes the native source, Apache-2.0 license and notices.

Copyright 2026 Biglup Labs. Licensed under Apache-2.0.
