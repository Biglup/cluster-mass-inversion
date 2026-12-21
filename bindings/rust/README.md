# Cluster Mass Inversion for Rust

Evaluate calibrated radial lensing and escape velocity profiles with the C11 model. The published 0.1.0 crate supports point predictions, signed spherical masses and distances. The development checkout adds the sampler and halo inference. Use a path dependency on `bindings/rust` and a C11 compiler.

## Compare fits in the development checkout

Export the weak profile using the [file interchange guide](../README.md#file-interchange). Run this program with the repository root as the working directory. For other data, supply the calibration flag from the JSON sidecar. The weak example uses fixed calibration.

```rust
use cluster_mass_inversion::{FitOptions, prepare_compact};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string("output-weak/profile.txt")?;
    let input = text.split_whitespace().map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()?;
    let model = prepare_compact(&input, true)?;
    let lens = model.fit(FitOptions::default())?;
    let joint = model.fit(FitOptions {
        velocities: true,
        mass_radii: Some(&[0.5, 1.0, 2.5]),
        ..Default::default()
    })?;
    println!("{:.3}", lens.density.last().unwrap().sd / joint.density.last().unwrap().sd);
    Ok(())
}
```

`prepare(&profile)` also returns a model with `fit`. The default is lensing only. Set `velocities` for a joint fit. `physical_only` and `fixed_depletion` require that switch. Use `exact_annuli` for continuous annular integration. With `keep_draws`, each of 4,000 rows occupies `width` consecutive doubles. `rhat` and `bulk_ess` follow active parameter order. Inspect `velocity_diagnostics` and `mass_bands` for negative masses and decreases.

Use `Geometry` for the critical densities. `fit_nfw` and `nfw_posterior` take physical edges, convergence estimates and a flat row-major total covariance. `compose_covariance` adds the two supplied scatter terms to the convergence covariance. Posterior weights are indexed by mass then concentration. See [halo tests](tests/halo.rs) for a worked example.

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
