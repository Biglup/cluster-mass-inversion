// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

//! Radial lensing and velocity inference, spherical masses, halo fits and cosmology.

mod halo;
mod native;
mod ranks;
mod sampling;

pub use halo::*;
pub use sampling::*;

use std::fmt;

const EXTRA_PARAMETERS: usize = 7;

/** Errors from profile conversion and the native model. */
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /** The data source was empty. */
    MissingSource,
    /** The grid, channel or parameter lengths are inconsistent or outside their limits. */
    Dimensions,
    /** A profile, parameter vector, radius or cosmological input is outside its domain. */
    Invalid,
    /** The expanded response exceeds the solver's capacity. */
    Capacity,
    /** The integration produced a nonfinite response. */
    Numeric,
    /** An unrecognized native status code. */
    Native(i32),
}

impl fmt::Display for Error {
    /** Describe a failed input check or native operation. */
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingSource => f.write_str("Declare the data source"),
            Self::Dimensions => f.write_str("Check profile, grid and parameter dimensions"),
            Self::Invalid => f.write_str("Invalid profile, parameter vector, radii or cosmology"),
            Self::Capacity => f.write_str("Buffer capacity exceeded"),
            Self::Numeric => f.write_str("Nonfinite response"),
            Self::Native(code) => write!(f, "C core error {code}"),
        }
    }
}

impl std::error::Error for Error {}

/** Only successful native calls produce usable outputs. */
fn check(status: i32) -> Result<(), Error> {
    match status {
        0 => Ok(()),
        1 => Err(Error::Invalid),
        3 => Err(Error::Capacity),
        4 => Err(Error::Numeric),
        code => Err(Error::Native(code)),
    }
}

/** Origin of the measurements. */
#[derive(Debug, Clone, Copy)]
pub enum Kind {
    /** Simulated measurements. */
    Synthetic,
    /** Observations from a named data source. */
    Observed,
}

/** Calibrated radial measurements with independent `[value, standard error]` pairs. */
#[derive(Debug, Clone, Copy)]
pub struct Profile<'a> {
    /** Origin of the data. */
    pub kind: Kind,
    /** Description or reference identifying the measurements. */
    pub source: &'a str,
    /** Critical surface density in 10^14 h solar masses/Mpc². */
    pub sigma: f64,
    /** Ratio of the second shear efficiency moment to the squared first moment. */
    pub fg: f64,
    /** Increasing outer radii in physical Mpc/h. */
    pub edges: &'a [f64],
    /** Increasing physical radii in (2, 20) Mpc/h. */
    pub velocity_radii: &'a [f64],
    /** Lower and upper bounds for Wg, Wmu, n0 and alpha. */
    pub calibration: [[f64; 2]; 4],
    /** Fixed calibration mode. Prediction always uses all supplied coordinates. */
    pub fixed: bool,
    /** Enclosed aperture masses in 10^14 solar masses/h. */
    pub aperture: &'a [[f64; 2]],
    /** Dimensionless reduced shear in the weak annuli. */
    pub shear: &'a [[f64; 2]],
    /** Counts per square arcminute in the weak annuli. */
    pub counts: &'a [[f64; 2]],
    /** Projected escape amplitudes and final errors in km/s. */
    pub amplitude: &'a [[f64; 2]],
}

/** Forward model switches, with velocities and discrete annuli by default. */
#[derive(Debug, Clone, Copy)]
pub struct Options {
    /** Require positive mass and potential depth at velocity sites. */
    pub velocities: bool,
    /** Use continuous annular areas in the lensing estimator. */
    pub exact_annuli: bool,
}

impl Default for Options {
    /** Match the joint forward prediction with discrete lensing weights. */
    fn default() -> Self {
        Self {
            velocities: true,
            exact_annuli: false,
        }
    }
}

/** Owned response matrices for repeated evaluations of the same profile. */
#[derive(Debug)]
pub struct Prepared {
    input: Vec<f64>,
    velocities: Vec<f64>,
    parameters: usize,
    width: usize,
    fixed: bool,
}

/** Signed spherical masses in 10^14 solar masses/h on an independent grid. */
#[derive(Debug)]
pub struct SphericalMass {
    /** Enclosed mass at each requested radius. */
    pub mass: Vec<f64>,
    /** Outer minus inner enclosed mass for adjacent radii. */
    pub shell_mass: Vec<f64>,
}

/** Check channel lengths before packing bounded slices and expanding the response in place. */
pub fn prepare(profile: &Profile<'_>) -> Result<Prepared, Error> {
    let bins = profile.edges.len();
    let apertures = profile.aperture.len();
    let velocities = profile.velocity_radii.len();
    if profile.source.trim().is_empty() {
        return Err(Error::MissingSource);
    }
    if !(2..=64).contains(&bins) || apertures > bins - 2 || !(1..=32).contains(&velocities) {
        return Err(Error::Dimensions);
    }
    let weak = bins - apertures - 1;
    if profile.shear.len() != weak
        || profile.counts.len() != weak
        || profile.amplitude.len() != velocities
    {
        return Err(Error::Dimensions);
    }

    let mut input = Vec::with_capacity(native::MAX_INPUT);
    input.extend([
        bins as f64,
        apertures as f64,
        velocities as f64,
        profile.sigma,
        profile.fg,
    ]);
    input.extend_from_slice(profile.edges);
    input.extend_from_slice(profile.calibration.as_flattened());
    let channels = [
        profile.aperture,
        profile.shear,
        profile.counts,
        profile.amplitude,
    ];
    for column in 0..2 {
        for channel in channels {
            input.extend(channel.iter().map(|pair| pair[column]));
        }
    }
    input.extend_from_slice(profile.velocity_radii);

    prepare_compact(&input, profile.fixed)
}

/// Prepare the numeric input layout documented for cmi_prepare, with final errors.
/// The caller retains provenance and supplies the calibration mode separately.
pub fn prepare_compact(compact: &[f64], fixed: bool) -> Result<Prepared, Error> {
    let count = compact.len();
    if !(5..=native::MAX_INPUT).contains(&count) {
        return Err(Error::Dimensions);
    }
    let mut input = compact.to_vec();
    let mut length = 0;
    input.resize(native::MAX_INPUT, 0.0);
    check(unsafe {
        native::cmi_prepare(
            input.as_mut_ptr(),
            count as i32,
            input.len() as i32,
            &mut length,
        )
    })?;
    input.truncate(length as usize);

    // cmi_prepare validates all dimensions and the exact input length before success.
    let bins = input[0] as usize;
    let apertures = input[1] as usize;
    let velocities = input[2] as usize;
    let weak = bins - apertures - 1;
    let parameters = bins + EXTRA_PARAMETERS;
    let observations = apertures + 2 * weak + velocities;
    Ok(Prepared {
        input,
        velocities: compact[count - velocities..].to_vec(),
        parameters,
        width: parameters + bins + velocities + observations,
        fixed,
    })
}

impl Prepared {
    /**
     * Evaluate K convergences followed by kappa_ext, q, depletion, Wg, Wmu, n0 and alpha.
     * Return parameters, projected masses, spherical masses, aperture masses, shear,
     * counts and amplitudes, in that order.
     */
    pub fn predict(&self, parameters: &[f64], options: Options) -> Result<Vec<f64>, Error> {
        if parameters.len() != self.parameters {
            return Err(Error::Dimensions);
        }
        let mut flags = 0;
        if options.velocities {
            flags |= native::VELOCITIES;
        }
        if options.exact_annuli {
            flags |= native::EXACT_ANNULI;
        }
        if !self.fixed {
            flags |= native::FREE_CALIBRATION;
        }
        let mut row = vec![0.0; self.width];
        check(unsafe {
            native::cmi_predict(
                self.input.as_ptr(),
                self.input.len() as i32,
                parameters.as_ptr(),
                parameters.len() as i32,
                flags,
                row.as_mut_ptr(),
                row.len() as i32,
            )
        })?;
        Ok(row)
    }

    /**
     * Evaluate equation 25 at the supplied exterior slope without dynamical positivity checks.
     * Supply 1 to 1024 increasing physical radii in (1e-8, 20) Mpc/h.
     */
    pub fn spherical_mass(
        &self,
        parameters: &[f64],
        radii: &[f64],
    ) -> Result<SphericalMass, Error> {
        let size = radii.len();
        if parameters.len() != self.parameters || !(1..=native::MAX_RADII).contains(&size) {
            return Err(Error::Dimensions);
        }
        let mut mass = vec![0.0; 2 * size - 1];
        check(unsafe {
            native::cmi_spherical_mass(
                self.input.as_ptr(),
                self.input.len() as i32,
                parameters.as_ptr(),
                parameters.len() as i32,
                radii.as_ptr(),
                size as i32,
                mass.as_mut_ptr(),
                mass.len() as i32,
            )
        })?;
        let shell_mass = mass.split_off(size);
        Ok(SphericalMass { mass, shell_mass })
    }
}

/** Observer distances and critical volume density in a flat matter and Lambda universe. */
#[derive(Debug, Default)]
#[repr(C)]
pub struct Distances {
    /** Radial comoving distance in Mpc/h. */
    pub comoving: f64,
    /** Angular diameter distance in Mpc/h. */
    pub angular_diameter: f64,
    /** Critical density in 10^14 h² solar masses/Mpc³. */
    pub rho_critical: f64,
}

/** Evaluate geometry for redshift in `[0, 20000]` and matter density fraction in `[0, 1]`. */
pub fn distances(z: f64, omega_m: f64) -> Result<Distances, Error> {
    let mut result = Distances::default();
    check(unsafe { native::cmi_distances(z, omega_m, &mut result) })?;
    Ok(result)
}
