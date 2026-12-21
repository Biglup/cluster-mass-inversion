// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use super::{Calibration, Distances, NfwProfile, RawFit, RawPosterior};
use std::ffi::c_int;

pub const MAX_INPUT: usize = 8192;
pub const MAX_RADII: usize = 1024;
pub const VELOCITIES: c_int = 1;
pub const FREE_CALIBRATION: c_int = 2;
pub const EXACT_ANNULI: c_int = 4;

unsafe extern "C" {
    /** Expand the compact input in place and report the number of doubles used. */
    pub fn cmi_prepare(
        buffer: *mut f64,
        count: c_int,
        capacity: c_int,
        length: *mut c_int,
    ) -> c_int;

    /** Write the parameters, enclosed masses and predicted observables in one row. */
    pub fn cmi_predict(
        input: *const f64,
        length: c_int,
        parameters: *const f64,
        count: c_int,
        flags: c_int,
        row: *mut f64,
        capacity: c_int,
    ) -> c_int;

    /** Write enclosed masses followed by successive differences. */
    pub fn cmi_spherical_mass(
        input: *const f64,
        length: c_int,
        parameters: *const f64,
        count: c_int,
        radii: *const f64,
        size: c_int,
        output: *mut f64,
        capacity: c_int,
    ) -> c_int;

    /** Compute flat-universe distances and critical density at one redshift. */
    pub fn cmi_distances(z: f64, omega_m: f64, result: *mut Distances) -> c_int;

    pub fn cmi_calibrate(
        lens: f64,
        redshifts: *const f64,
        weights: *const f64,
        count: c_int,
        omega_m: f64,
        reference: f64,
        result: *mut Calibration,
    ) -> c_int;

    pub fn cmi_compose_covariance(
        statistical: *const f64,
        parameters: c_int,
        lss: *const f64,
        intrinsic: *const f64,
        bins: c_int,
        output: *mut f64,
        capacity: c_int,
    ) -> c_int;

    pub fn cmi_fit_nfw(
        edges: *const f64,
        observed: *const f64,
        bins: c_int,
        rho_critical: f64,
        sigma_critical: f64,
        covariance: *const f64,
        result: *mut RawFit,
    ) -> c_int;

    pub fn cmi_nfw_posterior(
        edges: *const f64,
        observed: *const f64,
        bins: c_int,
        rho_critical: f64,
        sigma_critical: f64,
        covariance: *const f64,
        grid_size: c_int,
        weights: *mut f64,
        capacity: c_int,
        result: *mut RawPosterior,
    ) -> c_int;

    pub fn cmi_nfw_profile(
        radius: f64,
        mass: f64,
        concentration: f64,
        rho_critical: f64,
        result: *mut NfwProfile,
    ) -> c_int;

    pub fn cmi_nfw_kappa(
        edges: *const f64,
        bins: c_int,
        mass: f64,
        concentration: f64,
        rho_critical: f64,
        sigma_critical: f64,
        output: *mut f64,
        capacity: c_int,
    ) -> c_int;

    pub fn cmi_lss_covariance(
        theta: *const f64,
        bins: c_int,
        ell: *const f64,
        samples: c_int,
        power: *const f64,
        inner_bins: c_int,
        inner_power: *const f64,
        cross_power: *const f64,
        output: *mut f64,
        capacity: c_int,
    ) -> c_int;

    pub fn cmi_intrinsic_covariance(
        kappa: *const f64,
        bins: c_int,
        fraction: f64,
        output: *mut f64,
        capacity: c_int,
    ) -> c_int;

    pub fn cmi_sample(
        input: *const f64,
        length: c_int,
        flags: c_int,
        seed: u32,
        stream: c_int,
        thin: c_int,
        rows: *mut f64,
        capacity: c_int,
    ) -> c_int;
}
