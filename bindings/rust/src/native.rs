// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use super::Distances;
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
}
