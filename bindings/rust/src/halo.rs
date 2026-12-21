// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

//! Source calibration, halo models and row-major covariance matrices.
use super::{Error, check, native};

/// Weighted source distribution at a finite reference redshift.
#[repr(C)]
#[derive(Default, Debug)]
pub struct Calibration {
    pub sigma_critical: f64,
    pub beta_reference: f64,
    pub beta: f64,
    pub beta2: f64,
    pub w: f64,
    pub w2: f64,
    pub fg: f64,
}

/// Compute source efficiencies, including foreground objects in the denominator.
pub fn calibrate(
    lens: f64,
    redshifts: &[f64],
    weights: &[f64],
    omega_m: f64,
    reference: f64,
) -> Result<Calibration, Error> {
    let n = redshifts.len();
    if !(1..=4096).contains(&n) || weights.len() != n {
        return Err(Error::Dimensions);
    }
    let mut result = Calibration::default();
    check(unsafe {
        native::cmi_calibrate(
            lens,
            redshifts.as_ptr(),
            weights.as_ptr(),
            n as i32,
            omega_m,
            reference,
            &mut result,
        )
    })?;
    Ok(result)
}

/// Add the 20 percent projection scatter only when absent from the supplied error.
pub fn velocity_error(amplitude: f64, error: f64, includes_projection: bool) -> Result<f64, Error> {
    if !amplitude.is_finite() || amplitude < 0.0 || error <= 0.0 {
        return Err(Error::Invalid);
    }
    let result = if includes_projection {
        error
    } else {
        error.hypot(0.2 * amplitude)
    };
    if !result.is_finite() {
        return Err(Error::Invalid);
    }
    Ok(result)
}

#[derive(Clone, Copy, Debug)]
pub struct Geometry {
    pub rho_critical: f64,
    pub sigma_critical: f64,
}

#[repr(C)]
#[derive(Default, Debug)]
pub struct NfwProfile {
    pub density: f64,
    pub enclosed_mass: f64,
    pub radius_200c: f64,
    pub scale_radius: f64,
}

/// Spherical halo at a physical radius in Mpc/h.
pub fn nfw_profile(
    radius: f64,
    mass: f64,
    concentration: f64,
    rho_critical: f64,
) -> Result<NfwProfile, Error> {
    let mut result = NfwProfile::default();
    check(unsafe {
        native::cmi_nfw_profile(radius, mass, concentration, rho_critical, &mut result)
    })?;
    Ok(result)
}

fn bins(values: &[f64]) -> Result<usize, Error> {
    let n = values.len();
    if !(1..=64).contains(&n) {
        return Err(Error::Dimensions);
    }
    Ok(n)
}

/// Disk and annular convergence in order of increasing physical radius.
pub fn nfw_kappa(
    edges: &[f64],
    mass: f64,
    concentration: f64,
    g: Geometry,
) -> Result<Vec<f64>, Error> {
    let n = bins(edges)? as i32;
    let mut output = vec![0.0; edges.len()];
    check(unsafe {
        native::cmi_nfw_kappa(
            edges.as_ptr(),
            n,
            mass,
            concentration,
            g.rho_critical,
            g.sigma_critical,
            output.as_mut_ptr(),
            n,
        )
    })?;
    Ok(output)
}

pub struct InnerSpectrum<'a> {
    pub bins: usize,
    pub power: &'a [f64],
    pub cross: &'a [f64],
}

/// Project the supplied angular spectra onto annuli. Angles are in radians.
pub fn lss_covariance(
    theta: &[f64],
    ell: &[f64],
    power: &[f64],
    inner: Option<InnerSpectrum<'_>>,
) -> Result<Vec<f64>, Error> {
    let n = bins(theta)?;
    let m = ell.len();
    if !(2..=8192).contains(&m) || power.len() != m {
        return Err(Error::Dimensions);
    }
    let (split, auto, cross) = match inner {
        Some(s) if s.bins > 0 && s.bins < n && s.power.len() == m && s.cross.len() == m => {
            (s.bins, s.power.as_ptr(), s.cross.as_ptr())
        }
        Some(_) => return Err(Error::Dimensions),
        None => (0, std::ptr::null(), std::ptr::null()),
    };
    let mut matrix = vec![0.0; n * n];
    check(unsafe {
        native::cmi_lss_covariance(
            theta.as_ptr(),
            n as i32,
            ell.as_ptr(),
            m as i32,
            power.as_ptr(),
            split as i32,
            auto,
            cross,
            matrix.as_mut_ptr(),
            matrix.len() as i32,
        )
    })?;
    Ok(matrix)
}

/// Intrinsic covariance from a specified fractional scatter.
pub fn intrinsic_covariance(kappa: &[f64], fraction: f64) -> Result<Vec<f64>, Error> {
    let n = bins(kappa)?;
    let mut matrix = vec![0.0; n * n];
    check(unsafe {
        native::cmi_intrinsic_covariance(
            kappa.as_ptr(),
            n as i32,
            fraction,
            matrix.as_mut_ptr(),
            matrix.len() as i32,
        )
    })?;
    Ok(matrix)
}

/// Sum the three square convergence covariance matrices.
pub fn compose_covariance(
    statistical: &[f64],
    lss: &[f64],
    intrinsic: &[f64],
) -> Result<Vec<f64>, Error> {
    let n = statistical.len().isqrt();
    if !(1..=64).contains(&n)
        || [statistical, lss, intrinsic]
            .iter()
            .any(|m| m.len() != n * n)
    {
        return Err(Error::Dimensions);
    }
    let mut matrix = vec![0.0; n * n];
    check(unsafe {
        native::cmi_compose_covariance(
            statistical.as_ptr(),
            n as i32,
            lss.as_ptr(),
            intrinsic.as_ptr(),
            n as i32,
            matrix.as_mut_ptr(),
            matrix.len() as i32,
        )
    })?;
    Ok(matrix)
}

#[repr(C)]
pub(crate) struct RawFit {
    mass: f64,
    concentration: f64,
    radius: f64,
    chi2: f64,
    kappa: [f64; 64],
    residuals: [f64; 64],
    dof: i32,
    evaluations: i32,
    bounds: [i32; 2],
}
#[derive(Debug)]
pub struct NfwFit {
    pub mass_200c: f64,
    pub concentration_200c: f64,
    pub radius_200c: f64,
    pub chi2: f64,
    pub kappa: Vec<f64>,
    pub whitened_residuals: Vec<f64>,
    pub dof: i32,
    pub evaluations: i32,
    pub active_bounds: [i32; 2],
}

fn validate(edges: &[f64], observed: &[f64], cov: &[f64]) -> Result<i32, Error> {
    let n = bins(edges)?;
    if observed.len() != n || cov.len() != n * n {
        return Err(Error::Dimensions);
    }
    Ok(n as i32)
}

/// Conditional generalized least-squares fit using the supplied total covariance.
pub fn fit_nfw(edges: &[f64], observed: &[f64], cov: &[f64], g: Geometry) -> Result<NfwFit, Error> {
    let n = validate(edges, observed, cov)?;
    // All fields are floats or integers. Zero the unused fixed-capacity tail.
    let mut r: RawFit = unsafe { std::mem::zeroed() };
    check(unsafe {
        native::cmi_fit_nfw(
            edges.as_ptr(),
            observed.as_ptr(),
            n,
            g.rho_critical,
            g.sigma_critical,
            cov.as_ptr(),
            &mut r,
        )
    })?;
    Ok(NfwFit {
        mass_200c: r.mass,
        concentration_200c: r.concentration,
        radius_200c: r.radius,
        chi2: r.chi2,
        kappa: r.kappa[..edges.len()].to_vec(),
        whitened_residuals: r.residuals[..edges.len()].to_vec(),
        dof: r.dof,
        evaluations: r.evaluations,
        active_bounds: r.bounds,
    })
}

#[repr(C)]
pub(crate) struct RawPosterior {
    mass: [f64; 3],
    concentration: [f64; 3],
    radius: [f64; 3],
    m500: [f64; 3],
    r500: [f64; 3],
    enclosed: [[f64; 3]; 64],
    projected: [[f64; 3]; 64],
    grid: i32,
    log_norm: f64,
    cells: f64,
    peak: f64,
    edge: [f64; 4],
}
/// Marginal 16/50/84 percentiles and normalized mass-major cell weights.
#[derive(Debug)]
pub struct NfwPosterior {
    pub mass_200c: [f64; 3],
    pub concentration_200c: [f64; 3],
    pub radius_200c: [f64; 3],
    pub mass_500c: [f64; 3],
    pub radius_500c: [f64; 3],
    pub enclosed_mass: Vec<[f64; 3]>,
    pub projected_mass: Vec<[f64; 3]>,
    pub grid_size: usize,
    pub weights: Vec<f64>,
    pub log_normalization: f64,
    pub effective_cells: f64,
    pub peak_fraction: f64,
    pub edge_probability: [f64; 4],
}

/// Log-uniform prior, fixed covariance, 32 to 512 grid cells per axis.
pub fn nfw_posterior(
    edges: &[f64],
    observed: &[f64],
    cov: &[f64],
    g: Geometry,
    grid: usize,
) -> Result<NfwPosterior, Error> {
    let n = validate(edges, observed, cov)?;
    if !(32..=512).contains(&grid) {
        return Err(Error::Dimensions);
    }
    let mut weights = vec![0.0; grid * grid];
    // As for RawFit, the ABI contains only numeric fields and fixed arrays.
    let mut r: RawPosterior = unsafe { std::mem::zeroed() };
    check(unsafe {
        native::cmi_nfw_posterior(
            edges.as_ptr(),
            observed.as_ptr(),
            n,
            g.rho_critical,
            g.sigma_critical,
            cov.as_ptr(),
            grid as i32,
            weights.as_mut_ptr(),
            weights.len() as i32,
            &mut r,
        )
    })?;
    Ok(NfwPosterior {
        mass_200c: r.mass,
        concentration_200c: r.concentration,
        radius_200c: r.radius,
        mass_500c: r.m500,
        radius_500c: r.r500,
        enclosed_mass: r.enclosed[..edges.len()].to_vec(),
        projected_mass: r.projected[..edges.len()].to_vec(),
        grid_size: grid,
        weights,
        log_normalization: r.log_norm,
        effective_cells: r.cells,
        peak_fraction: r.peak,
        edge_probability: r.edge,
    })
}
