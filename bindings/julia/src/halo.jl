# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Native source calibration fields, in C declaration order."""
struct Calibration
    sigma_critical::Float64
    beta_reference::Float64
    beta::Float64
    beta2::Float64
    w::Float64
    w2::Float64
    fg::Float64
end

"""Calibrate a redshift histogram including foreground sources."""
function calibrate(lens, redshifts, weights; omega_m=0.3089, reference=20000.)
    n = length(redshifts)
    1 <= n <= 4096 || throw(DimensionMismatch("Check population size"))
    z = vector(redshifts, n, "redshifts")
    w = vector(weights, n, "weights")
    result = Ref{Calibration}()
    status = @ccall LIBCMI.cmi_calibrate(number(lens,"lens")::Cdouble,
        z::Ptr{Cdouble}, w::Ptr{Cdouble}, n::Cint, number(omega_m,"omega_m")::Cdouble,
        number(reference,"reference")::Cdouble, result::Ref{Calibration})::Cint
    check_status(status, "calibrate")
    return result[]
end

"""Add projection scatter once to a velocity amplitude error in km/s."""
function velocity_error(amplitude, error; includes_projection::Bool)
    a, e = number(amplitude,"amplitude"), number(error,"error")
    a >= 0 && e > 0 || throw(ArgumentError("Invalid amplitude or error"))
    return number(includes_projection ? e : hypot(e, 0.2*a), "total uncertainty")
end

function bins(values)
    n = length(values)
    1 <= n <= 64 || throw(DimensionMismatch("Use 1 through 64 bins"))
    return vector(values, n, "bins")
end

"""Make an owned contiguous row-major copy before crossing the C boundary."""
function square(values, n)
    values isa AbstractMatrix && size(values) == (n,n) || throw(DimensionMismatch("Covariance size"))
    return vector(vec(permutedims(values)), n*n, "covariance")
end

"""Intrinsic convergence covariance for the stated fractional scatter."""
function intrinsic_covariance(kappa; fraction)
    k = bins(kappa)
    n = length(k)
    result = zeros(n,n)
    status = @ccall LIBCMI.cmi_intrinsic_covariance(k::Ptr{Cdouble}, n::Cint,
        number(fraction,"fraction")::Cdouble, result::Ptr{Cdouble}, length(result)::Cint)::Cint
    check_status(status, "intrinsic_covariance")
    return permutedims(result)
end

"""Project auto and optional cross spectra. Supply angular edges in radians."""
function lss_covariance(theta, ell, power; inner_bins::Integer=0, inner_power=nothing, cross_power=nothing)
    radii = bins(theta)
    n, m = length(radii), length(ell)
    2 <= m <= 8192 && 0 <= inner_bins < n && !(inner_bins isa Bool) ||
        throw(DimensionMismatch("Check multipoles or source split"))
    x = vector(ell, m, "ell")
    p = vector(power, m, "power")
    if inner_bins == 0
        inner_power === nothing && cross_power === nothing || throw(ArgumentError("Unexpected spectra"))
        inner = cross = C_NULL
    else
        inner = vector(inner_power, m, "inner power")
        cross = vector(cross_power, m, "cross power")
    end
    result = zeros(n,n)
    status = @ccall LIBCMI.cmi_lss_covariance(radii::Ptr{Cdouble}, n::Cint, x::Ptr{Cdouble},
        m::Cint, p::Ptr{Cdouble}, inner_bins::Cint, inner::Ptr{Cdouble}, cross::Ptr{Cdouble},
        result::Ptr{Cdouble}, length(result)::Cint)::Cint
    check_status(status, "lss_covariance")
    return permutedims(result)
end

"""Sum statistical, large-scale structure and intrinsic covariance."""
function compose_covariance(statistical; lss, intrinsic)
    n = size(statistical, 1)
    1 <= n <= 64 || throw(DimensionMismatch("Invalid covariance size"))
    a, b, c = (square(m,n) for m in (statistical,lss,intrinsic))
    result = zeros(n,n)
    status = @ccall LIBCMI.cmi_compose_covariance(a::Ptr{Cdouble}, n::Cint,
        b::Ptr{Cdouble}, c::Ptr{Cdouble}, n::Cint, result::Ptr{Cdouble}, length(result)::Cint)::Cint
    check_status(status, "compose_covariance")
    return permutedims(result)
end

struct NfwProfile
    density::Float64
    enclosed_mass::Float64
    radius_200c::Float64
    scale_radius::Float64
end

"""Spherical halo at physical radius in Mpc/h."""
function nfw_profile(radius, mass, concentration; rho_critical)
    result = Ref{NfwProfile}()
    status = @ccall LIBCMI.cmi_nfw_profile(number(radius,"radius")::Cdouble,
        number(mass,"mass")::Cdouble, number(concentration,"concentration")::Cdouble,
        number(rho_critical,"rho")::Cdouble, result::Ref{NfwProfile})::Cint
    check_status(status, "nfw_profile")
    return result[]
end

"""Predict disk and annular convergence for fixed NFW parameters."""
function nfw_kappa(edges, mass, concentration; rho_critical, sigma_critical)
    x = bins(edges)
    n = length(x)
    result = zeros(n)
    status = @ccall LIBCMI.cmi_nfw_kappa(x::Ptr{Cdouble}, n::Cint,
        number(mass,"mass")::Cdouble, number(concentration,"concentration")::Cdouble,
        number(rho_critical,"rho")::Cdouble, number(sigma_critical,"sigma")::Cdouble,
        result::Ptr{Cdouble}, n::Cint)::Cint
    check_status(status, "nfw_kappa")
    return result
end

# These isbits records mirror the fixed-capacity C ABI. Expose only valid prefixes.
struct NativeFit
    mass::Float64
    concentration::Float64
    radius::Float64
    chi2::Float64
    kappa::NTuple{64,Float64}
    residuals::NTuple{64,Float64}
    dof::Cint
    evaluations::Cint
    bounds::NTuple{2,Cint}
end

"""Conditional generalized least squares with total covariance held fixed."""
function fit_nfw(edges, observed, covariance; rho_critical, sigma_critical)
    x = bins(edges)
    n = length(x)
    k = vector(observed,n,"observed")
    cov = square(covariance,n)
    result = Ref{NativeFit}()
    status = @ccall LIBCMI.cmi_fit_nfw(x::Ptr{Cdouble}, k::Ptr{Cdouble}, n::Cint,
        number(rho_critical,"rho")::Cdouble, number(sigma_critical,"sigma")::Cdouble,
        cov::Ptr{Cdouble}, result::Ref{NativeFit})::Cint
    check_status(status, "fit_nfw")
    r = result[]
    return (; mass_200c=r.mass, concentration_200c=r.concentration, radius_200c=r.radius,
            chi2=r.chi2, kappa=collect(r.kappa[1:n]), whitened_residuals=collect(r.residuals[1:n]),
            dof=r.dof, evaluations=r.evaluations, active_bounds=r.bounds)
end

const Interval = NTuple{3,Float64}
struct NativePosterior
    mass::Interval
    concentration::Interval
    radius::Interval
    m500::Interval
    r500::Interval
    enclosed::NTuple{64,Interval}
    projected::NTuple{64,Interval}
    grid::Cint
    log_norm::Float64
    cells::Float64
    peak::Float64
    edge::NTuple{4,Float64}
end

"""Marginal NFW intervals and normalized weights indexed by mass, then concentration."""
function nfw_posterior(edges, observed, covariance; rho_critical, sigma_critical, grid_size::Integer=256)
    x = bins(edges)
    n = length(x)
    k = vector(observed,n,"observed")
    cov = square(covariance,n)
    32 <= grid_size <= 512 || throw(DimensionMismatch("Grid size must be 32 through 512"))
    weights = zeros(Int(grid_size), Int(grid_size))
    result = Ref{NativePosterior}()
    status = @ccall LIBCMI.cmi_nfw_posterior(x::Ptr{Cdouble}, k::Ptr{Cdouble}, n::Cint,
        number(rho_critical,"rho")::Cdouble, number(sigma_critical,"sigma")::Cdouble,
        cov::Ptr{Cdouble}, grid_size::Cint, weights::Ptr{Cdouble}, length(weights)::Cint,
        result::Ref{NativePosterior})::Cint
    check_status(status,"nfw_posterior")
    r = result[]
    return (; mass_200c=r.mass, concentration_200c=r.concentration, radius_200c=r.radius,
            mass_500c=r.m500, radius_500c=r.r500, enclosed_mass=collect(r.enclosed[1:n]),
            projected_mass=collect(r.projected[1:n]), grid_size, weights=permutedims(weights),
            log_normalization=r.log_norm, effective_cells=r.cells, peak_fraction=r.peak,
            edge_probability=r.edge)
end
