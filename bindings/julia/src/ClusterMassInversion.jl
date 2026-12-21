# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Radial lensing, joint inference, spherical masses, halo fits and cosmology."""
module ClusterMassInversion

using Libdl

export Profile, prepare, predict, spherical_mass, distances, calibrate, velocity_error
export fit, score, lss_covariance, intrinsic_covariance, compose_covariance
export nfw_profile, nfw_kappa, fit_nfw, nfw_posterior

const LIBCMI = joinpath(@__DIR__, "..", "deps", "libcmi." * Libdl.dlext)
const MAX_INPUT = 8192
const MAX_RADII = 1024
const EXTRA_PARAMETERS = 7
const VELOCITIES = 1
const FREE_CALIBRATION = 2
const EXACT_ANNULI = 4
const MASS_TOLERANCE = 1e-9

"""Translate the C status before reading any result buffer."""
function check_status(status, operation)
    status == 0 && return
    status == 1 && throw(ArgumentError("Invalid input for $operation"))
    status == 3 && throw(DimensionMismatch("$operation exceeds solver capacity"))
    status == 4 && throw(OverflowError("Nonfinite response from $operation"))
    error("$operation failed with native status $status")
end

"""Require a finite plain number in the declared physical units."""
function number(value, name)
    if !(value isa Union{Integer, AbstractFloat, Rational}) || value isa Bool
        throw(ArgumentError("Expected a real number in the declared units for $name"))
    end
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("Nonfinite $name"))
    return result
end

"""Copy a one-dimensional input into an owned, contiguous buffer."""
function vector(values, count, name)
    values isa AbstractVector && length(values) == count ||
        throw(DimensionMismatch("Expected $count values in a vector for $name"))
    return Float64[number(value, name) for value in values]
end

"""Keep each measurement and its error in the same row of a two-column matrix."""
function pairs_matrix(values, count, name)
    values isa AbstractMatrix && size(values) == (count, 2) ||
        throw(DimensionMismatch("Expected a $count by 2 matrix for $name"))
    return map(value -> number(value, name), values)
end

"""A validated profile and its native response matrices, owned by Julia."""
struct Profile
    kind::String
    source::String
    fixed::Bool
    bins::Int
    width::Int
    velocity_radii::Vector{Float64}
    buffer::Vector{Float64}

    """Expand a compact profile and retain the row width for subsequent predictions."""
    function Profile(kind, source, fixed, compact::Vector{Float64})
        kind isa AbstractString && kind in ("synthetic", "observed") ||
            throw(ArgumentError("Expected synthetic or observed data"))
        source isa AbstractString && !isempty(strip(source)) ||
            throw(ArgumentError("Declare the data source"))
        fixed isa Bool || throw(ArgumentError("Expected a boolean calibration mode"))
        count = length(compact)
        count <= MAX_INPUT || throw(DimensionMismatch("Profile exceeds solver capacity"))
        buffer = resize!(copy(compact), MAX_INPUT)
        expanded = Ref{Cint}()
        status = @ccall LIBCMI.cmi_prepare(buffer::Ptr{Cdouble}, count::Cint,
                                           MAX_INPUT::Cint, expanded::Ref{Cint})::Cint
        check_status(status, "prepare")
        resize!(buffer, expanded[])
        bins, apertures, velocities = Int.(buffer[1:3])
        observations = apertures + 2 * (bins - apertures - 1) + velocities
        width = bins + EXTRA_PARAMETERS + bins + velocities + observations
        return new(kind, source, fixed, bins, width, compact[end-velocities+1:end], buffer)
    end
end

"""
    prepare(; kind, source, sigma, fg, edges, velocity_radii, calibration,
              aperture, shear, counts, amplitude, fixed=false)

Prepare a reusable Profile. Supply physical Mpc/h for radii, 10^14 h solar masses/Mpc^2
for sigma, 10^14 solar masses/h for aperture masses, counts per square arcminute
and km/s for amplitudes. Give each channel as a matrix of values and standard errors.
Calibration rows contain low and high bounds for Wg, Wmu, n0 and alpha.
"""
function prepare(; kind, source, sigma, fg, edges, velocity_radii, calibration,
                 aperture, shear, counts, amplitude, fixed=false)
    bins = length(edges)
    velocities = length(velocity_radii)
    apertures = size(aperture, 1)
    weak = bins - apertures - 1
    2 <= bins <= 64 && weak >= 1 && 1 <= velocities <= 32 ||
        throw(DimensionMismatch("Check bin, aperture and velocity counts"))

    grid = vector(edges, bins, "edges")
    radii = vector(velocity_radii, velocities, "velocity radii")
    bounds = pairs_matrix(calibration, 4, "calibration")
    observations = vcat(pairs_matrix(aperture, apertures, "aperture"),
                        pairs_matrix(shear, weak, "shear"),
                        pairs_matrix(counts, weak, "counts"),
                        pairs_matrix(amplitude, velocities, "amplitude"))
    header = [bins, apertures, velocities, number(sigma, "sigma"), number(fg, "fg")]
    compact = vcat(header, grid, vec(permutedims(bounds)), vec(observations), radii)
    return Profile(kind, source, fixed, compact)
end

"""
    predict(profile, parameters; velocities=true, exact_annuli=false)

Return the full row of parameters, projected and spherical masses and predictions.
The vector contains one convergence per edge, then kappa_ext, q, depletion,
Wg, Wmu, n0 and alpha. Supply all entries even with velocities disabled.
"""
function predict(profile::Profile, parameters; velocities::Bool=true, exact_annuli::Bool=false)
    values = vector(parameters, profile.bins + EXTRA_PARAMETERS, "parameters")
    flags = (velocities ? VELOCITIES : 0) | (profile.fixed ? 0 : FREE_CALIBRATION) |
            (exact_annuli ? EXACT_ANNULI : 0)
    row = Vector{Float64}(undef, profile.width)
    buffer = profile.buffer
    status = @ccall LIBCMI.cmi_predict(buffer::Ptr{Cdouble}, length(buffer)::Cint,
                                       values::Ptr{Cdouble}, length(values)::Cint,
                                       flags::Cint, row::Ptr{Cdouble}, length(row)::Cint)::Cint
    check_status(status, "predict")
    return row
end

"""
    spherical_mass(profile, parameters, radii)

Return signed enclosed and shell masses in 10^14 solar masses/h at increasing
physical radii in (1e-8, 20) Mpc/h. Flag negative values below -1e-9.
"""
function spherical_mass(profile::Profile, parameters, radii)
    values = vector(parameters, profile.bins + EXTRA_PARAMETERS, "parameters")
    count = length(radii)
    1 <= count <= MAX_RADII || throw(DimensionMismatch("Expected 1 to $MAX_RADII radii"))
    grid = vector(radii, count, "mass radii")
    output = Vector{Float64}(undef, 2 * count - 1)
    buffer = profile.buffer
    status = @ccall LIBCMI.cmi_spherical_mass(
        buffer::Ptr{Cdouble}, length(buffer)::Cint, values::Ptr{Cdouble}, length(values)::Cint,
        grid::Ptr{Cdouble}, count::Cint, output::Ptr{Cdouble}, length(output)::Cint)::Cint
    check_status(status, "spherical_mass")
    mass = output[1:count]
    shell_mass = output[count+1:end]
    return (; radii=grid, mass, shell_mass, negative_mass=mass .< -MASS_TOLERANCE,
            drop=shell_mass .< -MASS_TOLERANCE)
end

"""Native flat cosmology distance and density fields in C declaration order."""
struct Distances
    comoving::Cdouble
    angular_diameter::Cdouble
    rho_critical::Cdouble
end

"""
    distances(z, omega_m=0.3089)

Compute comoving and angular diameter distances in Mpc/h and critical density
in 10^14 h^2 solar masses/Mpc^3 for redshifts from zero to 20000.
"""
function distances(z, omega_m=0.3089)
    result = Ref{Distances}()
    status = @ccall LIBCMI.cmi_distances(number(z, "redshift")::Cdouble,
                                         number(omega_m, "omega_m")::Cdouble,
                                         result::Ref{Distances})::Cint
    check_status(status, "distances")
    return result[]
end

include("sampling.jl")
include("ranks.jl")
include("halo.jl")

end
