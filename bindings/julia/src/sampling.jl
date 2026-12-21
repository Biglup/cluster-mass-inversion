# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

const SEEDS = (19321, 53239, 81929, 114283)
const KEEP = 1000
const THIN = 24
const DRAWS = length(SEEDS) * KEEP
const HALF = KEEP ÷ 2
const SPLITS = 2 * length(SEEDS)
const FIXED_DEPLETION = 8
const PHYSICAL_ONLY = 16

"""Linear marginal quantile on sorted retained samples."""
function percentile(sorted, probability)
    pos = probability * (length(sorted) - 1)
    i = floor(Int, pos)
    return sorted[i+1] + (pos-i) * (sorted[i+2] - sorted[i+1])
end

"""Biweight location with tuning 6, sample deviation, interval and unranked split R-hat."""
function summarize(values)
    ordered = sort(collect(values))
    median = percentile(ordered, 0.5)
    scale = 6 * percentile(sort!(abs.(values .- median)), 0.5)
    center = median
    if scale > 0
        weights = max.(0.0, 1 .- ((values .- median) ./ scale).^2).^2
        center += sum(weights .* (values .- median)) / sum(weights)
    end

    parts = reshape(values .- first(values), HALF, SPLITS)
    means = sum(parts; dims=1) ./ HALF
    average = sum(means) / SPLITS
    sd = sqrt(sum(abs2, parts .- average) / (DRAWS - 1))
    within = sum(abs2, parts .- means) / (SPLITS * (HALF-1))
    between = sum(abs2, means .- average) / (SPLITS-1)
    frozen = any(col -> all(==(first(col)), col), eachcol(parts))
    split = frozen || within == 0 ? nothing : sqrt(1 - 1/HALF + between/within)
    return (; center, sd, lo=percentile(ordered, 0.16), hi=percentile(ordered, 0.84), split)
end

"""Compute differences within each draw before sorting marginal mass samples."""
function mass_bands(radii, masses)
    negative = masses .< -MASS_TOLERANCE
    drops = diff(masses; dims=1) .< -MASS_TOLERANCE
    quantiles = map(eachrow(masses)) do row
        ordered = sort(collect(row))
        map(p -> percentile(ordered, p), (0.16, 0.5, 0.84))
    end
    return (; radii=copy(radii), quantiles,
            negative_fraction=vec(sum(negative; dims=2)) ./ DRAWS,
            drop_fraction=vec(sum(drops; dims=2)) ./ DRAWS,
            any_negative_fraction=count(any(negative; dims=1)) / DRAWS,
            any_drop_fraction=count(any(drops; dims=1)) / DRAWS)
end

"""Convergence covariance using pooled arithmetic means."""
function covariance(draws)
    centered = draws .- draws[:,1]
    centered .-= sum(centered; dims=2) ./ DRAWS
    return centered * transpose(centered) / (DRAWS-1)
end

"""Each column is one native prediction row, grouped by chain."""
function sample_chains(profile, flags)
    draws = Matrix{Float64}(undef, profile.width, DRAWS)
    buffer = profile.buffer
    for (index, seed) in enumerate(SEEDS)
        chain = @view draws[:,(index-1)*KEEP+1:index*KEEP]
        status = @ccall LIBCMI.cmi_sample(buffer::Ptr{Cdouble}, length(buffer)::Cint,
            flags::Cint, seed::UInt32, (index-1)::Cint, THIN::Cint,
            chain::Ptr{Cdouble}, length(chain)::Cint)::Cint
        check_status(status, "sample")
    end
    return draws
end

"""Fit one likelihood. Use velocities=false for the lensing-only baseline.
Set mass_radii in Mpc/h for independently deprojected mass intervals.
Optional draws have shape (row width, 4000) in native column order."""
function fit(profile::Profile; velocities::Bool=true, keep_draws::Bool=false,
             exact_annuli::Bool=false, physical_only::Bool=false,
             fixed_depletion::Bool=false, mass_radii=nothing)
    !velocities && (fixed_depletion || physical_only || mass_radii !== nothing) &&
        throw(ArgumentError("Dynamical options require velocities"))
    if mass_radii !== nothing
        1 <= length(mass_radii) <= MAX_RADII || throw(DimensionMismatch("Mass grid size"))
        mass_radii = vector(mass_radii, length(mass_radii), "mass radii")
        1e-8 < first(mass_radii) && last(mass_radii) < 20 && all(diff(mass_radii) .> 0) ||
            throw(ArgumentError("Invalid mass grid"))
    end
    flags = (velocities ? VELOCITIES : 0) | (profile.fixed ? 0 : FREE_CALIBRATION) |
            (exact_annuli ? EXACT_ANNULI : 0) | (physical_only ? PHYSICAL_ONLY : 0) |
            (fixed_depletion ? FIXED_DEPLETION : 0)
    draws = sample_chains(profile, flags)
    estimates = map(summarize, eachrow(draws))
    bins = profile.bins
    params = bins + EXTRA_PARAMETERS
    active = collect(1:(velocities ? bins+3-Int(fixed_depletion) : bins))
    profile.fixed || append!(active, bins+4:params)
    all(i -> estimates[i].split !== nothing && isfinite(estimates[i].split) &&
        isfinite(estimates[i].center) && isfinite(estimates[i].sd), active) ||
        throw(ArgumentError("Invalid or constant sampled parameter"))

    diagnostics = [rank_diagnostics(draws[i,:]) for i in active]
    sites = profile.velocity_radii
    sphere = params+bins+1:params+bins+length(sites)
    predicted = last(sphere)+1:profile.width-(velocities ? 0 : length(sites))
    bands = nothing
    if mass_radii !== nothing
        masses = Matrix{Float64}(undef, length(mass_radii), DRAWS)
        for i in axes(draws,2)
            masses[:,i] = spherical_mass(profile, draws[1:params,i], mass_radii).mass
        end
        bands = mass_bands(mass_radii, masses)
    end
    return (; density=estimates[1:bins], covariance=covariance(draws[1:bins,:]),
            mass=estimates[params+1:params+bins], sphere=velocities ? estimates[sphere] : nothing,
            predicted=estimates[predicted], depletion=velocities ? estimates[bins+3] : nothing,
            rhat=first.(diagnostics), bulk_ess=last.(diagnostics),
            parameters=length(active), max_split=maximum(i -> estimates[i].split, active),
            velocity_diagnostics=velocities ? mass_bands(sites, draws[sphere,:]) : nothing,
            mass_bands=bands, draws=keep_draws ? draws : nothing)
end

"""Fractional absolute error and uncertainty against an independent input (Eq. 40)."""
function score(result, truth)
    reference = vector(truth, length(result.density), "truth")
    total = sum(reference)
    all(reference .>= 0) && isfinite(total) && total > 0 || throw(ArgumentError("Invalid truth"))
    error = sum(abs(v.center-t) for (v,t) in zip(result.density, reference)) / total
    width = sum(v.sd for v in result.density) / total
    all(isfinite, (error, width)) || throw(ArgumentError("Nonfinite score"))
    return (error, width)
end
