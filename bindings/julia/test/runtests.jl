# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

using ClusterMassInversion
using Test

const TOY = (kind="synthetic", source="Two-bin signed mass example", sigma=34.2, fg=1.0,
             edges=[0.3, 3.0], velocity_radii=[2.5, 4.0],
             calibration=[0.75 0.85; 0.68 0.78; 19 21; 0.2 0.4], aperture=zeros(0, 2),
             shear=[0.1 0.05], counts=[20 1], amplitude=[900 100; 800 100])
const PARAMETERS = [1.0, 0.0, 0.015, 1.0, 7.0, 0.8, 0.72, 20.0, 0.35]

"""Parse one numeric vector from the shared cases."""
numbers(io) = parse.(Float64, split(readline(io)))

"""Read rows of low/high bounds or value/error pairs as a two-column matrix."""
read_pairs(io) = permutedims(reshape(numbers(io), 2, :))

"""Prepare a calibrated reference profile from the shared cases."""
function read_profile(io)
    kind = readline(io)
    source = readline(io)
    fixed = parse(Bool, readline(io))
    sigma, fg = numbers(io)
    return prepare(; kind, source, fixed, sigma, fg, edges=numbers(io), velocity_radii=numbers(io),
                   calibration=read_pairs(io), aperture=read_pairs(io), shear=read_pairs(io),
                   counts=read_pairs(io), amplitude=read_pairs(io))
end

if isfile(joinpath(@__DIR__, "../../../testdata/manifest.json"))
    @testset "Synthetic profiles and full forward vector" begin
        open(`python3 $(joinpath(@__DIR__, "reference.py"))`) do io
            weak = read_profile(io)
            full = read_profile(io)
            parameters = numbers(io)
            expected = numbers(io)
            truth = numbers(io)
            errors = numbers(io)
            baseline = fit(weak; velocities=false)
            joint = fit(weak; keep_draws=true, mass_radii=[0.1,0.3,3.0])
            # Pre-migration tolerance shared with Python and WebAssembly.
            println("Eq40 ", score(baseline, truth), " ", score(joint, truth))
            @test isapprox(score(baseline, truth)[1], errors[1]; atol=0.015)
            @test isapprox(score(joint, truth)[1], errors[2]; atol=0.015)
            for i in 1:weak.bins
                values = joint.draws[i,:]
                variance = sum(abs2, values .- sum(values)/4000) / 3999
                @test joint.density[i].sd ≈ sqrt(variance) atol=1e-12
                @test joint.covariance[i,i] ≈ variance atol=1e-12
            end
            @test joint.parameters == 14
            @test length(joint.rhat) == length(joint.bulk_ess) == 14
            @test all(x -> 0 < x <= 4000, joint.bulk_ess)
            println("Rank diagnostics ",maximum(joint.rhat)," ", minimum(joint.bulk_ess))
            @test size(joint.draws) == (weak.width, 4000)
            @test size(joint.covariance) == (11,11)
            first_site = 2*weak.bins + 8
            mass = joint.draws[first_site:first_site+length(weak.velocity_radii)-1,:]
            drops = count(any(diff(mass; dims=1) .< -1e-9; dims=1))
            @test joint.velocity_diagnostics.any_drop_fraction == drops/4000
            @test length(joint.mass_bands.quantiles) == 3
            @test_throws ArgumentError fit(weak; velocities=false, physical_only=true)
            control = fit(weak; exact_annuli=true, fixed_depletion=true, physical_only=true)
            @test control.parameters == 13
            @test control.depletion.center == 7
            @test isnothing(control.draws)
            @test_throws ArgumentError fit(weak; mass_radii=[2.,1.])
            @test weak.fixed && !full.fixed
            row = predict(weak, parameters)
            @test length(row) == length(expected)
            @test all(abs.(row - expected) .<= 1e-9 .+ 1e-9 .* abs.(expected))
            @test predict(weak, parameters; exact_annuli=true) != row
            values = [fill(0.1, 15); 0.001; 1.3; 7; 0.8; 0.72; 20; 0.35]
            result = predict(full, values)
            @test length(result) == 77
            @test result[46:49] == result[23:26]
        end
    end
end

@testset "Signed shell masses" begin
    profile = prepare(; TOY...)
    @test profile isa Profile
    @test Base.pkgversion(ClusterMassInversion) == v"0.1.0"
    @test profile.kind == TOY.kind && profile.source == TOY.source
    row = @inferred predict(profile, PARAMETERS)
    @test row[1:9] == PARAMETERS
    @test predict(profile, PARAMETERS; velocities=false)[12:13] == zeros(2)
    @test predict(profile, PARAMETERS; velocities=false)[end-1:end] == zeros(2)

    grid = [2.5, 3.0, 4.0]
    storage = repeat(PARAMETERS; inner=2)
    result = @inferred spherical_mass(profile, view(storage, 1:2:18), grid)
    @test result.radii == grid && result.radii !== grid
    @test result.mass ≈ [6.9071588144801055, -0.8016786312331844, 5.4515428322067505] atol=1e-11
    @test result.shell_mass == diff(result.mass)
    @test result.negative_mass == [false, true, false]
    @test result.drop == [true, false]
    @test row[12:13] == result.mass[[1, 3]]
    @test isempty(spherical_mass(profile, PARAMETERS, [3.0]).shell_mass)
end

@testset "Profile dimensions, values and provenance" begin
    @test_throws MethodError prepare(; TOY..., covariance=[1.0])
    @test_throws ArgumentError prepare(; TOY..., kind="unknown")
    @test_throws ArgumentError prepare(; TOY..., source="  ")
    @test_throws ArgumentError prepare(; TOY..., fixed=1)
    @test_throws ArgumentError prepare(; TOY..., sigma=true)
    @test_throws ArgumentError prepare(; TOY..., fg=Inf)
    @test_throws ArgumentError prepare(; TOY..., shear=Any[true 0.1])
    @test_throws ArgumentError prepare(; TOY..., counts=Any[missing 0.1])
    @test_throws DimensionMismatch prepare(; TOY..., edges=[0.3 3.0])
    @test_throws DimensionMismatch prepare(; TOY..., calibration=transpose(TOY.calibration))
    @test_throws DimensionMismatch prepare(; TOY..., aperture=zeros(0, 3))
    @test_throws DimensionMismatch prepare(; TOY..., amplitude=[900 100])
    @test_throws DimensionMismatch prepare(; TOY..., shear=[0.1, 0.05])
    @test_throws ArgumentError prepare(; TOY..., velocity_radii=[2.5, 2.5])
    @test_throws ArgumentError prepare(; TOY..., sigma=0)
    @test_throws OverflowError prepare(; TOY..., sigma=floatmax(Float64))
    @test_throws ArgumentError prepare(; TOY..., counts=[20 0])
    @test_throws ArgumentError prepare(; TOY..., calibration=reverse(TOY.calibration; dims=2))
    @test_throws DimensionMismatch prepare(; TOY..., edges=range(0.1, 4; length=64),
        shear=ones(63, 2), counts=ones(63, 2), velocity_radii=range(2.1, 5; length=32),
        amplitude=ones(32, 2))
end

@testset "Invalid vectors and native errors" begin
    profile = prepare(; TOY...)
    @test_throws TypeError predict(profile, PARAMETERS; velocities=1)
    @test_throws DimensionMismatch predict(profile, PARAMETERS[1:8])
    @test_throws DimensionMismatch predict(profile, reshape(PARAMETERS, 3, 3))
    @test_throws ArgumentError predict(profile, Any[true; PARAMETERS[2:end]])
    @test_throws ArgumentError predict(profile, [NaN; PARAMETERS[2:end]])
    @test_throws ArgumentError predict(profile, [-1; PARAMETERS[2:end]])
    @test_throws ArgumentError spherical_mass(profile, [-1; PARAMETERS[2:end]], [3.0])
    for grid in (Float64[], ones(1, 1), range(0.1, 10; length=1025))
        @test_throws DimensionMismatch spherical_mass(profile, PARAMETERS, grid)
    end
    for grid in ([1e-8], [20.0], [2, 2], [3, 2], [true], ["1"], [NaN])
        @test_throws ArgumentError spherical_mass(profile, PARAMETERS, grid)
    end
end

@testset "Flat cosmology" begin
    @test distances(0).comoving == 0.0
    @test distances(20000, 1).comoving ≈ 2 * 2997.92458 * (1 - 1 / sqrt(20001)) rtol=1e-12
    @test distances(1, 0).angular_diameter ≈ 2997.92458 / 2 rtol=1e-12
    @test distances(0).rho_critical ≈ 3e4 / (8pi * 4.30091727003628e5) rtol=1e-12
    @test_throws ArgumentError distances(-1)
    @test_throws ArgumentError distances(1, 1.1)
    @test_throws ArgumentError distances([0.3])
end
@testset "Calibrated halo and marginalized intervals" begin
    c = calibrate(0.225, [0.1,1.,2.], [1.,2.,1.])
    @test c.fg > 1 && c.sigma_critical > 0
    @test velocity_error(500,100; includes_projection=false) ≈ hypot(100,100)
    @test_throws ArgumentError velocity_error(500,-1; includes_projection=true)
    g = (;rho_critical=0.004, sigma_critical=35.)
    edges = [0.1,0.3,0.7,1.4]
    k = nfw_kappa(edges,16.,3.5; g...)
    intrinsic = intrinsic_covariance(k; fraction=0.05)
    power = [1e-10,2e-10,1e-10]
    angles = edges ./ 1000
    ell = [10.,100.,1000.]
    lss = lss_covariance(angles,ell,power)
    @test lss == lss_covariance(angles,ell,power; inner_bins=2, inner_power=power, cross_power=power)
    stat = [i == j ? 0.0042 : 0.0002 for i in 1:4, j in 1:4]
    cov = compose_covariance(stat; lss, intrinsic)
    @test cov ≈ stat + lss + intrinsic
    halo = fit_nfw(edges,k,cov; g...)
    @test abs(halo.mass_200c - 16) < 1e-4
    @test abs(halo.concentration_200c - 3.5) < 1e-4
    sphere = nfw_profile(halo.radius_200c,16,3.5; rho_critical=g.rho_critical)
    @test abs(sphere.enclosed_mass - 16) < 1e-4
    posterior = nfw_posterior(edges,k,cov; g..., grid_size=96)
    @test sum(posterior.weights) ≈ 1
    @test 0 < posterior.mass_500c[2] < posterior.mass_200c[2]
    @test posterior.projected_mass[4][2] > posterior.enclosed_mass[4][2]
    @test_throws DimensionMismatch fit_nfw(edges,k,cov[2:end,:]; g...)
    @test_throws DimensionMismatch nfw_posterior(edges,k,cov; g..., grid_size=513)
    @test_throws DimensionMismatch lss_covariance(angles,ell,power[1:2])
end
