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
