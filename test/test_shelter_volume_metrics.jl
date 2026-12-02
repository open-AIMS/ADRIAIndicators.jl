"""
Tests for shelter volume metrics.
"""

using Test

using ADRIAIndicators: absolute_shelter_volume, relative_shelter_volume, maximum_colony_volume

@testset "Absolute Shelter Volume" begin
    n_tsteps, n_groups, n_sizes, n_locs = 2, 2, 3, 2
    relative_cover = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
    planar_area_params = zeros(Float64, n_groups, n_sizes, 2)
    habitable_area = [100.0, 200.0]

    relative_cover[1, 1, :, 1] = [0.1, 0.1, 0.05]
    relative_cover[1, 2, :, 1] = [0.05, 0.05, 0.2]

    relative_cover[2, 1, :, 2] = [0.0, 0.05, 0.3]
    relative_cover[2, 2, :, 2] = [0.2, 0.0, 0.05]

    colony_mean_diam_cm = [
        100.0 100.0 100.0;
        100.0 100.0 100.0;
    ]

    # Make shelter volume per m² equal to 0.1
    planar_area_params[:, :, 1] .= 0.0 # intercept
    planar_area_params[:, :, 2] .= 1.0 # coefficient

    asv = absolute_shelter_volume(
        relative_cover, colony_mean_diam_cm, planar_area_params, habitable_area
    )

    @test all(asv[1, :, :, 2] .≈ 0.0)
    @test all(asv[2, :, :, 1] .≈ 0.0)
    @test all(asv[1, :, :, 1] .≈ (relative_cover[1, :, :, 1] .* habitable_area[1] .* 0.1))
    @test all(asv[2, :, :, 2] .≈ (relative_cover[2, :, :, 2] .* habitable_area[2]) .* 0.1)

    colony_mean_diam_cm = [
        15.0 20.0 25.0;
        20.0 25.0 30.0;
    ]
    planar_area_params[1, :, :] = [
        -8.32 2.5;
        -7.37 2.34;
        -8.31 2.47
    ]
    planar_area_params[2, :, :] = [
        -7.37 2.34;
        -8.31 2.47;
        -9.69 2.49
    ]

    sv = exp.(
        planar_area_params[:, :, 1] .+
        planar_area_params[:, :, 2] .* log.(colony_mean_diam_cm)
    )
    sv .*= 0.001

    asv = absolute_shelter_volume(
        relative_cover, colony_mean_diam_cm, planar_area_params, habitable_area
    )
    @test size(asv) == (n_tsteps, n_groups, n_sizes, n_locs)
    @test all(
        asv .≈ (
            relative_cover .* reshape(habitable_area, (1, 1, 1, :)) .*
            reshape(sv, (1, 2, 3, 1))
        )
    )
end

@testset "Relative Shelter Volume" begin
    n_tsteps, n_groups, n_sizes, n_locs = 2, 2, 3, 2
    relative_cover = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
    planar_area_params = zeros(Float64, n_groups, n_sizes, 2)
    habitable_area = [100.0, 200.0]

    relative_cover[1, 1, :, 1] = [0.1, 0.1, 0.05]
    relative_cover[1, 2, :, 1] = [0.05, 0.05, 0.2]

    relative_cover[2, 1, :, 2] = [0.0, 0.05, 0.3]
    relative_cover[2, 2, :, 2] = [0.2, 0.0, 0.05]

    colony_mean_diam_cm = [
        100.0 100.0 100.0;
        100.0 100.0 100.0;
    ]

    # Make shelter volume per m² equal to 0.1
    planar_area_params[:, :, 1] .= 0.0 # intercept
    planar_area_params[:, :, 2] .= 1.0 # coefficient

    rsv = relative_shelter_volume(
        relative_cover,
        colony_mean_diam_cm,
        planar_area_params,
        habitable_area,
        (100.0, 0.0, 1.0)
    )
    
    # One reference coral per m²:
    # diameter 100cm => radius 0.5m
    # area = π * 0.5^2 = π * 0.25
    prop_cov = π * 0.25

    @test all(rsv[1, :, :, 2] .≈ 0.0)
    @test all(rsv[2, :, :, 1] .≈ 0.0)
    @test all(rsv[1, :, :, 1] .≈ relative_cover[1, :, :, 1] ./ prop_cov)
    @test all(rsv[2, :, :, 2] .≈ relative_cover[2, :, :, 2] ./ prop_cov)

    colony_mean_diam_cm = [
        15.0 20.0 25.0;
        20.0 25.0 30.0;
    ]
    planar_area_params[1, :, :] = [
        -8.32 2.5;
        -7.37 2.34;
        -8.31 2.47 # largest planar area
    ]
    planar_area_params[2, :, :] = [
        -7.37 2.34;
        -8.31 2.47;
        -9.69 2.49
    ]

    sv = exp.(
        planar_area_params[:, :, 1] .+
        planar_area_params[:, :, 2] .* log.(colony_mean_diam_cm)
    )
    sv .*= 0.001

    # MSV = sv[reference] * prop_cov * habitable_area
    prop_cov = π * (25.0 / (100.0 * 2.0))^2
    msv = sv[1, 3] .* habitable_area .* prop_cov
    rsv = relative_shelter_volume(
        relative_cover,
        colony_mean_diam_cm,
        planar_area_params,
        habitable_area,
        (25.0, -8.31, 2.47)
    )
    @test size(rsv) == (n_tsteps, n_groups, n_sizes, n_locs)
    @test all(
        rsv .≈
        (
            relative_cover .* reshape(habitable_area, (1, 1, 1, :)) .*
            reshape(sv, (1, 2, 3, 1))
        ) ./ reshape(msv, (1, 1, 1, 2))
    )
end

@testset "Maximum Colony Volume" begin
    @testset "Scalar Method" begin
        # exp(0 + 1 * log(100)) L/cm² = 100 L/cm² => 0.1 m³/m²
        @test maximum_colony_volume(100.0, 0.0, 1.0) ≈ 0.1
        # exp(log(2) + 2 * log(10)) = 2 * 10^2 = 200 => 0.2
        @test maximum_colony_volume(10.0, log(2.0), 2.0) ≈ 0.2
    end

    @testset "Array Method" begin
        colony_mean_diam_cm = [
            10.0 20.0;
            30.0 40.0
        ]
        planar_area_params = zeros(Float64, 2, 2, 2)
        planar_area_params[:, :, 2] .= 1.0
        planar_area_params[1, 2, 1] = log(3.0)
        planar_area_params[1, 1, 2] = 2.0

        # Volumes (m³/m²):
        # (1, 1): 10^2 * 1e-3 = 0.1
        # (1, 2): 3 * 20 * 1e-3 = 0.06
        # (2, 1): 30 * 1e-3 = 0.03
        # (2, 2): 40 * 1e-3 = 0.04
        @test maximum_colony_volume(colony_mean_diam_cm, planar_area_params) ≈ 0.1

        planar_area_params[1, 1, 2] = 1.0
        @test maximum_colony_volume(colony_mean_diam_cm, planar_area_params) ≈ 0.06
    end
end
