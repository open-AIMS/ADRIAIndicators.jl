"""
Tests for conversions between relative cover and LTMP cover.
"""

using Test
using ADRIAIndicators: relative_cover_to_ltmp_cover!, relative_cover_to_ltmp_cover,
    ltmp_cover_to_relative_cover!, ltmp_cover_to_relative_cover

# Habitable to reef area ratios of 0.5 and 0.25; total ratio 150 / 500 = 0.3
const HABITABLE_AREA = [50.0, 100.0]
const REEF_AREA = [100.0, 400.0]

@testset "Relative Cover to LTMP Cover" begin

    @testset "4D Cover" begin
        n_tsteps, n_groups, n_sizes, n_locs = 2, 2, 3, 2
        rel_cover = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
        rel_cover[:, :, :, 1] .= 0.4
        rel_cover[:, :, :, 2] .= 0.8
        rel_cover[2, 1, 3, 2] = 0.2

        expected = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
        expected[:, :, :, 1] .= 0.2
        expected[:, :, :, 2] .= 0.2
        expected[2, 1, 3, 2] = 0.05

        ltmp = relative_cover_to_ltmp_cover(rel_cover, HABITABLE_AREA, REEF_AREA, 4)
        @test size(ltmp) == size(rel_cover)
        @test ltmp ≈ expected

        out = fill(-1.0, size(rel_cover))
        @test isnothing(
            relative_cover_to_ltmp_cover!(rel_cover, HABITABLE_AREA, REEF_AREA, 4, out)
        )
        @test out ≈ expected
    end

    @testset "5D Cover" begin
        n_tsteps, n_groups, n_sizes, n_locs, n_scens = 2, 2, 2, 2, 3
        rel_cover = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs, n_scens)
        rel_cover[:, :, :, 1, :] .= 0.6
        rel_cover[:, :, :, 2, :] .= 0.4
        rel_cover[1, 2, 1, 1, 3] = 0.1

        expected = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs, n_scens)
        expected[:, :, :, 1, :] .= 0.3
        expected[:, :, :, 2, :] .= 0.1
        expected[1, 2, 1, 1, 3] = 0.05

        ltmp = relative_cover_to_ltmp_cover(rel_cover, HABITABLE_AREA, REEF_AREA, 4)
        @test size(ltmp) == size(rel_cover)
        @test ltmp ≈ expected

        out = zeros(Float64, size(rel_cover))
        relative_cover_to_ltmp_cover!(rel_cover, HABITABLE_AREA, REEF_AREA, 4, out)
        @test out ≈ expected
    end

    @testset "2D Cover" begin
        rel_cover = [0.2 0.4; 0.6 0.8]
        expected = [0.1 0.1; 0.3 0.2]

        @test relative_cover_to_ltmp_cover(rel_cover, HABITABLE_AREA, REEF_AREA, 2) ≈
            expected

        out = zeros(Float64, 2, 2)
        relative_cover_to_ltmp_cover!(rel_cover, HABITABLE_AREA, REEF_AREA, 2, out)
        @test out ≈ expected
    end

    @testset "Aggregated Locations" begin
        rel_cover = [0.5, 1.0, 0.1]
        expected = [0.15, 0.3, 0.03]

        @test relative_cover_to_ltmp_cover(rel_cover, HABITABLE_AREA, REEF_AREA, -1) ≈
            expected

        out = zeros(Float64, 3)
        relative_cover_to_ltmp_cover!(rel_cover, HABITABLE_AREA, REEF_AREA, -1, out)
        @test out ≈ expected
    end

    @testset "Dimension Mismatch" begin
        rel_cover = zeros(Float64, 2, 2, 3, 2)

        @test_throws DimensionMismatch relative_cover_to_ltmp_cover(
            rel_cover, [50.0, 100.0, 25.0], [100.0, 400.0, 50.0], 4
        )
        @test_throws DimensionMismatch relative_cover_to_ltmp_cover!(
            rel_cover, [50.0, 100.0, 25.0], [100.0, 400.0, 50.0], 4, similar(rel_cover)
        )
    end
end

@testset "LTMP Cover to Relative Cover" begin

    @testset "4D Cover" begin
        n_tsteps, n_groups, n_sizes, n_locs = 2, 2, 3, 2
        ltmp = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
        ltmp[:, :, :, 1] .= 0.2
        ltmp[:, :, :, 2] .= 0.1
        ltmp[1, 2, 2, 1] = 0.05

        expected = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs)
        expected[:, :, :, 1] .= 0.4
        expected[:, :, :, 2] .= 0.4
        expected[1, 2, 2, 1] = 0.1

        rel_cover = ltmp_cover_to_relative_cover(ltmp, HABITABLE_AREA, REEF_AREA, 4)
        @test size(rel_cover) == size(ltmp)
        @test rel_cover ≈ expected

        out = fill(-1.0, size(ltmp))
        @test isnothing(
            ltmp_cover_to_relative_cover!(ltmp, HABITABLE_AREA, REEF_AREA, 4, out)
        )
        @test out ≈ expected
    end

    @testset "5D Cover" begin
        n_tsteps, n_groups, n_sizes, n_locs, n_scens = 2, 2, 2, 2, 3
        ltmp = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs, n_scens)
        ltmp[:, :, :, 1, :] .= 0.3
        ltmp[:, :, :, 2, :] .= 0.1
        ltmp[2, 1, 2, 2, 1] = 0.2

        expected = zeros(Float64, n_tsteps, n_groups, n_sizes, n_locs, n_scens)
        expected[:, :, :, 1, :] .= 0.6
        expected[:, :, :, 2, :] .= 0.4
        expected[2, 1, 2, 2, 1] = 0.8

        rel_cover = ltmp_cover_to_relative_cover(ltmp, HABITABLE_AREA, REEF_AREA, 4)
        @test size(rel_cover) == size(ltmp)
        @test rel_cover ≈ expected

        out = zeros(Float64, size(ltmp))
        ltmp_cover_to_relative_cover!(ltmp, HABITABLE_AREA, REEF_AREA, 4, out)
        @test out ≈ expected
    end

    @testset "2D Cover" begin
        ltmp = [0.1 0.1; 0.3 0.2]
        expected = [0.2 0.4; 0.6 0.8]

        @test ltmp_cover_to_relative_cover(ltmp, HABITABLE_AREA, REEF_AREA, 2) ≈ expected

        out = zeros(Float64, 2, 2)
        ltmp_cover_to_relative_cover!(ltmp, HABITABLE_AREA, REEF_AREA, 2, out)
        @test out ≈ expected
    end

    @testset "Aggregated Locations" begin
        ltmp = [0.15, 0.3, 0.03]
        expected = [0.5, 1.0, 0.1]

        @test ltmp_cover_to_relative_cover(ltmp, HABITABLE_AREA, REEF_AREA, -1) ≈ expected

        out = zeros(Float64, 3)
        ltmp_cover_to_relative_cover!(ltmp, HABITABLE_AREA, REEF_AREA, -1, out)
        @test out ≈ expected
    end

    @testset "Dimension Mismatch" begin
        ltmp = zeros(Float64, 2, 2, 3, 2)

        @test_throws DimensionMismatch ltmp_cover_to_relative_cover(
            ltmp, [50.0, 100.0, 25.0], [100.0, 400.0, 50.0], 4
        )
        @test_throws DimensionMismatch ltmp_cover_to_relative_cover!(
            ltmp, [50.0, 100.0, 25.0], [100.0, 400.0, 50.0], 4, similar(ltmp)
        )
    end
end

@testset "Cover Conversion Round Trip" begin
    ltmp = reshape(collect(range(0.0, 0.25; length=2 * 2 * 3 * 2)), 2, 2, 3, 2)
    habitable_area = [120.0, 75.0]
    reef_area = [300.0, 90.0]

    rel_cover = ltmp_cover_to_relative_cover(ltmp, habitable_area, reef_area, 4)
    @test relative_cover_to_ltmp_cover(rel_cover, habitable_area, reef_area, 4) ≈ ltmp

    agg_ltmp = [0.1, 0.25, 0.4]
    agg_rel_cover = ltmp_cover_to_relative_cover(agg_ltmp, habitable_area, reef_area, -1)
    @test relative_cover_to_ltmp_cover(agg_rel_cover, habitable_area, reef_area, -1) ≈
        agg_ltmp
end

const CONVERSIONS = (
    (relative_cover_to_ltmp_cover!, relative_cover_to_ltmp_cover),
    (ltmp_cover_to_relative_cover!, ltmp_cover_to_relative_cover)
)

@testset "Invalid Location Dimension" begin
    cover = fill(0.5, 2, 3, 2)

    @testset "$(nameof(f))" for (f!, f) in CONVERSIONS
        for location_dim in (0, ndims(cover) + 1)
            @test_throws ArgumentError f(cover, HABITABLE_AREA, REEF_AREA, location_dim)
            @test_throws ArgumentError f!(
                cover, HABITABLE_AREA, REEF_AREA, location_dim, similar(cover)
            )
        end
    end
end

@testset "Output Buffer Size Mismatch" begin
    cover = fill(0.5, 2, 3, 2)

    @testset "$(nameof(f!))" for (f!, _) in CONVERSIONS
        @test_throws DimensionMismatch f!(
            cover, HABITABLE_AREA, REEF_AREA, 3, zeros(Float64, 2, 3, 3)
        )
    end
end

@testset "Mixed Precision" begin
    cover64 = reshape(collect(range(0.05, 0.95; length=2 * 3 * 2)), 2, 3, 2)
    cover32 = Float32.(cover64)
    int_habitable_area = [50, 100]
    int_reef_area = [100, 400]

    @testset "$(nameof(f))" for (f!, f) in CONVERSIONS
        for location_dim in (3, -1)
            expected = f(cover64, HABITABLE_AREA, REEF_AREA, location_dim)

            out32 = zeros(Float32, size(cover32))
            f!(cover32, HABITABLE_AREA, REEF_AREA, location_dim, out32)
            @test isapprox(out32, expected; rtol=1e-5)

            out64 = zeros(Float64, size(cover32))
            f!(cover32, HABITABLE_AREA, REEF_AREA, location_dim, out64)
            @test isapprox(out64, expected; rtol=1e-5)

            mixed = f(cover32, HABITABLE_AREA, REEF_AREA, location_dim)
            @test eltype(mixed) == Float64
            @test isapprox(mixed, expected; rtol=1e-5)

            with_int_areas = f(cover32, int_habitable_area, int_reef_area, location_dim)
            @test eltype(with_int_areas) == Float32
            @test isapprox(with_int_areas, expected; rtol=1e-5)

            @test @inferred(f(cover32, HABITABLE_AREA, REEF_AREA, location_dim)) isa
                Array{Float64,3}
            @test @inferred(f(cover32, int_habitable_area, int_reef_area, location_dim)) isa
                Array{Float32,3}
        end
    end
end

@testset "View Inputs" begin
    cover = reshape(collect(range(0.05, 0.95; length=2 * 3 * 2 * 2)), 2, 3, 2, 2)
    cover_view = view(cover, :, :, :, 2)
    areas = vcat(HABITABLE_AREA, 1.0)

    @testset "$(nameof(f))" for (f!, f) in CONVERSIONS
        for location_dim in (1, 3, -1)
            expected = f(copy(cover_view), HABITABLE_AREA, REEF_AREA, location_dim)

            out = zeros(Float64, 2, 3, 2, 2)
            out_view = view(out, :, :, :, 1)
            f!(cover_view, view(areas, 1:2), REEF_AREA, location_dim, out_view)
            @test out_view ≈ expected
            @test all(iszero, view(out, :, :, :, 2))
        end
    end
end
