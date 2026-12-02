using Test
using ADRIAIndicators: scenario_metric, scenario_metric!

@testset "Scenario Metric" begin
    metric_data = cat([1.0 2.0; 3.0 4.0], [5.0 6.0; 7.0 8.0], [9.0 10.0; 11.0 12.0], dims=3)
    # size: (2, 2, 3)

    location_area = [10.0, 20.0, 30.0]
    total_area = sum(location_area)
    location_dim = 3

    @testset "Relative In, Relative Out" begin
        result = scenario_metric(metric_data, location_area, location_dim)

        # Manual calculation
        abs_metric = metric_data .* reshape(location_area, (1, 1, 3))
        agg_metric = sum(abs_metric, dims=3)
        expected = agg_metric / total_area

        @test result ≈ dropdims(expected, dims=3)
    end

    @testset "Relative In, Absolute Out" begin
        result = scenario_metric(metric_data, location_area, location_dim; return_relative=false)

        # Manual calculation
        abs_metric = metric_data .* reshape(location_area, (1, 1, 3))
        expected = sum(abs_metric, dims=3)

        @test result ≈ dropdims(expected, dims=3)
    end

    @testset "Absolute In, Relative Out" begin
        result = scenario_metric(metric_data, location_area, location_dim; is_relative=false)

        # Manual calculation
        agg_metric = sum(metric_data, dims=3)
        expected = agg_metric / total_area

        @test result ≈ dropdims(expected, dims=3)
    end

    @testset "Absolute In, Absolute Out" begin
        result = scenario_metric(metric_data, location_area, location_dim; is_relative=false, return_relative=false)

        # Manual calculation
        expected = sum(metric_data, dims=3)

        @test result ≈ dropdims(expected, dims=3)
    end

    @testset "In-place, location dimension $(d)" for d in 1:3
        area = location_area[1:size(metric_data, d)]
        out_size = Tuple(size(metric_data, k) for k in 1:3 if k != d)
        for is_relative in (true, false), return_relative in (true, false)
            weights = reshape(area, ntuple(k -> k == d ? length(area) : 1, 3))
            abs_metric = is_relative ? metric_data .* weights : metric_data
            expected = dropdims(sum(abs_metric; dims=d); dims=d)
            expected = return_relative ? expected ./ sum(area) : expected

            out = zeros(out_size)
            scenario_metric!(
                metric_data, area, d, out; is_relative=is_relative,
                return_relative=return_relative
            )
            @test out ≈ expected
            @test scenario_metric(
                metric_data, area, d; is_relative=is_relative,
                return_relative=return_relative
            ) ≈ expected
        end
    end

    @testset "Mixed element types" begin
        result = scenario_metric(Float32.(metric_data), location_area, location_dim)
        @test result isa Array{Float64,2}
        @test result ≈ scenario_metric(metric_data, location_area, location_dim)

        out = zeros(Float32, 2, 2)
        scenario_metric!(metric_data, [10, 20, 30], location_dim, out)
        @test out ≈ result
    end

    @testset "Invalid arguments" begin
        @test_throws ArgumentError scenario_metric(metric_data, location_area, 0)
        @test_throws ArgumentError scenario_metric(metric_data, location_area, 4)
        @test_throws DimensionMismatch scenario_metric(metric_data, [1.0, 2.0], location_dim)
        @test_throws DimensionMismatch scenario_metric!(
            metric_data, location_area, location_dim, zeros(2, 3)
        )
        @test_throws DimensionMismatch scenario_metric!(
            metric_data, location_area, location_dim, zeros(2)
        )
    end
end
