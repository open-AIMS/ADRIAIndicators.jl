"""
Tests for reef indices.
"""

using Test
using ADRIAIndicators: reef_condition_index, reef_condition_index!, reef_tourism_index,
    reef_tourism_index!, reef_tourism_index_no_rubble, reef_tourism_index_no_rubble!,
    reef_biodiversity_condition_index, reef_biodiversity_condition_index!, reef_fish_index,
    reef_fish_index!

@testset "Reef Condition Index" begin

    @testset "Very Good Condition" begin
        # All metrics are high enough to pass all thresholds
        rc = fill(0.5, 1, 1)
        sv = fill(0.5, 1, 1)
        juv = fill(0.4, 1, 1)
        rubble = fill(0.1, 1, 1)  # High health contribution (rubble_comp = 0.9)

        expected_rci = [0.9]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end

    @testset "Good Condition" begin
        # Metrics are set to fail the "Very Good" thresholds but pass "Good" and lower
        rc = fill(0.40, 1, 1)
        sv = fill(0.40, 1, 1)
        juv = fill(0.32, 1, 1)
        rubble = fill(0.18, 1, 1)

        expected_rci = [0.7]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end

    @testset "Fair Condition" begin
        # Metrics are set to fail "Very Good" and "Good" but pass "Fair" and lower
        rc = fill(0.30, 1, 1)
        sv = fill(0.32, 1, 1)
        juv = fill(0.28, 1, 1)
        rubble = fill(0.22, 1, 1)

        expected_rci = [0.5]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end

    @testset "Poor Condition" begin
        # Metrics are set to only pass the "Poor" threshold
        rc = fill(0.20, 1, 1)
        sv = fill(0.28, 1, 1)
        juv = fill(0.22, 1, 1)
        rubble = fill(0.28, 1, 1)

        expected_rci = [0.3]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end

    @testset "Very Poor Condition" begin
        # Metrics are so low they fail all thresholds
        rc = fill(0.0, 1, 1)
        sv = fill(0.0, 1, 1)
        juv = fill(0.0, 1, 1)
        rubble = fill(0.9, 1, 1)

        expected_rci = [0.1]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end

    @testset "Combined Matrix Test" begin
        # Each column represents a different condition category from VG to VP
        rc =     [0.5 0.40 0.30 0.20 0.0]
        sv =     [0.5 0.40 0.32 0.28 0.0]
        juv =    [0.4 0.32 0.28 0.22 0.0]
        rubble = [0.1 0.18 0.22 0.28 0.9]

        expected_rci = [0.9 0.7 0.5 0.3 0.1]
        actual_rci = reef_condition_index(rc, sv, juv, rubble)

        @test actual_rci ≈ expected_rci
    end
end

@testset "Reef Tourism Index" begin

    @testset "Core Calculation and Rounding" begin
        # Inputs chosen to produce a value that requires rounding.
        # Raw value = -0.871 + 0.5 * (0.7678 + 0.2945 + 0.8371 + 0.7764)
        # Clamped value = 0.4669 
        # Rounded value = 0.47
        rc =     fill(0.5, 1, 1)
        sv =     fill(0.5, 1, 1)
        juv =    fill(0.5, 1, 1)
        rubble = fill(0.5, 1, 1)

        expected_rti = [0.47]

        # Test the wrapper function
        actual_rti_wrapper = reef_tourism_index(rc, sv, juv, rubble)
        @test actual_rti_wrapper ≈ expected_rti
    end

    @testset "Dimension Mismatch" begin
        rc =     zeros(1, 2)
        sv =     zeros(1, 2)
        juv =    zeros(1, 2)
        rubble = zeros(1, 1) # Mismatched dimension

        @test_throws DimensionMismatch reef_tourism_index(rc, sv, juv, rubble)
    end

    @testset "Combined Matrix Test" begin
        # Each column represents a different test case:
        # 1. Standard/Rounding Case
        # 2. Upper Clamp Case
        # 3. Lower Clamp Case (with negative inputs)
        # 4. Zero Input Case
        rc =     [0.5 1.0 -1.0 0.2]
        sv =     [0.5 1.0 -1.0 0.2]
        juv =    [0.5 1.0 -1.0 0.2]
        rubble = [0.5 1.0 -1.0 0.2]

        expected_rti = [0.47 0.9 0.1 0.13]
        actual_rti = reef_tourism_index(rc, sv, juv, rubble)

        @test actual_rti ≈ expected_rti
    end
end

@testset "Reef Condition Index (3 inputs)" begin

    @testset "Very Good Condition" begin
        # All metrics are high enough to pass all thresholds
        rc = fill(0.5, 1, 1)
        sv = fill(0.5, 1, 1)
        juv = fill(0.4, 1, 1)

        expected_rci = [0.9]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end

    @testset "Good Condition" begin
        # Metrics are set to fail the "Very Good" thresholds but pass "Good" and lower
        rc = fill(0.40, 1, 1)
        sv = fill(0.40, 1, 1)
        juv = fill(0.35, 1, 1)

        expected_rci = [0.7]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end

    @testset "Fair Condition" begin
        # Metrics are set to fail "Very Good" and "Good" but pass "Fair" and lower
        rc = fill(0.30, 1, 1)
        sv = fill(0.32, 1, 1)
        juv = fill(0.28, 1, 1)

        expected_rci = [0.5]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end

    @testset "Poor Condition" begin
        # Metrics are set to only pass the "Poor" threshold
        rc = fill(0.20, 1, 1)
        sv = fill(0.31, 1, 1)
        juv = fill(0.20, 1, 1)

        expected_rci = [0.3]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end

    @testset "Very Poor Condition" begin
        # Metrics are so low they fail all thresholds
        rc = fill(0.0, 1, 1)
        sv = fill(0.0, 1, 1)
        juv = fill(0.0, 1, 1)

        expected_rci = [0.1]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end

    @testset "Combined Matrix Test" begin
        # Each column represents a different condition category from VG to VP
        rc =  [0.5 0.40 0.30 0.20 0.0]
        sv =  [0.5 0.40 0.32 0.31 0.0]
        juv = [0.4 0.32 0.28 0.20 0.0]

        expected_rci = [0.9 0.7 0.5 0.3 0.1]
        actual_rci = reef_condition_index(rc, sv, juv)

        @test actual_rci ≈ expected_rci
    end
end


@testset "Reef Tourism Index No Rubble" begin

    @testset "Core Calculation and Rounding" begin
        # Inputs chosen to produce a value that requires rounding.
        # Raw value = 0.47947 + 0.1 * (0.12764 + 0.31946 + 0.11676 - 0.0036065)
        #           = 0.47947 + 0.1 * 0.5602535 = 0.47947 + 0.05602535 = 0.53549535
        # Clamped value = 0.53549535
        # Rounded value = 0.54
        rc =     fill(0.1, 1, 1)
        ce =     fill(0.1, 1, 1)
        sv =     fill(0.1, 1, 1)
        juv =    fill(0.1, 1, 1)

        expected_rti = [0.54]

        actual_rti_wrapper = reef_tourism_index_no_rubble(rc, ce, sv, juv)
        @test actual_rti_wrapper ≈ expected_rti
    end

    @testset "Dimension Mismatch" begin
        rc =     zeros(1, 2)
        ce =     zeros(1, 2)
        sv =     zeros(1, 2)
        juv =    zeros(1, 1) # Mismatched dimension

        @test_throws DimensionMismatch reef_tourism_index_no_rubble(rc, ce, sv, juv)
    end

    @testset "Combined Matrix Test" begin
        # Each column represents a different test case:
        # 1. Standard/Rounding Case
        # 2. Upper Clamp Case
        # 3. Lower Clamp Case (with negative inputs)
        # 4. Zero Input Case
        rc =     [0.1 1.0 -1.0 0.0]
        ce =     [0.1 1.0 -1.0 0.0]
        sv =     [0.1 1.0 -1.0 0.0]
        juv =    [0.1 1.0 -1.0 0.0]

        # Expected values calculated from the linear model coefficients
        # Case 1: 0.54 (as above)
        # Case 2 (Upper Clamp): Raw = 0.47947 + (0.12764 + 0.31946 + 0.11676 - 0.0036065) = 1.0397235 -> 0.9
        # Case 3 (Lower Clamp): Raw = 0.47947 - 0.5602535 = -0.0807835 -> 0.1
        # Case 4 (Zero): Raw = 0.47947 -> 0.48
        expected_rti = [0.54 0.9 0.1 0.48]
        actual_rti = reef_tourism_index_no_rubble(rc, ce, sv, juv)

        @test actual_rti ≈ expected_rti
    end
end

@testset "Reef Biodiversity Condition Index" begin

    @testset "Mean of Inputs" begin
        rc = [0.3 0.6]
        cd = [0.6 0.9]
        sv = [0.0 0.3]

        expected_rbci = [0.3 0.6]
        actual_rbci = reef_biodiversity_condition_index(rc, cd, sv)

        @test size(actual_rbci) == size(rc)
        @test actual_rbci ≈ expected_rbci
    end

    @testset "Clamping" begin
        # Means: 1.2 (clamped to 1.0), -0.5 (clamped to 0.0), 1.0 (boundary)
        rc = [1.5 -0.5 1.0]
        cd = [1.2 -0.5 1.0]
        sv = [0.9 -0.5 1.0]

        expected_rbci = [1.0 0.0 1.0]
        actual_rbci = reef_biodiversity_condition_index(rc, cd, sv)

        @test actual_rbci ≈ expected_rbci
    end

    @testset "Dimension Mismatch" begin
        rc = zeros(1, 2)
        cd = zeros(1, 2)
        sv = zeros(1, 1)

        @test_throws DimensionMismatch reef_biodiversity_condition_index(rc, cd, sv)
    end
end

@testset "Reef Fish Index" begin

    @testset "Core Calculation and Rounding" begin
        # SC = 1.232 + 0.007476 * (rc * 100), RFI = 0.01 * (-1623.6 + 1883.3 * SC)
        # rc = 0.0:  SC = 1.232,  RFI = 6.966256   -> 6.97
        # rc = 0.25: SC = 1.4189, RFI = 10.4861437 -> 10.49
        # rc = 0.5:  SC = 1.6058, RFI = 14.0060314 -> 14.01
        # rc = 1.0:  SC = 1.9796, RFI = 21.0458068 -> 21.05
        rc = [0.0 0.25; 0.5 1.0]

        expected_rfi = [6.97 10.49; 14.01 21.05]
        actual_rfi = reef_fish_index(rc)

        @test size(actual_rfi) == size(rc)
        @test actual_rfi ≈ expected_rfi
    end
end

@testset "Reef Condition Index Precision" begin

    @testset "Mixed Precision Threshold Boundary" begin
        # A Float64 shelter volume of exactly 0.30 meets the 0.30 threshold regardless of the
        # precision of the other inputs.
        mixed = reef_condition_index(fill(0.40f0, 1, 1), fill(0.30, 1, 1), fill(0.0, 1, 1))
        all_f64 = reef_condition_index(fill(0.40, 1, 1), fill(0.30, 1, 1), fill(0.0, 1, 1))

        @test eltype(mixed) == Float64
        @test mixed == all_f64 == fill(0.5, 1, 1)
    end

    @testset "Mixed Precision Values" begin
        rc = Float32[0.40 0.0]
        sv = [0.40 0.30]
        juv = Float32[0.0 0.25]
        rubble = [0.15 0.5]

        # Float32 inputs into a Float64 buffer give the Float64 index values.
        out = zeros(Float64, 1, 2)
        reef_condition_index!(rc, sv, juv, rubble, out)
        @test out == [0.7 0.5]

        out32 = zeros(Float32, 1, 2)
        reef_condition_index!(rc, sv, juv, out32)
        @test out32 == Float32[0.7 0.5]

        @test reef_condition_index([1 0], [1 0], [0 0]) == [0.9 0.1]
    end

    @testset "Float32 Threshold Boundaries" begin
        # All-Float32 inputs are compared against Float32 thresholds: a value equal to
        # Float32(threshold) meets it and its predecessor does not.
        rc = Float32[0.35 prevfloat(0.35f0) 0.15 0.0]
        sv = Float32[0.35 0.35 0.25 prevfloat(0.25f0)]
        juv = Float32[0.0 0.0 0.0 0.20]

        @test reef_condition_index(rc, sv, juv) == Float32[0.7 0.5 0.3 0.1]

        # Rubble is inverted in Float64 arithmetic: 1.0 - 0.2f0 is below Float32(0.8), so
        # only the 0.75 rubble threshold is met, while 1.0 - 0.1f0 meets Float32(0.9).
        rc = Float32[0.25 0.45]
        sv = Float32[0.0 0.0]
        juv = Float32[0.0 0.0]
        rubble = Float32[0.2 0.1]

        @test reef_condition_index(rc, sv, juv, rubble) == Float32[0.3 0.9]
    end
end

@testset "Index Dimension Mismatch" begin
    good = zeros(2, 3)
    bad = zeros(2, 2)

    for i in 1:4
        args = [i == j ? bad : good for j in 1:4]
        @test_throws DimensionMismatch reef_condition_index!(args...)
    end
    @test_throws DimensionMismatch reef_condition_index(good, good, bad)

    for i in 1:5
        args = [i == j ? bad : good for j in 1:5]
        @test_throws DimensionMismatch reef_condition_index!(args...)
    end
    @test_throws DimensionMismatch reef_condition_index(good, good, good, bad)

    for i in 1:4
        args = [i == j ? bad : good for j in 1:4]
        @test_throws DimensionMismatch reef_biodiversity_condition_index!(args...)
    end

    for i in 1:5
        args = [i == j ? bad : good for j in 1:5]
        @test_throws DimensionMismatch reef_tourism_index_no_rubble!(args...)
        @test_throws DimensionMismatch reef_tourism_index!(args...)
    end

    @test_throws DimensionMismatch reef_fish_index!(good, bad)
end
