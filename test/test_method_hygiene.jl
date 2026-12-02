"""
Method ambiguity and unbound type parameter checks.
"""

using Test
using ADRIAIndicators

@testset "Method hygiene" begin
    @test isempty(Test.detect_ambiguities(ADRIAIndicators))
    @test isempty(Test.detect_unbound_args(ADRIAIndicators))
end
