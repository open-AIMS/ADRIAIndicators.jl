# Executable entry point: call every wrapper on the synthetic inputs and print each result
# as `name index value` lines, plus a `name.status 1 code` line per call. Exits nonzero if
# any call returned an unexpected code. test/smoke_exe.jl checks the values.

include("ADRIAIndicatorsC.jl")
include("synthetic.jl")

# The wrappers are not exported: `using .ADRIAIndicatorsC` would leave them unresolved and
# fail the trim verifier.
import .ADRIAIndicatorsC as C

# Print to `Core.stdout`: `Base.stdout` is a global typed only as `IO`, so calls on it are
# dynamic and fail the trim verifier.
function report(name::String, status::Cint, expected::Cint)::Bool
    println(Core.stdout, name, ".status 1 ", status)
    return status == expected
end

function report(
    name::String, status::Cint, expected::Cint, out::Array{<:AbstractFloat}
)::Bool
    for i in eachindex(out)
        println(Core.stdout, name, " ", i, " ", Float64(out[i]))
    end
    return report(name, status, expected)
end

function (@main)(args::Vector{String})::Cint
    rc64, rc32 = synth_cover(Float64), synth_cover(Float32)
    area, reef = synth_area(Float64), synth_reef(Float64)
    mask, diameters = synth_mask(), synth_diameters()
    lc, sv, ji = synth_rci()
    ok = true

    rtc = zeros(Float64, NT, NG)
    st = GC.@preserve rc64 area rtc C.adria_relative_taxa_cover_f64(
        pointer(rc64), NT, NG, NS, NL, pointer(area), pointer(rtc)
    )
    ok &= report("rtc_f64", st, C.OK, rtc)

    rtc32 = zeros(Float32, NT, NG)
    st = GC.@preserve rc32 area rtc32 C.adria_relative_taxa_cover_f32_f64(
        pointer(rc32), NT, NG, NS, NL, pointer(area), pointer(rtc32)
    )
    ok &= report("rtc_f32_f64", st, C.OK, rtc32)

    ltmp = zeros(Float64, NT, NG, NS, NL)
    st = GC.@preserve rc64 area reef ltmp C.adria_relative_cover_to_ltmp_cover_f64(
        pointer(rc64), NT, NG, NS, NL, pointer(area), pointer(reef), 4, pointer(ltmp)
    )
    ok &= report("ltmp_f64", st, C.OK, ltmp)

    juv = zeros(Float32, NT, NL)
    st = GC.@preserve rc32 mask area diameters juv C.adria_juvenile_indicator_f32_f64(
        pointer(rc32), NT, NG, NS, NL, pointer(mask), pointer(area), pointer(diameters),
        MAX_JUV_DENSITY, pointer(juv)
    )
    ok &= report("juv_f32_f64", st, C.OK, juv)

    rci = zeros(Float64, size(lc))
    st = GC.@preserve lc sv ji rci C.adria_reef_condition_index_f64(
        pointer(lc), pointer(sv), pointer(ji), size(lc)..., pointer(rci)
    )
    ok &= report("rci_f64", st, C.OK, rci)

    # Asymmetric flags catch `is_relative` and `return_relative` being swapped.
    scenario_flags = (
        ("scen_f64_11", 0x01, 0x01), ("scen_f64_10", 0x01, 0x00),
        ("scen_f64_01", 0x00, 0x01)
    )
    for (name, is_relative, return_relative) in scenario_flags
        scen = zeros(Float64, NT, NG, NS)
        st = GC.@preserve rc64 area scen C.adria_scenario_metric_f64(
            pointer(rc64), NT, NG, NS, NL, pointer(area), is_relative, return_relative,
            pointer(scen)
        )
        ok &= report(name, st, C.OK, scen)
    end

    # Error paths: the package throws for an invalid location_dim; zero sizes are rejected
    # before any array is wrapped.
    st = GC.@preserve rc64 area reef ltmp C.adria_relative_cover_to_ltmp_cover_f64(
        pointer(rc64), NT, NG, NS, NL, pointer(area), pointer(reef), 7, pointer(ltmp)
    )
    ok &= report("ltmp_bad_location_dim", st, C.ERR_EXCEPTION)

    st = GC.@preserve rc64 area rtc C.adria_relative_taxa_cover_f64(
        pointer(rc64), 0, NG, NS, NL, pointer(area), pointer(rtc)
    )
    ok &= report("rtc_zero_dim", st, C.ERR_DIMS)

    return ok ? 0 : 1
end
