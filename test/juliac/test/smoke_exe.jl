# Run the compiled smoke executable and compare every series it prints with the result of
# the same package call in plain Julia.
#
#     cd test/juliac && julia --project=. test/smoke_exe.jl build/bin/adria_smoke

import ADRIAIndicators as AI
include(joinpath(@__DIR__, "..", "src", "synthetic.jl"))

# Mixed-precision references are computed into a Float32 buffer, as the wrappers do.
rtc32 = zeros(Float32, NT, NG)
AI.relative_taxa_cover!(synth_cover(Float32), synth_area(Float64), rtc32)
juv32 = zeros(Float32, NT, NL)
AI.juvenile_indicator!(
    synth_cover(Float32), synth_mask() .!= 0x00, synth_area(Float64), synth_diameters(),
    MAX_JUV_DENSITY, juv32
)
scen(is_relative, return_relative) = AI.scenario_metric(
    synth_cover(Float64), synth_area(Float64), 4; is_relative, return_relative
)

expected = Dict(
    "rtc_f64" => (AI.relative_taxa_cover(synth_cover(Float64), synth_area(Float64)), 1e-12),
    "rtc_f32_f64" => (rtc32, 1e-5),
    "ltmp_f64" => (
        AI.relative_cover_to_ltmp_cover(
            synth_cover(Float64), synth_area(Float64), synth_reef(Float64), 4
        ),
        1e-12
    ),
    "juv_f32_f64" => (juv32, 1e-5),
    "rci_f64" => (AI.reef_condition_index(synth_rci()...), 1e-12),
    "scen_f64_11" => (scen(true, true), 1e-12),
    "scen_f64_10" => (scen(true, false), 1e-12),
    "scen_f64_01" => (scen(false, true), 1e-12)
)
statuses = Dict(
    "rtc_f64" => 0, "rtc_f32_f64" => 0, "ltmp_f64" => 0, "juv_f32_f64" => 0,
    "rci_f64" => 0, "scen_f64_11" => 0, "scen_f64_10" => 0, "scen_f64_01" => 0,
    "ltmp_bad_location_dim" => 2, "rtc_zero_dim" => 1
)
known = union(keys(expected), ("$name.status" for name in keys(statuses)))

# Each line is `name index value`, with indices 1, 2, ... in order within a series.
# The exit code is checked after parsing, so the printed results are reported either way.
out = IOBuffer()
proc = run(pipeline(ignorestatus(`$(ARGS[1])`); stdout=out))

ok = true
got = Dict{String,Vector{Float64}}()
for line in eachline(seekstart(out))
    fields = split(line)
    if length(fields) != 3 || fields[1] ∉ known ||
        tryparse(Int, fields[2]) != length(get(got, fields[1], ())) + 1
        println("MALFORMED: $line")
        global ok = false  # without `global`, this would assign a new loop-local `ok`
        continue
    end
    push!(get!(got, fields[1], Float64[]), parse(Float64, fields[3]))
end

for (name, (ref, rtol)) in expected
    values = get(got, name, Float64[])
    if length(values) != length(ref) || !all(isapprox.(values, vec(ref); rtol))
        println("MISMATCH $name: got $values, expected $(vec(ref))")
        global ok = false
    end
end
for (name, code) in statuses
    status = get(got, "$name.status", nothing)
    if status != [code]
        println("MISMATCH $name.status: got $status, expected $code")
        global ok = false
    end
end
if !success(proc)
    println("$(ARGS[1]) exited with code $(proc.exitcode)")
    ok = false
end

# Trimming verifies only the wrappers reachable from `app.jl`, so each one must be called.
wrapper_names(path, pattern) = Set(m[1] for m in eachmatch(pattern, read(path, String)))
src = joinpath(@__DIR__, "..", "src")
defined = wrapper_names(
    joinpath(src, "ADRIAIndicatorsC.jl"), r"@ccallable function (adria_\w+)\("
)
called = wrapper_names(joinpath(src, "app.jl"), r"\bC\.(adria_\w+)\(")
for name in sort!(collect(setdiff(defined, called)))
    println("UNEXERCISED wrapper: $name is defined but never called from app.jl")
    global ok = false
end

println(ok ? "smoke_exe ok ($(length(got)) series)" : "smoke_exe FAILED")
exit(ok ? 0 : 1)
