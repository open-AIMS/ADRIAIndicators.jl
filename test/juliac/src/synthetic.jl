# Deterministic synthetic inputs shared by app.jl and test/smoke_exe.jl. No RNG, so the
# compiled binary, plain Julia and test/smoke_lib.py (which mirrors these formulas) all see
# identical data.

const NT, NG, NS, NL = 3, 2, 4, 5
const MAX_JUV_DENSITY = 51.8

synth_cover(::Type{T}) where {T<:Real} =
    T[0.01 * (1 + mod(t + 2g + 3s + 5l, 7)) for t in 1:NT, g in 1:NG, s in 1:NS, l in 1:NL]
synth_area(::Type{T}) where {T<:Real} = T[1.0e5 * l for l in 1:NL]
synth_reef(::Type{T}) where {T<:Real} = T[1.5e5 * l for l in 1:NL]
synth_mask() = UInt8[s <= 2 for g in 1:NG, s in 1:NS]
synth_diameters() = Float64[0.025 * s for g in 1:NG, s in 1:NS]

# Reef condition index inputs (LTMP cover, shelter volume, juvenile indicator), each 2 x 12.
# Column 4(c - 1) + i puts criterion c at (row 1) and just below (row 2) its threshold for
# level i + 1. The next criterion meets every level and the third none, so that threshold
# alone decides the level.
const RCI_PROBES = (
    (0.15, 0.25, 0.35, 0.45), (0.25, 0.30, 0.35, 0.45), (0.20, 0.25, 0.30, 0.35)
)

function synth_rci()
    inputs = (zeros(2, 12), zeros(2, 12), zeros(2, 12))
    for c in 1:3, i in 1:4
        l = 4(c - 1) + i
        inputs[c][1, l] = RCI_PROBES[c][i]
        inputs[c][2, l] = RCI_PROBES[c][i] - 0.001
        inputs[mod1(c + 1, 3)][:, l] .= 1.0
    end
    return inputs
end
