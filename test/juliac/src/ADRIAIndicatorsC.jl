"""
C-callable wrappers around a representative set of in-place ADRIAIndicators methods.

Arrays are column-major: callers pass Fortran-ordered buffers (or reverse the dimensions).
Dimensions are `Int64`, masks and flags are `UInt8` (0 or 1). Every wrapper returns `OK`,
`ERR_DIMS` if a dimension is not positive, or `ERR_EXCEPTION` if the package threw.
"""
module ADRIAIndicatorsC

import ADRIAIndicators as AI

const OK = Cint(0)
const ERR_DIMS = Cint(1)
const ERR_EXCEPTION = Cint(2)

"""
    _guarded(f, dims::Int64...)::Cint

Run `f()` if every dimension is positive and map the outcome to a return code. The exception
is discarded: printing it is not trim-friendly, and it must not unwind into C.
"""
function _guarded(f, dims::Int64...)::Cint
    all(>(0), dims) || return ERR_DIMS
    try
        f()
    catch
        return ERR_EXCEPTION
    end
    return OK
end

_wrap(p::Ptr, dims::Int64...) = unsafe_wrap(Array, p, dims)

function _relative_taxa_cover(
    rc::Ptr{<:Real}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    area::Ptr{<:Real}, out::Ptr{<:AbstractFloat}
)::Cint
    return _guarded(nt, ng, ns, nl) do
        AI.relative_taxa_cover!(
            _wrap(rc, nt, ng, ns, nl), _wrap(area, nl), _wrap(out, nt, ng)
        )
    end
end

Base.@ccallable function adria_relative_taxa_cover_f64(
    rc::Ptr{Float64}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    area::Ptr{Float64}, out::Ptr{Float64}
)::Cint
    return _relative_taxa_cover(rc, nt, ng, ns, nl, area, out)
end

Base.@ccallable function adria_relative_taxa_cover_f32_f64(
    rc::Ptr{Float32}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    area::Ptr{Float64}, out::Ptr{Float32}
)::Cint
    return _relative_taxa_cover(rc, nt, ng, ns, nl, area, out)
end

Base.@ccallable function adria_relative_cover_to_ltmp_cover_f64(
    rc::Ptr{Float64}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    habitable::Ptr{Float64}, reef::Ptr{Float64}, location_dim::Int64, out::Ptr{Float64}
)::Cint
    return _guarded(nt, ng, ns, nl) do
        AI.relative_cover_to_ltmp_cover!(
            _wrap(rc, nt, ng, ns, nl), _wrap(habitable, nl), _wrap(reef, nl),
            location_dim, _wrap(out, nt, ng, ns, nl)
        )
    end
end

Base.@ccallable function adria_juvenile_indicator_f32_f64(
    rc::Ptr{Float32}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    is_juvenile::Ptr{UInt8}, habitable::Ptr{Float64}, mean_diameters::Ptr{Float64},
    max_juv_density::Float64, out::Ptr{Float32}
)::Cint
    return _guarded(nt, ng, ns, nl) do
        # Copy into a BitMatrix: reinterpreting the bytes as Bool would be undefined
        # behaviour for values other than 0 and 1.
        mask = _wrap(is_juvenile, ng, ns) .!= 0x00
        AI.juvenile_indicator!(
            _wrap(rc, nt, ng, ns, nl), mask, _wrap(habitable, nl),
            _wrap(mean_diameters, ng, ns), max_juv_density, _wrap(out, nt, nl)
        )
    end
end

Base.@ccallable function adria_reef_condition_index_f64(
    ltmp_cover::Ptr{Float64}, shelter_volume::Ptr{Float64},
    juvenile_indicator::Ptr{Float64}, nt::Int64, nl::Int64, out::Ptr{Float64}
)::Cint
    return _guarded(nt, nl) do
        AI.reef_condition_index!(
            _wrap(ltmp_cover, nt, nl), _wrap(shelter_volume, nt, nl),
            _wrap(juvenile_indicator, nt, nl), _wrap(out, nt, nl)
        )
    end
end

Base.@ccallable function adria_scenario_metric_f64(
    metric::Ptr{Float64}, nt::Int64, ng::Int64, ns::Int64, nl::Int64,
    area::Ptr{Float64}, is_relative::UInt8, return_relative::UInt8, out::Ptr{Float64}
)::Cint
    return _guarded(nt, ng, ns, nl) do
        AI.scenario_metric!(
            _wrap(metric, nt, ng, ns, nl), _wrap(area, nl), 4, _wrap(out, nt, ng, ns);
            is_relative=is_relative != 0x00, return_relative=return_relative != 0x00
        )
    end
end

end # module
