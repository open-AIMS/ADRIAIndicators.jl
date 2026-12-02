"""
    _validate_conversion_args(cover::AbstractArray{<:Real,N}, habitable_area_m²::AbstractVector{<:Real}, reef_area_m²::AbstractVector{<:Real}, location_dim::Integer, out::AbstractArray{<:AbstractFloat,N}, cover_name::String, out_name::String)::Nothing where {N}

Check the arguments of a cover conversion. Throws a `DimensionMismatch` if the shapes are
inconsistent, and an `ArgumentError` if `location_dim` is neither -1 nor a dimension of
`cover` or if any array does not use 1-based indexing.
"""
function _validate_conversion_args(
    cover::AbstractArray{<:Real,N},
    habitable_area_m²::AbstractVector{<:Real},
    reef_area_m²::AbstractVector{<:Real},
    location_dim::Integer,
    out::AbstractArray{<:AbstractFloat,N},
    cover_name::String,
    out_name::String
)::Nothing where {N}
    _check_same_size(cover, cover_name, out, out_name)
    _check_same_size(habitable_area_m², "habitable_area_m²", reef_area_m², "reef_area_m²")
    if location_dim == -1
        return nothing
    end
    if !(1 <= location_dim <= N)
        throw(
            ArgumentError(
                "location_dim must be -1 or between 1 and $(N), got $(location_dim)."
            )
        )
    end
    _check_location_area(
        cover, cover_name, habitable_area_m², "habitable_area_m²", Int(location_dim)
    )

    return nothing
end

"""
    _scale_by_area_ratio!(out::AbstractArray{<:AbstractFloat,N}, cover::AbstractArray{<:Real,N}, numerator_area::AbstractVector{<:Real}, denominator_area::AbstractVector{<:Real}, location_dim::Integer)::Nothing where {N}

Multiply `cover` by `numerator_area ./ denominator_area` along `location_dim`, or by the ratio
of the area totals if `location_dim` is -1, and store the result in `out`. Assumes the
arguments have been validated.
"""
function _scale_by_area_ratio!(
    out::AbstractArray{<:AbstractFloat,N},
    cover::AbstractArray{<:Real,N},
    numerator_area::AbstractVector{<:Real},
    denominator_area::AbstractVector{<:Real},
    location_dim::Integer
)::Nothing where {N}
    P = promote_type(eltype(out), eltype(numerator_area), eltype(denominator_area))
    if location_dim == -1
        out .= cover .* _total_area(P, numerator_area) ./ _total_area(P, denominator_area)
        return nothing
    end

    # Iterate over columns so the inner loop runs along the contiguous first dimension
    d = Int(location_dim)
    columns = CartesianIndices(ntuple(k -> axes(cover, k + 1), Val(N - 1)))
    if d == 1
        @inbounds for J in columns, i in axes(cover, 1)
            out[i, J] = cover[i, J] * (P(numerator_area[i]) / P(denominator_area[i]))
        end
    else
        @inbounds for J in columns
            l = J[d - 1]
            ratio = P(numerator_area[l]) / P(denominator_area[l])
            for i in axes(cover, 1)
                out[i, J] = cover[i, J] * ratio
            end
        end
    end

    return nothing
end

"""
    relative_cover_to_ltmp_cover!(relative_cover::AbstractArray{<:Real,N}, habitable_area_m²::AbstractVector{<:Real}, reef_area_m²::AbstractVector{<:Real}, location_dim::Integer, out_ltmp_cover::AbstractArray{<:AbstractFloat,N})::Nothing where {N}

Convert relative cover to LTMP cover. If location dimension is -1, then assume the location
dimension has already been aggregated and multiply by the ratio of total habitable area to
total reef area.

The element type of `out_ltmp_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover (relative to habitable area) with value in [0, 1].
- `habitable_area_m²` : Habitable area of reef in m².
- `reef_area_m²` : Area of entire reef in m².
- `location_dim` : Index of the location dimension. Use -1 for no location dimension.
- `out_ltmp_cover` : Array buffer of the same shape as `relative_cover`.
"""
function relative_cover_to_ltmp_cover!(
    relative_cover::AbstractArray{<:Real,N},
    habitable_area_m²::AbstractVector{<:Real},
    reef_area_m²::AbstractVector{<:Real},
    location_dim::Integer,
    out_ltmp_cover::AbstractArray{<:AbstractFloat,N}
)::Nothing where {N}
    _validate_conversion_args(
        relative_cover,
        habitable_area_m²,
        reef_area_m²,
        location_dim,
        out_ltmp_cover,
        "relative_cover",
        "out_ltmp_cover"
    )
    _scale_by_area_ratio!(
        out_ltmp_cover, relative_cover, habitable_area_m², reef_area_m², location_dim
    )

    return nothing
end

"""
    relative_cover_to_ltmp_cover(relative_cover::AbstractArray{<:Real}, habitable_area_m²::AbstractVector{<:Real}, reef_area_m²::AbstractVector{<:Real}, location_dim::Integer)

Convert relative cover to LTMP cover. The conversion is given by

```math
\\begin{align*}
\\text{LTMP} = \\text{RC} \\cdot \\frac{A_H}{A_R},
\\end{align*}
```

where LTMP, RC, ``A_H`` and ``A_R`` represent LTMP cover, relative cover,
habitable area and reef area respectively.

If location dimension is -1, then assume the location
dimension has already been aggregated and multiply by the ratio of total habitable area to
total reef area.

# Arguments
- `relative_cover` : Relative cover (relative to habitable area) with value in [0, 1].
- `habitable_area_m²` : Habitable area of reef in m².
- `reef_area_m²` : Area of entire reef in m².
- `location_dim` : Index of the location dimension. Use -1 for no location dimension.

# Returns
LTMP cover with same array shape as the input `relative_cover`, with element type
`float(promote_type(...))` of the input element types.
"""
function relative_cover_to_ltmp_cover(
    relative_cover::AbstractArray{<:Real},
    habitable_area_m²::AbstractVector{<:Real},
    reef_area_m²::AbstractVector{<:Real},
    location_dim::Integer
)
    out_ltmp_cover = zeros(
        _out_eltype(relative_cover, habitable_area_m², reef_area_m²),
        size(relative_cover)
    )
    relative_cover_to_ltmp_cover!(
        relative_cover,
        habitable_area_m²,
        reef_area_m²,
        location_dim,
        out_ltmp_cover
    )

    return out_ltmp_cover
end

"""
    ltmp_cover_to_relative_cover!(ltmp_cover::AbstractArray{<:Real,N}, habitable_area_m²::AbstractVector{<:Real}, reef_area_m²::AbstractVector{<:Real}, location_dim::Integer, out_relative_cover::AbstractArray{<:AbstractFloat,N})::Nothing where {N}

Convert LTMP cover to relative cover. If location dimension is -1, then assume the location
dimension has already been aggregated and multiply by the ratio of total reef area to total
habitable area.

The element type of `out_relative_cover` sets the precision of the result.

# Arguments
- `ltmp_cover` : LTMP cover with value in [0, 1].
- `habitable_area_m²` : Habitable area of reef in m².
- `reef_area_m²` : Area of entire reef in m².
- `location_dim` : Index of the location dimension. Use -1 for no location dimension.
- `out_relative_cover` : Array buffer of the same shape as `ltmp_cover`.
"""
function ltmp_cover_to_relative_cover!(
    ltmp_cover::AbstractArray{<:Real,N},
    habitable_area_m²::AbstractVector{<:Real},
    reef_area_m²::AbstractVector{<:Real},
    location_dim::Integer,
    out_relative_cover::AbstractArray{<:AbstractFloat,N}
)::Nothing where {N}
    _validate_conversion_args(
        ltmp_cover,
        habitable_area_m²,
        reef_area_m²,
        location_dim,
        out_relative_cover,
        "ltmp_cover",
        "out_relative_cover"
    )
    _scale_by_area_ratio!(
        out_relative_cover, ltmp_cover, reef_area_m², habitable_area_m², location_dim
    )

    return nothing
end

"""
    ltmp_cover_to_relative_cover(ltmp_cover::AbstractArray{<:Real}, habitable_area_m²::AbstractVector{<:Real}, reef_area_m²::AbstractVector{<:Real}, location_dim::Integer)

Convert LTMP cover to relative cover. The conversion is given by

```math
\\begin{align*}
\\text{RC} = \\text{LTMP} \\cdot \\frac{A_R}{A_H},
\\end{align*}
```

where LTMP, RC, ``A_H`` and ``A_R`` represent LTMP cover, relative cover,
habitable area and reef area respectively.

If location dimension is -1, then assume the location
dimension has already been aggregated and multiply by the ratio of total reef area to total
habitable area.

# Arguments
- `ltmp_cover` : LTMP cover with value in [0, 1].
- `habitable_area_m²` : Habitable area of reef in m².
- `reef_area_m²` : Area of entire reef in m².
- `location_dim` : Index of the location dimension. Use -1 for no location dimension.

# Returns
Relative cover with same array shape as the input `ltmp_cover`, with element type
`float(promote_type(...))` of the input element types.
"""
function ltmp_cover_to_relative_cover(
    ltmp_cover::AbstractArray{<:Real},
    habitable_area_m²::AbstractVector{<:Real},
    reef_area_m²::AbstractVector{<:Real},
    location_dim::Integer
)
    out_relative_cover = zeros(
        _out_eltype(ltmp_cover, habitable_area_m², reef_area_m²),
        size(ltmp_cover)
    )
    ltmp_cover_to_relative_cover!(
        ltmp_cover,
        habitable_area_m²,
        reef_area_m²,
        location_dim,
        out_relative_cover
    )

    return out_relative_cover
end
