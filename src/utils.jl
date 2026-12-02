"""
    _out_eltype(xs...)

Output element type for allocating methods: the promoted element type of `xs`, converted to
floating point.

Pass arrays or scalars only, not heterogeneous tuples: `eltype((1.0, 1f0)) == Real`.
"""
_out_eltype(xs...) = float(promote_type(map(eltype, xs)...))

"""
    _drop_dim(sz::NTuple{N,Int}, d::Int) where {N}

Size tuple `sz` with dimension `d` removed. The result is inferred as `NTuple{N-1,Int}`.
"""
_drop_dim(sz::NTuple{N,Int}, d::Int) where {N} =
    ntuple(k -> k < d ? sz[k] : sz[k + 1], Val(N - 1))

"""
    _dimension_mismatch_message(array_name_1::String, array_name_2::String, dims1::Tuple, dims2::Tuple)::String

Construct an informative error message when a discrepancy between array dimensions is detected.

# Arguments
- `array_name_1` : Name of the first array.
- `array_name_2` : Name of the second array.
- `dims1` : Shape of the first array.
- `dims2` : Shape of the second array.

# Returns
String containing an informative error message.
"""
function _dimension_mismatch_message(
    array_name_1::String,
    array_name_2::String,
    dims1::Tuple,
    dims2::Tuple
)::String
    msg = "\'$(array_name_1)\' and \'$(array_name_2)\' have mismatching dimensions. "
    msg *= "\'$(array_name_1)\' and \'$(array_name_2)\' have shapes, $(dims1) and $(dims2) "
    msg *= "respectively. Please check the expected shapes and dimensions are correct."

    return msg
end

"""
    _check_out_size(out::AbstractArray, expected_size::Tuple, out_name::String)::Nothing

Throw a `DimensionMismatch` if the output buffer `out` does not have size `expected_size`, and
an `ArgumentError` if it does not use 1-based indexing.
"""
function _check_out_size(
    out::AbstractArray,
    expected_size::Tuple,
    out_name::String
)::Nothing
    Base.require_one_based_indexing(out)
    if size(out) != expected_size
        throw(
            DimensionMismatch(
                "\'$(out_name)\' must have size $(expected_size), " *
                "but has size $(size(out))."
            )
        )
    end

    return nothing
end

"""
    _check_same_size(reference::AbstractArray, reference_name::String, x::AbstractArray, x_name::String)::Nothing

Throw a `DimensionMismatch` if `x` does not have the same size as `reference`, and an
`ArgumentError` if either does not use 1-based indexing.
"""
function _check_same_size(
    reference::AbstractArray,
    reference_name::String,
    x::AbstractArray,
    x_name::String
)::Nothing
    Base.require_one_based_indexing(reference, x)
    if size(x) != size(reference)
        throw(
            DimensionMismatch(
                _dimension_mismatch_message(
                    reference_name, x_name, size(reference), size(x)
                )
            )
        )
    end

    return nothing
end

"""
    _check_location_area(x::AbstractArray, x_name::String, area::AbstractVector, area_name::String, location_dim::Int)::Nothing

Throw a `DimensionMismatch` if the length of `area` does not match the size of `x` along
`location_dim`, and an `ArgumentError` if either does not use 1-based indexing.
"""
function _check_location_area(
    x::AbstractArray,
    x_name::String,
    area::AbstractVector,
    area_name::String,
    location_dim::Int
)::Nothing
    Base.require_one_based_indexing(x, area)
    if length(area) != size(x, location_dim)
        throw(
            DimensionMismatch(
                _dimension_mismatch_message(x_name, area_name, size(x), size(area))
            )
        )
    end

    return nothing
end

"""
    _total_area(::Type{P}, area::AbstractVector{<:Real}) where {P<:AbstractFloat}

Sum of `area`, accumulated in `P`. Integer areas are summed exactly before conversion.
"""
_total_area(::Type{P}, area::AbstractVector{<:Real}) where {P<:AbstractFloat} =
    isempty(area) ? zero(P) : sum(P, area)
_total_area(::Type{P}, area::AbstractVector{<:Integer}) where {P<:AbstractFloat} =
    P(sum(area))
