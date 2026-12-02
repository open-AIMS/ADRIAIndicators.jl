"""
    _check_juvenile_mask(is_juvenile::AbstractMatrix{Bool}, relative_cover::AbstractArray{<:Real})::Nothing

Throw a `DimensionMismatch` if `is_juvenile` [groups ⋅ sizes] does not match the groups and
size classes of `relative_cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations (⋅ scenarios)], and
an `ArgumentError` if either does not use 1-based indexing.
"""
function _check_juvenile_mask(
    is_juvenile::AbstractMatrix{Bool},
    relative_cover::AbstractArray{<:Real}
)::Nothing
    Base.require_one_based_indexing(is_juvenile, relative_cover)
    if size(is_juvenile) != (size(relative_cover, 2), size(relative_cover, 3))
        throw(
            DimensionMismatch(
                "The dimensions of is_juvenile must match the number of functional groups and size classes in relative_cover."
            )
        )
    end

    return nothing
end

"""
    _check_juvenile_mask(is_juvenile::AbstractVector{Bool}, relative_cover::AbstractArray{<:Real})::Nothing

Throw a `DimensionMismatch` if the length of `is_juvenile` [sizes] does not match the number
of size classes of `relative_cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations (⋅ scenarios)],
and an `ArgumentError` if either does not use 1-based indexing.
"""
function _check_juvenile_mask(
    is_juvenile::AbstractVector{Bool},
    relative_cover::AbstractArray{<:Real}
)::Nothing
    Base.require_one_based_indexing(is_juvenile, relative_cover)
    if length(is_juvenile) != size(relative_cover, 3)
        throw(
            DimensionMismatch(
                "The length of is_juvenile must match the number of size classes in relative_cover."
            )
        )
    end

    return nothing
end

"""
    _sum_juveniles!(out::AbstractArray{<:AbstractFloat,2}, cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool})::Nothing

Store the sum of the juvenile entries of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations]
over groups and sizes in `out` [timesteps ⋅ locations]. Assumes the sizes have been
validated.
"""
function _sum_juveniles!(
    out::AbstractArray{<:AbstractFloat,2},
    cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes, g in 1:n_groups
        is_juvenile[g, s] || continue
        @simd for t in 1:n_timesteps
            out[t, l] += cover[t, g, s, l]
        end
    end

    return nothing
end

"""
    _sum_juveniles!(out::AbstractArray{<:AbstractFloat,2}, cover::AbstractArray{<:Real,4}, is_juvenile::AbstractVector{Bool})::Nothing

Store the sum of the juvenile size classes of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations]
over groups and sizes in `out` [timesteps ⋅ locations]. Assumes the sizes have been
validated.
"""
function _sum_juveniles!(
    out::AbstractArray{<:AbstractFloat,2},
    cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractVector{Bool}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes
        is_juvenile[s] || continue
        for g in 1:n_groups
            @simd for t in 1:n_timesteps
                out[t, l] += cover[t, g, s, l]
            end
        end
    end

    return nothing
end

"""
    _sum_taxa_juveniles!(out::AbstractArray{<:AbstractFloat,2}, cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})::Nothing

Store the area-weighted sum of the juvenile entries of `cover`
[timesteps ⋅ groups ⋅ sizes ⋅ locations] over sizes and locations in `out`
[timesteps ⋅ groups]. Assumes the sizes have been validated.
"""
function _sum_taxa_juveniles!(
    out::AbstractArray{<:AbstractFloat,2},
    cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations
        area = location_area[l]
        for s in 1:n_sizes, g in 1:n_groups
            is_juvenile[g, s] || continue
            @simd for t in 1:n_timesteps
                out[t, g] += cover[t, g, s, l] * area
            end
        end
    end

    return nothing
end

"""
    _sum_juvenile_sizes!(out::AbstractArray{<:AbstractFloat,3}, cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool})::Nothing

Store the sum of the juvenile entries of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations]
over sizes in `out` [timesteps ⋅ groups ⋅ locations]. Assumes the sizes have been validated.
"""
function _sum_juvenile_sizes!(
    out::AbstractArray{<:AbstractFloat,3},
    cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes, g in 1:n_groups
        is_juvenile[g, s] || continue
        @simd for t in 1:n_timesteps
            out[t, g, l] += cover[t, g, s, l]
        end
    end

    return nothing
end

"""
    _sum_juvenile_sizes!(out::AbstractArray{<:AbstractFloat,3}, cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})::Nothing

Store the sum of the juvenile entries of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations]
over sizes, multiplied by `location_area`, in `out` [timesteps ⋅ groups ⋅ locations].
Assumes the sizes have been validated.
"""
function _sum_juvenile_sizes!(
    out::AbstractArray{<:AbstractFloat,3},
    cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations
        area = location_area[l]
        for s in 1:n_sizes, g in 1:n_groups
            is_juvenile[g, s] || continue
            @simd for t in 1:n_timesteps
                out[t, g, l] += cover[t, g, s, l] * area
            end
        end
    end

    return nothing
end

"""
    relative_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, out_relative_juveniles::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the relative coral cover composed of juveniles.

The element type of `out_relative_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `out_relative_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations].
"""
function relative_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    out_relative_juveniles::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_out_size(
        out_relative_juveniles, (n_timesteps, n_locations), "out_relative_juveniles"
    )

    _sum_juveniles!(out_relative_juveniles, relative_cover, is_juvenile)

    return nothing
end

"""
    relative_juveniles!(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool}, out_relative_juveniles::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the relative coral cover composed of juveniles for a 5-dimensional array of relative
cover.

The element type of `out_relative_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `out_relative_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations ⋅ scenarios].
"""
function relative_juveniles!(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool},
    out_relative_juveniles::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_out_size(
        out_relative_juveniles,
        (n_timesteps, n_locations, n_scenarios),
        "out_relative_juveniles"
    )

    for scenario_idx in 1:n_scenarios
        relative_juveniles!(
            view(relative_cover, :, :, :, :, scenario_idx),
            is_juvenile,
            view(out_relative_juveniles, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    relative_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool})

Calculate the relative coral cover composed of juveniles.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].

# Returns
A 2D array of relative juvenile cover with dimensions [timesteps ⋅ locations], with element
type `float(eltype(relative_cover))`.
"""
function relative_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool}
)
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_relative_juveniles = zeros(_out_eltype(relative_cover), n_timesteps, n_locations)
    relative_juveniles!(relative_cover, is_juvenile, out_relative_juveniles)

    return out_relative_juveniles
end

"""
    relative_juveniles(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool})

Calculate the relative coral cover composed of juveniles for a 5-dimensional array of relative
cover.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].

# Returns
A 3D array of relative juvenile cover with dimensions [timesteps ⋅ locations ⋅ scenarios],
with element type `float(eltype(relative_cover))`.
"""
function relative_juveniles(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool}
)
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    out_relative_juveniles = zeros(
        _out_eltype(relative_cover), n_timesteps, n_locations, n_scenarios
    )
    relative_juveniles!(relative_cover, is_juvenile, out_relative_juveniles)

    return out_relative_juveniles
end

"""
    relative_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractVector{Bool}, out_relative_juveniles::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the relative coral cover composed of juveniles. Accepts a boolean vector
indicating which size classes are juvenile; the same mask is applied across all functional
groups (i.e., juveniles are assumed to be of equivalent size across all groups).

The element type of `out_relative_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean vector indicating which size classes are juvenile [sizes]. Length must match the number of size classes.
- `out_relative_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations].
"""
function relative_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractVector{Bool},
    out_relative_juveniles::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_out_size(
        out_relative_juveniles, (n_timesteps, n_locations), "out_relative_juveniles"
    )

    _sum_juveniles!(out_relative_juveniles, relative_cover, is_juvenile)

    return nothing
end

"""
    relative_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractVector{Bool})

Calculate the relative coral cover composed of juveniles. Accepts a boolean vector
indicating which size classes are juvenile; the same mask is applied across all functional
groups (i.e., juveniles are assumed to be of equivalent size across all groups).

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean vector indicating which size classes are juvenile [sizes]. Length must match the number of size classes.

# Returns
A 2D array of relative juvenile cover with dimensions [timesteps ⋅ locations], with element
type `float(eltype(relative_cover))`.
"""
function relative_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractVector{Bool}
)
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_relative_juveniles = zeros(_out_eltype(relative_cover), n_timesteps, n_locations)
    relative_juveniles!(relative_cover, is_juvenile, out_relative_juveniles)

    return out_relative_juveniles
end

"""
    relative_juveniles!(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractVector{Bool}, out_relative_juveniles::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the relative coral cover composed of juveniles for a 5-dimensional array of relative
cover. Accepts a boolean vector indicating which size classes are juvenile; the same mask is
applied across all functional groups (i.e., juveniles are assumed to be of equivalent size
across all groups).

The element type of `out_relative_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean vector indicating which size classes are juvenile [sizes]. Length must match the number of size classes.
- `out_relative_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations ⋅ scenarios].
"""
function relative_juveniles!(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractVector{Bool},
    out_relative_juveniles::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_out_size(
        out_relative_juveniles,
        (n_timesteps, n_locations, n_scenarios),
        "out_relative_juveniles"
    )

    for scenario_idx in 1:n_scenarios
        relative_juveniles!(
            view(relative_cover, :, :, :, :, scenario_idx),
            is_juvenile,
            view(out_relative_juveniles, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    relative_juveniles(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractVector{Bool})

Calculate the relative coral cover composed of juveniles for a 5-dimensional array of relative
cover. Accepts a boolean vector indicating which size classes are juvenile; the same mask is
applied across all functional groups (i.e., juveniles are assumed to be of equivalent size
across all groups).

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean vector indicating which size classes are juvenile [sizes]. Length must match the number of size classes.

# Returns
A 3D array of relative juvenile cover with dimensions [timesteps ⋅ locations ⋅ scenarios],
with element type `float(eltype(relative_cover))`.
"""
function relative_juveniles(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractVector{Bool}
)
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    out_relative_juveniles = zeros(
        _out_eltype(relative_cover), n_timesteps, n_locations, n_scenarios
    )
    relative_juveniles!(relative_cover, is_juvenile, out_relative_juveniles)

    return out_relative_juveniles
end

"""
    relative_taxa_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real}, out_relative_taxa_juveniles::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the relative coral cover composed of juveniles over time and functional group.
Returns the output into a preallocated buffer.

The element type of `out_relative_taxa_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Vector containing the area of each location with dimensions [locations].
- `out_relative_taxa_juveniles` : Output array buffer with dimensions [timesteps ⋅ groups].
"""
function relative_taxa_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real},
    out_relative_taxa_juveniles::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, n_groups, _, _ = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(
        out_relative_taxa_juveniles, (n_timesteps, n_groups), "out_relative_taxa_juveniles"
    )

    _sum_taxa_juveniles!(
        out_relative_taxa_juveniles, relative_cover, is_juvenile, location_area
    )
    out_relative_taxa_juveniles ./= _total_area(
        promote_type(eltype(out_relative_taxa_juveniles), eltype(location_area)),
        location_area
    )

    return nothing
end

"""
    relative_taxa_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})

Calculate the relative coral cover composed of juveniles over time and functional group.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Vector containing the area of each location with dimensions [locations].

# Returns
Array with dimensions [timesteps ⋅ groups], with element type `float(promote_type(...))` of
the input element types.
"""
function relative_taxa_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, _ = size(relative_cover)
    out_relative_taxa_juveniles = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_groups
    )
    relative_taxa_juveniles!(
        relative_cover, is_juvenile, location_area, out_relative_taxa_juveniles
    )

    return out_relative_taxa_juveniles
end

"""
    relative_loc_taxa_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, out_relative_loc_taxa_juveniles::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the relative coral cover composed of juveniles over time, functional group and
location. Returns the output into a preallocated buffer.

The element type of `out_relative_loc_taxa_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `out_relative_loc_taxa_juveniles` : Output array buffer with dimensions [timesteps ⋅ groups ⋅ locations].
"""
function relative_loc_taxa_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    out_relative_loc_taxa_juveniles::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_out_size(
        out_relative_loc_taxa_juveniles,
        (n_timesteps, n_groups, n_locations),
        "out_relative_loc_taxa_juveniles"
    )

    _sum_juvenile_sizes!(out_relative_loc_taxa_juveniles, relative_cover, is_juvenile)

    return nothing
end

"""
    relative_loc_taxa_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool})

Calculate the relative coral cover composed of juveniles over time, functional group and
location.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].

# Returns
Array with dimensions [timesteps ⋅ groups ⋅ locations], with element type
`float(eltype(relative_cover))`.
"""
function relative_loc_taxa_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool}
)
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    out_relative_loc_taxa_juveniles = zeros(
        _out_eltype(relative_cover), n_timesteps, n_groups, n_locations
    )
    relative_loc_taxa_juveniles!(
        relative_cover, is_juvenile, out_relative_loc_taxa_juveniles
    )

    return out_relative_loc_taxa_juveniles
end

"""
    absolute_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real}, out_absolute_juveniles::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the absolute coral cover composed of juveniles for each timestep and location.

The element type of `out_absolute_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.
- `out_absolute_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations].
"""
function absolute_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real},
    out_absolute_juveniles::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(
        out_absolute_juveniles, (n_timesteps, n_locations), "out_absolute_juveniles"
    )

    _sum_juveniles!(out_absolute_juveniles, relative_cover, is_juvenile)

    @inbounds for l in 1:n_locations
        area = location_area[l]
        for t in 1:n_timesteps
            out_absolute_juveniles[t, l] *= area
        end
    end

    return nothing
end

"""
    absolute_juveniles!(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real}, out_absolute_juveniles::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the absolute coral cover composed of juveniles for each timestep, location, and scenario.

The element type of `out_absolute_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.
- `out_absolute_juveniles` : Output array buffer with dimensions [timesteps ⋅ locations ⋅ scenarios].
"""
function absolute_juveniles!(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real},
    out_absolute_juveniles::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(
        out_absolute_juveniles,
        (n_timesteps, n_locations, n_scenarios),
        "out_absolute_juveniles"
    )

    for scenario_idx in 1:n_scenarios
        absolute_juveniles!(
            view(relative_cover, :, :, :, :, scenario_idx),
            is_juvenile,
            location_area,
            view(out_absolute_juveniles, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    absolute_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})

Calculate the absolute coral cover composed of juveniles for each timestep and location.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.

# Returns
A 2D array of absolute juvenile cover with dimensions [timesteps ⋅ locations], with element
type `float(promote_type(...))` of the input element types.
"""
function absolute_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_absolute_juveniles = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_locations
    )
    absolute_juveniles!(relative_cover, is_juvenile, location_area, out_absolute_juveniles)

    return out_absolute_juveniles
end

"""
    absolute_juveniles(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})

Calculate the absolute coral cover composed of juveniles for each timestep, location, and scenario.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.

# Returns
A 3D array of absolute juvenile cover with dimensions [timesteps ⋅ locations ⋅ scenarios],
with element type `float(promote_type(...))` of the input element types.
"""
function absolute_juveniles(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    out_absolute_juveniles = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_locations, n_scenarios
    )
    absolute_juveniles!(relative_cover, is_juvenile, location_area, out_absolute_juveniles)

    return out_absolute_juveniles
end

"""
    absolute_taxa_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real}, out_absolute_taxa_juveniles::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the coral cover occupied by juveniles over timesteps and functional groups. Write
results in a preallocated buffer.

The element type of `out_absolute_taxa_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.
- `out_absolute_taxa_juveniles` : Out array buffer with dimensions [timesteps ⋅ groups].
"""
function absolute_taxa_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real},
    out_absolute_taxa_juveniles::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, n_groups, _, _ = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(
        out_absolute_taxa_juveniles, (n_timesteps, n_groups), "out_absolute_taxa_juveniles"
    )

    _sum_taxa_juveniles!(
        out_absolute_taxa_juveniles, relative_cover, is_juvenile, location_area
    )

    return nothing
end

"""
    absolute_taxa_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})

Calculate the coral cover occupied by juveniles in absolute units over timesteps and
functional groups.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.

# Returns
A 2D array with dimensions [timesteps ⋅ groups], with element type
`float(promote_type(...))` of the input element types.
"""
function absolute_taxa_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, _ = size(relative_cover)
    out_absolute_taxa_juveniles = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_groups
    )
    absolute_taxa_juveniles!(
        relative_cover, is_juvenile, location_area, out_absolute_taxa_juveniles
    )

    return out_absolute_taxa_juveniles
end

"""
    absolute_loc_taxa_juveniles!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real}, out_absolute_loc_taxa_juveniles::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the coral cover occupied by juveniles in absolute units over timesteps, functional
groups and locations. Write results into a preallocated buffer.

The element type of `out_absolute_loc_taxa_juveniles` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.
- `out_absolute_loc_taxa_juveniles` : Out array buffer with dimensions [timesteps ⋅ groups ⋅ locations].
"""
function absolute_loc_taxa_juveniles!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real},
    out_absolute_loc_taxa_juveniles::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(
        out_absolute_loc_taxa_juveniles,
        (n_timesteps, n_groups, n_locations),
        "out_absolute_loc_taxa_juveniles"
    )

    _sum_juvenile_sizes!(
        out_absolute_loc_taxa_juveniles, relative_cover, is_juvenile, location_area
    )

    return nothing
end

"""
    absolute_loc_taxa_juveniles(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, location_area::AbstractVector{<:Real})

Calculate the coral cover occupied by juveniles in absolute units over timesteps, functional
groups and locations.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `location_area` : Habitable area for each location.

# Returns
A 3D array of absolute juvenile cover with dimensions [timesteps ⋅ groups ⋅ locations], with
element type `float(promote_type(...))` of the input element types.
"""
function absolute_loc_taxa_juveniles(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    out_absolute_loc_taxa_juveniles = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_groups, n_locations
    )
    absolute_loc_taxa_juveniles!(
        relative_cover, is_juvenile, location_area, out_absolute_loc_taxa_juveniles
    )

    return out_absolute_loc_taxa_juveniles
end

"""
    _max_juvenile_area(max_juv_colony_area::Real, max_juv_density::Real)

Calculate the maximum possible area that can be covered by juveniles for a given m².

# Arguments
- `max_juv_colony_area` : Maximum colony area of a juvenile in m².
- `max_juv_density` : Maximum juvenile density in individuals/m².
"""
_max_juvenile_area(max_juv_colony_area::Real, max_juv_density::Real) =
    max_juv_density * max_juv_colony_area

"""
    _maximum_colony_area(mean_colony_diameters::AbstractMatrix{<:Real}, is_juvenile::AbstractMatrix{Bool})

Calculate the largest colony area over the juvenile entries of `mean_colony_diameters`
[groups ⋅ sizes]. The result has element type `float(eltype(mean_colony_diameters))`, and is
zero if no entry is juvenile. Assumes the sizes have been validated.
"""
function _maximum_colony_area(
    mean_colony_diameters::AbstractMatrix{<:Real},
    is_juvenile::AbstractMatrix{Bool}
)
    R = float(eltype(mean_colony_diameters))
    max_diameter = zero(R)
    @inbounds for j in axes(mean_colony_diameters, 2), i in axes(mean_colony_diameters, 1)
        if is_juvenile[i, j]
            max_diameter = max(max_diameter, R(mean_colony_diameters[i, j]))
        end
    end

    return R(π) / 4 * max_diameter^2
end

"""
    juvenile_indicator!(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, habitable_area::AbstractVector{<:Real}, mean_colony_diameters::AbstractMatrix{<:Real}, max_juv_density::Real, out_juvenile_indicator::AbstractArray{<:AbstractFloat,2})::Nothing

Indicator for juvenile density (0 - 1) where 1 indicates the maximum theoretical density for
juveniles have been achieved.

The element type of `out_juvenile_indicator` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `habitable_area` : Available area habitable by coral for each location.
- `mean_colony_diameters` : Mean colony diameter for each group and size class with dimensions [groups ⋅ size classes]
- `max_juv_density` : Maximum density juveniles can occur in.
- `out_juvenile_indicator` : Output array buffer for the juvenile indicator metrics with dimensions [timesteps ⋅ locations]
"""
function juvenile_indicator!(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    habitable_area::AbstractVector{<:Real},
    mean_colony_diameters::AbstractMatrix{<:Real},
    max_juv_density::Real,
    out_juvenile_indicator::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_same_size(
        mean_colony_diameters, "mean_colony_diameters", is_juvenile, "is_juvenile"
    )
    _check_location_area(
        relative_cover, "relative_cover", habitable_area, "habitable_area", 4
    )
    _check_out_size(
        out_juvenile_indicator, (n_timesteps, n_locations), "out_juvenile_indicator"
    )

    if !any(is_juvenile)
        fill!(out_juvenile_indicator, zero(eltype(out_juvenile_indicator)))
        return nothing
    end

    max_col_area = _maximum_colony_area(mean_colony_diameters, is_juvenile)
    max_juv_area = _max_juvenile_area(max_col_area, max_juv_density)

    _sum_juveniles!(out_juvenile_indicator, relative_cover, is_juvenile)

    # Absolute juvenile cover divided by the maximum possible juvenile area
    @inbounds for l in 1:n_locations
        area = habitable_area[l]
        denom = max_juv_area * area
        for t in 1:n_timesteps
            # Not simplified to `/ max_juv_area`, so results match v0.3.0 bit for bit
            out_juvenile_indicator[t, l] = out_juvenile_indicator[t, l] * area / denom
        end
    end

    return nothing
end

"""
    juvenile_indicator!(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool}, habitable_area::AbstractVector{<:Real}, mean_colony_diameters::AbstractMatrix{<:Real}, max_juv_density::Real, out_juvenile_indicator::AbstractArray{<:AbstractFloat,3})::Nothing

Indicator for juvenile density (0 - 1) where 1 indicates the maximum theoretical density for
juveniles have been achieved.

The element type of `out_juvenile_indicator` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios]
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `habitable_area` : Available area habitable by coral for each location.
- `mean_colony_diameters` : Mean colony diameter for each group and size class with dimensions [groups ⋅ size classes]
- `max_juv_density` : Maximum density juveniles can occur in.
- `out_juvenile_indicator` : Output array buffer for the juvenile indicator metrics with dimensions [timesteps ⋅ locations ⋅ scenarios]
"""
function juvenile_indicator!(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool},
    habitable_area::AbstractVector{<:Real},
    mean_colony_diameters::AbstractMatrix{<:Real},
    max_juv_density::Real,
    out_juvenile_indicator::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    _check_juvenile_mask(is_juvenile, relative_cover)
    _check_same_size(
        mean_colony_diameters, "mean_colony_diameters", is_juvenile, "is_juvenile"
    )
    _check_location_area(
        relative_cover, "relative_cover", habitable_area, "habitable_area", 4
    )
    _check_out_size(
        out_juvenile_indicator,
        (n_timesteps, n_locations, n_scenarios),
        "out_juvenile_indicator"
    )

    for scenario_idx in 1:n_scenarios
        juvenile_indicator!(
            view(relative_cover, :, :, :, :, scenario_idx),
            is_juvenile,
            habitable_area,
            mean_colony_diameters,
            max_juv_density,
            view(out_juvenile_indicator, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    juvenile_indicator(relative_cover::AbstractArray{<:Real,4}, is_juvenile::AbstractMatrix{Bool}, habitable_area::AbstractVector{<:Real}, mean_colony_diameters::AbstractMatrix{<:Real}, max_juv_density::Real)

Indicator for juvenile density (0 - 1) where 1 indicates the maximum theoretical density for
juveniles have been achieved. The juvenile indicator is defined as follows.

The maximum juvenile colony area ``J_A`` refers to the maximum mean colony area over all juvenile
size classes and all functional groups. Maximum juvenile density ``J_D``refers to the
maximum density juvenile can occur at over all juvenile size classes and functional groups.
Then Juvenile Indicator (I) is given as,

```math
\\begin{align*}
    I(x; J_A, J_D, H_A) = \\frac{A(x; H_A)}{J_A \\cdot J_D \\cdot H_A},
\\end{align*}
```
where ``H_A`` refers to habitable area and ``A(x; H_A)`` refers to absolute juvenile cover.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `habitable_area` : Available area habitable by coral for each location.
- `mean_colony_diameters` : Mean colony diameter for each group and size class with dimensions [groups ⋅ size classes]
- `max_juv_density` : Maximum juvenile density for all juvenile size classes and functional groups.

# Returns
A 2D array of juvenile indicators with dimensions [timesteps ⋅ locations], with element type
`float(promote_type(...))` of the element types of `relative_cover`, `habitable_area`,
`mean_colony_diameters` and the type of `max_juv_density`.
"""
function juvenile_indicator(
    relative_cover::AbstractArray{<:Real,4},
    is_juvenile::AbstractMatrix{Bool},
    habitable_area::AbstractVector{<:Real},
    mean_colony_diameters::AbstractMatrix{<:Real},
    max_juv_density::Real
)
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_juvenile_indicator = zeros(
        _out_eltype(relative_cover, habitable_area, mean_colony_diameters, max_juv_density),
        n_timesteps,
        n_locations
    )
    juvenile_indicator!(
        relative_cover,
        is_juvenile,
        habitable_area,
        mean_colony_diameters,
        max_juv_density,
        out_juvenile_indicator
    )

    return out_juvenile_indicator
end

"""
    juvenile_indicator(relative_cover::AbstractArray{<:Real,5}, is_juvenile::AbstractMatrix{Bool}, habitable_area::AbstractVector{<:Real}, mean_colony_diameters::AbstractMatrix{<:Real}, max_juv_density::Real)

Indicator for juvenile density (0 - 1) where 1 indicates the maximum theoretical density for
juveniles have been achieved. The juvenile indicator is defined as follows.

The maximum juvenile colony area ``J_A`` refers to the maximum mean colony area over all juvenile
size classes and all functional groups. Maximum juvenile density ``J_D``refers to the
maximum density juvenile can occur at over all juvenile size classes and functional groups.
Then Juvenile Indicator (I) is given as,

```math
\\begin{align*}
    I(x; J_A, J_D, H_A) = \\frac{A(x; H_A)}{J_A \\cdot J_D \\cdot H_A},
\\end{align*}
```
where ``H_A`` refers to habitable area and ``A(x; H_A)`` refers to absolute juvenile cover.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios]
- `is_juvenile` : A boolean matrix indicating which functional groups and size classes are juvenile [groups ⋅ sizes].
- `habitable_area` : Available area habitable by coral for each location.
- `mean_colony_diameters` : Mean colony diameter for each group and size class with dimensions [groups ⋅ size classes]
- `max_juv_density` : Maximum juvenile density for all juvenile size classes and functional groups.

# Returns
A 3D array of juvenile indicators with dimensions [timesteps ⋅ locations ⋅ scenarios], with
element type `float(promote_type(...))` of the element types of `relative_cover`,
`habitable_area`, `mean_colony_diameters` and the type of `max_juv_density`.
"""
function juvenile_indicator(
    relative_cover::AbstractArray{<:Real,5},
    is_juvenile::AbstractMatrix{Bool},
    habitable_area::AbstractVector{<:Real},
    mean_colony_diameters::AbstractMatrix{<:Real},
    max_juv_density::Real
)
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    out_juvenile_indicator = zeros(
        _out_eltype(relative_cover, habitable_area, mean_colony_diameters, max_juv_density),
        n_timesteps,
        n_locations,
        n_scenarios
    )
    juvenile_indicator!(
        relative_cover,
        is_juvenile,
        habitable_area,
        mean_colony_diameters,
        max_juv_density,
        out_juvenile_indicator
    )

    return out_juvenile_indicator
end
