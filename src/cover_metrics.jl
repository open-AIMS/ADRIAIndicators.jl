"""
    _sum_groups_and_sizes!(out::AbstractArray{<:AbstractFloat,2}, cover::AbstractArray{<:Real,4})::Nothing

Store the sum of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations] over groups and sizes in
`out` [timesteps ⋅ locations]. Assumes the sizes have been validated.
"""
function _sum_groups_and_sizes!(
    out::AbstractArray{<:AbstractFloat,2},
    cover::AbstractArray{<:Real,4}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes, g in 1:n_groups
        @simd for t in 1:n_timesteps
            out[t, l] += cover[t, g, s, l]
        end
    end

    return nothing
end

"""
    _sum_groups_and_sizes!(out::AbstractArray{<:AbstractFloat,2}, cover::AbstractArray{<:Real,4}, subtracted_cover::AbstractArray{<:Real,4})::Nothing

Store the sum of `cover .- subtracted_cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations] over
groups and sizes in `out` [timesteps ⋅ locations]. Assumes the sizes have been validated.
"""
function _sum_groups_and_sizes!(
    out::AbstractArray{<:AbstractFloat,2},
    cover::AbstractArray{<:Real,4},
    subtracted_cover::AbstractArray{<:Real,4}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes, g in 1:n_groups
        @simd for t in 1:n_timesteps
            out[t, l] += cover[t, g, s, l] - subtracted_cover[t, g, s, l]
        end
    end

    return nothing
end

"""
    _sum_sizes!(out::AbstractArray{<:AbstractFloat,3}, cover::AbstractArray{<:Real,4})::Nothing

Store the sum of `cover` [timesteps ⋅ groups ⋅ sizes ⋅ locations] over sizes in `out`
[timesteps ⋅ groups ⋅ locations]. Assumes the sizes have been validated.
"""
function _sum_sizes!(
    out::AbstractArray{<:AbstractFloat,3},
    cover::AbstractArray{<:Real,4}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(cover)
    fill!(out, zero(eltype(out)))
    @inbounds for l in 1:n_locations, s in 1:n_sizes, g in 1:n_groups
        @simd for t in 1:n_timesteps
            out[t, g, l] += cover[t, g, s, l]
        end
    end

    return nothing
end

"""
    relative_cover!(relative_cover::AbstractArray{<:Real,4}, out_relative_cover::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the relative cover per location by summing over groups and size classes.

The element type of `out_relative_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `out_relative_cover` : Output array buffer for relative cover with dimensions [timesteps ⋅ locations].
"""
function relative_cover!(
    relative_cover::AbstractArray{<:Real,4},
    out_relative_cover::AbstractArray{<:AbstractFloat,2}
)::Nothing
    Base.require_one_based_indexing(relative_cover)
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_out_size(out_relative_cover, (n_timesteps, n_locations), "out_relative_cover")

    _sum_groups_and_sizes!(out_relative_cover, relative_cover)

    return nothing
end

"""
    relative_cover(relative_cover::AbstractArray{<:Real,4})

Calculate the relative cover per location by summing over groups and size classes.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.

# Returns
A 2D array of relative cover with dimensions [timesteps ⋅ locations], with element type
`float(eltype(relative_cover))`.
"""
function relative_cover(relative_cover::AbstractArray{<:Real,4})
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_relative_cover = zeros(_out_eltype(relative_cover), n_timesteps, n_locations)
    relative_cover!(relative_cover, out_relative_cover)

    return out_relative_cover
end

"""
    relative_taxa_cover!(relative_cover::AbstractArray{<:Real,4}, location_area::AbstractVector{<:Real}, out_relative_taxa_cover::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the relative taxa cover, summed up across all locations.

The element type of `out_relative_taxa_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `location_area` : The coral habitable area for each location.
- `out_relative_taxa_cover` : Output array buffer with dimensions [timesteps ⋅ groups].
"""
function relative_taxa_cover!(
    relative_cover::AbstractArray{<:Real,4},
    location_area::AbstractVector{<:Real},
    out_relative_taxa_cover::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", location_area, "location_area", 4
    )
    _check_out_size(out_relative_taxa_cover, (n_timesteps, n_groups), "out_relative_taxa_cover")

    total_area = _total_area(
        promote_type(eltype(out_relative_taxa_cover), eltype(location_area)), location_area
    )

    fill!(out_relative_taxa_cover, zero(eltype(out_relative_taxa_cover)))

    @inbounds for l in 1:n_locations
        area = location_area[l]
        for s in 1:n_sizes
            for g in 1:n_groups
                @simd for t in 1:n_timesteps
                    out_relative_taxa_cover[t, g] += relative_cover[t, g, s, l] * area
                end
            end
        end
    end

    out_relative_taxa_cover ./= total_area

    return nothing
end

"""
    relative_taxa_cover(relative_cover::AbstractArray{<:Real,4}, location_area::AbstractVector{<:Real})

Calculate the relative taxa cover, summed up across all locations.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `location_area` : The coral habitable area for each location.

# Returns
A 2D array of relative taxa cover with dimensions [timesteps ⋅ groups], with element type
`float(promote_type(...))` of the input element types.
"""
function relative_taxa_cover(
    relative_cover::AbstractArray{<:Real,4},
    location_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, _ = size(relative_cover)
    out_relative_taxa_cover = zeros(
        _out_eltype(relative_cover, location_area), n_timesteps, n_groups
    )
    relative_taxa_cover!(relative_cover, location_area, out_relative_taxa_cover)

    return out_relative_taxa_cover
end

"""
    relative_loc_taxa_cover!(relative_cover::AbstractArray{<:Real,4}, out_relative_loc_taxa_cover::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the relative taxa cover for each location.

The element type of `out_relative_loc_taxa_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `out_relative_loc_taxa_cover` : Output array buffer with dimensions [timesteps ⋅ groups ⋅ locations].
"""
function relative_loc_taxa_cover!(
    relative_cover::AbstractArray{<:Real,4},
    out_relative_loc_taxa_cover::AbstractArray{<:AbstractFloat,3}
)::Nothing
    Base.require_one_based_indexing(relative_cover)
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    _check_out_size(
        out_relative_loc_taxa_cover,
        (n_timesteps, n_groups, n_locations),
        "out_relative_loc_taxa_cover"
    )

    _sum_sizes!(out_relative_loc_taxa_cover, relative_cover)

    return nothing
end

"""
    relative_loc_taxa_cover(relative_cover::AbstractArray{<:Real,4})

Calculate the relative taxa cover for each location.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.

# Returns
A 3D array of relative taxa cover with dimensions [timesteps ⋅ groups ⋅ locations], with
element type `float(eltype(relative_cover))`.
"""
function relative_loc_taxa_cover(relative_cover::AbstractArray{<:Real,4})
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    out_relative_loc_taxa_cover = zeros(
        _out_eltype(relative_cover), n_timesteps, n_groups, n_locations
    )
    relative_loc_taxa_cover!(relative_cover, out_relative_loc_taxa_cover)

    return out_relative_loc_taxa_cover
end

"""
    ltmp_cover!(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real}, out_ltmp_cover::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the LTMP cover for each location. LTMP cover is the proportion of the reef area
occupied by coral relative to the area of the reef, which may include non-habitable area.
The `relative_cover` input is relative to habitable area.

The element type of `out_ltmp_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².
- `out_ltmp_cover` : Output array buffer for LTMP cover with dimensions [timesteps ⋅ locations].
"""
function ltmp_cover!(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real},
    out_ltmp_cover::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", habitable_area, "habitable_area", 4
    )
    _check_location_area(relative_cover, "relative_cover", reef_area, "reef_area", 4)
    _check_out_size(out_ltmp_cover, (n_timesteps, n_locations), "out_ltmp_cover")

    # Cover relative to habitable area
    _sum_groups_and_sizes!(out_ltmp_cover, relative_cover)

    # LTMP = RC * (Habitable Area / Reef Area)
    P = promote_type(eltype(out_ltmp_cover), eltype(habitable_area), eltype(reef_area))
    @inbounds for l in 1:n_locations
        area_coeff = P(habitable_area[l]) / P(reef_area[l])
        for t in 1:n_timesteps
            out_ltmp_cover[t, l] *= area_coeff
        end
    end

    return nothing
end

"""
    ltmp_cover(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real})

Calculate the LTMP cover for each location. LTMP cover is the proportion of the reef area
occupied by coral relative to the area of the reef, which may include non-habitable area.
The `relative_cover` input is relative to habitable area.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².

# Returns
A 2D array of LTMP cover with dimensions [timesteps ⋅ locations], with element type
`float(promote_type(...))` of the input element types.
"""
function ltmp_cover(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real}
)
    n_timesteps, _, _, n_locations = size(relative_cover)
    out_ltmp_cover = zeros(
        _out_eltype(relative_cover, habitable_area, reef_area), n_timesteps, n_locations
    )
    ltmp_cover!(relative_cover, habitable_area, reef_area, out_ltmp_cover)

    return out_ltmp_cover
end

"""
    ltmp_taxa_cover!(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real}, out_ltmp_taxa_cover::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the LTMP taxa cover, summed up across all locations.

The element type of `out_ltmp_taxa_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².
- `out_ltmp_taxa_cover` : Output array buffer with dimensions [timesteps ⋅ groups].
"""
function ltmp_taxa_cover!(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real},
    out_ltmp_taxa_cover::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, n_groups, n_sizes, n_locations = size(relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", habitable_area, "habitable_area", 4
    )
    _check_location_area(relative_cover, "relative_cover", reef_area, "reef_area", 4)
    _check_out_size(out_ltmp_taxa_cover, (n_timesteps, n_groups), "out_ltmp_taxa_cover")

    total_reef_area = _total_area(
        promote_type(eltype(out_ltmp_taxa_cover), eltype(reef_area)), reef_area
    )

    fill!(out_ltmp_taxa_cover, zero(eltype(out_ltmp_taxa_cover)))

    @inbounds for l in 1:n_locations
        h_area = habitable_area[l]
        for s in 1:n_sizes
            for g in 1:n_groups
                @simd for t in 1:n_timesteps
                    out_ltmp_taxa_cover[t, g] += relative_cover[t, g, s, l] * h_area
                end
            end
        end
    end

    out_ltmp_taxa_cover ./= total_reef_area

    return nothing
end

"""
    ltmp_taxa_cover(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real})

Calculate the LTMP taxa cover, summed up across all locations.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².

# Returns
A 2D array of LTMP taxa cover with dimensions [timesteps ⋅ groups], with element type
`float(promote_type(...))` of the input element types.
"""
function ltmp_taxa_cover(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, _ = size(relative_cover)
    out_ltmp_taxa_cover = zeros(
        _out_eltype(relative_cover, habitable_area, reef_area), n_timesteps, n_groups
    )
    ltmp_taxa_cover!(relative_cover, habitable_area, reef_area, out_ltmp_taxa_cover)

    return out_ltmp_taxa_cover
end

"""
    ltmp_loc_taxa_cover!(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real}, out_ltmp_loc_taxa_cover::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the LTMP taxa cover for each location.

The element type of `out_ltmp_loc_taxa_cover` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².
- `out_ltmp_loc_taxa_cover` : Output array buffer with dimensions [timesteps ⋅ groups ⋅ locations].
"""
function ltmp_loc_taxa_cover!(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real},
    out_ltmp_loc_taxa_cover::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    _check_location_area(
        relative_cover, "relative_cover", habitable_area, "habitable_area", 4
    )
    _check_location_area(relative_cover, "relative_cover", reef_area, "reef_area", 4)
    _check_out_size(
        out_ltmp_loc_taxa_cover,
        (n_timesteps, n_groups, n_locations),
        "out_ltmp_loc_taxa_cover"
    )

    # Taxa cover relative to habitable area
    _sum_sizes!(out_ltmp_loc_taxa_cover, relative_cover)

    # Convert to be relative to reef area for each location
    P = promote_type(
        eltype(out_ltmp_loc_taxa_cover), eltype(habitable_area), eltype(reef_area)
    )
    @inbounds for l in 1:n_locations
        area_coeff = P(habitable_area[l]) / P(reef_area[l])
        for g in 1:n_groups, t in 1:n_timesteps
            out_ltmp_loc_taxa_cover[t, g, l] *= area_coeff
        end
    end

    return nothing
end

"""
    ltmp_loc_taxa_cover(relative_cover::AbstractArray{<:Real,4}, habitable_area::AbstractVector{<:Real}, reef_area::AbstractVector{<:Real})

Calculate the LTMP taxa cover for each location.

# Arguments
- `relative_cover` : Relative cover with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitable_area` : The habitable area for each location in m².
- `reef_area` : The total area for each location in m².

# Returns
A 3D array of LTMP taxa cover with dimensions [timesteps ⋅ groups ⋅ locations], with element
type `float(promote_type(...))` of the input element types.
"""
function ltmp_loc_taxa_cover(
    relative_cover::AbstractArray{<:Real,4},
    habitable_area::AbstractVector{<:Real},
    reef_area::AbstractVector{<:Real}
)
    n_timesteps, n_groups, _, n_locations = size(relative_cover)
    out_ltmp_loc_taxa_cover = zeros(
        _out_eltype(relative_cover, habitable_area, reef_area),
        n_timesteps,
        n_groups,
        n_locations
    )
    ltmp_loc_taxa_cover!(relative_cover, habitable_area, reef_area, out_ltmp_loc_taxa_cover)

    return out_ltmp_loc_taxa_cover
end

"""
    absolute_coral_area!(relative_cover::AbstractArray{<:Real,4}, habitat_area::AbstractVector{<:Real}, out_absolute_coral_area::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the absolute coral area (km²) for each timestep and location.
Coral area is calculated by summing relative cover across groups and sizes, and multiplying
by the total available coral habitat area.

The element type of `out_absolute_coral_area` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover as a proportion [0, 1] with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitat_area` : Total available coral habitat area (km²) for each reef.
- `out_absolute_coral_area` : Output array buffer with dimensions [timesteps ⋅ locations] in square kilometers (km²).
"""
function absolute_coral_area!(
    relative_cover::AbstractArray{<:Real,4},
    habitat_area::AbstractVector{<:Real},
    out_absolute_coral_area::AbstractArray{<:AbstractFloat,2}
)::Nothing
    n_timesteps, _, _, n_locations = size(relative_cover)
    _check_location_area(relative_cover, "relative_cover", habitat_area, "habitat_area", 4)
    _check_out_size(
        out_absolute_coral_area, (n_timesteps, n_locations), "out_absolute_coral_area"
    )

    _sum_groups_and_sizes!(out_absolute_coral_area, relative_cover)

    # Area (km²) = sum(proportion) * habitat_area (km²)
    @inbounds for l in 1:n_locations
        area = habitat_area[l]
        for t in 1:n_timesteps
            out_absolute_coral_area[t, l] *= area
        end
    end

    return nothing
end

"""
    absolute_coral_area!(relative_cover::AbstractArray{<:Real,5}, habitat_area::AbstractVector{<:Real}, out_absolute_coral_area::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the absolute coral area (km²) for each timestep, location, and scenario.

The element type of `out_absolute_coral_area` sets the precision of the result.

# Arguments
- `relative_cover` : Relative cover as a proportion [0, 1] with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `habitat_area` : Total available coral habitat area (km²) for each reef.
- `out_absolute_coral_area` : Output array buffer with dimensions [timesteps ⋅ locations ⋅ scenarios] in square kilometers (km²).
"""
function absolute_coral_area!(
    relative_cover::AbstractArray{<:Real,5},
    habitat_area::AbstractVector{<:Real},
    out_absolute_coral_area::AbstractArray{<:AbstractFloat,3}
)::Nothing
    n_timesteps, _, _, n_locations, n_scenarios = size(relative_cover)
    _check_location_area(relative_cover, "relative_cover", habitat_area, "habitat_area", 4)
    _check_out_size(
        out_absolute_coral_area,
        (n_timesteps, n_locations, n_scenarios),
        "out_absolute_coral_area"
    )

    for scenario_idx in 1:n_scenarios
        absolute_coral_area!(
            view(relative_cover, :, :, :, :, scenario_idx),
            habitat_area,
            view(out_absolute_coral_area, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    absolute_coral_area(relative_cover::AbstractArray{<:Real,4}, habitat_area::AbstractVector{<:Real})

Calculate the absolute coral area (km²) for each timestep and location.

# Arguments
- `relative_cover` : Relative cover as a proportion [0, 1] with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitat_area` : Total available coral habitat area (km²) for each reef.

# Returns
Absolute coral area in square kilometers (km²) with dimensions [timesteps ⋅ locations], with
element type `float(promote_type(...))` of the input element types.
"""
function absolute_coral_area(
    relative_cover::AbstractArray{<:Real,4},
    habitat_area::AbstractVector{<:Real}
)
    out_absolute_coral_area = zeros(
        _out_eltype(relative_cover, habitat_area),
        size(relative_cover, 1),
        size(relative_cover, 4)
    )
    absolute_coral_area!(relative_cover, habitat_area, out_absolute_coral_area)

    return out_absolute_coral_area
end

"""
    absolute_coral_area(relative_cover::AbstractArray{<:Real,5}, habitat_area::AbstractVector{<:Real})

Calculate the absolute coral area (km²) for each timestep, location, and scenario.

# Arguments
- `relative_cover` : Relative cover as a proportion [0, 1] with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `habitat_area` : Total available coral habitat area (km²) for each reef.

# Returns
Absolute coral area in square kilometers (km²) with dimensions
[timesteps ⋅ locations ⋅ scenarios], with element type `float(promote_type(...))` of the
input element types.
"""
function absolute_coral_area(
    relative_cover::AbstractArray{<:Real,5},
    habitat_area::AbstractVector{<:Real}
)
    out_absolute_coral_area = zeros(
        _out_eltype(relative_cover, habitat_area),
        size(relative_cover, 1),
        size(relative_cover, 4),
        size(relative_cover, 5)
    )
    absolute_coral_area!(relative_cover, habitat_area, out_absolute_coral_area)

    return out_absolute_coral_area
end

"""
    coral_area_saved!(intervention_cover::AbstractArray{<:Real,4}, counterfactual_cover::AbstractArray{<:Real,4}, habitat_area::AbstractVector{<:Real}, out_coral_area_saved::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the coral area saved (km²) between an intervention and a counterfactual for each
timestep and location. Both intervention and counterfactual arrays must have the same shape.

The element type of `out_coral_area_saved` sets the precision of the result.

# Arguments
- `intervention_cover` : Relative cover (proportion [0, 1]) for the intervention scenario [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `counterfactual_cover` : Relative cover (proportion [0, 1]) for the counterfactual scenario [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitat_area` : Total available coral habitat area (km²) for each reef.
- `out_coral_area_saved` : Output array buffer with dimensions [timesteps ⋅ locations] in square kilometers (km²).
"""
function coral_area_saved!(
    intervention_cover::AbstractArray{<:Real,4},
    counterfactual_cover::AbstractArray{<:Real,4},
    habitat_area::AbstractVector{<:Real},
    out_coral_area_saved::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(
        intervention_cover,
        "intervention_cover",
        counterfactual_cover,
        "counterfactual_cover"
    )
    n_timesteps, _, _, n_locations = size(intervention_cover)
    _check_location_area(
        intervention_cover, "intervention_cover", habitat_area, "habitat_area", 4
    )
    _check_out_size(out_coral_area_saved, (n_timesteps, n_locations), "out_coral_area_saved")

    # Difference in relative cover
    _sum_groups_and_sizes!(out_coral_area_saved, intervention_cover, counterfactual_cover)

    # Area (km²) = sum(proportion) * habitat_area (km²)
    @inbounds for l in 1:n_locations
        area = habitat_area[l]
        for t in 1:n_timesteps
            out_coral_area_saved[t, l] *= area
        end
    end

    return nothing
end

"""
    coral_area_saved!(intervention_cover::AbstractArray{<:Real,5}, counterfactual_cover::AbstractArray{<:Real,5}, habitat_area::AbstractVector{<:Real}, out_coral_area_saved::AbstractArray{<:AbstractFloat,3})::Nothing

Calculate the coral area saved (km²) between an intervention and a counterfactual for each
timestep, location, and scenario. Both intervention and counterfactual arrays must have the
same shape, implying a 1-to-1 mapping between scenarios (e.g., cf1 -> int1, cf2 -> int2).

The element type of `out_coral_area_saved` sets the precision of the result.

# Arguments
- `intervention_cover` : Relative cover (proportion [0, 1]) for the intervention scenarios [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `counterfactual_cover` : Relative cover (proportion [0, 1]) for the counterfactual scenarios [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `habitat_area` : Total available coral habitat area (km²) for each reef.
- `out_coral_area_saved` : Output array buffer with dimensions [timesteps ⋅ locations ⋅ scenarios] in square kilometers (km²).
"""
function coral_area_saved!(
    intervention_cover::AbstractArray{<:Real,5},
    counterfactual_cover::AbstractArray{<:Real,5},
    habitat_area::AbstractVector{<:Real},
    out_coral_area_saved::AbstractArray{<:AbstractFloat,3}
)::Nothing
    _check_same_size(
        intervention_cover,
        "intervention_cover",
        counterfactual_cover,
        "counterfactual_cover"
    )
    n_timesteps, _, _, n_locations, n_scenarios = size(intervention_cover)
    _check_location_area(
        intervention_cover, "intervention_cover", habitat_area, "habitat_area", 4
    )
    _check_out_size(
        out_coral_area_saved,
        (n_timesteps, n_locations, n_scenarios),
        "out_coral_area_saved"
    )

    for scenario_idx in 1:n_scenarios
        coral_area_saved!(
            view(intervention_cover, :, :, :, :, scenario_idx),
            view(counterfactual_cover, :, :, :, :, scenario_idx),
            habitat_area,
            view(out_coral_area_saved, :, :, scenario_idx)
        )
    end

    return nothing
end

"""
    coral_area_saved(intervention_cover::AbstractArray{<:Real,4}, counterfactual_cover::AbstractArray{<:Real,4}, habitat_area::AbstractVector{<:Real})

Calculate the coral area saved (km²) between an intervention and a counterfactual for each
timestep and location. Both intervention and counterfactual arrays must have the same shape.

# Arguments
- `intervention_cover` : Relative cover (proportion [0, 1]) for the intervention scenario [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `counterfactual_cover` : Relative cover (proportion [0, 1]) for the counterfactual scenario [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `habitat_area` : Total available coral habitat area (km²) for each reef.

# Returns
An array of coral area saved in square kilometers (km²) with dimensions
[timesteps ⋅ locations], with element type `float(promote_type(...))` of the input element
types.
"""
function coral_area_saved(
    intervention_cover::AbstractArray{<:Real,4},
    counterfactual_cover::AbstractArray{<:Real,4},
    habitat_area::AbstractVector{<:Real}
)
    out_coral_area_saved = zeros(
        _out_eltype(intervention_cover, counterfactual_cover, habitat_area),
        size(intervention_cover, 1),
        size(intervention_cover, 4)
    )
    coral_area_saved!(
        intervention_cover,
        counterfactual_cover,
        habitat_area,
        out_coral_area_saved
    )

    return out_coral_area_saved
end

"""
    coral_area_saved(intervention_cover::AbstractArray{<:Real,5}, counterfactual_cover::AbstractArray{<:Real,5}, habitat_area::AbstractVector{<:Real})

Calculate the coral area saved (km²) between an intervention and a counterfactual for each
timestep, location, and scenario. Both intervention and counterfactual arrays must have the
same shape, implying a 1-to-1 mapping between scenarios (e.g., cf1 -> int1, cf2 -> int2).

# Arguments
- `intervention_cover` : Relative cover (proportion [0, 1]) for the intervention scenarios [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `counterfactual_cover` : Relative cover (proportion [0, 1]) for the counterfactual scenarios [timesteps ⋅ groups ⋅ sizes ⋅ locations ⋅ scenarios].
- `habitat_area` : Total available coral habitat area (km²) for each reef.

# Returns
An array of coral area saved in square kilometers (km²) with dimensions
[timesteps ⋅ locations ⋅ scenarios], with element type `float(promote_type(...))` of the
input element types.
"""
function coral_area_saved(
    intervention_cover::AbstractArray{<:Real,5},
    counterfactual_cover::AbstractArray{<:Real,5},
    habitat_area::AbstractVector{<:Real}
)
    out_coral_area_saved = zeros(
        _out_eltype(intervention_cover, counterfactual_cover, habitat_area),
        size(intervention_cover, 1),
        size(intervention_cover, 4),
        size(intervention_cover, 5)
    )
    coral_area_saved!(
        intervention_cover,
        counterfactual_cover,
        habitat_area,
        out_coral_area_saved
    )

    return out_coral_area_saved
end
