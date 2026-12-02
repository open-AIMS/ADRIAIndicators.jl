"""
    coral_diversity!(r_taxa_cover::AbstractArray{<:Real,3}, out_coral_diversity::AbstractArray{R,2})::Nothing where {R<:AbstractFloat}

Calculates coral taxa diversity as a dimensionless metric.

The element type of `out_coral_diversity` sets the precision of the result.

# Arguments
- `r_taxa_cover` : Relative Taxa Cover of dimensions [timesteps ⋅ groups ⋅ locations], relative to habitable area.
- `out_coral_diversity` : Output array buffer [timesteps ⋅ locations]
"""
function coral_diversity!(
    r_taxa_cover::AbstractArray{<:Real,3},
    out_coral_diversity::AbstractArray{R,2}
)::Nothing where {R<:AbstractFloat}
    Base.require_one_based_indexing(r_taxa_cover)
    n_tsteps, n_groups, n_locs = size(r_taxa_cover)
    _check_out_size(out_coral_diversity, (n_tsteps, n_locs), "out_coral_diversity")

    @inbounds for l in 1:n_locs
        for t in 1:n_tsteps
            loc_cover::R = zero(R)
            for g in 1:n_groups
                loc_cover += r_taxa_cover[t, g, l]
            end

            if loc_cover > zero(R)
                sum_sq::R = zero(R)
                for g in 1:n_groups
                    sum_sq += (r_taxa_cover[t, g, l] / loc_cover)^2
                end
                out_coral_diversity[t, l] = one(R) - sum_sq
            else
                out_coral_diversity[t, l] = zero(R)
            end
        end
    end

    return nothing
end

"""
    coral_diversity(rel_cover::AbstractArray{<:Real,3})

Calculates coral taxa diversity as a dimensionless metric. Derived from the Simpson's Diversity Index.

Formulated as part of a reef condition index by Dr Mike Williams (mjmcwilliam@outlook.com) and
Dr Morgan Pratchett (morgan.pratchett@jcu.edu.au).

The coral diversity metric (``D``) for a given location and timestep is given as

```math
\\begin{align*}
D(x) = 1 - \\sum_{g=1}^{G} (\\frac{x_g}{x_T})^2,
\\end{align*}
```

where ``x_g`` is the relative coral cover for the functional group, ``g``, and ``x_T`` is
total relative coral cover at the given location and timestep.

# Arguments
- `rel_cover` : Relative Taxa Cover of dimensions [timesteps ⋅ groups ⋅ locations], relative to habitable area.

# Returns
Matrix containing coral diversity metric of dimension [timesteps ⋅ locations], with element
type `float(eltype(rel_cover))`.
"""
function coral_diversity(rel_cover::AbstractArray{<:Real,3})
    n_tsteps, _, n_locs = size(rel_cover)
    coral_div = zeros(_out_eltype(rel_cover), n_tsteps, n_locs)
    coral_diversity!(rel_cover, coral_div)

    return coral_div
end

"""
    coral_evenness!(rel_cover::AbstractArray{<:Real,3}, out_coral_evenness::AbstractArray{R,2})::Nothing where {R<:AbstractFloat}

Calculates evenness across functional coral groups in ADRIA as a diversity metric.
Inverse Simpsons diversity indicator, normalized by the number of groups ``G`` to range between ``[0, 1]``.

The element type of `out_coral_evenness` sets the precision of the result.

# Arguments
- `rel_cover` : Relative Taxa Cover of dimensions [timesteps ⋅ groups ⋅ locations], relative to habitable area.
- `out_coral_evenness` : Output array buffer [timesteps ⋅ locations]

# References
1. Hill, M. O. (1973).
    Diversity and Evenness: A Unifying Notation and Its Consequences.
    Ecology, 54(2), 427-432.
    https://doi.org/10.2307/1934352
"""
function coral_evenness!(
    rel_cover::AbstractArray{<:Real,3},
    out_coral_evenness::AbstractArray{R,2}
)::Nothing where {R<:AbstractFloat}
    Base.require_one_based_indexing(rel_cover)
    n_tsteps, n_groups, n_locs = size(rel_cover)
    _check_out_size(out_coral_evenness, (n_tsteps, n_locs), "out_coral_evenness")

    @inbounds for l in 1:n_locs
        for t in 1:n_tsteps
            loc_cover::R = zero(R)
            for g in 1:n_groups
                loc_cover += rel_cover[t, g, l]
            end

            if loc_cover > zero(R)
                sum_sq::R = zero(R)
                for g in 1:n_groups
                    sum_sq += (rel_cover[t, g, l] / loc_cover)^2
                end
                out_coral_evenness[t, l] = inv(sum_sq) / n_groups
            else
                out_coral_evenness[t, l] = zero(R)
            end
        end
    end

    return nothing
end

"""
    coral_evenness(rel_cover::AbstractArray{<:Real,3})

Calculates evenness across functional coral groups in ADRIA as a diversity metric.
Inverse Simpsons diversity indicator, normalized by the number of groups ``G`` to range between ``[0, 1]``.

The coral evenness metric (E) is given as follows,

```math
\\begin{align*}
E(x) = \\frac{1}{G} \\left(\\sum_{g=1}^{G}\\left(\\frac{x_g}{x_T} \\right)^2\\right)^{-1}
\\end{align*}
```

# Arguments
- `rel_cover` : Relative Taxa Cover of dimensions [timesteps ⋅ groups ⋅ locations], relative to habitable area.

# Returns
Matrix containing coral evenness metric of dimensions [timesteps ⋅ locations], with element
type `float(eltype(rel_cover))`.

# References
1. Hill, M. O. (1973).
    Diversity and Evenness: A Unifying Notation and Its Consequences.
    Ecology, 54(2), 427-432.
    https://doi.org/10.2307/1934352
"""
function coral_evenness(rel_cover::AbstractArray{<:Real,3})
    n_tsteps, _, n_locs = size(rel_cover)
    coral_even = zeros(_out_eltype(rel_cover), n_tsteps, n_locs)
    coral_evenness!(rel_cover, coral_even)

    return coral_even
end

"""
    _colony_Lcm2_to_m3m2(colony_mean_diam_cm::Real, planar_area_int::Real, planar_area_coef::Real)

Helper function to convert coral colony values from Litres/cm² to m³/m²

# Arguments
- `colony_mean_diam_cm` : Mean colony diameter
- `planar_area_int` : planar area model intercept
- `planar_area_coef` : planar area model coefficient

# Returns
Assumed colony volume (m³/m²), with type `float(promote_type(...))` of the argument types.

# References
1. Aston Eoghan A., Duce Stephanie, Hoey Andrew S., Ferrari Renata (2022).
    A Protocol for Extracting Structural Metrics From 3D Reconstructions of Corals.
    Frontiers in Marine Science, 9.
    https://doi.org/10.3389/fmars.2022.854395

"""
function _colony_Lcm2_to_m3m2(
    colony_mean_diam_cm::Real,
    planar_area_int::Real,
    planar_area_coef::Real
)
    R = float(
        promote_type(
            typeof(colony_mean_diam_cm), typeof(planar_area_int), typeof(planar_area_coef)
        )
    )
    colony_litres_per_cm2 = exp(
        R(planar_area_int) + R(planar_area_coef) * log(R(colony_mean_diam_cm))
    )

    # dm³ (litres) to m³
    return colony_litres_per_cm2 / 1000
end

"""
    maximum_colony_volume(colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3})

Find the maximum colony volume per m² among all provided species and size classes.

# Arguments
- `colony_mean_diam_cm` : Matrix of mean colony diameter with dimensions [groups ⋅ sizes]
- `planar_area_params` : 3-D array of planar area parameters with dimensions [groups ⋅ sizes ⋅ (intercept, coefficient)]

# Returns
Maximum colony volume (m³/m²), with type `float(promote_type(...))` of the input element
types.
"""
function maximum_colony_volume(
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3}
)
    max_vol = zero(_out_eltype(colony_mean_diam_cm, planar_area_params))
    for idx in CartesianIndices(colony_mean_diam_cm)
        v = _colony_Lcm2_to_m3m2(
            colony_mean_diam_cm[idx],
            planar_area_params[idx, 1],
            planar_area_params[idx, 2]
        )
        if v > max_vol
            max_vol = v
        end
    end

    return max_vol
end

"""
    maximum_colony_volume(diam::Real, intercept::Real, coefficient::Real)

Calculate colony volume per m² for a specific parameterization.

# Arguments
- `diam` : Mean colony diameter in cm.
- `intercept` : Planar area model intercept.
- `coefficient` : Planar area model coefficient.

# Returns
Colony volume (m³/m²), with type `float(promote_type(...))` of the argument types.
"""
function maximum_colony_volume(diam::Real, intercept::Real, coefficient::Real)
    return _colony_Lcm2_to_m3m2(diam, intercept, coefficient)
end

"""
    _check_shelter_volume_args(rel_cover::AbstractArray{<:Real,4}, colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3}, habitable_area::AbstractVector{<:Real}, out::AbstractArray{<:AbstractFloat,4}, habitable_area_name::String, out_name::String)::Nothing

Throw a `DimensionMismatch` if the colony diameters [groups ⋅ sizes], planar area parameters
[groups ⋅ sizes ⋅ 2], habitable area [locations] or `out` do not match `rel_cover`
[timesteps ⋅ groups ⋅ sizes ⋅ locations], and an `ArgumentError` if any of them does not use
1-based indexing.
"""
function _check_shelter_volume_args(
    rel_cover::AbstractArray{<:Real,4},
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3},
    habitable_area::AbstractVector{<:Real},
    out::AbstractArray{<:AbstractFloat,4},
    habitable_area_name::String,
    out_name::String
)::Nothing
    Base.require_one_based_indexing(colony_mean_diam_cm, planar_area_params)
    _, n_groups, n_sizes, _ = size(rel_cover)
    if size(colony_mean_diam_cm) != (n_groups, n_sizes)
        throw(
            DimensionMismatch(
                _dimension_mismatch_message(
                    "rel_cover",
                    "colony_mean_diam_cm",
                    size(rel_cover),
                    size(colony_mean_diam_cm)
                )
            )
        )
    end
    if size(planar_area_params) != (n_groups, n_sizes, 2)
        throw(
            DimensionMismatch(
                _dimension_mismatch_message(
                    "rel_cover",
                    "planar_area_params",
                    size(rel_cover),
                    size(planar_area_params)
                )
            )
        )
    end
    _check_location_area(rel_cover, "rel_cover", habitable_area, habitable_area_name, 4)
    _check_out_size(out, size(rel_cover), out_name)

    return nothing
end

"""
    absolute_shelter_volume!(rel_cover::AbstractArray{<:Real,4}, colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3}, habitable_area::AbstractVector{<:Real}, out_ASV::AbstractArray{<:AbstractFloat,4})::Nothing

Calculate the volume of shelter provided by the given coral cover. See
[`absolute_shelter_volume`](@ref) for details.

The element type of `out_ASV` sets the precision of the result.

# Arguments
- `rel_cover` : 4-D Array of relative coral cover with dimensions [timesteps ⋅ groups ⋅ size ⋅ locations], relative to habitable area.
- `colony_mean_diam_cm` : Matrix of mean colony diameter with dimensions [groups ⋅ size]
- `planar_area_params` : 3-D array of planar area parameters with dimensions [groups ⋅ size ⋅ (intercept, coefficient)]
- `habitable_area` : Vector of habitable area for each location [locations]
- `out_ASV` : Output array buffer for absolute shelter volume [timesteps ⋅ groups ⋅ size ⋅ locations]
"""
function absolute_shelter_volume!(
    rel_cover::AbstractArray{<:Real,4},
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3},
    habitable_area::AbstractVector{<:Real},
    out_ASV::AbstractArray{<:AbstractFloat,4}
)::Nothing
    _check_shelter_volume_args(
        rel_cover,
        colony_mean_diam_cm,
        planar_area_params,
        habitable_area,
        out_ASV,
        "habitable_area",
        "out_ASV"
    )
    n_timesteps, n_groups, n_sizes, n_locations = size(rel_cover)

    @inbounds for l in 1:n_locations
        h_area = habitable_area[l]
        for s in 1:n_sizes
            for g in 1:n_groups
                colony_vol = _colony_Lcm2_to_m3m2(
                    colony_mean_diam_cm[g, s],
                    planar_area_params[g, s, 1],
                    planar_area_params[g, s, 2]
                )
                @simd for t in 1:n_timesteps
                    out_ASV[t, g, s, l] = rel_cover[t, g, s, l] * h_area * colony_vol
                end
            end
        end
    end

    return nothing
end

"""
    absolute_shelter_volume(rel_cover::AbstractArray{<:Real,4}, colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3}, habitable_area::AbstractVector{<:Real})

Calculate the volume of shelter provided by the given coral cover. This function uses
log-log linear models to predict the volume of shelter provided from a given planar area.
The parametrisation of this log-log linear model must be provided by the user. For
possible parametrisations of the log-log linear model used to
predict shelter volume from planar area, see Urbina-Barreto et al. (2021), [1].

The log-log
linear model is given by

```math
\\begin{align*}
    \\log(S) = b + a\\log(PA),
\\end{align*}
```
where ``S`` and ``PA`` are shelter volume (``m^3m_{-2}``) and planar area, respectively.
Then absolute shelter volume is given by

```math
\\begin{align*}
    ASV = A_C \\cdot S,
\\end{align*}
```
where ``ASV`` and ``A_C`` refers to absolute shelter volume and absolute coral cover,
respectively.

# Arguments
- `rel_cover` : 4-D Array of relative coral cover with dimensions [timesteps ⋅ groups ⋅ size ⋅ locations], relative to habitable area.
- `colony_mean_diam_cm` : Matrix of mean colony diameter with dimensions [groups ⋅ size]
- `planar_area_params` : 3-D array of planar area params with dimensions [groups ⋅ size ⋅ (intercept, coefficient)]
- `habitable_area` : Vector of habitable area for each location [locations]

# Returns
- Output array containing absolute shelter volume [timesteps ⋅ groups ⋅ size ⋅ locations],
  with element type `float(promote_type(...))` of the input element types.

# References
1. Urbina-Barreto, I., Chiroleu, F., Pinel, R., Fréchon, L., Mahamadaly, V.,
     Elise, S., Kulbicki, M., Quod, J.-P., Dutrieux, E., Garnier, R.,
     Henrich Bruggemann, J., Penin, L., & Adjeroud, M. (2021).
   Quantifying the shelter capacity of coral reefs using photogrammetric
     3D modeling: From colonies to reefscapes.
   Ecological Indicators, 121, 107151.
   https://doi.org/10.1016/j.ecolind.2020.107151
"""
function absolute_shelter_volume(
    rel_cover::AbstractArray{<:Real,4},
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3},
    habitable_area::AbstractVector{<:Real}
)
    out_ASV = zeros(
        _out_eltype(rel_cover, colony_mean_diam_cm, planar_area_params, habitable_area),
        size(rel_cover)
    )
    absolute_shelter_volume!(
        rel_cover, colony_mean_diam_cm, planar_area_params, habitable_area, out_ASV
    )

    return out_ASV
end

"""
    relative_shelter_volume!(rel_cover::AbstractArray{<:Real,4}, colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3}, habitable_area_m²::AbstractVector{<:Real}, out_RSV::AbstractArray{<:AbstractFloat,4}, reference::Tuple{Real,Real,Real})::Nothing

Calculate the relative shelter volume for a range of covers. Relative to the theoretical
maximum of one reference coral per m² with the specified reference parameterisation.
Relative shelter volume (RSV) is given by

```math
\\begin{align*}
    \\text{RSV}(x) = \\frac{ASV(x)}{MSV(x)},
\\end{align*}
```

where ASV and MSV are Absolute Shelter Volume and Maximum Shelter Volume respectively.

The element type of `out_RSV` sets the precision of the result.

# Arguments
- `rel_cover` : Relative Cover array with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `colony_mean_diam_cm` : Mean colony diameter per group and size class with dimensions [groups ⋅ sizes].
- `planar_area_params` : Array containing the planar area parameters with dimensions [groups ⋅ sizes ⋅ (intercept, coefficient)].
- `habitable_area_m²` : Habitable area in m² with dimensions [locations]. Only its length is
  checked: the habitable area cancels out of the ratio, so its values are unused (the
  argument is kept for API stability).
- `out_RSV` : Output Relative shelter volume array buffer with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations].
- `reference` : Parameterisation to use as reference (mean diameter, intercept, coefficient).
"""
function relative_shelter_volume!(
    rel_cover::AbstractArray{<:Real,4},
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3},
    habitable_area_m²::AbstractVector{<:Real},
    out_RSV::AbstractArray{<:AbstractFloat,4},
    reference::Tuple{Real,Real,Real}
)::Nothing
    _check_shelter_volume_args(
        rel_cover,
        colony_mean_diam_cm,
        planar_area_params,
        habitable_area_m²,
        out_RSV,
        "habitable_area_m²",
        "out_RSV"
    )
    n_timesteps, n_groups, n_sizes, n_locations = size(rel_cover)

    # One reference coral per m²
    prop_cov = π * (reference[1] / (100 * 2))^2
    # Calculate max colony volume per m² from reference
    max_colony_vol = _colony_Lcm2_to_m3m2(reference...) * prop_cov

    # RSV = (rel_cover * habitable_area * colony_vol) / (habitable_area * max_colony_vol)
    #     = (rel_cover * colony_vol) / max_colony_vol
    @inbounds for l in 1:n_locations
        for s in 1:n_sizes
            for g in 1:n_groups
                colony_vol = _colony_Lcm2_to_m3m2(
                    colony_mean_diam_cm[g, s],
                    planar_area_params[g, s, 1],
                    planar_area_params[g, s, 2]
                )
                factor = colony_vol / max_colony_vol
                @simd for t in 1:n_timesteps
                    out_RSV[t, g, s, l] = rel_cover[t, g, s, l] * factor
                end
            end
        end
    end

    return nothing
end

"""
    relative_shelter_volume(rel_cover::AbstractArray{<:Real,4}, colony_mean_diam_cm::AbstractArray{<:Real,2}, planar_area_params::AbstractArray{<:Real,3}, habitable_area_m²::AbstractVector{<:Real}, reference::Tuple{Real,Real,Real})

Calculate the relative shelter volume for a range of covers. Relative shelter volume (RSV) is
given by

```math
\\begin{align*}
    \\text{RSV}(x) = \\frac{ASV(x)}{MSV(x)},
\\end{align*}
```

where ASV and MSV are Absolute Shelter Volume and Maximum Shelter Volume respectively.
The maximum shelter volume is defined by assuming one reference colony per m².
For possible parametrisations of the log-log linear model used to predict shelter volume
from planar area, see Urbina-Barreto et al., [1].

# Arguments
- `rel_cover` : Relative Cover array with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations], relative to habitable area.
- `colony_mean_diam_cm` : Mean colony diameter per group and size class with dimensions [groups ⋅ sizes].
- `planar_area_params` : Array containing the planar area parameters with dimensions [groups ⋅ sizes ⋅ (intercept, coefficient)].
- `habitable_area_m²` : Habitable area in m² with dimensions [locations].
- `reference` : Parameterisation to use as reference (mean diameter, intercept, coefficient).

# Returns
Relative shelter volume in an array with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations],
with element type `float(promote_type(...))` of the input array element types (the element
types of `reference` do not affect it).

# References
1. Urbina-Barreto, I., Chiroleu, F., Pinel, R., Fréchon, L., Mahamadaly, V.,
     Elise, S., Kulbicki, M., Quod, J.-P., Dutrieux, E., Garnier, R.,
     Henrich Bruggemann, J., Penin, L., & Adjeroud, M. (2021).
   Quantifying the shelter capacity of coral reefs using photogrammetric
     3D modeling: From colonies to reefscapes.
   Ecological Indicators, 121, 107151.
   https://doi.org/10.1016/j.ecolind.2020.107151
"""
function relative_shelter_volume(
    rel_cover::AbstractArray{<:Real,4},
    colony_mean_diam_cm::AbstractArray{<:Real,2},
    planar_area_params::AbstractArray{<:Real,3},
    habitable_area_m²::AbstractVector{<:Real},
    reference::Tuple{Real,Real,Real}
)
    out_RSV = zeros(
        _out_eltype(rel_cover, colony_mean_diam_cm, planar_area_params, habitable_area_m²),
        size(rel_cover)
    )
    relative_shelter_volume!(
        rel_cover,
        colony_mean_diam_cm,
        planar_area_params,
        habitable_area_m²,
        out_RSV,
        reference
    )

    return out_RSV
end

"""
    _sum_over_location!(out::AbstractArray{R,M}, metric::AbstractArray{<:Real,N}, location_area::AbstractVector{<:Real}, location_dim::Int, is_relative::Bool)::Nothing where {R<:AbstractFloat,M,N}

Store the sum of `metric` over `location_dim` in `out`, weighting each location by its area
if `is_relative`. Assumes the arguments have been validated.
"""
function _sum_over_location!(
    out::AbstractArray{R,M},
    metric::AbstractArray{<:Real,N},
    location_area::AbstractVector{<:Real},
    location_dim::Int,
    is_relative::Bool
)::Nothing where {R<:AbstractFloat,M,N}
    # Iterate over columns so the inner loop runs along the contiguous first dimension
    columns = CartesianIndices(ntuple(k -> axes(metric, k + 1), Val(N - 1)))
    if location_dim == 1
        @inbounds for J in columns
            acc::R = zero(R)
            if is_relative
                @simd for i in axes(metric, 1)
                    acc += metric[i, J] * location_area[i]
                end
            else
                @simd for i in axes(metric, 1)
                    acc += metric[i, J]
                end
            end
            out[J] = acc
        end
    else
        fill!(out, zero(R))
        @inbounds for J in columns
            K = CartesianIndex(_drop_dim(Tuple(J), location_dim - 1))
            if is_relative
                area = location_area[J[location_dim - 1]]
                @simd for i in axes(metric, 1)
                    out[i, K] += metric[i, J] * area
                end
            else
                @simd for i in axes(metric, 1)
                    out[i, K] += metric[i, J]
                end
            end
        end
    end

    return nothing
end

"""
    scenario_metric!(metric::AbstractArray{<:Real,N}, location_area::AbstractVector{<:Real}, location_dim::Integer, out_scenario_metric::AbstractArray{<:AbstractFloat,M}; is_relative::Bool=true, return_relative::Bool=true)::Nothing where {N,M}

Aggregate a metric across the location dimension and store the result in
`out_scenario_metric`. See [`scenario_metric`](@ref) for details.

The element type of `out_scenario_metric` sets the precision of the result.

# Arguments
- `metric` : An array containing the metric to aggregate.
- `location_area` : A vector of area values for each location.
- `location_dim` : The dimension of the `metric` array that corresponds to location.
- `out_scenario_metric` : Output array buffer with the dimensions of `metric`, excluding
  `location_dim` (so `M == N - 1`).
- `is_relative` : Whether the input `metric` is relative to location area. Defaults to `true`.
- `return_relative` : Whether the output should be relative to total area. Defaults to `true`.

# Throws
- `ArgumentError` if `location_dim` is not between 1 and `N`.
- `DimensionMismatch` if `M != N - 1`, if the length of `location_area` does not match the
  size of `metric` along `location_dim`, or if `out_scenario_metric` has the wrong size.
"""
function scenario_metric!(
    metric::AbstractArray{<:Real,N},
    location_area::AbstractVector{<:Real},
    location_dim::Integer,
    out_scenario_metric::AbstractArray{<:AbstractFloat,M};
    is_relative::Bool=true,
    return_relative::Bool=true
)::Nothing where {N,M}
    if M != N - 1
        throw(
            DimensionMismatch(
                "\'out_scenario_metric\' must have $(N - 1) dimensions, but has $(M)."
            )
        )
    end
    if !(1 <= location_dim <= N)
        throw(
            ArgumentError("location_dim must be between 1 and $(N), got $(location_dim).")
        )
    end
    d = Int(location_dim)
    _check_location_area(metric, "metric", location_area, "location_area", d)
    _check_out_size(out_scenario_metric, _drop_dim(size(metric), d), "out_scenario_metric")

    _sum_over_location!(out_scenario_metric, metric, location_area, d, is_relative)
    if return_relative
        out_scenario_metric ./= _total_area(
            promote_type(eltype(out_scenario_metric), eltype(location_area)), location_area
        )
    end

    return nothing
end

"""
    scenario_metric(metric::AbstractArray{<:Real,N}, location_area::AbstractVector{<:Real}, location_dim::Integer; is_relative::Bool=true, return_relative::Bool=true) where {N}

Aggregate a metric across the location dimension.

This function can take a metric that is either relative to location area or absolute, and
can return a metric that is either relative to the total area or absolute.

# Arguments
- `metric` : An array containing the metric to aggregate.
- `location_area` : A vector of area values for each location.
- `location_dim` : The dimension of the `metric` array that corresponds to location.
- `is_relative` : Whether the input `metric` is relative to location area. Defaults to `true`.
- `return_relative` : Whether the output should be relative to total area. Defaults to `true`.

# Returns
An `N - 1` dimensional array with the location dimension removed, containing the aggregated
metric, with element type `float(promote_type(eltype(metric), eltype(location_area)))`.
"""
function scenario_metric(
    metric::AbstractArray{<:Real,N},
    location_area::AbstractVector{<:Real},
    location_dim::Integer;
    is_relative::Bool=true,
    return_relative::Bool=true
) where {N}
    out_scenario_metric = zeros(
        _out_eltype(metric, location_area), _drop_dim(size(metric), Int(location_dim))
    )
    scenario_metric!(
        metric,
        location_area,
        location_dim,
        out_scenario_metric;
        is_relative=is_relative,
        return_relative=return_relative
    )

    return out_scenario_metric
end
