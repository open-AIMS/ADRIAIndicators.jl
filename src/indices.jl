# Reef Condition Index thresholds for the five condition levels (very poor to very good),
# and the index value assigned to each level.
const _RCI_CRIT_COVER = (0.05, 0.15, 0.25, 0.35, 0.45)
const _RCI_CRIT_SV = (0.15, 0.25, 0.30, 0.35, 0.45)
const _RCI_CRIT_JUV = (0.15, 0.20, 0.25, 0.30, 0.35)
const _RCI_CRIT_RUB = (0.70, 0.75, 0.80, 0.85, 0.90)
const _RCI_VALUES = (0.1, 0.3, 0.5, 0.7, 0.9)
const _RCI_CRITERIA_THRESHOLD = 2

"""
    _meets(x::Real, threshold::Float64)::Bool

Whether `x` meets `threshold`, with the threshold converted to the floating point precision
of `x`.
"""
_meets(x::Real, threshold::Float64)::Bool = x >= oftype(float(x), threshold)

"""
    reef_condition_index!(ltmp_cover::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, juvenile_indicator::AbstractArray{<:Real,2}, out_rci::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Condition Index (RCI).

This method uses three inputs: LTMP coral cover, relative shelter volume, and juvenile
indicator. It is limited to outputs that can be provided by models of corals alone.

Each input is compared against its thresholds in its own floating point precision. The
element type of `out_rci` sets the precision of the result.

# Arguments
- `ltmp_cover` : LTMP Coral Cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `juvenile_indicator`: Juvenile Indicator with dimensions [timesteps ⋅ locations].
- `out_rci` : Output RCI buffer with dimensions [timesteps ⋅ locations].

# References
1. Ryan F. Heneghan, Gabriela Scheufele, Yves-Marie Bozec et al. A framework to inform
    economic valuation of non-use benefits from coral-reef intervention efforts, 02 October
    2025, PREPRINT (Version 1) available at Research Square
    [https://doi.org/10.21203/rs.3.rs-7644150/v1]
"""
function reef_condition_index!(
    ltmp_cover::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    juvenile_indicator::AbstractArray{<:Real,2},
    out_rci::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(
        ltmp_cover, "ltmp_cover", relative_shelter_volume, "relative_shelter_volume"
    )
    _check_same_size(ltmp_cover, "ltmp_cover", juvenile_indicator, "juvenile_indicator")
    _check_out_size(out_rci, size(ltmp_cover), "out_rci")

    R = eltype(out_rci)
    for l in axes(ltmp_cover, 2)
        for t in axes(ltmp_cover, 1)
            lc = ltmp_cover[t, l]
            sv = relative_shelter_volume[t, l]
            ji = juvenile_indicator[t, l]

            val = R(0.1)
            for i in 1:5
                met = _meets(lc, _RCI_CRIT_COVER[i]) +
                      _meets(sv, _RCI_CRIT_SV[i]) +
                      _meets(ji, _RCI_CRIT_JUV[i])
                if met >= _RCI_CRITERIA_THRESHOLD
                    val = R(_RCI_VALUES[i])
                end
            end
            out_rci[t, l] = val
        end
    end

    return nothing
end

"""
    reef_condition_index(ltmp_cover::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, juvenile_indicator::AbstractArray{<:Real,2})

Calculate the Reef Condition Index (RCI).

This method uses three inputs: LTMP cover, relative shelter volume, and juvenile indicator.

The RCI is a categorical index assessing the overall health and condition of a reef location
based on three key ecological metrics. The index assigns a discrete score (0.1, 0.3, 0.5, 0.7, or 0.9)
representing categories from "Very Poor" to "Very Good".

For each input there are five levels of condition ranging from very poor to very good. Then
the location is assigned a condition of very poor to very good if that location meets at
least two of the metrics condition criteria. The condition level is then assigned a
numerical value based on its categorisation. Each input is compared against its thresholds
in its own floating point precision.

# Arguments
- `ltmp_cover` : Relative Coral Cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `juvenile_indicator`: Relative juvenile cover with dimensions [timesteps ⋅ locations].

# Returns
RCI array with dimensions [timesteps ⋅ locations], with element type
`float(promote_type(...))` of the input element types.

# References
1. Ryan F. Heneghan, Gabriela Scheufele, Yves-Marie Bozec et al. A framework to inform
    economic valuation of non-use benefits from coral-reef intervention efforts, 02 October
    2025, PREPRINT (Version 1) available at Research Square
    [https://doi.org/10.21203/rs.3.rs-7644150/v1]
"""
function reef_condition_index(
    ltmp_cover::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    juvenile_indicator::AbstractArray{<:Real,2}
)
    out_rci = zeros(
        _out_eltype(ltmp_cover, relative_shelter_volume, juvenile_indicator),
        size(ltmp_cover)
    )
    reef_condition_index!(
        ltmp_cover,
        relative_shelter_volume,
        juvenile_indicator,
        out_rci
    )

    return out_rci
end

"""
    reef_condition_index!(ltmp_cover::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, juvenile_indicator::AbstractArray{<:Real,2}, rubble::AbstractArray{<:Real,2}, out_rci::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Condition Index (RCI).

This method uses four inputs: LTMP cover, relative shelter volume, juvenile indicator, and
rubble. It is limited to outputs that can be provided by models of corals alone.

Each input is compared against its thresholds in its own floating point precision. The
element type of `out_rci` sets the precision of the result.

# Arguments
- `ltmp_cover` : LTMP Coral Cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `juvenile_indicator`: Juvenile Indicator with dimensions [timesteps ⋅ locations].
- `rubble` : Relative rubble cover with dimensions [timesteps ⋅ locations].
- `out_rci` : Output RCI buffer with dimensions [timesteps ⋅ locations].

# References
1. Ryan F. Heneghan, Gabriela Scheufele, Yves-Marie Bozec et al. A framework to inform
    economic valuation of non-use benefits from coral-reef intervention efforts, 02 October
    2025, PREPRINT (Version 1) available at Research Square
    [https://doi.org/10.21203/rs.3.rs-7644150/v1]
"""
function reef_condition_index!(
    ltmp_cover::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    juvenile_indicator::AbstractArray{<:Real,2},
    rubble::AbstractArray{<:Real,2},
    out_rci::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(
        ltmp_cover, "ltmp_cover", relative_shelter_volume, "relative_shelter_volume"
    )
    _check_same_size(ltmp_cover, "ltmp_cover", juvenile_indicator, "juvenile_indicator")
    _check_same_size(ltmp_cover, "ltmp_cover", rubble, "rubble")
    _check_out_size(out_rci, size(ltmp_cover), "out_rci")

    R = eltype(out_rci)
    for l in axes(ltmp_cover, 2)
        for t in axes(ltmp_cover, 1)
            lc = ltmp_cover[t, l]
            sv = relative_shelter_volume[t, l]
            ji = juvenile_indicator[t, l]
            rb = rubble[t, l]

            val = R(0.1)
            for i in 1:5
                # Rubble is inverted: low rubble cover indicates good condition.
                met = _meets(lc, _RCI_CRIT_COVER[i]) +
                      _meets(sv, _RCI_CRIT_SV[i]) +
                      _meets(ji, _RCI_CRIT_JUV[i]) +
                      ((1.0 - rb) >= oftype(float(rb), _RCI_CRIT_RUB[i]))
                if met >= _RCI_CRITERIA_THRESHOLD
                    val = R(_RCI_VALUES[i])
                end
            end
            out_rci[t, l] = val
        end
    end

    return nothing
end

"""
    reef_condition_index(ltmp_cover::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, juvenile_indicator::AbstractArray{<:Real,2}, rubble::AbstractArray{<:Real,2})

Calculate the Reef Condition Index (RCI).

This method uses four inputs: LTMP cover, relative shelter volume, juvenile indicator, and rubble.

The RCI is a categorical index assessing the overall health and condition of a reef location
based on four key ecological metrics. The index assigns a discrete score (0.1, 0.3, 0.5, 0.7, or 0.9)
representing categories from "Very Poor" to "Very Good".

For each input there are five levels of condition ranging from very poor to very good. Rubble
cover is inverted, where high values indicate worse condition. Then the location is
assigned a condition of very poor to very good if that location meets at least 2 of the
metrics condition criteria. The condition level is then assigned a numerical value based on
its categorisation. Each input is compared against its thresholds in its own floating point
precision.

# Arguments
- `ltmp_cover` : Relative Coral Cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `juvenile_indicator`: Relative juvenile cover with dimensions [timesteps ⋅ locations].
- `rubble` : Relative rubble cover with dimensions [timesteps ⋅ locations].

# Returns
RCI array with dimensions [timesteps ⋅ locations], with element type
`float(promote_type(...))` of the input element types.

# References
1. Ryan F. Heneghan, Gabriela Scheufele, Yves-Marie Bozec et al. A framework to inform
    economic valuation of non-use benefits from coral-reef intervention efforts, 02 October
    2025, PREPRINT (Version 1) available at Research Square
    [https://doi.org/10.21203/rs.3.rs-7644150/v1]
"""
function reef_condition_index(
    ltmp_cover::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    juvenile_indicator::AbstractArray{<:Real,2},
    rubble::AbstractArray{<:Real,2}
)
    out_rci = zeros(
        _out_eltype(ltmp_cover, relative_shelter_volume, juvenile_indicator, rubble),
        size(ltmp_cover)
    )
    reef_condition_index!(
        ltmp_cover, relative_shelter_volume, juvenile_indicator, rubble, out_rci
    )

    return out_rci
end

"""
    reef_biodiversity_condition_index!(rc::AbstractArray{<:Real,2}, cd::AbstractArray{<:Real,2}, sv::AbstractArray{<:Real,2}, out_rbci::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Biodiversity Condition Index (RBCI). It is limited to outputs that can
be provided by coral ecology models.

The element type of `out_rbci` sets the precision of the result.

# Arguments
- `rc` : Relative coral cover, relative to habitable area.
- `cd` : Coral diversity.
- `sv` : Relative shelter volume.
- `out_rbci` : Output array buffer for the RBCI.
"""
function reef_biodiversity_condition_index!(
    rc::AbstractArray{<:Real,2},
    cd::AbstractArray{<:Real,2},
    sv::AbstractArray{<:Real,2},
    out_rbci::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(rc, "rc", cd, "cd")
    _check_same_size(rc, "rc", sv, "sv")
    _check_out_size(out_rbci, size(rc), "out_rbci")

    @. out_rbci = clamp((rc + cd + sv) / 3.0, 0.0, 1.0)

    return nothing
end

"""
    reef_biodiversity_condition_index(relative_cover::AbstractArray{<:Real,2}, coral_diversity::AbstractArray{<:Real,2}, shelter_volume::AbstractArray{<:Real,2})

Calculate the Reef Biodiversity Condition Index (RBCI). The RBCI is simply the average of
relative cover (RC), coral diversity (CD), and shelter volume (SV). Given as

```math
\\begin{align*}
\\text{RBCI} = \\frac{\\text{RC} + \\text{CD} + \\text{SV}}{3}.
\\end{align*}
```
It is limited to outputs that can be provided by coral ecology models.

# Arguments
- `relative_cover` : Relative coral cover, relative to habitable area.
- `coral_diversity` : Coral diversity.
- `shelter_volume` : Relative shelter volume.

# Returns
A 2D array of the Reef Biodiversity Condition Index, with element type
`float(promote_type(...))` of the input element types.
"""
function reef_biodiversity_condition_index(
    relative_cover::AbstractArray{<:Real,2},
    coral_diversity::AbstractArray{<:Real,2},
    shelter_volume::AbstractArray{<:Real,2}
)
    out_rbci = zeros(
        _out_eltype(relative_cover, coral_diversity, shelter_volume), size(relative_cover)
    )
    reef_biodiversity_condition_index!(
        relative_cover, coral_diversity, shelter_volume, out_rbci
    )

    return out_rbci
end

"""
    reef_tourism_index_no_rubble!(ltmp_cover::AbstractArray{<:Real,2}, coral_evenness::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, relative_juveniles::AbstractArray{<:Real,2}, out_rti::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Tourism Index (RTI) for a single scenario without rubble as input. This
version of the RTI is for ecological models that do not model rubble.

This method uses four inputs: relative cover, coral evenness, relative shelter volume, and relative juveniles.

The element type of `out_rti` sets the precision of the result.

# Arguments
- `ltmp_cover` : Relative coral cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `coral_evenness` : Coral evenness with dimensions [timesteps ⋅ locations].
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `relative_juveniles` : Relative juvenile cover with dimensions [timesteps ⋅ locations].
- `out_rti` : Output array buffer for the RTI with dimensions [timesteps ⋅ locations].
"""
function reef_tourism_index_no_rubble!(
    ltmp_cover::AbstractArray{<:Real,2},
    coral_evenness::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    relative_juveniles::AbstractArray{<:Real,2},
    out_rti::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(ltmp_cover, "ltmp_cover", coral_evenness, "coral_evenness")
    _check_same_size(
        ltmp_cover, "ltmp_cover", relative_shelter_volume, "relative_shelter_volume"
    )
    _check_same_size(ltmp_cover, "ltmp_cover", relative_juveniles, "relative_juveniles")
    _check_out_size(out_rti, size(ltmp_cover), "out_rti")

    # Intercept and coefficient resulting from regressions.
    intcp = 0.47947
    rc_coef = 0.12764
    evenness_coef = 0.31946
    sv_coef = 0.11676
    jv_coef = -0.0036065

    @. out_rti = intcp +
        (rc_coef * ltmp_cover) +
        (evenness_coef * coral_evenness) +
        (sv_coef * relative_shelter_volume) +
        (jv_coef * relative_juveniles)

    @. out_rti = round(clamp(out_rti, 0.1, 0.9); digits=2)

    return nothing
end

"""
    reef_tourism_index_no_rubble(ltmp_cover::AbstractArray{<:Real,2}, coral_evenness::AbstractArray{<:Real,2}, relative_shelter_volume::AbstractArray{<:Real,2}, relative_juveniles::AbstractArray{<:Real,2})

Calculate the Reef Tourism Index (RTI) for a single scenario, without rubble as input. This
version of the RTI is for ecological models that do not model rubble.

This method uses four inputs: relative cover, coral evenness, relative shelter volume, and relative juveniles.

The RTI is a continuous version of the Reef Condition Index, fitted with a linear regression model.

# Arguments
- `ltmp_cover` : Relative coral cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `coral_evenness` : Coral evenness with dimensions [timesteps ⋅ locations].
- `relative_shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `relative_juveniles` : Relative juvenile cover with dimensions [timesteps ⋅ locations].

# Returns
A 2D array of the Reef Tourism Index with dimensions [timesteps ⋅ locations], with element
type `float(promote_type(...))` of the input element types.
"""
function reef_tourism_index_no_rubble(
    ltmp_cover::AbstractArray{<:Real,2},
    coral_evenness::AbstractArray{<:Real,2},
    relative_shelter_volume::AbstractArray{<:Real,2},
    relative_juveniles::AbstractArray{<:Real,2}
)
    out_rti = zeros(
        _out_eltype(ltmp_cover, coral_evenness, relative_shelter_volume, relative_juveniles),
        size(ltmp_cover)
    )
    reef_tourism_index_no_rubble!(
        ltmp_cover,
        coral_evenness,
        relative_shelter_volume,
        relative_juveniles,
        out_rti
    )

    return out_rti
end

"""
    reef_tourism_index!(ltmp_cover::AbstractArray{<:Real,2}, shelter_volume::AbstractArray{<:Real,2}, relative_juveniles::AbstractArray{<:Real,2}, rubble::AbstractArray{<:Real,2}, out_rti::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Tourism Index (RTI) for a single scenario.

This method uses four inputs: relative cover, shelter volume, relative juveniles, and rubble.

The element type of `out_rti` sets the precision of the result.

# Arguments
- `ltmp_cover` : Relative coral cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `relative_juveniles` : Relative juvenile cover with dimensions [timesteps ⋅ locations].
- `rubble` : Rubble as a proportion of location area with dimensions [timesteps ⋅ locations].
- `out_rti` : Output array buffer for the RTI with dimensions [timesteps ⋅ locations].
"""
function reef_tourism_index!(
    ltmp_cover::AbstractArray{<:Real,2},
    shelter_volume::AbstractArray{<:Real,2},
    relative_juveniles::AbstractArray{<:Real,2},
    rubble::AbstractArray{<:Real,2},
    out_rti::AbstractArray{<:AbstractFloat,2}
)::Nothing
    _check_same_size(ltmp_cover, "ltmp_cover", shelter_volume, "shelter_volume")
    _check_same_size(ltmp_cover, "ltmp_cover", relative_juveniles, "relative_juveniles")
    _check_same_size(ltmp_cover, "ltmp_cover", rubble, "rubble")
    _check_out_size(out_rti, size(ltmp_cover), "out_rti")

    # Intercept and coefficient resulting from regressions.
    intcp = -0.871
    rc_coef = 0.7678
    sv_coef = 0.2945
    jv_coef = 0.8371
    rubble_coef = 0.7764

    @. out_rti = intcp +
        (rc_coef * ltmp_cover) +
        (sv_coef * shelter_volume) +
        (jv_coef * relative_juveniles) +
        (rubble_coef * ( 1 - rubble))

    @. out_rti = round(clamp(out_rti, 0.1, 0.9); digits=2)

    return nothing
end

"""
    reef_tourism_index(ltmp_cover::AbstractArray{<:Real,2}, shelter_volume::AbstractArray{<:Real,2}, relative_juveniles::AbstractArray{<:Real,2}, rubble::AbstractArray{<:Real,2})

Calculate the Reef Tourism Index (RTI) for a single scenario. The RTI is the Reef
Condition Index made continuous by fitting a linear regression model using relative cover,
shelter volume, relative juveniles, and rubble to underpin it.

This method uses four inputs: relative cover, shelter volume, relative juveniles, and rubble.

# Arguments
- `ltmp_cover` : Relative Coral Cover with dimensions [timesteps ⋅ locations], relative to reef area.
- `shelter_volume` : Relative shelter volume with dimensions [timesteps ⋅ locations].
- `relative_juveniles` : Relative juvenile cover with dimensions [timesteps ⋅ locations].
- `rubble` : Rubble as proportion of location area with dimensions [timesteps ⋅ locations].

# Returns
A 2D array of the Reef Tourism Index with dimensions [timesteps ⋅ locations], with element
type `float(promote_type(...))` of the input element types.
"""
function reef_tourism_index(
    ltmp_cover::AbstractArray{<:Real,2},
    shelter_volume::AbstractArray{<:Real,2},
    relative_juveniles::AbstractArray{<:Real,2},
    rubble::AbstractArray{<:Real,2}
)
    out_rti = zeros(
        _out_eltype(ltmp_cover, shelter_volume, relative_juveniles, rubble),
        size(ltmp_cover)
    )
    reef_tourism_index!(
        ltmp_cover, shelter_volume, relative_juveniles, rubble, out_rti
    )

    return out_rti
end

"""
    reef_fish_index!(rc::AbstractArray{<:Real,2}, out_rfi::AbstractArray{<:AbstractFloat,2})::Nothing

Calculate the Reef Fish Index (RFI) for a single scenario.

The element type of `out_rfi` sets the precision of the result.

# Arguments
- `rc` : Relative coral cover with dimensions [timesteps ⋅ locations], relative to habitable area.
- `out_rfi` : Output array buffer for the RFI with dimensions [timesteps ⋅ locations].
"""
function reef_fish_index!(
    rc::AbstractArray{<:Real,2},
    out_rfi::AbstractArray{<:AbstractFloat,2}
)::Nothing
    Base.require_one_based_indexing(rc)
    _check_out_size(out_rfi, size(rc), "out_rfi")

    @. out_rfi = 0.01 * (-1623.6 + 1883.3 * (1.232 + 0.007476 * (rc * 100.0)))
    @. out_rfi = round(out_rfi; digits=2)

    return nothing
end

"""
    reef_fish_index(relative_cover::AbstractArray{<:Real,2})

Calculate the Reef Fish Index (RFI) for a single scenario. The RFI is composed
of two linear regressions mapping relative coral cover to structural complexity and finally,
structural complexity to fish biomass. Initial linear regression based off figure 4a and 6b in
Graham et al., 2013 [1]. RFI (kg/km²) as a functional of relative cover (``x``) is given as

```math
\\begin{align*}
\\text{SC}(x) &= 1.232 .+ 0.007476 ⋅ x ⋅ 100\\\\
\\text{RFI} &= 0.01 ⋅ (-1623.6 + 1883.3 ⋅ SC),
\\end{align*}
```
where SC is the structural complexity of the location.

# Arguments
- `relative_cover` : Relative coral cover with dimensions [timesteps ⋅ locations], relative to habitable area.

# Returns
A 2D array of the Reef Fish Index with dimensions [timesteps ⋅ locations], with element type
`float(eltype(relative_cover))`.

# References
1. Graham, N.A.J., Nash, K.L. The importance of structural complexity in coral reef
    ecosystems. Coral Reefs 32, 315–326 (2013). https://doi.org/10.1007/s00338-012-0984-y
"""
function reef_fish_index(relative_cover::AbstractArray{<:Real,2})
    out_rfi = zeros(_out_eltype(relative_cover), size(relative_cover))
    reef_fish_index!(relative_cover, out_rfi)

    return out_rfi
end
