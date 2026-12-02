"""
Element type, inference, view and allocation tests for every public in-place and allocating
method pair.

Each entry in the method table is run for several combinations of input and output element
types. The results are compared against the all-Float64 result for the same input values.
"""
module TestNumericTypes

using Test
using ADRIAIndicators
using ADRIAIndicators: relative_cover_to_ltmp_cover, relative_cover_to_ltmp_cover!,
    ltmp_cover_to_relative_cover, ltmp_cover_to_relative_cover!
using ADRIAIndicators: relative_cover, relative_cover!, relative_taxa_cover,
    relative_taxa_cover!, relative_loc_taxa_cover, relative_loc_taxa_cover!, ltmp_cover,
    ltmp_cover!, ltmp_taxa_cover, ltmp_taxa_cover!, ltmp_loc_taxa_cover,
    ltmp_loc_taxa_cover!, absolute_coral_area, absolute_coral_area!, coral_area_saved,
    coral_area_saved!
using ADRIAIndicators: relative_juveniles, relative_juveniles!, relative_taxa_juveniles,
    relative_taxa_juveniles!, relative_loc_taxa_juveniles, relative_loc_taxa_juveniles!,
    absolute_juveniles, absolute_juveniles!, absolute_taxa_juveniles,
    absolute_taxa_juveniles!, absolute_loc_taxa_juveniles, absolute_loc_taxa_juveniles!,
    juvenile_indicator, juvenile_indicator!
using ADRIAIndicators: coral_diversity, coral_diversity!, coral_evenness, coral_evenness!,
    absolute_shelter_volume, absolute_shelter_volume!, relative_shelter_volume,
    relative_shelter_volume!, maximum_colony_volume, scenario_metric, scenario_metric!
using ADRIAIndicators: reef_condition_index, reef_condition_index!,
    reef_biodiversity_condition_index, reef_biodiversity_condition_index!,
    reef_tourism_index_no_rubble, reef_tourism_index_no_rubble!, reef_tourism_index,
    reef_tourism_index!, reef_fish_index, reef_fish_index!

# Argument roles. Cover-like and area-like arrays take the cover and area element types of
# a combination; masks take the mask type of a layout. Any other argument is passed as is.
struct Cover{T}
    x::T
end
struct Area{T}
    x::T
end
struct Mask{T}
    x::T
end

# Expected allocating element types are written out, not computed: `alloc` applies when an
# area-like argument is present, `alloc_cover` when only cover-like arguments are.
const COMBOS = [
    (cover=Float64, area=Float64, out=Float64, alloc=Float64, alloc_cover=Float64),
    (cover=Float32, area=Float32, out=Float32, alloc=Float32, alloc_cover=Float32),
    (cover=Float32, area=Float64, out=Float32, alloc=Float64, alloc_cover=Float32),
    (cover=Float32, area=Float64, out=Float64, alloc=Float64, alloc_cover=Float32),
    (cover=Float64, area=Float32, out=Float64, alloc=Float64, alloc_cover=Float64),
    (cover=Float32, area=Int, out=Float32, alloc=Float32, alloc_cover=Float32)
]
const INTEGER_COMBO = (cover=Int, area=Int, out=Float64, alloc=Float64, alloc_cover=Float64)
const FLOAT64_COMBO, FLOAT32_COMBO, MIXED_COMBO = COMBOS[1], COMBOS[2], COMBOS[3]

# The all-Float64 combination passes masks as `Array{Bool}` and all others as `BitArray`, so
# both mask types are tested without a separate layout.
dense_layout(combo) = (views=false, mask=combo === FLOAT64_COMBO ? :bool : :bit)
const VIEW_LAYOUT = (views=true, mask=:bit)

# All test values are multiples of 1/64, so they are exact in Float32 and become integers
# when scaled by 64 for Int inputs. References are computed from the converted values.
# Habitable to reef area ratios are powers of two, so they are also exact in Float32.
dyadic(dims...; step=7, modulus=17) =
    reshape([(step * i) % modulus / 64 for i in 1:prod(dims)], dims)

function test_data(n_locations::Int)
    n_t, n_g, n_s, n_scen = 3, 2, 4, 2
    n_l = n_locations
    index_input(step) = dyadic(n_t, n_l; step=step, modulus=61)
    planar_area_params = cat([-8.25 -8.0 -7.75 -7.5; -8.5 -8.0 -7.5 -7.0],
        [1.5 1.25 1.5 1.75; 1.25 1.5 1.75 2.0]; dims=3)

    return (
        cover4=dyadic(n_t, n_g, n_s, n_l),
        cover5=dyadic(n_t, n_g, n_s, n_l, n_scen),
        counterfactual4=dyadic(n_t, n_g, n_s, n_l; step=5),
        counterfactual5=dyadic(n_t, n_g, n_s, n_l, n_scen; step=5),
        taxa_cover=dyadic(n_t, n_g, n_l; step=3),
        location_first=dyadic(n_l, n_t, n_g),
        habitable_area=[64.0, 128.0, 32.0][1:n_l],
        reef_area=[128.0, 128.0, 64.0][1:n_l],
        is_juvenile=Bool[1 1 0 0; 1 0 0 0],
        is_juvenile_size=Bool[1, 1, 0, 0],
        colony_diameters=[2.0 5.0 10.0 20.0; 3.0 6.0 12.0 24.0],
        max_juv_density=51.0,
        planar_area_params=planar_area_params,
        reference=(25.0, -8.25, 1.5),
        index_inputs=(index_input(7), index_input(11), index_input(13), index_input(17))
    )
end

# Every distinct method and argument type combination is compiled once, so the table limits
# the combinations to keep the tests fast:
# - `all_combos=true` runs every element type combination, including integer inputs, on one
#   representative per eltype-sensitive code pattern: the area ratio promotion of the
#   conversions, the `_total_area` accumulation of the cover metrics,
#   `_maximum_colony_area` of the juvenile metrics, the `acc::R` accumulator of
#   `scenario_metric`, the colony volume (`_colony_Lcm2_to_m3m2`) of the shelter volumes and
#   the RCI thresholds (`_meets`).
# - Every other entry runs the all-Float64 and the mixed combination. Entries with an
#   area-like argument also run all-Float32, as their mixed result is Float64 and would not
#   reveal a hard-coded Float64 result.
# - `views=false` skips the view layout where the computation is the same loop helper, or
#   the same broadcast, as an entry tested with views. The 5-D methods apply the 4-D methods
#   to views of each scenario.
function method_table(d)
    cover, cover5, area = Cover(d.cover4), Cover(d.cover5), Area(d.habitable_area)
    reef_area = Area(d.reef_area)
    mask, size_mask = Mask(d.is_juvenile), Mask(d.is_juvenile_size)
    diameters, params = Area(d.colony_diameters), Cover(d.planar_area_params)
    i1, i2, i3, i4 = d.index_inputs
    function entry(f!, f, inputs; kwargs=NamedTuple(), out_position=length(inputs) + 1,
        rtol64=1e-12, all_combos=false, views=true)
        return (; f!, f, inputs, kwargs, out_position, rtol64, all_combos, views)
    end

    return [
        entry(relative_cover_to_ltmp_cover!, relative_cover_to_ltmp_cover,
            (cover, area, reef_area, 4); all_combos=true),
        entry(ltmp_cover_to_relative_cover!, ltmp_cover_to_relative_cover,
            (cover, area, reef_area, 4); views=false),
        entry(relative_cover!, relative_cover, (cover,); views=false),
        entry(relative_taxa_cover!, relative_taxa_cover, (cover, area); all_combos=true),
        entry(relative_loc_taxa_cover!, relative_loc_taxa_cover, (cover,); views=false),
        entry(ltmp_cover!, ltmp_cover, (cover, area, reef_area)),
        entry(ltmp_taxa_cover!, ltmp_taxa_cover, (cover, area, reef_area)),
        entry(ltmp_loc_taxa_cover!, ltmp_loc_taxa_cover, (cover, area, reef_area)),
        entry(absolute_coral_area!, absolute_coral_area, (cover, area); views=false),
        entry(absolute_coral_area!, absolute_coral_area, (cover5, area); views=false),
        entry(coral_area_saved!, coral_area_saved,
            (cover, Cover(d.counterfactual4), area)),
        entry(coral_area_saved!, coral_area_saved,
            (cover5, Cover(d.counterfactual5), area); views=false),
        entry(relative_juveniles!, relative_juveniles, (cover, mask); views=false),
        entry(relative_juveniles!, relative_juveniles, (cover5, mask); views=false),
        entry(relative_juveniles!, relative_juveniles, (cover, size_mask)),
        entry(relative_juveniles!, relative_juveniles, (cover5, size_mask); views=false),
        entry(relative_taxa_juveniles!, relative_taxa_juveniles, (cover, mask, area)),
        entry(relative_loc_taxa_juveniles!, relative_loc_taxa_juveniles, (cover, mask)),
        entry(absolute_juveniles!, absolute_juveniles, (cover, mask, area); views=false),
        entry(absolute_juveniles!, absolute_juveniles, (cover5, mask, area); views=false),
        entry(absolute_taxa_juveniles!, absolute_taxa_juveniles, (cover, mask, area);
            views=false),
        entry(absolute_loc_taxa_juveniles!, absolute_loc_taxa_juveniles,
            (cover, mask, area)),
        # The maximum colony area (π/4 ⋅ d²) is evaluated in the precision of the diameters,
        # so Float32 diameters limit a Float64 result to Float32 accuracy.
        entry(juvenile_indicator!, juvenile_indicator,
            (cover, mask, area, diameters, Area(d.max_juv_density)); rtol64=1e-6,
            all_combos=true),
        entry(juvenile_indicator!, juvenile_indicator,
            (cover5, mask, area, diameters, Area(d.max_juv_density)); rtol64=1e-6,
            views=false),
        entry(coral_diversity!, coral_diversity, (Cover(d.taxa_cover),)),
        entry(coral_evenness!, coral_evenness, (Cover(d.taxa_cover),)),
        entry(absolute_shelter_volume!, absolute_shelter_volume,
            (cover, diameters, params, area); all_combos=true),
        entry(relative_shelter_volume!, relative_shelter_volume,
            (cover, diameters, params, area, d.reference); out_position=5),
        entry(scenario_metric!, scenario_metric, (cover, area, 4)),
        entry(scenario_metric!, scenario_metric, (cover, area, 4);
            kwargs=(is_relative=false,), views=false),
        entry(scenario_metric!, scenario_metric, (Cover(d.location_first), area, 1);
            kwargs=(is_relative=false, return_relative=false), all_combos=true),
        # Index inputs: the first takes the cover element type, the others the area type.
        entry(reef_condition_index!, reef_condition_index,
            (Cover(i1), Area(i2), Area(i3)); all_combos=true),
        entry(reef_condition_index!, reef_condition_index,
            (Cover(i1), Area(i2), Area(i3), Area(i4))),
        entry(reef_biodiversity_condition_index!, reef_biodiversity_condition_index,
            (Cover(i1), Area(i2), Area(i3)); views=false),
        entry(reef_tourism_index_no_rubble!, reef_tourism_index_no_rubble,
            (Cover(i1), Area(i2), Area(i3), Area(i4)); views=false),
        entry(reef_tourism_index!, reef_tourism_index,
            (Cover(i1), Area(i2), Area(i3), Area(i4))),
        entry(reef_fish_index!, reef_fish_index, (Cover(i1),); views=false)
    ]
end

has_area(entry) = any(a -> a isa Area, entry.inputs)

function entry_combos(entry)
    entry.all_combos && return [COMBOS; INTEGER_COMBO]
    return has_area(entry) ? [FLOAT64_COMBO, MIXED_COMBO, FLOAT32_COMBO] :
           [FLOAT64_COMBO, MIXED_COMBO]
end

convert_values(::Type{T}, x) where {T<:AbstractFloat} = T.(x)
convert_values(::Type{Int}, x) = round.(Int, 64 .* x)

# A view selecting the last slice of a larger array, as in `view(big, :, :, :, :, 2)`.
function as_view(x::AbstractArray)
    big = zeros(eltype(x), size(x)..., 2)
    slice = selectdim(big, ndims(big), 2)
    slice .= x
    return slice
end
as_view(x::Real) = x

materialise(arg, combo, layout) = arg
function materialise(arg::Cover, combo, layout)
    x = convert_values(combo.cover, arg.x)
    return layout.views ? as_view(x) : x
end
function materialise(arg::Area, combo, layout)
    x = convert_values(combo.area, arg.x)
    return layout.views ? as_view(x) : x
end
function materialise(arg::Mask, combo, layout)
    return layout.mask == :bit ? BitArray(arg.x) : Array{Bool}(arg.x)
end

reference_arg(arg, combo) = arg
reference_arg(arg::Cover, combo) = Float64.(convert_values(combo.cover, arg.x))
reference_arg(arg::Area, combo) = Float64.(convert_values(combo.area, arg.x))
reference_arg(arg::Mask, combo) = arg.x

dense(x::SubArray) = copy(x)
dense(x) = x

with_out(args::Tuple, out, position) =
    (args[1:(position - 1)]..., out, args[position:end]...)

function alloc(f!::F, args::Tuple, kwargs::NamedTuple) where {F}
    f!(args...; kwargs...)
    return @allocated f!(args...; kwargs...)
end

tolerance(entry, ::Type{Float32}) = 1.0f-5
tolerance(entry, ::Type{Float64}) = entry.rtol64

const TESTED_METHODS = Set{Method}()

function check_entry(entry, combo, layout)
    args = map(a -> materialise(a, combo, layout), entry.inputs)
    reference = entry.f(map(a -> reference_arg(a, combo), entry.inputs)...; entry.kwargs...)
    expected_eltype = has_area(entry) ? combo.alloc : combo.alloc_cover

    result = if isempty(entry.kwargs)
        @inferred entry.f(args...)
    else
        @inferred entry.f(args...; entry.kwargs...)
    end
    @test eltype(result) == expected_eltype
    @test isapprox(result, reference; rtol=tolerance(entry, expected_eltype))

    out = zeros(combo.out, size(reference))
    layout.views && (out = as_view(out))
    fill!(out, NaN)
    full_args = with_out(args, out, entry.out_position)
    @test alloc(entry.f!, full_args, entry.kwargs) == 0
    @test isapprox(out, reference; rtol=tolerance(entry, combo.out))

    if layout.views
        dense_out = zeros(combo.out, size(reference))
        dense_args = with_out(map(dense, args), dense_out, entry.out_position)
        entry.f!(dense_args...; entry.kwargs...)
        @test out == dense_out
    end

    push!(TESTED_METHODS, which(entry.f, Base.typesof(args...)))
    push!(TESTED_METHODS, which(entry.f!, Base.typesof(full_args...)))
    return nothing
end

entry_label(entry) = string(
    nameof(entry.f!), "(", join(map(arg_label, entry.inputs), ", "), ")",
    isempty(entry.kwargs) ? "" : " $(entry.kwargs)"
)
arg_label(arg::Union{Cover,Area,Mask}) = "$(nameof(typeof(arg))){$(ndims(arg.x))}"
arg_label(arg) = repr(arg)

const DATA = test_data(3)
const METHOD_TABLE = method_table(DATA)

@testset "Numeric types" begin
    @testset "$(entry_label(entry))" for entry in METHOD_TABLE
        @testset "cover=$(c.cover) area=$(c.area) out=$(c.out)" for c in entry_combos(entry)
            check_entry(entry, c, dense_layout(c))
        end
        if entry.views
            @testset "$(VIEW_LAYOUT)" begin
                check_entry(entry, MIXED_COMBO, VIEW_LAYOUT)
            end
        end
    end
end

@testset "Public API coverage" begin
    # `maximum_colony_volume` returns a scalar and has no in-place method; it is covered by
    # the "Maximum colony volume" tests below.
    untabulated = (:maximum_colony_volume,)
    public_methods = Set{Method}(
        m for name in names(ADRIAIndicators)
        if name !== :ADRIAIndicators && name ∉ untabulated
        for m in methods(getfield(ADRIAIndicators, name))
    )
    @test isempty(symdiff(public_methods, TESTED_METHODS))
end

@testset "Integer output buffers are rejected" begin
    @testset "$(entry_label(entry))" for entry in METHOD_TABLE
        args = map(a -> materialise(a, FLOAT64_COMBO, dense_layout(FLOAT64_COMBO)),
            entry.inputs)
        out = zeros(Int, size(entry.f(args...; entry.kwargs...)))
        @test_throws MethodError entry.f!(
            with_out(args, out, entry.out_position)...; entry.kwargs...
        )
    end
end

# Methods that divide by the total area return 0 / 0 for an empty location dimension.
function divides_by_total_area(entry)
    entry.f === scenario_metric && return get(entry.kwargs, :return_relative, true)
    return entry.f in (relative_taxa_cover, ltmp_taxa_cover, relative_taxa_juveniles)
end

@testset "Empty location dimension" begin
    @testset "$(entry_label(entry))" for entry in method_table(test_data(0))
        args = map(a -> materialise(a, MIXED_COMBO, dense_layout(MIXED_COMBO)),
            entry.inputs)
        expected = divides_by_total_area(entry) ? NaN : 0.0
        result = entry.f(args...; entry.kwargs...)
        @test all(isequal(expected), result)

        out = fill(-1.0f0, size(result))
        entry.f!(with_out(args, out, entry.out_position)...; entry.kwargs...)
        @test all(isequal(expected), out)
    end
end

@testset "All-zero cover diversity and evenness" begin
    @testset "$(nameof(f!))" for f! in (coral_diversity!, coral_evenness!)
        for cover in (zeros(3, 2, 3), zeros(Float32, 3, 2, 3))
            out = fill(NaN32, 3, 3)
            f!(cover, out)
            @test all(iszero, out)
        end
    end
end

@testset "Juvenile indicator without juveniles" begin
    d = DATA
    no_juveniles = falses(size(d.is_juvenile))
    out = fill(NaN32, 3, 3)
    juvenile_indicator!(d.cover4, no_juveniles, d.habitable_area, d.colony_diameters,
        d.max_juv_density, out)
    @test all(iszero, out)
end

@testset "Maximum colony volume" begin
    diameters = [2 5 10 20; 3 6 12 24]
    params = Float32.(DATA.planar_area_params)
    reference = maximum_colony_volume(Float64.(diameters), Float64.(params))

    @test @inferred(maximum_colony_volume(diameters, params)) isa Float32
    @test maximum_colony_volume(diameters, params) ≈ reference rtol = 1.0f-5
    @test @inferred(maximum_colony_volume(20, -8.25f0, 1.5f0)) isa Float32
    @test maximum_colony_volume(20, -8.25f0, 1.5f0) ≈
          maximum_colony_volume(20.0, -8.25, 1.5) rtol = 1.0f-5
    @test @inferred(maximum_colony_volume(diameters, round.(Int, params))) isa Float64
end

# Summing many Float32 areas in Float32 limits a Float64 result to about 1e-7 accuracy
@testset "Area totals accumulate in the output precision" begin
    n = 10_000
    weyl(i, α) = (i * α) % 1  # deterministic and equidistributed in [0, 1)
    area = Float32[1000 * weyl(i, 0.6180339887498949) for i in 1:n]
    reef_area = Float32[1000 * (1 + weyl(i, 0.7320508075688772)) for i in 1:n]
    cover = reshape([weyl(i, 0.4142135623730951) for i in 1:n], 1, 1, 1, n)

    out = zeros(1, 1)
    relative_taxa_cover!(cover, area, out)
    @test out[1] ≈ sum(big.(vec(cover)) .* area) / sum(big, area) rtol = 1e-12

    out = zeros(size(cover))
    relative_cover_to_ltmp_cover!(cover, area, reef_area, -1, out)
    @test out ≈ cover .* (sum(big, area) / sum(big, reef_area)) rtol = 1e-12
end

# A view with the values and size of `x` whose axes start at 2 instead of 1
function offset_axes(x::AbstractArray)
    parent = zeros(eltype(x), size(x) .+ 1)
    parent[map(n -> 2:(n + 1), size(x))...] = x
    return view(parent, map(n -> Base.IdentityUnitRange(2:(n + 1)), size(x))...)
end

# Each argument of `args` that is an array, replaced in turn by its `offset_axes` view
offset_variants(args::Tuple) =
    (Base.setindex(args, offset_axes(a), i) for (i, a) in enumerate(args) if a isa Array)

# `Base.require_one_based_indexing` raises an `ArgumentError` for any non-1-based argument.
# The shared validators are tested directly for every array argument. One public method per
# validator, and each method that checks its input itself, show that the check is reached.
@testset "Non-1-based arrays are rejected" begin
    d = DATA
    cover, area, reef_area = d.cover4, d.habitable_area, d.reef_area
    diameters, params = d.colony_diameters, d.planar_area_params
    rc, taxa_cover = d.index_inputs[1], d.taxa_cover
    out_tl, out_tg, out_4d = zeros(3, 3), zeros(3, 2), zeros(size(cover))

    @testset "$(nameof(validator))" for (validator, args) in (
        (ADRIAIndicators._check_out_size, (out_tl, (3, 3), "out")),
        (ADRIAIndicators._check_same_size, (out_tl, "a", rc, "b")),
        (ADRIAIndicators._check_location_area, (cover, "cover", area, "area", 4)),
        (ADRIAIndicators._check_juvenile_mask, (d.is_juvenile, cover)),
        (ADRIAIndicators._check_juvenile_mask, (d.is_juvenile_size, cover)),
        (ADRIAIndicators._validate_conversion_args,
            (cover, area, reef_area, 4, out_4d, "cover", "out")),
        (ADRIAIndicators._check_shelter_volume_args,
            (cover, diameters, params, area, out_4d, "area", "out"))
    )
        @test validator(args...) === nothing
        for offset_args in offset_variants(args)
            @test_throws ArgumentError validator(offset_args...)
        end
    end

    @testset "$(nameof(f!))" for (f!, args) in (
        (relative_taxa_cover!, (cover, area, offset_axes(out_tg))),
        (relative_taxa_cover!, (cover, offset_axes(area), out_tg)),
        (reef_condition_index!, (rc, rc, offset_axes(rc), out_tl)),
        (relative_juveniles!, (offset_axes(cover), d.is_juvenile, out_tl)),
        (relative_cover_to_ltmp_cover!, (cover, area, offset_axes(reef_area), 4, out_4d)),
        (absolute_shelter_volume!, (cover, offset_axes(diameters), params, area, out_4d)),
        (absolute_shelter_volume!, (cover, diameters, offset_axes(params), area, out_4d)),
        (relative_cover!, (offset_axes(cover), out_tl)),
        (relative_loc_taxa_cover!, (offset_axes(cover), zeros(3, 2, 3))),
        (coral_diversity!, (offset_axes(taxa_cover), out_tl)),
        (coral_evenness!, (offset_axes(taxa_cover), out_tl)),
        (reef_fish_index!, (offset_axes(rc), out_tl))
    )
        @test_throws ArgumentError f!(args...)
    end
end

@testset "Dimension checks" begin
    d = DATA
    cover, cover5, area, mask = d.cover4, d.cover5, d.habitable_area, d.is_juvenile
    diameters, params = d.colony_diameters, d.planar_area_params
    out_tl, out_tg, out_4d = zeros(3, 3), zeros(3, 2), zeros(size(cover))

    @test_throws DimensionMismatch relative_cover!(cover, zeros(3, 2))
    @test_throws DimensionMismatch ltmp_cover!(cover, area, d.reef_area[1:2], out_tl)
    @test_throws DimensionMismatch absolute_coral_area!(cover, area[1:2], out_tl)
    @test_throws DimensionMismatch absolute_coral_area!(cover5, area, zeros(3, 3, 1))
    @test_throws DimensionMismatch coral_area_saved!(
        cover, d.counterfactual4[:, :, 1:2, :], area, out_tl
    )
    @test_throws DimensionMismatch coral_area_saved!(
        cover, d.counterfactual4, area[1:2], out_tl
    )
    @test_throws DimensionMismatch relative_juveniles!(cover, mask[:, 1:3], out_tl)
    @test_throws DimensionMismatch relative_taxa_juveniles!(cover, mask, area[1:2], out_tg)
    @test_throws DimensionMismatch juvenile_indicator!(
        cover, mask, area, diameters[:, 1:3], d.max_juv_density, out_tl
    )
    @test_throws DimensionMismatch coral_evenness!(d.taxa_cover, out_tg)
    @test_throws DimensionMismatch absolute_shelter_volume!(
        cover, diameters[:, 1:3], params, area, out_4d
    )
    @test_throws DimensionMismatch absolute_shelter_volume!(
        cover, diameters, params[:, :, 1:1], area, out_4d
    )
    @test_throws DimensionMismatch relative_shelter_volume!(
        cover, diameters, params, area[1:2], out_4d, d.reference
    )
end

@testset "Zero scenarios still check the other arguments" begin
    d = DATA
    no_scenarios = zeros(size(d.cover4)..., 0)
    area, mask, diameters = d.habitable_area[1:2], d.is_juvenile, d.colony_diameters
    @testset "$(nameof(f))" for (f, args) in (
        (absolute_coral_area, (no_scenarios, area)),
        (coral_area_saved, (no_scenarios, no_scenarios, area)),
        (relative_juveniles, (no_scenarios, mask[:, 1:3])),
        (relative_juveniles, (no_scenarios, d.is_juvenile_size[1:3])),
        (absolute_juveniles, (no_scenarios, mask, area)),
        (juvenile_indicator, (no_scenarios, mask, area, diameters, d.max_juv_density))
    )
        @test_throws DimensionMismatch f(args...)
    end
end

end
