# Usage

## Dimension order

Array dimensions always follow the same order:

1. Time
2. Groups
3. Sizes
4. Locations
5. Scenarios

Missing dimensions are dropped without changing the order of the rest. For example, a
metric aggregated over groups and sizes returns `[timesteps ⋅ locations]`.

All cover inputs are expected to be provided as cover relative to the habitable area (a
proportion between 0 and 1).

## Numeric types and mixed precision

Each argument may have any real element type, independently of the others. For example,
Float32 model output can be combined with Float64 areas without conversion. Any
`AbstractArray` with one-based indexing, including views and ranges, is accepted as an
input. Arrays that are not one-based, such as an `OffsetArray`, are rejected with an
`ArgumentError`.

- Allocating methods return an array whose element type is the promoted floating point type
  of the inputs: `float(promote_type(...))` of their element types.
- In-place methods (ending in `!`) compute in the precision of the output buffer: its
  element type sets the precision of the result, and of any sums accumulated in it. The
  buffer must have a floating point element type; an integer buffer raises a `MethodError`.

A Float32 buffer uses half the memory of a Float64 one, but each step of a sum over many
locations or scenarios is then rounded to Float32. For large aggregations, pass a Float64
buffer.

The Reef Condition Index compares each input against its thresholds in that input's own
precision, so the category assigned does not depend on the element types of the other
inputs or of the output buffer.

```@example types
import ADRIAIndicators: relative_taxa_cover, relative_taxa_cover!

# Float32 cover [timesteps ⋅ groups ⋅ sizes ⋅ locations] and Float64 areas [locations]
cover = fill(0.1f0, 1, 2, 3, 2)
area = [1.0e5, 3.0e5]

# Float32 and Float64 inputs promote to Float64
eltype(relative_taxa_cover(cover, area))
```

```@example types
# Compute in Float32
out_f32 = zeros(Float32, 1, 2)
relative_taxa_cover!(cover, area, out_f32)
out_f32
```

```@example types
# Compute in Float64. The Float32 input 0.1f0 is widened exactly, so the result is
# 3 * Float64(0.1f0) rather than 0.3.
out_f64 = zeros(Float64, 1, 2)
relative_taxa_cover!(cover, area, out_f64)
out_f64[1, 1]
```

## Importing metrics

Metrics are public but not exported, so `import` the ones you need, or call them as
`ADRIAIndicators.metric(...)`.

```julia
import ADRIAIndicators: ltmp_cover

ltmp_cover(relative_cover, habitable_area, reef_area)

# or, without importing
using ADRIAIndicators
ADRIAIndicators.ltmp_cover(relative_cover, habitable_area, reef_area)
```

## Example: the Reef Condition Index

A typical workflow for calculating the Reef Condition Index (RCI), using synthetic arrays
in place of real model outputs.

### 1. Model outputs and parameters

```@example rci
import ADRIAIndicators: ltmp_cover, relative_shelter_volume, juvenile_indicator
import ADRIAIndicators: reef_condition_index, reef_condition_index!

n_timesteps, n_groups, n_sizes, n_locations = 10, 5, 6, 3

# Coral cover relative to habitable area [timesteps ⋅ groups ⋅ sizes ⋅ locations].
# Total cover grows from 2%, split across groups, sizes and locations by weight.
total_cover = [0.02 * 1.3^(t - 1) for t in 1:n_timesteps]
size_weights = [0.02, 0.05, 0.18, 0.25, 0.30, 0.20]       # [sizes]
group_weights = [0.20, 0.18, 0.22, 0.16, 0.24]            # [groups]
location_weights = [1.00, 0.85, 1.15]                     # [locations]

relative_cover = [
    total_cover[t] * size_weights[s] * group_weights[g] * location_weights[l]
    for t in 1:n_timesteps, g in 1:n_groups, s in 1:n_sizes, l in 1:n_locations
]

# Habitable area in m² [locations]
habitable_area = [1.0e5, 2.0e5, 1.5e5]

# Total reef area in m², which may include non-habitable area [locations]
reef_area = [1.5e5, 2.5e5, 2.0e5]

# Which group and size class combinations are juvenile [groups ⋅ sizes].
# Here, the first two size classes, for every group.
is_juvenile = repeat([true, true, false, false, false, false]', n_groups, 1)

# Mean colony diameter in cm [groups ⋅ sizes]
mean_colony_diameters = repeat([2.5, 5.0, 10.0, 15.0, 20.0, 25.0]', n_groups, 1)

# Parameters of the log-log planar area model of [Urbina-Barreto et al. 2021],
# with dimensions [groups ⋅ sizes ⋅ (intercept, coefficient)].
planar_area_params = zeros(Float64, n_groups, n_sizes, 2)
planar_area_params[:, :, 1] .= -8.31  # intercept
planar_area_params[:, :, 2] .= 2.47   # coefficient

# Maximum possible juvenile density (individuals/m²)
max_juv_density = 15.0

size(relative_cover)
```

### 2. Intermediate metrics

```@example rci
# (a) LTMP cover [timesteps ⋅ locations]
cover = ltmp_cover(relative_cover, habitable_area, reef_area)

round.(cover; digits=3)
```

```@example rci
# (b) Relative shelter volume, aggregated over groups and sizes to
# [timesteps ⋅ locations]. The reference parameterisation defines the maximum
# shelter volume, assuming one reference colony per m².
reference = (25.0, -8.31, 2.47)  # (mean diameter cm, intercept, coefficient)
shelter_volume_4d = relative_shelter_volume(
    relative_cover, mean_colony_diameters, planar_area_params, habitable_area, reference
)
shelter_volume = dropdims(sum(shelter_volume_4d; dims=(2, 3)); dims=(2, 3))

round.(shelter_volume; digits=3)
```

```@example rci
# (c) Juvenile indicator [timesteps ⋅ locations].
# Colony diameters are expected in m here, hence the conversion from cm.
juveniles = juvenile_indicator(
    relative_cover,
    is_juvenile,
    habitable_area,
    mean_colony_diameters ./ 100,
    max_juv_density
)

round.(juveniles; digits=3)
```

### 3. The Reef Condition Index

The RCI is categorical: one of five values from 0.1 ("very poor") to 0.9 ("very good")
per timestep and location.

```@example rci
rci = reef_condition_index(cover, shelter_volume, juveniles)
```

Every metric that returns an array also has an in-place version (ending in `!`) taking a
pre-allocated output array, for cases where memory is not managed by the Julia runtime, such
as wrappers for other languages.

```@example rci
out_rci = zeros(Float64, n_timesteps, n_locations)
reef_condition_index!(cover, shelter_volume, juveniles, out_rci)

out_rci == rci
```

### 4. Plotting the results

Any Julia plotting package can be used; [`Makie.jl`](https://docs.makie.org) is shown here.

```@example rci
using CairoMakie

indicators = [
    "LTMP cover" => cover,
    "Relative shelter volume" => shelter_volume,
    "Juvenile indicator" => juveniles,
    "Reef Condition Index" => rci
]

fig = Figure(; size=(800, 520))
for (i, (name, data)) in enumerate(indicators)
    ax = Axis(fig[fld(i - 1, 2) + 1, mod(i - 1, 2) + 1]; title=name, xlabel="Timestep")
    series!(
        ax, 1:n_timesteps, permutedims(data);
        marker=:circle, labels=["Location $l" for l in 1:n_locations]
    )
end
Legend(fig[3, 1:2], contents(fig[1, 1])[1]; orientation=:horizontal)

fig
```
