# ADRIAIndicators.jl

[![status](https://joss.theoj.org/papers/677b03e0c4bae4215670366edf8a5567/status.svg)](https://joss.theoj.org/papers/677b03e0c4bae4215670366edf8a5567)
[![Paper DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17032475.svg)](https://doi.org/10.5281/zenodo.17032475)

[![Package
DOI](https://img.shields.io/badge/Package-10.25845/J495-6204.svg)](https://doi.org/10.25845/J495-6204)
[![Documentation](https://img.shields.io/badge/docs-dev-blue)](https://open-aims.github.io/ADRIAIndicators.jl/dev/)
[![codecov](https://codecov.io/gh/open-AIMS/ADRIAIndicators.jl/graph/badge.svg)](https://codecov.io/gh/open-AIMS/ADRIAIndicators.jl)

ADRIAIndicators provides a set of standard metrics for summarizing the state of reef ecological
model outputs.

## Installation

To install ADRIAIndicators.jl, open a Julia REPL and run:
```julia
using Pkg
Pkg.add("ADRIAIndicators")
```

or via the package manager:

```julia
julia> ]add ADRIAIndicators
```

## Testing

To run tests in a project environment:
```julia
julia> ]test ADRIAIndicators
```

To run tests in a development/testing environment:
```julia
julia> ]test
```

## Usage

Each metric that returns an array has an option to write the metric into a provided buffer, this version of the function is denoted by a `!` at the end of the function name.

All cover inputs are expected to be provided as cover relative to the habitable area (a proportion between 0 and 1).

```julia
import ADRIAIndicators: relative_juveniles, relative_juveniles!

# Create some dummy data
n_timesteps = 10
n_groups = 6
n_sizes = 6
n_locations = 5

# Raw model coral cover outputs with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations]
raw_model_cover = rand(n_timesteps, n_groups, n_sizes, n_locations);

# Juvenile mask with dimensions [groups ⋅ sizes]. Each row corresponds to a functional group,
# and each column to a size class. Here, the first two size classes are juvenile for all groups.
is_juvenile = repeat([true, true, false, false, false, false]', n_groups, 1);

# Calculate and allocate new array for metric
rel_juveniles = relative_juveniles(raw_model_cover, is_juvenile);
# Output dimensions: [timesteps ⋅ locations] = (10, 5)

# For convenience, if juvenile size classes are the same across all groups,
# a boolean vector can be passed instead:
is_juvenile_vec = [true, true, false, false, false, false];  # [sizes]
rel_juveniles_vec = relative_juveniles(raw_model_cover, is_juvenile_vec);

# Perform the computation and write the metric into a provided buffer.
rel_juveniles_out = zeros(Float64, n_timesteps, n_locations);
relative_juveniles!(raw_model_cover, is_juvenile, rel_juveniles_out);
```

Arguments may have different real element types, so Float32 model output can be combined
with Float64 areas without conversion. Allocating methods return the promoted floating point
type of their inputs, and in-place methods compute in the precision of the provided buffer.

```julia
import ADRIAIndicators: relative_taxa_cover

relative_taxa_cover(rand(Float32, 10, 6, 6, 5), rand(Float64, 5))  # Matrix{Float64}
```

## Available Metrics

- Relative/Absolute/LTMP Cover
- Relative/Absolute Shelter Volume
- Relative/Absolute Juveniles
- Juvenile Indicator
- Coral Diversity
- Coral Evenness
- Reef Biodiversity Condition Index
- Reef Condition Index (RCI)
- Reef Fish Index (RFI)
- Reef Tourism Index (RTI)

For the RCI and RFI, users are requested to cite in addition to this package:

> Heneghan, R.F., Scheufele, G., Bozec, YM. et al. A framework to inform economic valuation
> of non-use benefits from coral reef intervention efforts. Coral Reefs 45, 1337–1350
> (2026). https://doi.org/10.1007/s00338-026-02844-9
>
> Graham, N., & Nash, K. (2013). The importance of structural complexity in coral reef
> ecosystems. Coral Reefs, 32, 315-326. https://doi.org/10.1007/s00338-012-0984-y

## Contributing

Contributions are welcome! Please see the [contributing guidelines](CONTRIBUTING.md) for
more information.

Bugs and other issues can be reported via creating an
[issue](https://github.com/open-AIMS/ADRIAIndicators.jl/issues).
Specific queries can be sent into `decisionsupport[at]aims.gov.au`

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Building Documentation

To build documentation locally:

```bash
cd docs

julia --project=. make.jl
```

Then open `index.html` in the `docs/build` directory.
