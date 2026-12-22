---
title: 'ADRIAIndicators.jl: a Julia package for summarizing reef ecological model outputs'
tags:
  - Julia
  - ecology
  - coral reefs
  - metrics
authors:
  - name: Daniel Tan
    orcid: 0009-0004-8696-0631
    affiliation: 1
  - name: Takuya Iwanaga
    orcid: 0000-0001-8173-0870
    affiliation: 1
  - name: Rose Crocker
    orcid: 0009-0007-3586-705X
    affiliation: 1
  - name: Pedro Ribeiro de Almeida
    orcid: 0009-0007-4814-3261
    affiliation: 1
  - name: Ken Anthony
    orcid: 0000-0002-2383-2729
    affiliation: 2
  - name: Arne A. S. Adam
    orcid: 0000-0002-2960-7880
    affiliation: 3
  - name: Ryan F. Heneghan
    orcid: 0000-0001-7626-1248
    affiliation: 4
  - name: Michael McWilliam
    orcid: 0000-0001-5748-0859
    affiliation: 5
  - name: Morgan Pratchett
    orcid: 0000-0002-1862-8459
    affiliation: 5
  - name: Vanessa Haller-Bull
    orcid: 0000-0002-3919-7053
    affiliation: 1
  - name: Yves-Marie Bozec
    orcid: 0000-0002-7190-5187
    affiliation: 3
  - name: Anna K. Cresswell
    orcid: 0000-0001-6740-9052
    affiliation: 1
  - name: Juan Carlos Ortiz
    orcid: 0009-0003-2816-4074
    affiliation: 1
affiliations:
 - name: Australian Institute of Marine Science, Townsville, Queensland, Australia
   index: 1
 - name: Nature Assets Consulting
   index: 2
 - name: School of the Environment, University of Queensland, St Lucia, Queensland, Australia
   index: 3
 - name: School of Environment and Science, Griffith University, Nathan 4111, QLD Australia
   index: 4
 - name: College of Science and Engineering, James Cook University, Townsville, QLD 4811, Australia
   index: 5
reviewers:
  - github: tonyewong
    given-names: Tony
    surname: Wong
    orcid:  0000-0002-7304-3883
date: 23 March 2026
bibliography: paper.bib
---

# Summary

ADRIAIndicators.jl is a Julia package for analyzing outputs from coral reef ecological
models. Its primary purpose is to provide a standardized and dependency-free toolkit for
transforming high-dimensional model outputs such as coral abundance by reef, time,
species, and size class into lower-dimensional, interpretable metrics. The package offers a
wide range of functions, from simple aggregations and unit conversions to more complex
indices and estimators derived from regression models. These tools help with the
estimation of functional diversity, juvenile abundance, shelter volume, fish biomass, and
overall reef condition, enabling consistent and comparable analysis across different coral
ecology models such as CoralBlox [@CoralBloxCode; @CoralBloxPreprint], C~Scape [@CScape],
ReefMod [@ReefMod], and CoCoNet [@CoCoNet].

# Statement of Need

Models of coral reef ecosystems often produce large volumes of high-dimensional data. There
is a need for standardized tools to summarize and analyze these model outputs to facilitate
inter-model comparison of environmental projections and communicate results to managers and
stakeholders. ADRIAIndicators.jl provides a set of standard indicator metrics that can be
used to summarize reef state in ecological model outputs. These were originally implemented
within the ADRIA.jl Decision Support package [@ADRIA] but were being reproduced in many
workflows that did not use ADRIA.jl. Separating these indicators from ADRIA.jl is part of
efforts to better compartmentalize code in a more reusable and interoperable manner.

ADRIAIndicators.jl is written in Julia [@Julia], a high-level, high-performance programming
language for technical computing. This package is designed to be easy to use, and provides
an in-place option for all metrics for any eventual wrappers that may be implemented in
other languages such as Python and R. Such wrappers could be developed leveraging Julia's
support for language interoperability and compilation capabilities (such as those provided
by JuliaC.jl).

# State of the Field

In the field of coral reef ecology, models such as ReefMod [@ReefMod], C~Scape [@CScape],
and CoCoNet [@CoCoNet] have historically employed internal, custom-coded implementations for
calculating ecological indicators. As these indicators are tightly coupled to the
individual codebases, research teams must reimplement common metrics (e.g., Simpson’s
Diversity or unit conversions). Furthermore, the absence of a shared codebase and data
standard can introduce subtle inconsistencies in how different models calculate complex
indicators like Shelter Volume [@URBINABARRETO2021107151] or the Reef Condition Index
[@ReefConditionIndex]. Siloed efforts also raise the risk of code drift as changes are made
in the normal course of model development and improvement. Subtle discrepancies may then
accumulate and compound, leading to ambiguity when comparing model outputs.

ADRIAIndicators.jl addresses these challenges by providing a standalone, model-agnostic
library that decouples ecological indicators from specific ecological models. This approach
allows researchers to apply identical analytical pipelines to outputs from diverse modeling
platforms, facilitating rigorous cross-model benchmarking and ensuring that management
decisions are based on comparable ecological signals.

# Software Design

ADRIAIndicators.jl is designed for high performance and minimal overhead, leveraging Julia's
strengths in numerical computing. The package uses multiple dispatch to handle different
output dimensions (e.g., 4D arrays for single scenarios vs. 5D arrays for
ensemble outputs) while maintaining a consistent API. Key design features include:

- **In-place Operations:** All metrics provide mutating versions (indicated by appending `!`
  to the function name) to allow for memory-efficient processing of large-scale reef
  simulation data without unnecessary allocations.
- **Flexible Numeric Types:** Arguments may use different real element types (e.g., Float32
  model output with Float64 areas), and in-place methods compute in the precision of the
  supplied output buffer. All in-place methods are type-stable and allocation-free, a
  prerequisite for compiling them ahead of time with JuliaC.jl (`--trim`) for use from other
  languages.
- **Dependency-Free:** The core library has zero external package dependencies, ensuring
  long-term stability and ease of integration into other modeling suites.
- **Dimensional Consistency:** Functions strictly adhere to the `[Time, Groups, Sizes,
  Locations, Scenarios]` dimensional order, simplifying data preparation for end-users.

## Available Indicators

The indicators implemented in ADRIAIndicators.jl are classified into three categories:
Aggregations, Conversions, and Metrics. Aggregations are convenience methods for
reducing the dimensionality of data by summarizing arrays. Conversions handle
transformations between different units or representations of coral cover.
Metrics derive higher-level, interpretable indicators from the raw model
data, such as coral diversity, shelter volume, and composite indices for reef health.

| **Metric Name**                                  | **Type**          | **Reference**   |
|--------------------------------------------------|-------------------|-----------------|
| Relative Cover                                   | Aggregation       |                 |
| Relative Location Taxonomy Cover                 | Aggregation       |                 |
| Relative Taxonomy Cover                          | Aggregation       |                 |
| LTMP Cover                                       | Aggregation       |                 |
| LTMP Location Taxonomy Cover                     | Aggregation       |                 |
| LTMP Taxonomy Cover                              | Aggregation       |                 |
| Relative Juveniles                               | Aggregation       |                 |
| Relative Location Taxonomy Juveniles             | Aggregation       |                 |
| Relative Taxonomy Juveniles                      | Aggregation       |                 |
| Relative Habitable Cover to Reef Cover           | Conversion        |                 |
| Reef Cover to Relative Habitable Cover           | Conversion        |                 |
| Absolute Shelter Volume                          | Metric            | [@ASTON_STRUCTURAL; @URBINABARRETO2021107151]|
| Relative Shelter Volume                          | Metric            | -               |
| Coral Diversity                                  | Metric            | [@CoralDiversity]|
| Coral Evenness                                   | Metric            | -               |
| Reef Condition Index                             | Metric            |[@ReefConditionIndex]|
| Reef Fish Index                                  | Metric            | [@ReefFishIndex] |

*A dash (-) in the 'Reference' column indicates the reference is the same as the entry directly above it.*

## Usage

The order of dimensions is always the same in ADRIAIndicators.jl,

1. Time
2. Groups
3. Sizes
4. Locations
5. Scenarios

If a dimension is missing then the order remains the same however the missing dimensions are
excluded. Variants of indicators that mutate a buffer - indicated with an appended `!`
following Julia convention - are also provided allowing users to write results directly into
an existing array. The mutating implementation is relied on by functions that allocate the
returned array. The implementation approach of allocating variants wrapping non-allocating
methods was adopted to account for future use cases that require working with data that is
managed outside of Julia (e.g., arrays managed by C or Python).

```julia
import ADRIAIndicators: relative_juveniles, relative_juveniles!

# Create some dummy model output data
n_timesteps = 75
n_groups = 5
n_sizes = 7
n_locations = 3806

# Raw model coral cover outputs with dimensions [timesteps ⋅ groups ⋅ sizes ⋅ locations]
raw_model_cover = rand(n_timesteps, n_groups, n_sizes, n_locations);

# Juveniles mask with dimensions [sizes] indicating which size classes are considered
# to be juvenile
is_juvenile = [true, true, false, false, false, false, false];

# Calculate and allocate new array for metric
rel_juveniles = relative_juveniles(raw_model_cover, is_juvenile);

# Users can provide output buffers if it is more convenient for them
rel_juveniles_out = zeros(Float64, n_timesteps, n_locations);
relative_juveniles!(raw_model_cover, is_juvenile, rel_juveniles_out);
```

# Research Impact

ADRIAIndicators.jl provides a standardized collection of metrics for the analysis of reef
model outputs, supporting consistent comparative studies and ensemble modeling efforts. By
establishing a shared library of indicators, the package ensures that different simulation
platforms can summarize raw outputs using identical mathematical formulations, facilitating
like-for-like comparison across workflows.

Currently, the package provides the mathematical definitions and computations for the
metrics module of ADRIA.jl [@ADRIA], a decision-support platform used to evaluate coral reef
intervention decisions. In this workflow, ADRIAIndicators.jl summarizes the high-dimensional
spatial-demographic projections from CoralBlox [@CoralBloxCode] into standardized
indicators, such as relative shelter volume and reef condition indices, which are then fed
directly into ADRIA's decision-support algorithms. Similarly, CScapeInterface.jl
[@CScapeInterface] leverages the package to post-process and export C~Scape [@CScape]
simulation results, allowing these high-fidelity spatial projections to also be fed into
ADRIA's analysis platform for the same analysis as CoralBlox.jl. Furthermore, usage is
planned for the ReefGuide tool [@ReefGuide], a web-based assessment platform.

Decoupling these indicators from ecological models ensures that different coral ecology
models such as CoralBlox, C~Scape, or observational data are summarized consistently.
This standardized definition of metrics is essential for large-scale collaborative
initiatives like the Reef Restoration and Adaptation Program (RRAP), while the
allocation-free in-place methods ensure that post-processing massive simulation ensembles
does not become a computational bottleneck. Additionally, the package facilitates the
sharing of metrics with other reef systems beyond the Great Barrier Reef, where they are
currently used.

# AI Usage Disclosure

Gemini 2.5 Pro and Gemini 3 Pro were used in the development of tests for all implemented
metrics in ADRIAIndicators.jl and were reviewed by the authors to ensure correctness.
Sonnet 5.5 was used to assist in reorganizing code and extend tests.

# Acknowledgements

AIMS acknowledges the Traditional Owners of the Land and Sea Country on which these
indicators were developed. This package originally existed as a module of the ADRIA.jl
platform and is maintained by the Australian Institute of Marine Science (AIMS) Decision
Support team. Work was conducted and funded as part of the Reef Restoration and Adaptation
Program (RRAP) and includes additional work funded by the Great Barrier Reef Foundation
(GBRF).

# References
