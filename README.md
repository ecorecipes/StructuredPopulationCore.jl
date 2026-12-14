# StructuredPopulationCore.jl

Shared abstractions for structured population modeling in Julia. This package provides the common types, eigenanalysis routines, and analysis functions used by [MatrixProjectionModels.jl](https://github.com/ecorecipes/MatrixProjectionModels.jl), [IntegralProjectionModels.jl](https://github.com/ecorecipes/IntegralProjectionModels.jl), [FiniteStatePopulationDynamics.jl](https://github.com/ecorecipes/FiniteStatePopulationDynamics.jl), [ContinuousStatePopulationDynamics.jl](https://github.com/ecorecipes/ContinuousStatePopulationDynamics.jl), and [CategoricalPopulationDynamics.jl](https://github.com/ecorecipes/CategoricalPopulationDynamics.jl).

## Features

- **Eigenanalysis**: `lambda`, `stable_distribution`, `reproductive_value`, `sensitivity`, `elasticity`, `damping_ratio`
- **Transient dynamics**: `first_step_amplification`, `attenuation_envelope`, `upper_inertia`, `lower_inertia`, `transient_summary`
- **LTRE decompositions**: `ltre`, `exact_ltre`, `stochastic_ltre`, `sna_ltre`, `ltre_random`
- **State domains & kernel–matrix operations**: `ContinuousDomain`, `DiscreteDomain`, `ProductDomain`, `marginal`, `coarsen`, `stratify`, `left_kan_extension`, `right_kan_extension`
- **Matrix properties**: `is_irreducible`, `is_primitive`, `is_ergodic`
- **Time-lag & fundamental-matrix support**: `net_repro_rate`, `TimeLagStructure`, `expand_lag_matrix`, `net_repro_rate_lagged`, `generation_time_lagged`
- **Stochastic growth & demographic stochasticity**: `stochastic_growth_rate`, `mean_kernel`, `MarkovEnvironment`, `gillespie`, `demographic_moments`, `extinction_pgf`
- **Shared type hierarchy**: `DensityIndependent`/`DensityDependent`, `Deterministic`/`Stochastic*`, `DirectIteration`/`EigenAnalysis`

## Vignettes

- [`01_spc_analysis_toolkit`](vignettes/01_spc_analysis_toolkit/01_spc_analysis_toolkit.md) — dispatch uniformity across IPM, MPM, and raw matrices; transient bounds; deterministic, exact, and SNA LTRE; state domains and coarsening/stratification.

## Installation

This package is not yet registered in the Julia General registry. Install directly from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/ecorecipes/ProjectionModels.jl")   # the package StructuredPopulationCore
```

## Related

- [MatrixProjectionModels.jl](https://github.com/ecorecipes/MatrixProjectionModels.jl) — discrete-stage matrix models
- [IntegralProjectionModels.jl](https://github.com/ecorecipes/IntegralProjectionModels.jl) — continuous-state integral projection models
- [FiniteStatePopulationDynamics.jl](https://github.com/ecorecipes/FiniteStatePopulationDynamics.jl) — finite-state continuous-time dynamics
- [ContinuousStatePopulationDynamics.jl](https://github.com/ecorecipes/ContinuousStatePopulationDynamics.jl) — continuous-state continuous-time dynamics
- [CategoricalPopulationDynamics.jl](https://github.com/ecorecipes/CategoricalPopulationDynamics.jl) — categorical/functorial framework
- [PhysiologicallyBasedDemographicModels.jl](https://github.com/ecorecipes/PhysiologicallyBasedDemographicModels.jl) — application-level PBDM reference suite
