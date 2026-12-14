# SPC: The Shared Analysis Layer
Simon Frost

- [Introduction](#introduction)
- [A simple perennial plant](#a-simple-perennial-plant)
- [Three representations of one
  model](#three-representations-of-one-model)
  - [1. IPM solution object](#1-ipm-solution-object)
  - [2. Matrix Projection Model (from the same
    kernel)](#2-matrix-projection-model-from-the-same-kernel)
  - [3. Raw matrix (plain Julia array)](#3-raw-matrix-plain-julia-array)
- [SPC analysis: one API, three
  inputs](#spc-analysis-one-api-three-inputs)
  - [Dominant eigenvalue (λ)](#dominant-eigenvalue-λ)
  - [Stable distribution (right eigenvector
    $\mathbf{w}$)](#stable-distribution-right-eigenvector-mathbfw)
  - [Reproductive value (left eigenvector
    $\mathbf{v}$)](#reproductive-value-left-eigenvector-mathbfv)
  - [Sensitivity and elasticity](#sensitivity-and-elasticity)
  - [Damping ratio](#damping-ratio)
  - [Structural properties](#structural-properties)
- [Transient dynamics (Stott et
  al. 2011)](#transient-dynamics-stott-et-al-2011)
- [Life Table Response Experiments
  (LTRE)](#life-table-response-experiments-ltre)
- [State domains and kernel–matrix
  operations](#state-domains-and-kernelmatrix-operations)
- [What SPC provides vs. what is
  package-specific](#what-spc-provides-vs-what-is-package-specific)
- [Summary](#summary)
- [References](#references)

## Introduction

`StructuredPopulationCore.jl` (SPC) provides the analytical backbone
shared by every package in the population-dynamics ecosystem. Its
functions accept:

- **Raw matrices** (`AbstractMatrix`)
- **`MatrixProjectionModel`** objects (from `MatrixProjectionModels.jl`)
- **`IPMSolution`** objects (from `IntegralProjectionModels.jl`)

This means the same code — `lambda`, `stable_distribution`,
`reproductive_value`, `sensitivity`, `elasticity`, `transient_summary`,
`ltre` — works regardless of whether the underlying model was specified
as a matrix projection model, an integral projection model, or a plain
Julia matrix.

This vignette demonstrates:

1.  **Dispatch uniformity** by analysing the same perennial plant across
    IPM, MPM, and raw-matrix representations;
2.  **Transient dynamics** (Stott et al. 2011) via
    `first_step_amplification`, `attenuation_envelope`, `upper_inertia`,
    `lower_inertia`, and `transient_summary`;
3.  **Life Table Response Experiments (LTRE)** via deterministic `ltre`,
    exact fANOVA `exact_ltre`, and small-noise approximation `sna_ltre`;
4.  **State domains and kernel–matrix operations** via
    `ContinuousDomain`, `DiscreteDomain`, `ProductDomain`, `marginal`,
    `coarsen`, `stratify`, `left_kan_extension`, and
    `right_kan_extension`.

``` julia
using StructuredPopulationCore
using MatrixProjectionModels
using IntegralProjectionModels
using LinearAlgebra
using Random

const SPC = StructuredPopulationCore
const MPM = MatrixProjectionModels
const IPM = IntegralProjectionModels
```

    IntegralProjectionModels

## A simple perennial plant

We define vital rates for a size-structured perennial herb:

``` julia
# Vital-rate parameters
β0_s, β1_s = -2.0, 0.6     # survival logistic
β0_g, β1_g = 0.4, 0.9      # growth regression
σ_g = 0.4                   # growth SD
repr_int = -3.0             # flowering logistic intercept
repr_slope = 1.2            # flowering logistic slope
seed_int = 0.0              # log seed count intercept
seed_slope = 0.4            # log seed count slope
μ_r, σ_r = 1.0, 0.3        # recruit size distribution
L, U_bound = 0.0, 5.0      # domain bounds
```

    (0.0, 5.0)

## Three representations of one model

### 1. IPM solution object

``` julia
domain = ContinuousDomain(L, U_bound, 80)
surv = IPM.LinearSurvival(β0_s, β1_s)
grow = IPM.NormalGrowth(β0_g, β1_g, σ_g)
fec  = IPM.LogisticFecundityRate(repr_int, repr_slope, seed_int, seed_slope, μ_r, σ_r)
K    = IPM.PKernel(surv, grow, domain; eviction = IPM.TruncatedDistributions) +
       IPM.FKernel(fec, domain)
n0   = IPM.normal_population(domain, 2.0, 0.6)
prob = IPM.IPMProblem(SPC.SimpleIPM(), SPC.DensityIndependent(),
                      SPC.Deterministic(), K, domain, n0, (0, 1))

ipm_sol = IPM.solve(prob, IPM.EigenAnalysis())
println("IPM solution type: ", typeof(ipm_sol))
```

    IPM solution type: IPMSolution{Vector{Int64}, Vector{Vector{Float64}}, Matrix{Float64}, @NamedTuple{lambda::Float64, stable_dist::Vector{Float64}, repro_value::Vector{Float64}}}

### 2. Matrix Projection Model (from the same kernel)

``` julia
A_matrix = ipm_sol.kernel_matrices   # 80×80 discretised kernel
mpm = MPM.MatrixProjectionModel(A_matrix)
println("MPM type: ", typeof(mpm))
```

    MPM type: MatrixProjectionModel{Float64, Matrix{Float64}}

### 3. Raw matrix (plain Julia array)

``` julia
raw = Matrix(mpm)   # plain Matrix{Float64}
println("Raw matrix type: ", typeof(raw))
```

    Raw matrix type: Matrix{Float64}

## SPC analysis: one API, three inputs

### Dominant eigenvalue (λ)

``` julia
λ_ipm = SPC.lambda(ipm_sol)
λ_mpm = SPC.lambda(mpm)
λ_raw = SPC.lambda(raw)

println("λ (IPM solution): ", round(λ_ipm; digits = 10))
println("λ (MPM object):   ", round(λ_mpm; digits = 10))
println("λ (raw matrix):   ", round(λ_raw; digits = 10))
println()
println("All agree: ", λ_ipm ≈ λ_mpm ≈ λ_raw)
```

    λ (IPM solution): 0.6683660542
    λ (MPM object):   0.6683660542
    λ (raw matrix):   0.6683660542

    All agree: true

### Stable distribution (right eigenvector $\mathbf{w}$)

``` julia
w_ipm = SPC.stable_distribution(ipm_sol)
w_mpm = SPC.stable_distribution(mpm)
w_raw = SPC.stable_distribution(raw)

println("max |w_ipm − w_mpm| = ", maximum(abs.(w_ipm .- w_mpm)))
println("max |w_mpm − w_raw| = ", maximum(abs.(w_mpm .- w_raw)))
println("∑w = ", round(sum(w_raw); digits = 6), " (normalised to 1)")
```

    max |w_ipm − w_mpm| = 0.0
    max |w_mpm − w_raw| = 0.0
    ∑w = 1.0 (normalised to 1)

### Reproductive value (left eigenvector $\mathbf{v}$)

``` julia
v_ipm = SPC.reproductive_value(ipm_sol)
v_mpm = SPC.reproductive_value(mpm)
v_raw = SPC.reproductive_value(raw)

println("max |v_ipm − v_mpm| = ", maximum(abs.(v_ipm .- v_mpm)))
println("max |v_mpm − v_raw| = ", maximum(abs.(v_mpm .- v_raw)))
```

    max |v_ipm − v_mpm| = 0.0
    max |v_mpm − v_raw| = 0.0

### Sensitivity and elasticity

``` julia
sens_ipm = SPC.sensitivity(ipm_sol)
sens_mpm = SPC.sensitivity(mpm)
sens_raw = SPC.sensitivity(raw)

elas_ipm = SPC.elasticity(ipm_sol)
elas_mpm = SPC.elasticity(mpm)
elas_raw = SPC.elasticity(raw)

println("Sensitivity agreement:")
println("  max |IPM − MPM| = ", maximum(abs.(sens_ipm .- sens_mpm)))
println("  max |MPM − raw| = ", maximum(abs.(sens_mpm .- sens_raw)))
println()
println("Elasticity agreement:")
println("  max |IPM − MPM| = ", maximum(abs.(elas_ipm .- elas_mpm)))
println("  max |MPM − raw| = ", maximum(abs.(elas_mpm .- elas_raw)))
println("  ∑ elasticity    = ", round(sum(elas_raw); digits = 6), " (should be 1)")
```

    Sensitivity agreement:
      max |IPM − MPM| = 0.0
      max |MPM − raw| = 0.0

    Elasticity agreement:
      max |IPM − MPM| = 0.0
      max |MPM − raw| = 0.0
      ∑ elasticity    = 1.0 (should be 1)

### Damping ratio

``` julia
ρ_mpm = SPC.damping_ratio(mpm)
ρ_raw = SPC.damping_ratio(raw)

println("Damping ratio:")
println("  MPM: ", round(ρ_mpm; digits = 6))
println("  Raw: ", round(ρ_raw; digits = 6))
println("  (Higher = faster convergence to stable distribution)")
```

    Damping ratio:
      MPM: 1.266421
      Raw: 1.266421
      (Higher = faster convergence to stable distribution)

### Structural properties

``` julia
println("Matrix structural properties:")
println("  Irreducible: ", SPC.is_irreducible(raw))
println("  Primitive:   ", SPC.is_primitive(raw))
println("  Ergodic:     ", SPC.is_ergodic(raw))
```

    Matrix structural properties:
      Irreducible: true
      Primitive:   true
      Ergodic:     true

Both `is_primitive` and `is_ergodic` return `true`, consistent with the
finite damping ratio ($\rho \approx 1.27 > 1$).

## Transient dynamics (Stott et al. 2011)

Asymptotic metrics ($\lambda$, $\mathbf{w}$, $\rho$) govern long-term
growth, but populations starting away from their stable distribution can
experience pronounced short-term amplification or attenuation. SPC
computes both the population-independent bounds
(`first_step_amplification`, `attenuation_envelope`, `upper_inertia`,
`lower_inertia`) and case-specific transient metrics
(`case_attenuation`, `case_inertia`) in one call to `transient_summary`.

``` julia
ts = transient_summary(raw, n0)
println("Transient bounds for the 80×80 perennial plant kernel:")
println("  First-step amplification (ρ̄₁): ", round(ts.first_step_amplification; digits = 4))
println("  Max amplification:             ", round(ts.max_amplification; digits = 4),
        " (at t = ", ts.max_amplification_time, ")")
println("  First-step attenuation (ρ̲₁):   ", round(ts.first_step_attenuation; digits = 4))
println("  Attenuation envelope at t = 3: ", round(attenuation_envelope(raw, 3); digits = 4))
println("  Upper / lower inertia:         ",
        round(ts.upper_inertia; digits = 4), " / ", round(ts.lower_inertia; digits = 4))
println("  Case-specific inertia (n₀):    ", round(ts.case_inertia; digits = 4))
```

    Transient bounds for the 80×80 perennial plant kernel:
      First-step amplification (ρ̄₁): 11.4656
      Max amplification:             36.7067 (at t = 78)
      First-step attenuation (ρ̲₁):   0.2558
      Attenuation envelope at t = 3: 0.0869
      Upper / lower inertia:         36.7067 / 0.0434
      Case-specific inertia (n₀):    2.0107

## Life Table Response Experiments (LTRE)

To attribute differences in $\lambda$ between management treatments or
habitats to specific vital-rate transitions, SPC provides classical
deterministic LTRE (`ltre`), exact fANOVA LTRE (`exact_ltre`; Hernandez
et al. 2023), and small-noise approximation LTRE (`sna_ltre`; Davison et
al. 2019).

``` julia
# 3-stage perennial (seedling, juvenile, adult): baseline vs. habitat restoration
A_ref = [
    0.05  0.00  3.20
    0.35  0.45  0.00
    0.00  0.30  0.78
]
A_treat = [
    0.05  0.00  3.80
    0.45  0.50  0.00
    0.00  0.35  0.82
]

res_det = ltre(A_treat, A_ref)
res_ex  = exact_ltre(A_treat, A_ref; directional = true)

println("Deterministic LTRE (midpoint approximation):")
println("  λ_ref = ", round(res_det.lambda_reference; digits = 4),
        ", λ_treat = ", round(res_det.lambda_treatment; digits = 4),
        ", Δλ = ", round(res_det.delta_lambda; digits = 4))
println("  Sum of midpoint contributions = ", round(sum(res_det.contributions); digits = 4))
println("  Sum of exact fANOVA effects   = ", round(sum(res_ex.effects); digits = 4),
        " (exact: ", isapprox(sum(res_ex.effects), res_det.delta_lambda; atol = 1e-10), ")")
println("  Largest element contribution: ",
        round(maximum(res_det.contributions); digits = 4))
```

    Deterministic LTRE (midpoint approximation):
      λ_ref = 1.1838, λ_treat = 1.3557, Δλ = 0.1719
      Sum of midpoint contributions = 0.1719
      Sum of exact fANOVA effects   = 0.1719 (exact: true)
      Largest element contribution: 0.0594

We can also decompose differences in stochastic log growth rate
$r_s = \log \lambda_s$ into mean, elasticity, temporal CV, and temporal
correlation components with `sna_ltre`:

``` julia
rng = MersenneTwister(42)
ref_env   = [A_ref   .* (1 .+ 0.08 .* randn(rng, 3, 3)) .|> (x -> max(x, 0.0)) for _ in 1:40]
treat_env = [A_treat .* (1 .+ 0.14 .* randn(rng, 3, 3)) .|> (x -> max(x, 0.0)) for _ in 1:40]

res_sna = sna_ltre(treat_env, ref_env)
sna_sum = sum(res_sna.cont_mean) + sum(res_sna.cont_elasticity) +
          sum(res_sna.cont_cv) + sum(res_sna.cont_correlation)
println("SNA-LTRE decomposition of Δr = ", round(res_sna.delta_r; digits = 5), ":")
println("  Mean shift:        ", round(sum(res_sna.cont_mean); digits = 5))
println("  Elasticity shift:  ", round(sum(res_sna.cont_elasticity); digits = 5))
println("  Temporal CV shift: ", round(sum(res_sna.cont_cv); digits = 5))
println("  Correlation shift: ", round(sum(res_sna.cont_correlation); digits = 5))
println("  Component sum:     ", round(sna_sum; digits = 5))
```

    SNA-LTRE decomposition of Δr = 0.12278:
      Mean shift:        0.12552
      Elasticity shift:  8.0e-5
      Temporal CV shift: -0.00194
      Correlation shift: -0.00102
      Component sum:     0.12265

## State domains and kernel–matrix operations

SPC defines the shared state-domain layer (`ContinuousDomain`,
`DiscreteDomain`, `ProductDomain`) together with mesh-coarsening,
stratification, and kernel discretisation/prolongation operators
(`coarsen`, `stratify`, `left_kan_extension`, `right_kan_extension`).

``` julia
# 1. Multi-dimensional continuous state space (body size × pathogen load)
size_dom = ContinuousDomain(0.0, 5.0, 10)
load_dom = ContinuousDomain(0.0, 4.0, 8)
dom2d    = ProductDomain(size_dom, load_dom)
stages   = DiscreteDomain([:seedling, :juvenile, :adult])

# Construct a joint density on dom2d and extract marginals
pts = meshpoints(dom2d)
joint_vec = [exp(-0.5 * ((z - 2.5)^2 + (p - 1.5)^2)) for (z, p) in pts]
joint_vec ./= sum(joint_vec)
marg_size = marginal(dom2d, joint_vec, 1)

println("ProductDomain size: ", size(dom2d), " (", n_states(dom2d), " states); ",
        "DiscreteDomain stages: ", stages.labels)
println("Marginal over size sums to: ", round(sum(marg_size); digits = 6))

# 2. Coarsen the 80×80 plant kernel to 20×20 and check λ conservation
coarse_dom = ContinuousDomain(L, U_bound, 20)
A_coarse   = coarsen(raw, domain, coarse_dom)
println("Coarsened 80→20 λ = ", round(lambda(A_coarse); digits = 5),
        " (fine λ = ", round(λ_raw; digits = 5), ")")

# 3. Stratify a 3-stage local matrix across two coupled habitat patches
dispersal = [0.85 0.15; 0.15 0.85]
A_meta    = stratify(A_ref, dispersal)
println("Stratified 2-patch matrix size: ", size(A_meta),
        ", λ = ", round(lambda(A_meta); digits = 5),
        " (local λ = ", round(lambda(A_ref); digits = 5), ")")

# 4. Kernel–matrix round-trip via right_kan_extension / left_kan_extension
K_pw = right_kan_extension(A_coarse, coarse_dom)
A_rt = left_kan_extension(K_pw, coarse_dom)
println("Kan-extension round-trip max error: ", maximum(abs.(A_rt .- A_coarse)))
```

    ProductDomain size: (10, 8) (80 states); DiscreteDomain stages: [:seedling, :juvenile, :adult]
    Marginal over size sums to: 1.0
    Coarsened 80→20 λ = 0.67277 (fine λ = 0.66837)
    Stratified 2-patch matrix size: (6, 6), λ = 1.18383 (local λ = 1.18383)
    Kan-extension round-trip max error: 0.0

## What SPC provides vs. what is package-specific

| Function / Family | SPC | MPM | IPM | Input types |
|----|----|----|----|----|
| `lambda`, `stable_distribution`, `reproductive_value` | ✓ | ✓ (extends) | ✓ (extends) | Matrix, MPM, IPMSolution |
| `sensitivity`, `elasticity`, `damping_ratio` | ✓ | ✓ (extends) | ✓ (extends) | Matrix, MPM, IPMSolution |
| `is_irreducible`, `is_primitive`, `is_ergodic` | ✓ | ✓ | — | Matrix |
| `transient_summary`, `first_step_amplification`, `attenuation_envelope` | ✓ | ✓ | ✓ | Matrix, AbstractProjectionSolution |
| `ltre`, `exact_ltre`, `stochastic_ltre`, `sna_ltre`, `ltre_random` | ✓ | ✓ | ✓ | Matrix / Vector of Matrices |
| `ContinuousDomain`, `DiscreteDomain`, `ProductDomain`, `coarsen`, `stratify` | ✓ | ✓ | ✓ | Domains, Matrices |
| `net_repro_rate` | ✓ | ✓ (extends) | ✓ (extends) | `(matU, matR)`, MPM/IPM types |
| `net_repro_rate_lagged`, `generation_time_lagged` | ✓ | — | — | Lagged `matU`, `matR` |
| `gen_time` (stage-decomposed) | — | ✓ | — | `matU`, `matR` / MPM |

**Key design principle:** SPC is the shared analytical core:
eigenanalysis, structural properties, transient bounds, LTRE
decompositions, state domains, time-lagged and fundamental-matrix $R_0$
(`net_repro_rate`), and shared verbs (`project`, `stoch_lambda`,
`demographic_ensemble`) all live in SPC. Downstream packages
(`MatrixProjectionModels.jl`, `IntegralProjectionModels.jl`,
`FiniteStatePopulationDynamics.jl`,
`ContinuousStatePopulationDynamics.jl`) re-export these generics and add
model-specific constructors, decompositions, and solvers.

## Summary

`StructuredPopulationCore.jl` ensures that **population analysts write
analysis code once** and apply it to any representation:

``` julia
# This works for matrices, MPMs, and IPM solutions:
λ  = SPC.lambda(model_or_solution)
w  = SPC.stable_distribution(model_or_solution)
S  = SPC.sensitivity(model_or_solution)
E  = SPC.elasticity(model_or_solution)
ts = SPC.transient_summary(model_or_solution)
```

The underlying model can be a 3×3 stage matrix, an 80×80 discretised IPM
kernel, or the output of an IPM solve — the analysis layer doesn’t care.

## References

- Caswell, H. (2001). *Matrix Population Models*. Sinauer.
- Davison, R., Jacquemyn, H., Adriaens, D., Honnay, O., de Kroon, H., &
  Tuljapurkar, S. (2010). Demographic effects of habitat fragmentation
  on a perennial herb. *Journal of Ecology*, 98(1), 255–267.
- Davison, R., Nicolè, F., Jacquemyn, H., & Tuljapurkar, S. (2019).
  Contributions of covariance: decomposing the components of stochastic
  population growth in *Cypripedium calceolus*. *Methods in Ecology and
  Evolution*, 10(10), 1656–1672.
- Ellner, S. P., Childs, D. Z., & Rees, M. (2016). *Data-driven
  Modelling of Structured Populations*. Springer.
- Hernandez, C. M., van Daalen, S. F., Caswell, H., Neubert, M. G., &
  Gribble, K. E. (2023). Exact Life Table Response Experiments. *Methods
  in Ecology and Evolution*, 14(4), 1065–1078.
- Stott, I., Townley, S., & Hodgson, D. J. (2011). A framework for
  studying transient dynamics of population projection matrix models.
  *Ecology Letters*, 14(9), 959–970.
