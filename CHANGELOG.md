# Changelog

## Unreleased

### Fixed
- **ProjectionModels-001**: Replaced uncoupled Monte Carlo finite-difference perturbations in `stochastic_ltre` (`_stochastic_sensitivities`) with analytic Tuljapurkar / Caswell (2005) forward–backward stochastic sensitivities evaluated directly on the observed treatment and reference matrix sets (`_analytic_stochastic_sensitivities`). Eliminates the ~100× Monte Carlo noise blowup in `cont_mean` and `cont_sd`, preserves cross-element correlations and bounds without synthetic Gaussian draws, and recovers exact `d log(λ)/da` in the deterministic limit (`σ = 0`).
