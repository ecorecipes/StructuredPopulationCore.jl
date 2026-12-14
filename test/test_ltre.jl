using Test
using StructuredPopulationCore
using Random

@testset "LTRE Analysis" begin
    # Test matrices (from exactLTRE R package examples)
    A1 = [0.0 0.0 5.0; 0.8 0.0 0.0; 0.0 0.7 0.2]
    A2 = [0.0 0.0 4.0; 0.9 0.0 0.0; 0.0 0.5 0.3]
    A3 = [0.0 0.0 6.0; 0.4 0.0 0.0; 0.0 0.6 0.25]

    @testset "Classical fixed-design LTRE" begin
        result = ltre(A2, A1)
        @test result isa LTREResult
        @test size(result.contributions) == (3, 3)
        @test size(result.difference) == (3, 3)
        # Sum of contributions should approximate Δλ
        @test abs(sum(result.contributions) - result.delta_lambda) < 0.05
        @test result.delta_lambda ≈ result.lambda_treatment - result.lambda_reference

        # Test midpoint vs reference method
        result_ref = ltre(A2, A1; method = :reference)
        @test abs(sum(result_ref.contributions) - result_ref.delta_lambda) < 0.1

        # Test multiple treatments
        results = ltre([A2, A3], A1)
        @test length(results) == 2

        # Test vector of matrices with mean reference
        results2 = ltre([A1, A2, A3])
        @test length(results2) == 3
    end

    @testset "Classical random-design LTRE" begin
        result = ltre_random([A1, A2, A3])
        @test result isa RandomLTREResult
        @test size(result.contributions) == (9, 9)
        @test result.var_lambda > 0
        @test result.lambda_mean > 0
    end

    @testset "Exact fixed-design LTRE" begin
        result = exact_ltre(A2, A1)
        @test result isa ExactLTREResult
        @test result.method == :fixed
        @test !result.directional
        # Exact LTRE should perfectly recover Δλ
        actual_diff = lambda(A2) - lambda(A1)
        @test abs(sum(result.effects) - actual_diff) < 1.0e-10

        # Directional version
        result_dir = exact_ltre(A2, A1; directional = true)
        @test result_dir.directional
        @test abs(sum(result_dir.effects) - actual_diff) < 1.0e-10

        # Limited interaction order
        result_max2 = exact_ltre(A2, A1; maxint = 2)
        @test length(result_max2.effects) <= length(result.effects)
        @test_throws ArgumentError exact_ltre(A2, A1; maxint = :invalid)
    end

    @testset "Exact random-design LTRE" begin
        result = exact_ltre([A1, A2, A3])
        @test result isa ExactLTREResult
        @test result.method == :random
        @test length(result.effects) > 0
        @test_throws ArgumentError exact_ltre([A1, A2, A3]; maxint = :invalid)
    end

    @testset "SNA-LTRE" begin
        A4 = [0.0 0.0 5.5; 0.7 0.0 0.0; 0.0 0.65 0.22]
        result = sna_ltre([A1, A2], [A3, A4])
        @test result isa SNALTREResult
        @test size(result.cont_mean) == (3, 3)
        @test size(result.cont_elasticity) == (3, 3)
        @test size(result.cont_cv) == (3, 3)
        @test size(result.cont_correlation) == (3, 3)
        @test isfinite(result.r_treatment)
        @test isfinite(result.r_reference)
    end

    @testset "Stochastic LTRE" begin
        # Small times/burn_in to keep the O(n^2) sensitivity simulation fast;
        # this is checking plumbing/reproducibility, not statistical precision.
        result = stochastic_ltre(
            [A1, A2], [A3];
            times = 400, burn_in = 50, rng = Random.Xoshiro(1)
        )
        @test result isa StochasticLTREResult
        @test size(result.cont_mean) == (3, 3)
        @test size(result.cont_sd) == (3, 3)
        @test size(result.mean_diff) == (3, 3)
        @test size(result.sd_diff) == (3, 3)
        @test isfinite(result.lambda_s_treatment)
        @test isfinite(result.lambda_s_reference)

        # Explicit rng makes the simulation reproducible.
        result_a = stochastic_ltre(
            [A1, A2], [A3];
            times = 400, burn_in = 50, rng = Random.Xoshiro(42)
        )
        result_b = stochastic_ltre(
            [A1, A2], [A3];
            times = 400, burn_in = 50, rng = Random.Xoshiro(42)
        )
        @test result_a.lambda_s_treatment == result_b.lambda_s_treatment
        @test result_a.lambda_s_reference == result_b.lambda_s_reference
        @test result_a.cont_mean == result_b.cont_mean

        # Regression tests for ProjectionModels-001:
        # 1. Deterministic limit (σ = 0): stochastic sensitivities equal exact d log(λ)/da
        res_det = stochastic_ltre([A2, A2], [A1, A1]; times = 2000, burn_in = 500, rng = Random.Xoshiro(7))
        expected_sens = 0.5 .* (sensitivity(A2) ./ lambda(A2) .+ sensitivity(A1) ./ lambda(A1))
        @test res_det.cont_mean ≈ (A2 .- A1) .* expected_sens atol = 1.0e-12
        @test all(iszero, res_det.cont_sd)
        @test isapprox(res_det.lambda_s_treatment, lambda(A2); atol = 1.0e-12)
        @test isapprox(res_det.lambda_s_reference, lambda(A1); atol = 1.0e-12)
        @test isapprox(sum(res_det.cont_mean), log(lambda(A2)) - log(lambda(A1)); atol = 0.01)

        # 2. Stochastic accuracy & seed-to-seed stability (no Monte Carlo noise blowup)
        A4 = [0.0 0.0 5.5; 0.7 0.0 0.0; 0.0 0.65 0.22]
        runs = [
            stochastic_ltre([A1, A2], [A3, A4]; times = 10000, burn_in = 2000, rng = Random.Xoshiro(s))
            for s in 1:5
        ]
        for r in runs
            Δr = log(r.lambda_s_treatment) - log(r.lambda_s_reference)
            tot = sum(r.cont_mean) + sum(r.cont_sd)
            @test isapprox(tot, Δr; atol = 0.02)
        end
        # Spread of total mean and SD contributions across seeds is tiny (not ~69)
        mean_sums = [sum(r.cont_mean) for r in runs]
        sd_sums = [sum(r.cont_sd) for r in runs]
        @test maximum(mean_sums) - minimum(mean_sums) < 0.02
        @test maximum(sd_sums) - minimum(sd_sums) < 0.02
    end

    @testset "SNA-LTRE elasticity factor-of-2 accuracy (ProjectionModels-002)" begin
        rng = Random.Xoshiro(2026)
        base_treat = [0.2 0.0 2.5; 0.65 0.35 0.0; 0.0 0.55 0.7]
        base_ref = [0.4 0.0 1.2; 0.45 0.5 0.0; 0.0 0.35 0.85]
        treat_mats = [base_treat .* exp.(0.35 .* randn(rng, 3, 3)) for _ in 1:30]
        ref_mats = [base_ref .* exp.(0.35 .* randn(rng, 3, 3)) for _ in 1:30]
        res = sna_ltre(treat_mats, ref_mats)
        total_cont = sum(res.cont_mean) + sum(res.cont_elasticity) + sum(res.cont_cv) + sum(res.cont_correlation)
        @test isapprox(total_cont, res.delta_r; rtol = 0.05)

        # Direct check on variance term change: Δ(-0.5 e' τ e) ≈ sum(cont_elas + cont_cv + cont_corr)
        λ_t = lambda(sum(treat_mats) ./ length(treat_mats))
        λ_r = lambda(sum(ref_mats) ./ length(ref_mats))
        true_var_change = (res.r_treatment - log(λ_t)) - (res.r_reference - log(λ_r))
        approx_var_change = sum(res.cont_elasticity) + sum(res.cont_cv) + sum(res.cont_correlation)
        @test isapprox(approx_var_change, true_var_change; rtol = 0.08)
    end

    @testset "G-matrix" begin
        G2 = gmatrix(2)
        @test size(G2) == (4, 4)
        @test G2[1, 1] == 1.0
        @test G2[4, 4] == 1.0

        G3 = gmatrix(3)
        @test size(G3) == (8, 8)
    end
end
