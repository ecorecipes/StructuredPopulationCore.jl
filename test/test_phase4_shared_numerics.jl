using Random
using EcologicalInterfaces

@testset "Phase 4 shared numerics (ORG-012, 047, 062, 064, 109)" begin
    @testset "Shared verb ownership (ORG-047)" begin
        @test StructuredPopulationCore.marginal === EcologicalInterfaces.marginal
        @test StructuredPopulationCore.sensitivity === EcologicalInterfaces.sensitivity
    end

    @testset "net_repro_rate and net_repro_rate_lagged input validation (ORG-012)" begin
        U_bad = [0.7 0.0; 0.5 0.5]  # col 1 sum = 1.2 > 1
        F_ok = [0.0 2.0; 0.0 0.0]
        @test_throws ArgumentError net_repro_rate(U_bad, F_ok)
        @test_throws ArgumentError net_repro_rate_lagged(U_bad, F_ok)

        U_ok = [0.3 0.0; 0.4 0.5]
        F_neg = [0.0 -1.0; 0.0 0.0]
        @test_throws ArgumentError net_repro_rate(U_ok, F_neg)
        @test_throws ArgumentError net_repro_rate_lagged(U_ok, F_neg)

        # Well-conditioned 20-stage stasis matrix agrees between lagged & non-lagged
        U20 = diagm(0 => fill(0.9, 20))
        F20 = zeros(20, 20)
        F20[1, 20] = 5.7e-6
        @test isapprox(net_repro_rate(U20, F20), net_repro_rate_lagged(U20, F20); rtol = 1.0e-10)
    end

    @testset "Generic element types (BigFloat, ORG-064)" begin
        A_bf = BigFloat[0.0 3.0; 0.5 0.0]
        @test lambda(A_bf) isa BigFloat
        @test isapprox(lambda(A_bf), sqrt(BigFloat("1.5")); rtol = 1.0e-12)

        U_bf = BigFloat[0.2 0.0; 0.5 0.4]
        F_bf = BigFloat[0.0 3.0; 0.0 0.0]
        r0_bf = net_repro_rate(U_bf, F_bf)
        @test r0_bf isa BigFloat
        @test isapprox(r0_bf, net_repro_rate(Float64.(U_bf), Float64.(F_bf)); rtol = 1.0e-11)
        r0_lag_bf = net_repro_rate_lagged(U_bf, F_bf)
        @test r0_lag_bf isa BigFloat
        @test isapprox(r0_lag_bf, r0_bf; rtol = 1.0e-11)
    end

    @testset "eigenanalysis_power rng reproducibility (ORG-062)" begin
        A = [0.0 3.0 1.0; 0.5 0.0 0.0; 0.0 0.3 0.0]
        ea1 = eigenanalysis_power(A; rng = Xoshiro(77))
        ea2 = eigenanalysis_power(A; rng = Xoshiro(77))
        @test ea1.lambda == ea2.lambda
        @test ea1.stable_dist == ea2.stable_dist
        @test ea1.repro_value == ea2.repro_value
    end
end
