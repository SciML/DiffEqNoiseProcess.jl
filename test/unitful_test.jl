using DiffEqNoiseProcess, Unitful, Random, Test

@testset "Unitful time" begin
    @test DiffEqNoiseProcess.wiener_randn(
        Random.default_rng(), typeof(1.0u"ns^(1/2)")
    ) isa Float64

    # Fixed steps only: rejecting a step with units is not supported yet.
    for alg in (:RSwM1, :RSwM3)
        W = WienerProcess(0.0u"ns", 0.0u"ns^(1/2)", rswm = RSWM(adaptivealg = alg))
        W.dt = 0.1u"ns"
        setup_next_step!(W, nothing, nothing)
        @test unit(W.dW) == u"ns^(1/2)"
        for _ in 1:3
            accept_step!(W, 0.1u"ns", nothing, nothing)
            setup_next_step!(W, nothing, nothing)
        end
        @test W.curt ≈ 0.3u"ns"
        @test unit(W.curW) == u"ns^(1/2)"
        @test unit(W.dW) == u"ns^(1/2)"
    end
end
