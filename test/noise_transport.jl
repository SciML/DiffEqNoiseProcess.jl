@testset "NoiseTransport" begin
    using DiffEqNoiseProcess, Distributions, Random, Test

    # test steps
    f = (u, p, t, Y) -> exp(Y * t)

    W = NoiseTransport(0.0, f, randn)

    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)

    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    @test W(W.curt + W.dt)[1] - W.curW == W.dW

    # test solving it
    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)

    @test sol(nothing, nothing, sol.curt + sol.dt, sol.rv)[1] - sol.curW == sol.dW

    # compare with NoiseFunction
    f1 = (u, p, t, Y) -> exp(t)
    f2 = (u, p, t) -> exp(t)
    RV = (rng) -> nothing
    W = NoiseTransport(0.0, f1, RV)
    Y = NoiseFunction(0.0, f2)

    tt = 0.0:0.1:1.0
    @test W.(tt) == Y.(tt)

    # system with scaler noise
    f = (out, u, p, t, Y) -> (out .= exp(Y * t))
    W = NoiseTransport(0.0, f, randn, 1.0, noise_prototype = rand(4))
    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)

    out1 = rand(4)
    out2 = nothing
    sol(out1, out2, nothing, nothing, 0.5, sol.rv)

    @test out1 == sol(0.5)[1] == W(nothing, nothing, 0.5, sol.rv)[1]

    # scalar with random vector
    f = (u, p, t, rv) -> sin(p[1] * t + rv[1]) + cos(p[2] * t + rv[2])
    t0 = 0.0
    rv = randn(2)
    p = (π, 2π)
    @test_nowarn NoiseTransport(t0, f, randn!, rv, noise_prototype = f(nothing, p, t0, rv))

    # system with random variable from Distributions.jl
    f! = (out, u, p, t, rv) -> (out .= sin.(rv * t))
    RV(rng) = rand(rng, Beta(2, 3))
    @test_nowarn NoiseTransport(t0, f!, RV; noise_prototype = zeros(4))

    # system with random vector
    f! = function (out, u, p, t, v)
        out[1] = sin(v[1] * t)
        out[2] = sin(t + v[2])
        out[3] = cos(t) * v[1] + sin(t) * v[2]
        nothing
    end

    RV! = (rng, v) -> (v[1] = randn(rng); v[2] = rand(rng))
    rv = zeros(2)

    @test_nowarn NoiseTransport(t0, f!, RV!, rv, noise_prototype = zeros(3))
end

@testset "NoiseTransport initial realization" begin
    t0, dt = 1.0, 0.25
    scalar_transport(u, p, t, rv) = (1 + t) * rv
    vector_transport(u, p, t, rv) = (1 + t) * only(rv)
    function transport!(out, u, p, t, rv)
        out[1] = vector_transport(u, p, t, rv)
        return nothing
    end
    sample(calls) = rng -> begin
        calls[] += 1
        return rand(rng)
    end
    sample!(calls) = (rng, rv) -> begin
        rv[1] = sample(calls)(rng)
        return nothing
    end

    @testset "Explicit scalar realization" begin
        rng = Xoshiro(42)
        rng_before = copy(rng)
        calls = Ref(0)

        noise = NoiseTransport(
            t0, scalar_transport, sample(calls), 2.0; rng, reseed = false)
        calculate_step!(noise, dt, nothing, nothing)

        @test noise.rv == 2.0
        @test noise.dW ≈ 0.5
        @test calls[] == 0
        @test copy(rng) == rng_before
    end

    @testset "Explicit in-place realization" begin
        rng = Xoshiro(42)
        rng_before = copy(rng)
        calls = Ref(0)

        noise = NoiseTransport(t0, transport!, sample!(calls), [2.0];
            rng, reseed = false, noise_prototype = [4.0])
        @test noise.curW == [4.0]
        calculate_step!(noise, dt, nothing, nothing)

        @test noise.rv == [2.0]
        @test noise.dW ≈ [0.5]
        @test calls[] == 0
        @test copy(rng) == rng_before
    end

    @testset "Shared realization buffer" begin
        rv = [2.0]
        calls = Ref(0)
        sampler! = sample!(calls)
        first_noise = NoiseTransport(t0, vector_transport, sampler!, rv;
            rng = Xoshiro(42), reseed = false)
        first_rv = copy(first_noise.rv)
        calculate_step!(first_noise, dt, nothing, nothing)
        first_increment = first_noise.dW

        NoiseTransport(
            t0, vector_transport, sampler!, rv; rng = Xoshiro(43), reseed = false)
        calculate_step!(first_noise, dt, nothing, nothing)

        @test rv == [2.0]
        @test first_noise.rv == first_rv == [2.0]
        @test first_increment ≈ 0.5
        @test first_noise.dW ≈ 0.5
        @test first_noise.dW ≈ first_increment
        @test calls[] == 0
    end

    @testset "Sampled scalar realization" begin
        rng = Xoshiro(42)
        rng_expected = copy(rng)
        expected_rv = rand(rng_expected)
        calls = Ref(0)
        auxiliary_transport(u, p, t, rv) = -scalar_transport(u, p, t, rv)

        noise = NoiseTransport(
            t0, scalar_transport, sample(calls), 2.0, auxiliary_transport;
            rng, reseed = false, sample_initial = true, noise_prototype = 4.0)
        @test noise.curW == (1 + t0) * expected_rv
        @test noise.curZ == -(1 + t0) * expected_rv
        calculate_step!(noise, dt, nothing, nothing)

        @test noise.rv == expected_rv
        @test noise.dW ≈ dt * expected_rv
        @test noise.dZ ≈ -dt * expected_rv
        @test calls[] == 1
        @test copy(rng) == rng_expected
    end

    @testset "Sampled in-place realization" begin
        rv = [2.0]
        prototype = [4.0]
        rng = Xoshiro(42)
        rng_expected = copy(rng)
        expected_rv = rand(rng_expected)
        calls = Ref(0)
        function auxiliary_transport!(out, u, p, t, rv)
            out[1] = -vector_transport(u, p, t, rv)
            return nothing
        end

        noise = NoiseTransport(t0, transport!, sample!(calls), rv, auxiliary_transport!;
            rng, reseed = false, sample_initial = true, noise_prototype = prototype)
        @test noise.curW == [(1 + t0) * expected_rv]
        @test noise.curZ == [-(1 + t0) * expected_rv]
        calculate_step!(noise, dt, nothing, nothing)

        @test noise.rv == [expected_rv]
        @test noise.rv !== rv
        @test rv == [2.0]
        @test prototype == [4.0]
        @test noise.dW ≈ [dt * expected_rv]
        @test noise.dZ ≈ [-dt * expected_rv]
        @test calls[] == 1
        @test copy(rng) == rng_expected
    end
end
