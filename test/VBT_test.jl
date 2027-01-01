@testset "Virtual Brownian Tree tests" begin
    using DiffEqNoiseProcess, DiffEqBase, StochasticDiffEq, Test, Random

    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 3, search_depth = 5)
    @test isinplace(W) == false
    @test length(W.seeds) == 2^(W.tree_depth)
    @test length(W.W) == 2^(W.tree_depth) + 1
    @test length(W.t) == 2^(W.tree_depth) + 1
    @test length(unique(W.seeds)) == length(W.seeds)

    # step to cached value
    dt = W.t[2] - W.t[1]
    calculate_step!(W, dt, nothing, nothing)
    @test W.dW == W.W[2] - W.W[1]

    for i in 1:(length(W.t) - 1)
        accept_step!(W, dt, nothing, nothing)
    end
    @test_throws ErrorException accept_step!(W, dt, nothing, nothing)

    # test interpolation/binary search
    rng = Xoshiro() # instantiate PRNG
    rngcopy = copy(rng)
    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 1, search_depth = 5, rng = rng)
    t = (W.t[2] - W.t[1]) / 8
    # VBT but with deeper tree such that no binary search is required
    Wcopy = VirtualBrownianTree(0.0, 0.0; tree_depth = 4, search_depth = 5, rng = rngcopy)
    @test W(t) == Wcopy(t)

    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 1, rng = rng)
    for i in 1:10
        accept_step!(W, 0.1, nothing, nothing)
    end

    # test NoiseProblem
    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 1, rng = rng)
    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.05)

    # test rational numbers
    W = VirtualBrownianTree(0 // 1, 0.0; tree_depth = 1, rng = rng)
    prob = NoiseProblem(W, (0, 1))
    sol = solve(prob; dt = 1 // 2)

    W = VirtualBrownianTree!(0.0, zeros(8); tree_depth = 3, search_depth = 5)
    @test isinplace(W) == true
    dt = W.t[2] - W.t[1]
    calculate_step!(W, dt, nothing, nothing)
    @test W.dW == W.W[2] - W.W[1]

    for i in 1:(length(W.t) - 1)
        accept_step!(W, dt, nothing, nothing)
    end

    # test memory size
    w0 = zeros(1_000_000)
    W = VirtualBrownianTree(0.0, w0; tree_depth = 0)
    # size = 4*W0 to store W0, Wend, curW, and dW
    @test isapprox(Base.summarysize(W) / Base.summarysize(w0), 4, rtol = 1.0e-4)

    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 1 / 10)

    @test isapprox(Base.summarysize(sol) / Base.summarysize(w0), 4, rtol = 1.0e-4)

    # test reproducibility
    f = (u, p, t) -> 1.01u
    g = (u, p, t) -> 1.01u
    dt = 1 // 2^4

    ## forward reproducibility
    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 5, tend = 2.0)
    prob = SDEProblem(f, g, 1.0, (0.0, 1.0), noise = W)

    sol1 = solve(prob, EM(), dt = dt, save_noise = true)
    sol2 = solve(prob, EM(), dt = dt)

    @test sol1.W.W ≈ sol2.W.W
    @test sol1.u ≈ sol2.u

    sol2 = solve(prob, EM(), dt = dt)
    @test sol1.W.W ≈ sol2.W.W
    @test sol1.u ≈ sol2.u

    prob2 = SDEProblem(f, g, sol1(0.5), (0.5, 1.0), noise = W)

    sol2 = solve(prob2, EM(), dt = dt, save_noise = true)

    @test sol1.W.W ≈ sol2.W.W
    @test sol2.u[1] == sol1(0.5)
    @test sol2.u[2] ≈ sol1(0.5 + dt)
    @test sol1(sol2.t).u ≈ sol2.u

    ## backward reproducibility
    W = VirtualBrownianTree(-2.0, 0.0; tree_depth = 6, tend = 2.0)
    prob = SDEProblem(f, g, 1.0, (1.0, 0.0), noise = W)

    sol1 = solve(prob, EM(), dt = dt, save_noise = true)
    sol2 = solve(prob, EM(), dt = dt)

    @test sol1.W.W ≈ sol2.W.W
    @test sol1.u ≈ sol2.u

    sol2 = solve(prob, EM(), dt = dt)
    @test sol1.W.W ≈ sol2.W.W
    @test sol1.u ≈ sol2.u

    prob2 = SDEProblem(f, g, sol1(0.5), (0.5, 0.0), noise = W)

    sol2 = solve(prob2, EM(), dt = dt, save_noise = true)

    @test sol1.W.W ≈ sol2.W.W
    @test sol2.u[1] == sol1(0.5)
    @test sol2.u[2] ≈ sol1(0.5 - dt)
    @test sol1(sol2.t).u ≈ sol2.u

    ## forward vs backward reproducibility with reduced diffusion
    f = (u, p, t) -> 1.01u
    g = (u, p, t) -> 0.11u
    W = VirtualBrownianTree(-2.0, 0.0; tree_depth = 6, tend = 2.0)
    dt = 1 / 2^8
    prob1 = SDEProblem(f, g, 1.0, (0.0, 1.0), noise = W)
    sol1 = solve(prob1, EM(), dt = dt, save_noise = true)
    prob2 = SDEProblem(f, g, sol1(1.0), (1.0, 0.0), noise = W)
    sol2 = solve(prob2, EM(), dt = dt, save_noise = true)
    sol3 = solve(prob2, EM(), dt = dt, save_noise = true)
    @test sol1.W.W ≈ sol2.W.W
    @test sol2.u ≈ sol3.u
    @test sol2.u ≈ reverse(sol1.u) rtol = 0.01
end

# The tree samples midpoints from the conditional law of the Brownian bridge, so with
# W and Z pinned at both ends the value at a node is exactly
# N(a + (t - t0) / (tend - t0) * (b - a), (t - t0) * (tend - t) / (tend - t0)).
# Between nodes, `W(t)` returns the value at the first dyadic midpoint within `atol`
# of `t`, so the default `atol = 1e-10` changes these moments by O(1e-10) only.
@testset "Virtual Brownian Tree bridge moments" begin
    using DiffEqNoiseProcess, Test, Random, Statistics

    N = 10_000
    t0, tend = 0.0, 2.0
    # cached nodes (0.5, 1.0, 1.5), a deeper dyadic point and two non-dyadic points
    ts = [0.5, 1.0, 1.5, 0.375, 0.6, 1.9]

    # 5 standard errors: sqrt(v / N) for the mean, v * sqrt(2 / (N - 1)) for the variance
    function test_moments(samples, means, v)
        @test all(abs.(vec(mean(samples; dims = 1)) .- means) .< 5 * sqrt(v / N))
        @test all(abs.(vec(var(samples; dims = 1)) .- v) .< 5 * v * sqrt(2 / (N - 1)))
    end

    # the first columns are W, the rest (if the tree has a Z) are Z
    function test_bridge(query, make, a, b)
        samples = [zeros(N, length(a)) for _ in ts]
        for k in 1:N
            W = make(Xoshiro(k))
            for (j, t) in enumerate(ts)
                w, z = query(W, t)
                samples[j][k, :] .= z === nothing ? w : [w; z]
            end
        end
        for (j, t) in enumerate(ts)
            θ = (t - t0) / (tend - t0)
            test_moments(samples[j], a .+ θ .* (b .- a), θ * (tend - t))
            # the first and last components are independent
            v = θ * (tend - t)
            c = cov(samples[j][:, 1], samples[j][:, end])
            @test abs(c) < 5 * v / sqrt(N)
        end
    end

    callable(W, t) = W(t)
    function step_to(W, t)
        calculate_step!(W, t - t0, nothing, nothing)
        return W.curW + W.dW, W.dZ === nothing ? nothing : W.curZ + W.dZ
    end

    kw = (; tend, tree_depth = 2)
    scalar(rng) = VirtualBrownianTree(t0, 0.0, 3.0; Wend = 1.0, Zend = 8.0, rng, kw...)
    # Z has a different length than W
    W0, Wend = [0.0, -1.0], [1.0, 2.0]
    Z0, Zend = [3.0, 0.0, -2.0], [8.0, -4.0, -2.0]
    outofplace(rng) = VirtualBrownianTree(t0, W0, Z0; Wend, Zend, rng, kw...)
    inplace(rng) = VirtualBrownianTree!(t0, W0, Z0; Wend, Zend, rng, kw...)

    @testset "scalar, out of place" begin
        test_bridge(callable, scalar, [0.0, 3.0], [1.0, 8.0])
        test_bridge(step_to, scalar, [0.0, 3.0], [1.0, 8.0])
    end
    @testset "vector, $(nameof(make)), $(nameof(query))" for make in (outofplace, inplace),
            query in (callable, step_to)

        test_bridge(query, make, [W0; Z0], [Wend; Zend])
    end
    inplace_without_Z(rng) = VirtualBrownianTree!(t0, W0; Wend, rng, kw...)
    @testset "vector, in place without Z, $(nameof(query))" for query in (callable, step_to)
        test_bridge(query, inplace_without_Z, W0, Wend)
    end

    @testset "in-place W(t) keeps the pending step" begin
        W = inplace(Xoshiro(1))
        calculate_step!(W, 0.375, nothing, nothing)
        dW, dZ = copy(W.dW), copy(W.dZ)
        W(0.6)
        @test W.dW == dW
        @test W.dZ == dZ
        accept_step!(W, 0.375, nothing, nothing)
        @test W.curW == W0 + dW
        @test W.curZ == Z0 + dZ
    end

    @testset "default end points, $name" for (name, make) in (
            (
                "out of place",
                rng -> VirtualBrownianTree(t0, 0.0, 3.0; rng, kw...),
            ),
            (
                "in place",
                rng -> VirtualBrownianTree!(t0, [0.0], [3.0]; rng, kw...),
            ),
        )
        samples = zeros(N, 2)
        for k in 1:N
            W = make(Xoshiro(k))
            samples[k, :] .= [W.W[end]; W.Z[end]]
        end
        test_moments(samples, [0.0, 3.0], tend - t0)
        # W and Z are independent
        @test abs(cov(samples[:, 1], samples[:, 2])) < 5 * (tend - t0) / sqrt(N)
    end
end

@testset "Virtual Brownian Tree in-place bridge signatures" begin
    using DiffEqNoiseProcess, Test, Random
    using DiffEqNoiseProcess: INPLACE_WHITE_NOISE_DIST, VBT_BRIDGE, interpolate!

    # deterministic bridges: the exact value is the mean of the pinned end points
    function bridge10(out, W, W0, Wh, q, h, u, p, t, rng)
        out .= q .* (W0 .+ Wh)
        return out
    end
    function bridge11(out, dW, W, W0, Wh, q, h, u, p, t, rng)
        out .= q .* (W0 .+ Wh)
        return out
    end
    # the cache construction uses 10 arguments and the buffer-writing search 11
    both(args::Vararg{Any, 10}) = bridge10(args...)
    both(args::Vararg{Any, 11}) = bridge11(args...)

    @testset "$(nameof(bridge)), tree_depth = $tree_depth" for (bridge, tree_depth) in (
            (bridge10, 0), (bridge10, 2), (bridge11, 0), (both, 0), (both, 2),
        )
        make(Z0) = VirtualBrownianTree!(
            0.0, [0.0], Z0, INPLACE_WHITE_NOISE_DIST, bridge;
            Wend = [1.0], Zend = Z0 === nothing ? nothing : [8.0], tree_depth,
            search_depth = 3, rng = Xoshiro(11)
        )
        # the search stops on a midpoint of depth 3
        W = make(nothing)
        calculate_step!(W, 0.125, nothing, nothing)
        @test W.dW == [0.125]
        out = [0.0]
        interpolate!(out, nothing, make(nothing), nothing, nothing, 0.5)
        @test out == [0.5]

        W = make([3.0])
        calculate_step!(W, 0.125, nothing, nothing)
        @test (W.dW, W.dZ) == ([0.125], [0.625])
        out1, out2 = [0.0], [0.0]
        interpolate!(out1, out2, make([3.0]), nothing, nothing, 0.5)
        @test (out1, out2) == ([0.5], [5.5])
    end

    # a bridge that returns its value without writing into the first argument
    W = VirtualBrownianTree!(
        0.0, [0.0], nothing, INPLACE_WHITE_NOISE_DIST, VBT_BRIDGE;
        Wend = [1.0], tree_depth = 2, rng = Xoshiro(11)
    )
    expected = VirtualBrownianTree(0.0, [0.0]; Wend = [1.0], tree_depth = 2, rng = Xoshiro(11))
    @test W(0.375)[1] == expected(0.375)[1] != [0.0]
end

# `W(t)` calls the 10-argument form of an in-place bridge and uses the value it returns
@testset "Virtual Brownian Tree in-place W(t) bridge calls" begin
    using DiffEqNoiseProcess, Test, Random
    using DiffEqNoiseProcess: INPLACE_WHITE_NOISE_DIST

    make(W0, Wend, bridge) = VirtualBrownianTree!(
        0.0, W0, nothing, INPLACE_WHITE_NOISE_DIST, bridge;
        Wend, tree_depth = 0, search_depth = 4, rng = Xoshiro(11)
    )

    function trailing_varargs(out, W, W0, Wh, q, h, args...)
        out .= q .* (W0 .+ Wh)
        return out
    end
    @test make([0.0], [1.0], trailing_varargs)(0.25)[1] == [0.25]

    # the 11-argument form uses `dW` as scratch space
    scratch(out, W, W0, Wh, q, h, u, p, t, rng) = q .* (W0 .+ Wh)
    function scratch(out, dW, W, W0, Wh, q, h, u, p, t, rng)
        dW .= W0 .+ Wh
        out .= q .* (W0 .+ Wh)
        return out
    end
    W = make([0.0], [1.0], scratch)
    calculate_step!(W, 0.25, nothing, nothing)
    @test W.dW == [0.25]
    @test W(0.75)[1] == [0.75]
    @test W.dW == [0.25]

    # the returned value need not fit the element type of `W0`
    returns_only(out, W, W0, Wh, q, h, u, p, t, rng) = q .* (W0 .+ Wh)
    @test make([0], [1], returns_only)(0.5)[1] == [1 // 2]
end

@testset "Virtual Brownian Tree bridge scratch and Z prototype" begin
    using DiffEqNoiseProcess, Test, Random
    using DiffEqNoiseProcess: INPLACE_WHITE_NOISE_DIST, WHITE_NOISE_DIST, interpolate!

    # an 11-argument bridge may use `dW` as scratch space, also while computing Z
    function scratch(out, dW, W, W0, Wh, q, h, u, p, t, rng)
        dW .= W0 .+ Wh
        out .= q .* dW
        return out
    end
    W = VirtualBrownianTree!(
        0.0, [0.0], [3.0], INPLACE_WHITE_NOISE_DIST, scratch;
        Wend = [1.0], Zend = [8.0], tree_depth = 0, search_depth = 4, rng = Xoshiro(11)
    )
    calculate_step!(W, 0.25, nothing, nothing)
    @test (W.dW, W.dZ) == ([0.25], [1.25])
    out1, out2 = [0.0], [0.0]
    interpolate!(out1, out2, W, nothing, nothing, 0.75)
    @test (out1, out2) == ([0.75], [6.75])
    @test W.dW == [0.25]

    @testset "in place with a scalar Z, tree_depth = $tree_depth" for tree_depth in (0, 2)
        W = VirtualBrownianTree!(
            0.0, [0.0, 0.0], 3.0; Wend = [1.0, 1.0], Zend = 8.0, tree_depth, search_depth = 4,
            rng = Xoshiro(11)
        )
        @test all(z -> z isa Float64, W.Z)
        w, z = W(0.375)
        @test z isa Float64
        @test z != w[1]
    end

    # bridges typed for the element type of W keep working when Z has another one
    typed(dW::Vector{Float64}, W, W0, Wh, q, h, u, p, t, rng) = q .* (W0 .+ Wh)
    @testset "Z of length $n, tree_depth = $tree_depth" for (n, tree_depth) in (
            (1, 0), (1, 2), (2, 0),
        )
        W = VirtualBrownianTree(
            0.0, [0.0], fill(3.0f0, n), WHITE_NOISE_DIST, typed;
            Wend = [1.0], Zend = fill(8.0f0, n), tree_depth, search_depth = 4,
            rng = Xoshiro(11)
        )
        # a recursive query and one at the first midpoint
        for t in (0.125, 0.5)
            w, z = W(t)
            @test w == [t]
            @test z == fill(3 + 5t, n)
        end
    end
end

@testset "Virtual Brownian Tree Z prototype by bridge" begin
    using DiffEqNoiseProcess, Test, Random
    using DiffEqNoiseProcess: WHITE_NOISE_DIST

    # the built-in bridges sample noise of the eltype of Z
    @testset "complex Z, $ctor, tree_depth = $tree_depth" for ctor in (
                VirtualBrownianTree, VirtualBrownianTree!,
            ), tree_depth in (0, 2)
        W = ctor(
            0.0, [0.0], [0.0im]; Wend = [1.0], Zend = [0.0im], tree_depth, search_depth = 4,
            rng = Xoshiro(11)
        )
        w, z = W(0.375)
        @test eltype(z) == ComplexF64
        @test all(!iszero, imag(z))
    end

    # an integer Z still gets floating point noise
    W = VirtualBrownianTree(
        0.0, [0.0], [3, 3]; Wend = [1.0], Zend = [8, 8], tree_depth = 0, search_depth = 4,
        rng = Xoshiro(11)
    )
    @test eltype(W(0.375)[2]) == Float64

    # custom bridges get the W prototype, also through a generic wrapper
    typed(dW::Vector{Float64}, W, W0, Wh, q, h, u, p, t, rng) = q .* (W0 .+ Wh)
    wrapper(args...) = typed(args...)
    W = VirtualBrownianTree(
        0.0, [0.0], Float32[3, 3], WHITE_NOISE_DIST, wrapper;
        Wend = [1.0], Zend = Float32[8, 8], tree_depth = 0, search_depth = 4,
        rng = Xoshiro(11)
    )
    w, z = W(0.125)
    @test w == [0.125]
    @test z == Float32[3.625, 3.625]
    @test eltype(z) == Float32
end
