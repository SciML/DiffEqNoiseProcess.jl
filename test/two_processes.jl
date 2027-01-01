using DiffEqBase, DiffEqNoiseProcess, Test, LinearAlgebra
using Random
seed = 100;
Random.seed!(seed);
@testset "Two noise processes for different m" begin
    for m in 1:4
        rand_prototype = zeros(m)
        rand_prototype2 = similar(rand_prototype, Int(m * (m - 1) / 2))
        rand_prototype2 .= false

        rng_base = Xoshiro()
        Random.seed!(rng_base)
        rng1 = copy(rng_base)
        rng2 = copy(rng_base)

        W = WienerProcess!(
            0.0, copy(rand_prototype), copy(rand_prototype2),
            save_everystep = true,
            rng = rng1, reseed = false
        )
        prob = NoiseProblem(W, (0.0, 1.0))
        sol = solve(prob; dt = 0.2)

        Woop = WienerProcess(
            0.0, copy(rand_prototype), copy(rand_prototype2),
            save_everystep = true,
            rng = rng2, reseed = false
        )
        proboop = NoiseProblem(Woop, (0.0, 1.0))
        soloop = solve(proboop; dt = 0.2)

        @test norm(soloop.W - sol.W) == 0.0
        @test norm(soloop.Z - sol.Z) == 0.0
    end
end

# https://github.com/SciML/DiffEqNoiseProcess.jl/issues/258
@testset "Default rng gives each process its own stream" begin
    W1 = WienerProcess(0.0, 0.0, 0.0; reseed = false)
    W2 = WienerProcess(0.0, 0.0, 0.0; reseed = false)
    sol1 = solve(NoiseProblem(W1, (0.0, 1.0)); dt = 0.1)
    sol2 = solve(NoiseProblem(W2, (0.0, 1.0)); dt = 0.1)
    @test sol1.W != sol2.W

    W3 = WienerProcess(0.0, 0.0, 0.0; rng = Xoshiro(7), reseed = false)
    W4 = WienerProcess(0.0, 0.0, 0.0; rng = Xoshiro(7), reseed = false)
    sol3 = solve(NoiseProblem(W3, (0.0, 1.0)); dt = 0.1)
    sol4 = solve(NoiseProblem(W4, (0.0, 1.0)); dt = 0.1)
    @test sol3.W == sol4.W
end

@testset "NoiseProblem RNG options" begin
    W = RealWienerProcess(0.0, 0.0, 1.0; rng = Xoshiro(17))
    tspan = (0.0, 1.0)
    rng_seed = 999
    rng = MersenneTwister(rng_seed)
    reference_rng = MersenneTwister(rng_seed)
    noise_seed = rand(reference_rng, UInt64)
    seeded_prob = NoiseProblem(W, tspan; seed = noise_seed, rng)
    reference = solve(seeded_prob; dt = 0.1)
    @test rand(copy(rng), UInt64) == rand(MersenneTwister(rng_seed), UInt64)

    prob = NoiseProblem(W, tspan; rng)
    from_problem = solve(prob; dt = 0.1)
    @test from_problem.W == reference.W
    @test from_problem.Z == reference.Z
    @test rand(copy(rng), UInt64) == rand(reference_rng, UInt64)

    from_solve = solve(prob; dt = 0.1, rng = MersenneTwister(rng_seed))
    @test from_solve.W == reference.W
    @test solve(NoiseProblem(W, tspan); dt = 0.1, rng = MersenneTwister(rng_seed)).W ==
        reference.W

    W_fixed = RealWienerProcess(0.0, 0.0, 1.0; rng = Xoshiro(17), reseed = false)
    fixed_prob = NoiseProblem(W_fixed, tspan)
    @test solve(fixed_prob; dt = 0.1, rng).W == solve(fixed_prob; dt = 0.1).W
end
