@testset "GeometricBM" begin
    using DiffEqNoiseProcess, DiffEqBase, Test, Statistics

    μ = 1.0
    σ = 2.0

    W = GeometricBrownianMotionProcess(μ, σ, 0.0, 1.0, 1.0)
    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)
    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    W = GeometricBrownianMotionProcess(μ, σ, 0.0, 1.0, 1.0)
    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)

    W = GeometricBrownianMotionProcess(μ, σ, 0 // 1, 1.0, 1.0)
    prob_rational = NoiseProblem(W, (0, 1))
    dt = 1 // 10
    sol = solve(prob_rational; dt = dt)

    dt = dt / 100
    for t in dt:dt:(1 - dt)
        sol(t)
    end

    t = 1.0
    u0 = 1.0
    expected_mean = u0 * exp(μ * t)
    expected_variance = u0^2 * exp(2μ * t) * (exp(σ^2 * t) - 1)
    ensemble_prob = EnsembleProblem(prob; output_func = (sol, ctx) -> (sol.u[end], false))
    sol = solve(ensemble_prob; dt = 0.1, trajectories = 40000)
    @test abs(mean(sol) - expected_mean) < 0.4
    #abs(var(sol) - expected_variance) < 0.4 # Converges slowly

    W = GeometricBrownianMotionProcess!(μ, σ, 0.0, ones(2), ones(2))
    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)
end

@testset "GeometricBM exact moments" begin
    using DiffEqNoiseProcess, Test, Statistics, Random

    x0 = 5.0
    T = 1.0
    N = 100_000

    # X_T is lognormal. The bounds are 5 Monte Carlo standard errors, where the
    # standard error of the sample variance is var * sqrt((excess kurtosis + 2) / N).
    function test_moments(X, μ, σ)
        w = exp(σ^2 * T)
        exact_mean = x0 * exp(μ * T)
        exact_var = exact_mean^2 * (w - 1)
        excess_kurtosis = w^4 + 2w^3 + 3w^2 - 6
        @test abs(mean(X) - exact_mean) < 5 * sqrt(exact_var / N)
        @test abs(var(X) - exact_var) < 5 * exact_var * sqrt((excess_kurtosis + 2) / N)
    end

    function final_value(process, μ, σ, u0, rng)
        W = process(μ, σ, 0.0, u0; rng = rng)
        calculate_step!(W, T / 2, nothing, nothing)
        accept_step!(W, T / 2, nothing, nothing)
        accept_step!(W, T / 2, nothing, nothing)
        return W.curW
    end

    @testset "in place, scalar parameters" begin
        X = final_value(GeometricBrownianMotionProcess!, 0.25, 0.4, fill(x0, N), Xoshiro(100))
        test_moments(X, 0.25, 0.4)
    end

    @testset "in place, vector parameters" begin
        μ = repeat([0.25, -0.5], inner = N)
        σ = repeat([0.4, 0.8], inner = N)
        X = final_value(GeometricBrownianMotionProcess!, μ, σ, fill(x0, 2N), Xoshiro(100))
        test_moments(X[1:N], 0.25, 0.4)
        test_moments(X[(N + 1):end], -0.5, 0.8)
    end

    @testset "out of place, scalar state" begin
        X = [final_value(GeometricBrownianMotionProcess, 0.25, 0.4, x0, Xoshiro(i)) for i in 1:N]
        test_moments(X, 0.25, 0.4)
    end
end
