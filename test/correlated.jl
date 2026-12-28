using StaticArrays
@testset "Correlated Wiener Process" begin
    using DiffEqNoiseProcess, DiffEqBase, Test, Statistics

    W_not_correlated = WienerProcess(0.0, zeros(2), zeros(2))
    @test W_not_correlated.covariance == nothing

    # oop
    ρ = 0.3
    Γ = [1 ρ; ρ 1]
    W = CorrelatedWienerProcess(Γ, 0.0, zeros(2), zeros(2))

    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)
    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)

    # inplace
    W = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))

    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)
    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.01)

    output_func = (sol, ctx) -> (sol.dW, false)
    ensemble_prob = EnsembleProblem(prob, output_func = output_func)
    @time sol = Array(solve(ensemble_prob, dt = dt, trajectories = 1_000_000))

    @test zero(mean(sol, dims = 2)[:]) ≈ mean(sol, dims = 2)[:] atol = 1.0e-2
    @test W.covariance ≈ cov(sol, dims = 2) / dt rtol = 1.0e-2

    # with StaticArrays
    Γ = @SMatrix [
        1.0 ρ
        ρ 1.0
    ]
    W = CorrelatedWienerProcess(Γ, 0.0, @SVector(zeros(2)), @SVector(zeros(2)))

    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)
    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    prob = NoiseProblem(W, (0.0, 1.0))
    sol = solve(prob; dt = 0.1)

    @test sol.u[1] isa SArray
    @test sol.u[end] isa SArray
end

@testset "Correlated Wiener increments do not rescale the factor matrix" begin
    using DiffEqNoiseProcess, LinearAlgebra, Random, Test

    n = 50
    Γ = [0.5^abs(i - j) for i in 1:n, j in 1:n]
    W = CorrelatedWienerProcess(Γ, 0.0, zeros(n); rng = Xoshiro(1))
    dt = 0.1

    γ = svd(Γ)
    expected = sqrt(dt) * (γ.U * Diagonal(sqrt.(γ.S)) * randn(copy(W.rng), n))
    calculate_step!(W, dt, nothing, nothing)
    @test W.dW ≈ expected

    step_bytes(W, dt) = @allocated calculate_step!(W, dt, nothing, nothing)
    step_bytes(W, dt)
    @test step_bytes(W, dt) < n^2 * sizeof(Float64)
end
