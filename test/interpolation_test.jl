@testset "Noise Interpolation Test" begin
    using DiffEqNoiseProcess

    W = WienerProcess(0.0, 0.0, 0.0)

    dt = 0.1
    calculate_step!(W, dt, nothing, nothing)

    for i in 1:10
        accept_step!(W, dt, nothing, nothing)
    end

    dt = dt / 100
    for t in dt:dt:(1 - dt)
        W(t)
    end

    dt = dt / 100
    for t in dt:dt:(1 - dt)
        W(t)
    end
end

# `interpolate!` must sample W and Z from the process conditioned on the saved values
# on both sides of `t`. Each case is mapped to a Gaussian by `transform`, whose exact
# conditional mean and variance given X(tl) = a and X(tl + h) = b, at tl + s, are:
#   Wiener: a + (b - a)s/h and s(h - s)/h
#   GBM:    the same for log(X), with the variance scaled by σ²
#   OU:     μ + ((a - μ)sinh(Θ(h - s)) + (b - μ)sinh(Θs))/sinh(Θh) and
#           σ²sinh(Θs)sinh(Θ(h - s))/(Θsinh(Θh))
@testset "Interpolated W and Z follow the conditional distribution" begin
    using DiffEqNoiseProcess, Random, Statistics, Test

    Θ, μ, σ = 1.5, 0.25, 0.4
    wiener_moments(a, b, s, h) = (a + (b - a) * s / h, s * (h - s) / h)
    function gbm_moments(a, b, s, h)
        m, v = wiener_moments(log(a), log(b), s, h)
        return m, σ^2 * v
    end
    function ou_moments(a, b, s, h)
        m = μ + ((a - μ) * sinh(Θ * (h - s)) + (b - μ) * sinh(Θ * s)) / sinh(Θ * h)
        return m, σ^2 * sinh(Θ * s) * sinh(Θ * (h - s)) / (Θ * sinh(Θ * h))
    end

    # The bracketing values differ between W and Z and between the two intervals, so
    # reading the wrong array or the wrong interval shifts the mean.
    ts = [0.0, 1.0, 2.5]
    Ws = [5.0, 7.0, 4.0]
    Zs = [3.0, 8.0, 6.0]
    n = 20_000

    # Five standard errors of the sample mean and variance of n Gaussian draws.
    function check_moments(draws, (m, v))
        @test mean(draws) ≈ m atol = 5 * sqrt(v / n)
        @test var(draws) ≈ v atol = 5 * v * sqrt(2 / (n - 1))
    end

    kwargs = (; save_everystep = false) # keep the bracket fixed between draws
    cases = [
        (
            "Wiener", identity, wiener_moments, (false, true),
            (x, rng) -> WienerProcess(0.0, x, x; rng, kwargs...),
            (x, rng) -> WienerProcess!(0.0, x, x; rng, kwargs...),
        ),
        (
            "GBM", log, gbm_moments, (false, true),
            (x, rng) -> GeometricBrownianMotionProcess(μ, σ, 0.0, x, x; rng, kwargs...),
            (x, rng) -> GeometricBrownianMotionProcess!(μ, σ, 0.0, x, x; rng, kwargs...),
        ),
        (
            "OU", identity, ou_moments, (false,),
            (x, rng) -> OrnsteinUhlenbeckProcess(Θ, μ, σ, 0.0, x, x; rng, kwargs...),
            (x, rng) -> OrnsteinUhlenbeckProcess!(Θ, μ, σ, 0.0, x, x; rng, kwargs...),
        ),
    ]
    forms = [("scalar", false, identity), ("vector", false, x -> [x, x]), ("in-place", true, x -> [x, x])]

    for (name, transform, moments, directions, oop, iip) in cases,
            (form, inplace, wrap) in forms, reverse in directions, i in 1:2

        @testset "$name $form reverse=$reverse interval $i" begin
            W = (inplace ? iip : oop)(wrap(1.0), Xoshiro(100))
            W.dt = 1.0
            copyto!(resize!(W.t, 3), ts)
            copyto!(resize!(W.W, 3), wrap.(Ws))
            copyto!(resize!(W.Z, 3), wrap.(Zs))

            s, h = 0.3, ts[i + 1] - ts[i]
            draws = map(1:n) do _
                w, z = DiffEqNoiseProcess.interpolate!(
                    W, nothing, nothing, ts[i] + s; reverse
                )
                transform(last(w)), transform(last(z))
            end
            check_moments(first.(draws), moments(Ws[i], Ws[i + 1], s, h))
            check_moments(last.(draws), moments(Zs[i], Zs[i + 1], s, h))
        end
    end
end
