"""
    cpp_bridge(dW, cpp, W, W0, Wh, q, h, u, p, t, rng)

Generate compound Poisson process bridge interpolation between two points.

Uses binomial thinning to distribute jumps appropriately between endpoints.

# Arguments
- `dW`: Noise increment container
- `cpp`: CompoundPoissonProcess parameters
- `W`: Current noise process state
- `W0`: Starting value
- `Wh`: Jump count difference (must be integer)
- `q`: Interpolation parameter (0 to 1)
- `h`: Total time interval
- `u`, `p`, `t`: State, parameters, and time (for compatibility)
- `rng`: Random number generator

# Returns
Number of jumps distributed according to binomial thinning
"""
function cpp_bridge(dW, cpp, W, W0, Wh, q, h, u, p, t, rng)
    return rand.(rng, Distributions.Binomial.(Int.(Wh), float.(q)))
end
"""
    cpp_bridge!(rand_vec, cpp, W, W0, Wh, q, h, u, p, t, rng)

In-place version of `cpp_bridge`.

# Effects
Modifies rand_vec to contain binomially distributed jump counts
"""
function cpp_bridge!(rand_vec, cpp, W, W0, Wh, q, h, u, p, t, rng)
    return rand_vec .= rand.(rng, Distributions.Binomial.(Int.(Wh), float.(q)))
end

"""
    CompoundPoissonProcess{R, CR}

A compound Poisson process for modeling jump processes.

The process has jumps that occur according to a Poisson process with given rate,
and jump sizes determined by a specified distribution.

# Fields
- `rate`: Jump rate function or constant (λ parameter)
- `currate`: Current rate value (cached for efficiency)
- `computerates`: Whether to recompute rates at each step

# Constructor
```julia
CompoundPoissonProcess(rate, t0, W0; computerates = true, rswm = RSWM(adaptivealg = :RSwM0), kwargs...)
```

# Keyword Arguments
- `computerates`: If `true`, recompute rates at each step (for state-dependent rates)
- `rswm`: RSWM algorithm configuration. Defaults to `:RSwM0` (no memory) which is appropriate
  for state-dependent rates. Use `RSWM(adaptivealg = :RSwM3)` for constant-rate processes
  if memory reuse is desired.

# Why `:RSwM0` is the Default
For tau-leaping with state-dependent rates, the rate λ is approximated as constant over each
step. When a step is rejected, storing the "future" portion doesn't make sense because you
don't know the correct λ anyway - it's always an approximation. Recalculating fresh is more
appropriate for this use case than reusing values generated with the wrong rate.

# Examples
```julia
# Constant rate
proc = CompoundPoissonProcess(2.0, 0.0, 0.0)

# State-dependent rate (default RSwM0 is appropriate)
rate_func(u, p, t) = 1.0 + 0.5*sin(t)
proc = CompoundPoissonProcess(rate_func, 0.0, 0.0)

# Constant rate with memory reuse (optional optimization)
proc = CompoundPoissonProcess(2.0, 0.0, 0.0; rswm = RSWM(adaptivealg = :RSwM3))
```

# References
https://www.math.wisc.edu/~anderson/papers/AndPostleap.pdf
Incorporating postleap checks in tau-leaping
J. Chem. Phys. 128, 054103 (2008); https://doi.org/10.1063/1.2819665
"""
mutable struct CompoundPoissonProcess{R, CR}
    rate::R
    currate::CR
    computerates::Bool
    function CompoundPoissonProcess(
            rate, t0, W0; computerates = true,
            rswm = RSWM(adaptivealg = :RSwM0), kwargs...
        )
        cpp = new{typeof(rate), typeof(W0)}(rate, W0, computerates)
        return NoiseProcess{false}(
            t0, W0, nothing, cpp,
            (
                dW, W, W0, Wh, q, h, u, p, t,
                rng,
            ) -> cpp_bridge(
                dW, cpp, W,
                W0, Wh, q, h,
                u, p, t, rng
            );
            continuous = false, cache = cpp, rswm = rswm, kwargs...
        )
    end
end
"""
    (P::CompoundPoissonProcess)(dW, W, dt, u, p, t, rng)

Generate compound Poisson process increments.

Samples from a Poisson distribution with rate λ*dt to determine the number
of jumps in the time interval dt.

# Arguments
- `dW`: Noise increment container
- `W`: Current noise process state
- `dt`: Time step
- `u`: Current state (for state-dependent rates)
- `p`: Parameters
- `t`: Current time
- `rng`: Random number generator

# Returns
Number of jumps in the interval dt
"""
function (P::CompoundPoissonProcess)(dW, W, dt, u, p, t, rng)
    P.computerates && (P.currate = P.rate(u, p, t))
    return PoissonRandom.pois_rand.(rng, dt .* P.currate)
end

"""
    CompoundPoissonProcess!{R, CR}

In-place version of CompoundPoissonProcess.

See `CompoundPoissonProcess` for details.

# Constructor
```julia
CompoundPoissonProcess!(rate, t0, W0; computerates = true, rswm = RSWM(adaptivealg = :RSwM0), kwargs...)
```

# Keyword Arguments
- `computerates`: If `true`, recompute rates at each step (for state-dependent rates)
- `rswm`: RSWM algorithm configuration. Defaults to `:RSwM0` (no memory) which is appropriate
  for state-dependent rates.
"""
struct CompoundPoissonProcess!{R, CR}
    rate::R
    currate::CR
    computerates::Bool
    function CompoundPoissonProcess!{R, CR}(rate, currate, computerates) where {R, CR}
        return new{R, CR}(rate, currate, computerates)
    end
    function CompoundPoissonProcess!(
            rate, t0, W0; computerates = true,
            rswm = RSWM(adaptivealg = :RSwM0), kwargs...
        )
        cpp = CompoundPoissonProcess!{typeof(rate), typeof(W0)}(rate, copy(W0), computerates)
        return NoiseProcess{true}(
            t0, W0, nothing, cpp,
            (
                rand_vec, W, W0, Wh, q, h, u, p, t,
                rng,
            ) -> cpp_bridge!(
                rand_vec,
                W.dist, W,
                W0, Wh,
                q, h, u,
                p, t,
                rng
            );
            continuous = false, cache = cpp, rswm = rswm, kwargs...
        )
    end
end
"""
    (P::CompoundPoissonProcess!)(rand_vec, W, dt, u, p, t, rng)

Generate compound Poisson process increments in-place.

This is the in-place version that modifies the provided array.

# Arguments
- `rand_vec`: Array to fill with jump counts
- `W`: Current noise process state
- `dt`: Time step
- `u`: Current state (for state-dependent rates)
- `p`: Parameters
- `t`: Current time
- `rng`: Random number generator

# Effects
Modifies rand_vec to contain Poisson-distributed jump counts
"""
function (P::CompoundPoissonProcess!)(rand_vec, W, dt, u, p, t, rng)
    P.computerates && P.rate(P.currate, u, p, t)
    return @. rand_vec = PoissonRandom.pois_rand(rng, dt * P.currate)
end
