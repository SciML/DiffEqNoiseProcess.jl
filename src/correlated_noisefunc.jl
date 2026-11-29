struct CorrelatedWienerDist{iip, F} <: Function
    factor::F
end

function (dist::CorrelatedWienerDist{false})(dW, W, dt, u, p, t, rng)
    if dW isa AbstractArray
        return dist.factor * sqrt.(abs(dt)) * wiener_randn(rng, dW)
    else
        return dist.factor * sqrt.(abs(dt)) * wiener_randn(rng, typeof(dW))
    end
end

function (dist::CorrelatedWienerDist{true})(rand_vec, W, dt, u, p, t, rng)
    # Copies can share the factor across threads, so keep scratch storage local.
    b = Vector{eltype(rand_vec)}(undef, length(rand_vec))
    wiener_randn!(rng, b)
    b .*= sqrt.(abs(dt))
    return mul!(rand_vec, dist.factor, b)
end

function check_correlated_remake_prototypes(dist::CorrelatedWienerDist{iip}, W0, Z0) where {iip}
    rows, columns = size(dist.factor)
    rows == columns || throw(DimensionMismatch("the retained covariance factor must be square"))
    for (name, prototype) in ((:W0, W0), (:Z0, Z0))
        name === :Z0 && prototype === nothing && continue
        if !(prototype isa AbstractVecOrMat && size(prototype, 1) == rows && (!iip || size(prototype, 2) == 1))
            shape = iip ? "a vector or single-column matrix with $rows rows" : "a vector or matrix with $rows rows"
            throw(DimensionMismatch("$name must be $shape for the retained covariance factor"))
        end
    end
    return nothing
end

function construct_correlated_noisefunc(Γ)
    γ = svd(Γ)
    A = γ.U * Diagonal(sqrt.(γ.S))
    dist = CorrelatedWienerDist{false, typeof(A)}(A)
    bridge = function (dW, W, W0, Wh, q, h, u, p, t, rng)
        error("Bridging distribution is unknown. Cannot use adapativity")
    end
    return dist, bridge
end

"""
    CorrelatedWienerProcess(Γ, t0, W0, Z0 = nothing; rng = Random.default_rng())

Construct an out-of-place Wiener process with constant covariance matrix `Γ`.
The covariance is factored once and applied to independent normal increments.

```julia
Γ = [1.0 0.2; 0.2 1.0]
W = CorrelatedWienerProcess(Γ, 0.0, zeros(2))
```

# Arguments
- `Γ`: Square, positive-semidefinite covariance matrix.
- `t0`: Initial time.
- `W0`: Initial process value and prototype; its length must match `Γ`.
- `Z0`: Optional auxiliary process value.

# Keywords
- `rng`: Random number generator used for increments.

# Returns
A `NoiseProcess` with `isinplace(W) == false`.
"""
function CorrelatedWienerProcess(
        Γ, t0, W0, Z0 = nothing;
        rng = Random.default_rng()
    )
    return NoiseProcess{false}(
        t0, W0, Z0, construct_correlated_noisefunc(Γ)..., rswm = RSWM(),
        rng = rng, covariance = Γ
    )
end

function construct_correlated_noisefunc!(Γ)
    γ = svd(Γ)
    A = γ.U * Diagonal(sqrt.(γ.S))
    dist = CorrelatedWienerDist{true, typeof(A)}(A)
    bridge = function (rand_vec, W, W0, Wh, q, h, u, p, t, rng)
        error("Bridging distribution is unknown. Cannot use adapativity")
    end
    return dist, bridge
end

"""
    CorrelatedWienerProcess!(Γ, t0, W0, Z0 = nothing; rng = Random.default_rng())

Construct the in-place variant of [`CorrelatedWienerProcess`](@ref). It uses
the same constant covariance model and writes increments into `W0`-shaped
storage.

```julia
Γ = [1.0 0.2; 0.2 1.0]
W = CorrelatedWienerProcess!(Γ, 0.0, zeros(2))
calculate_step!(W, 0.01, nothing, nothing)
```

# Arguments
- `Γ`: Square, positive-semidefinite covariance matrix.
- `t0`: Initial time.
- `W0`: Initial process value and storage prototype.
- `Z0`: Optional auxiliary process value.

# Keywords
- `rng`: Random number generator used for increments.

# Returns
A `NoiseProcess` with `isinplace(W) == true`.
"""
function CorrelatedWienerProcess!(
        Γ, t0, W0, Z0 = nothing;
        rng = Random.default_rng()
    )
    return NoiseProcess{true}(
        t0, W0, Z0, construct_correlated_noisefunc!(Γ)...,
        rswm = RSWM(), rng = rng, covariance = Γ
    )
end
