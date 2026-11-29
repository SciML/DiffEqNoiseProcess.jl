DiffEqBase.has_reinit(i::NoiseProcessType) = true
function DiffEqBase.reinit!(
        W::Union{NoiseProcess, NoiseApproximation}, dt;
        t0 = W.t[1],
        erase_sol = true,
        setup_next = false
    )
    if erase_sol
        resize!(W.t, 1)
        resize!(W.W, 1)
        if W.Z !== nothing
            resize!(W.Z, 1)
        end
    end

    if W isa NoiseApproximation
        reinit!(W.source1)
        if W.source2 !== nothing
            reinit!(W.source2)
        end
    elseif W isa NoiseProcess
        ResettableStacks.reset!(W.S₁)
        while length(W.S₁) < length(W.reinitS₁)
            increment = W.reinitS₁.data[W.S₁.cur + 1]
            # In-place steps mutate the increments in S₁.
            push!(W.S₁, isinplace(W) ? deepcopy(increment) : increment)
        end
        ResettableStacks.reset!(W.S₂)
    end

    # Back to noise' starting state
    W.curt = first(W.t)

    if isinplace(W)
        W.curW .= first(W.W)
        if W.Z !== nothing
            W.curZ .= first(W.Z)
        end
    else
        W.curW = first(W.W)
        if W.Z !== nothing
            W.curZ = first(W.Z)
        end
    end

    if W.curt != t0
        # jump to prob's initial state if different from noise's
        W.dt = t0 - W.curt
        setup_next_step!(W, nothing, nothing)
        accept_step!(W, dt, nothing, nothing, false)
    end

    # prepare for actual first step
    W.dt = dt

    setup_next && setup_next_step!(W, nothing, nothing)

    return nothing
end

function DiffEqBase.reinit!(
        W::VirtualBrownianTree, dt;
        t0 = W.t[1],
        erase_sol = false,
        setup_next = true
    )

    # Back to noise's starting state
    W.curt = first(W.t)

    if isinplace(W)
        W.curW .= first(W.W)
        if W.Z !== nothing
            W.curZ .= first(W.Z)
        end
    else
        W.curW = first(W.W)
        if W.Z !== nothing
            W.curZ = first(W.Z)
        end
    end

    if W.curt != t0
        # jump to prob's initial state if different from noise's
        W.dt = t0 - W.curt
        setup_next_step!(W, nothing, nothing)
        accept_step!(W, dt, nothing, nothing, false)
    end

    # prepare for actual first step
    W.dt = dt
    setup_next && setup_next_step!(W, nothing, nothing)
    return nothing
end

function DiffEqBase.reinit!(
        W::NoiseGrid, dt;
        t0 = W.t[1],
        erase_sol = true,
        setup_next = false
    )
    W.curt = t0
    W.dt = dt
    if t0 == W.t[1]
        idx = 1
    else
        tdir = sign(W.t[2] - W.t[1])
        @inbounds idx = searchsortedfirst(
            W.t, t0 - tdir * 10eps(typeof(t0)),
            rev = tdir < 0
        )
        # (tdir < 0) && (idx -= one(idx))
    end

    if isinplace(W)
        W.curW .= W.W[idx]
        if W.Z !== nothing
            W.curZ .= W.Z[idx]
        end
    else
        W.curW = W.W[idx]
        if W.Z !== nothing
            W.curZ = W.Z[idx]
        end
    end
    W.step_setup = true
    setup_next && setup_next_step!(W, nothing, nothing)
    return nothing
end

function DiffEqBase.reinit!(
        W::Union{SimpleNoiseProcess, BoxWedgeTail}, dt;
        t0 = W.t[1],
        erase_sol = true,
        setup_next = false
    )
    W.curt = t0
    W.dt = dt

    setup_next && setup_next_step!(W, nothing, nothing)
    return nothing
end

function DiffEqBase.reinit!(
        W::NoiseFunction, dt;
        t0 = W.t0,
        erase_sol = true,
        setup_next = false
    )
    W.curt = t0
    W.dt = dt

    if isinplace(W)
        W.curW .= first(W(t0))
        W.dW .= W.curW
        if W.Z !== nothing
            W.curZ .= last(W(t0))
            W.dZ .= W.curZ
        end
    else
        W.curW = first(W(t0))
        W.dW = W.curW
        if W.Z !== nothing
            W.curZ = last(W(t0))
            W.dZ = W.curZ
        end
    end

    return nothing
end

function DiffEqBase.reinit!(
        W::NoiseTransport, dt;
        t0 = W.t0,
        erase_sol = true,
        setup_next = false
    )
    W.curt = t0
    W.dt = dt

    if W.rv isa AbstractArray
        W.RV(W.rng, W.rv)
    else
        W.rv = W.RV(W.rng)
    end

    if isinplace(W)
        W.curW .= first(W(t0))
        W.dW .= W.curW
        if W.Z !== nothing
            W.curZ .= last(W(t0))
            W.dZ .= W.curZ
        end
    else
        W.curW = first(W(t0))
        W.dW = W.curW
        if W.Z !== nothing
            W.curZ = last(W(t0))
            W.dZ = W.curZ
        end
    end

    return nothing
end

function DiffEqBase.reinit!(
        W::NoiseWrapper, dt;
        t0 = W.t[1],
        erase_sol = true,
        setup_next = false
    )
    W.curt = t0
    W.dt = dt

    if isinplace(W)
        W.curW .= W.W[1]
        W.dW .= W.curW
        if W.Z !== nothing
            W.curZ .= W.Z[1]
            W.dZ .= W.curZ
        end
    else
        W.curW = W.W[1]
        W.dW = W.curW
        if W.Z !== nothing
            W.curZ = W.Z[1]
            W.dZ = W.curZ
        end
    end

    return nothing
end

function Base.reverse(W::NoiseGrid)
    if W.Z === nothing
        return NoiseGrid(reverse(W.t), reverse(W.W))
    else
        return NoiseGrid(reverse(W.t), reverse(W.W), reverse(W.Z))
    end
end

function Base.reverse(
        W::Union{
            NoiseProcess, SimpleNoiseProcess, NoiseWrapper, NoiseFunction, NoiseTransport,
            NoiseApproximation, BoxWedgeTail,
        }
    )
    W.save_everystep = false
    return NoiseWrapper(W, reverse = true)
end
Base.reverse(W::VirtualBrownianTree) = W

for WType in (SimpleNoiseProcess, NoiseFunction, NoiseTransport, VirtualBrownianTree, BoxWedgeTail),
        PType in (NoiseApproximation, NoiseGrid)
    @eval function interpolate!(W::$WType, u, p::$PType, t)
        return invoke(interpolate!, Tuple{$WType, Any, Any, Any}, W, u, p, t)
    end
end

for WType in (NoiseProcess, NoiseWrapper), PType in (NoiseApproximation, NoiseGrid)
    @eval function interpolate!(W::$WType, u, p::$PType, t; reverse = false)
        return invoke(interpolate!, Tuple{$WType, Any, Any, Any}, W, u, p, t; reverse)
    end
end

"""
    remake(np::NoiseProcess; rng, t0, W0, Z0, save_everystep, reset, reseed)

Clone a noise process with independent stepping state. Supplying any of `t0`,
`W0`, or `Z0` starts a fresh trajectory. Omitted initial values come from the
source's first saved point. A conditioned process can restart at its original
initial values. Construct a new bridge to change those values.

Omitting `rng` or supplying the source's RNG copies its state. A distinct
supplied RNG is retained by reference, so remakes given the same instance share
its stream. A supplied `TaskLocalRNG` is copied.
"""
function remake(np::NoiseProcess; rng = np.rng, kwargs...)
    initial_keys = (:t0, :W0, :Z0)
    option_keys = (:save_everystep, :reset, :reseed)
    for name in keys(kwargs)
        if !(name in initial_keys || name in option_keys)
            throw(ArgumentError("unsupported NoiseProcess remake keyword: $name"))
        end
    end

    if any(key -> haskey(kwargs, key), initial_keys)
        original = (first(np.t), first(np.W), np.Z === nothing ? nothing : first(np.Z))
        initial = map((key, value) -> get(kwargs, key, value), initial_keys, original)
        conditioned = !isempty(np.reinitS₁)
        if conditioned && (typeof(initial) !== typeof(original) || !isequal(initial, original))
            throw(ArgumentError("cannot change the initial conditions of a conditioned NoiseProcess; construct a new bridge instead"))
        end

        if np.dist isa CorrelatedWienerDist
            check_correlated_remake_prototypes(np.dist, initial[2], initial[3])
        end

        # Preserve aliases between the distribution, bridge, and cache.
        dist, bridge, covariance, rswm, cache, saved_rng = deepcopy(
            (
                np.dist, np.bridge, np.covariance, np.rswm, np.cache,
                rng === np.rng ? rng : nothing,
            )
        )
        result = NoiseProcess{isinplace(np)}(
            initial..., dist, bridge;
            covariance, rswm, cache, rng = rng === np.rng ? saved_rng : rng,
            np.save_everystep, np.reset, np.reseed, np.continuous
        )
        if conditioned
            result.reinitS₁ = deepcopy(np.reinitS₁)
            result.S₁ = deepcopy(result.reinitS₁)
        end
    else
        result = deepcopy(np)
        if rng !== np.rng
            result = remake_noise_rng(result, rng)
        end
    end

    for name in option_keys
        haskey(kwargs, name) && setfield!(result, name, kwargs[name])
    end
    return result
end

function remake_noise_rng(
        np::NoiseProcess{T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C},
        rng
    ) where {T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C}
    rng = rng isa Random.TaskLocalRNG ? copy(rng) : rng
    fields = map(name -> name === :rng ? rng : getfield(np, name), fieldnames(typeof(np)))
    return NoiseProcess{T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C, typeof(rng)}(fields...)
end
