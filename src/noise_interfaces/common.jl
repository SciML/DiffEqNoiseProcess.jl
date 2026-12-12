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
            index = W.S₁.cur + 1
            checkpoint = W.reinitS₁.data[index]
            if !isinplace(W)
                push!(W.S₁, checkpoint)
            elseif index <= length(W.S₁.data) && can_reuse_bridge_slot(W.S₁.data[index], checkpoint)
                ResettableStacks.copyat_or_push!(W.S₁, checkpoint)
            else
                push!(W.S₁, deepcopy(checkpoint))
            end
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

function can_reuse_bridge_slot(active, checkpoint)
    _, active_W, active_Z = active
    _, checkpoint_W, checkpoint_Z = checkpoint
    return active_W !== checkpoint_W && axes(active_W) == axes(checkpoint_W) &&
        (
        checkpoint_Z === nothing ||
            (active_Z !== checkpoint_Z && axes(active_Z) == axes(checkpoint_Z))
    )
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
source's first saved point. The type of `t0` determines the time and step-size
storage type. It must be able to represent the step size you intend to use.
Distributions and callbacks are deep-copied and must support `deepcopy`.

A conditioned process can restart at its original initial values. Construct a
new bridge to change those values. Ornstein–Uhlenbeck and geometric Brownian
remakes reject the `Z0` keyword because auxiliary increments use the primary
state. A compound Poisson remake can resize the rate buffer of an in-place
process that recomputes its rates. The rate callback must support the new buffer.
Other compound Poisson remakes keep the rate buffer's axes, and any auxiliary
prototype must match the primary prototype.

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

    rng = rng === np.rng || rng isa Random.TaskLocalRNG ? copy(rng) : rng
    if any(key -> haskey(kwargs, key), initial_keys)
        original = (first(np.t), first(np.W), np.Z === nothing ? nothing : first(np.Z))
        initial = map((key, value) -> get(kwargs, key, value), initial_keys, original)
        check_remake_auxiliary_override(np.dist, kwargs, initial, original)
        conditioned = !isempty(np.reinitS₁)
        if conditioned && (typeof(initial) !== typeof(original) || !isequal(initial, original))
            throw(ArgumentError("cannot change the initial conditions of a conditioned NoiseProcess; construct a new bridge instead"))
        end

        W0, Z0 = initial[2], initial[3]
        if isinplace(np)
            for (name, prototype) in ((:W0, W0), (:Z0, Z0))
                if prototype isa Union{Number, SArray, AbstractRange}
                    throw(ArgumentError("$name must support mutation for an in-place NoiseProcess"))
                end
            end
        end
        check_remake_prototypes(np.dist, W0, Z0)

        dist, cache = np.dist, np.cache
        if dist isa CompoundPoissonProcess! && dist.computerates && axes(dist.currate) != axes(W0)
            rates = copyto!(similar(W0, eltype(dist.currate), axes(W0)), W0)
            rebuilt = CompoundPoissonProcess!{typeof(dist.rate), typeof(rates)}(dist.rate, rates, true)
            cache = cache === dist ? rebuilt : cache
            dist = rebuilt
        end
        result = NoiseProcess{isinplace(np)}(
            initial..., dist, np.bridge;
            np.covariance, np.rswm, cache, rng,
            np.save_everystep, np.reset, np.reseed, np.continuous
        )
        result.dist, result.bridge, result.covariance, result.rswm, result.cache =
            deepcopy_remake_state((dist, np.bridge, np.covariance, np.rswm, cache), np, result)
        if conditioned
            result.reinitS₁ = deepcopy(np.reinitS₁)
            result.S₁ = deepcopy(result.reinitS₁)
        end
    else
        result = clone_noise_process(np, rng)
    end

    for name in option_keys
        haskey(kwargs, name) && setfield!(result, name, kwargs[name])
    end
    return result
end

function clone_noise_process(
        np::NoiseProcess{T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C},
        rng
    ) where {T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C}
    names = fieldnames(typeof(np))
    fields = map(name -> name === :rng ? rng : getfield(np, name), names)
    result = NoiseProcess{T, N, Tt, T2, T3, ZType, F, F2, CovType, iip, S1, S2, RSWM, C, typeof(rng)}(fields...)
    state = map((name, field) -> name === :rng ? nothing : field, names, fields)
    state = deepcopy_remake_state(state, np, result)
    for (name, value) in zip(names, state)
        name === :rng || setfield!(result, name, value)
    end
    return result
end

function deepcopy_remake_state(state, source, result)
    # Redirect captured references to the new process and its RNG before copying the graph.
    copies = IdDict{Any, Any}(source => result, source.rng => result.rng)
    try
        return Base.deepcopy_internal(state, copies)
    catch err
        if err isa TypeError
            if err.expected === typeof(source.rng) && err.got === result.rng
                throw(ArgumentError("cannot change the RNG type when the source RNG is captured by the noise process"))
            elseif err.expected === typeof(source) && err.got === result
                throw(ArgumentError("cannot change the NoiseProcess type when its state captures the source process"))
            end
        end
        rethrow()
    end
end

check_remake_auxiliary_override(dist, kwargs, initial, original) = nothing

function check_remake_auxiliary_override(
        ::Union{OrnsteinUhlenbeck, OrnsteinUhlenbeck!, GeometricBrownianMotion, GeometricBrownianMotion!},
        kwargs, initial, original
    )
    if haskey(kwargs, :Z0)
        throw(ArgumentError("cannot override Z0 for Ornstein–Uhlenbeck or geometric Brownian noise because auxiliary increments use the primary state"))
    end
    _, W0, Z0 = initial
    if Z0 !== nothing && !isequal(W0, Z0) && !isequal(W0, original[2])
        throw(ArgumentError("an Ornstein–Uhlenbeck or geometric Brownian remake cannot introduce initial values with Z0 different from W0 because auxiliary increments use the primary state"))
    end
    return nothing
end

check_remake_prototypes(dist, W0, Z0) = nothing

function check_remake_prototypes(dist::Union{CompoundPoissonProcess, CompoundPoissonProcess!}, W0, Z0)
    if Z0 !== nothing && axes(Z0) != axes(W0)
        throw(DimensionMismatch("Z0 must match the axes of W0 for a compound Poisson process"))
    end
    if !(dist isa CompoundPoissonProcess! && dist.computerates) && axes(W0) != axes(dist.currate)
        throw(DimensionMismatch("W0 must match the retained compound Poisson rate axes"))
    end
    return nothing
end

function check_remake_prototypes(dist::GeometricBrownianMotion, W0, Z0)
    if !(W0 isa Number && (Z0 === nothing || Z0 isa Number))
        throw(ArgumentError("out-of-place geometric Brownian motion requires scalar initial values"))
    end
    return nothing
end

function check_remake_broadcast(name, prototype, inputs...)
    target = axes(prototype)
    for input in inputs, (dimension, axis) in pairs(axes(input))
        if dimension > length(target) || (axis != target[dimension] && length(axis) != 1)
            throw(DimensionMismatch("$name cannot accommodate the retained noise parameters or primary prototype"))
        end
    end
    return nothing
end

function check_remake_inplace_axes(name, prototype, inputs...)
    # The in-place samplers use FastBroadcast with fixed axes.
    if !all(input -> isempty(axes(input)) || axes(input) == axes(prototype), inputs)
        throw(DimensionMismatch("$name must match the axes of the retained noise parameters or primary prototype"))
    end
    return nothing
end

function check_remake_prototypes(dist::GeometricBrownianMotion!, W0, Z0)
    check_remake_inplace_axes(:W0, W0, dist.μ, dist.σ)
    Z0 === nothing || check_remake_inplace_axes(:Z0, Z0, W0, dist.μ, dist.σ)
    return nothing
end

function check_remake_prototypes(dist::OrnsteinUhlenbeck!, W0, Z0)
    check_remake_inplace_axes(:W0, W0, dist.Θ, dist.μ, dist.σ)
    Z0 === nothing || check_remake_inplace_axes(:Z0, Z0, W0, dist.Θ, dist.μ, dist.σ)
    return nothing
end

function check_remake_prototypes(dist::OrnsteinUhlenbeck, W0, Z0)
    check_remake_broadcast(:W0, W0, dist.Θ, dist.μ, dist.σ)
    Z0 === nothing || check_remake_broadcast(:Z0, Z0, W0, dist.Θ, dist.μ, dist.σ)
    return nothing
end
