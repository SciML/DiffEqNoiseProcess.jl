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
            push!(W.S₁, W.reinitS₁.data[W.S₁.cur + 1])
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

function Base.similar(np::NoiseProcess, ::Type{NoiseProcess} = NoiseProcess)
    NoiseProcess{isinplace(np)}(0.0, 0.0, np.Z isa AbstractVector ? np.Z[1] : np.Z, np.dist,
                                np.bridge;
                                rswm = np.rswm, save_everystep = np.save_everystep,
                                rng = deepcopy(np.rng),
                                reset = np.reset, reseed = np.reseed,
                                continuous = np.continuous,
                                cache = np.cache)
end

function SciMLBase.remake(np::NoiseProcess; kwargs...)
    np_new = copy(np)
    inits = (t0 = :t, W0 = :W, Z0 = :Z)
    for kwarg in kwargs
        if first(kwarg) in keys(inits)
            setfield!(np_new, inits[first(kwarg)], [second(kwarg)])
        else
            setfield!(np_new, kwarg...)
        end
    end
    np_new
end
