"""
    save_noise!(W::AbstractNoiseProcess)

Save the current time and noise value to the process history when the concrete
process stores a history. Solver integrations call this after an accepted step.

# Interface rules
- Implementations must be idempotent when the current time is already the last
  saved time.
- Primary and optional auxiliary values must remain aligned with the saved times.
- Function- and transport-based processes may implement this as a no-op because
  they evaluate values lazily.

# Returns
`nothing`.
"""
@inline function save_noise!(W::NoiseProcess)
    if W.t != W.curt
        push!(W.W, copy(W.curW))
        push!(W.t, copy(W.curt))
        if W.Z !== nothing
            push!(W.Z, copy(W.curZ))
        end
    end
    return nothing
end

"""
    accept_step!(W::AbstractNoiseProcess, dt, u, p, setup_next = true)

Commit the pending increment prepared by `calculate_step!` or
`setup_next_step!`. A concrete implementation must advance the current time by
the pending step, update primary and auxiliary values exactly once, and store
the proposed next step `dt`.

# Arguments
- `W`: Noise process being advanced.
- `dt`: Proposed width of the next step; it may differ from the pending width.
- `u`: Current differential-equation state, or `nothing` when unused.
- `p`: Current parameters, or `nothing` when unused.
- `setup_next`: If `true`, prepare the next pending increment before returning.

# Returns
`nothing`.
"""
@inline function accept_step!(W::NoiseProcess, dt, u, p, setup_next = true)
    W.curt += W.dt
    W.iter += 1

    if isinplace(W)
        @.. W.curW += W.dW
        if W.Z !== nothing
            @.. W.curZ += W.dZ
        end
    else
        W.curW += W.dW
        if W.Z !== nothing
            W.curZ += W.dZ
        end
    end

    if W.save_everystep
        push!(W.W, copy(W.curW))
        push!(W.t, copy(W.curt))
        if W.Z !== nothing
            push!(W.Z, copy(W.curZ))
        end
    end

    W.dt = dt #dtpropose
    # Setup next step
    if setup_next
        setup_next_step!(W::NoiseProcess, u, p)
    end
    return nothing
end

"""
    setup_next_step!(W::AbstractNoiseProcess, u, p)

Prepare the pending increment for the process's current `W.dt`.

# Interface rules
The method is called before the first step and after an accepted step. It must
leave a valid pending increment for `calculate_step!`/`accept_step!`, and it must
preserve the distributional contract of the concrete process when adaptive
steps are reused. `NoiseProcess` uses RSwM stacks; function, transport, grid,
and VBT implementations may prepare a value directly.

# Arguments
- `W`: Noise process to prepare.
- `u`: Current differential-equation state, or `nothing` when unused.
- `p`: Current parameters, or `nothing` when unused.

# Returns
`nothing`.
"""
@inline function setup_next_step!(W::NoiseProcess, u, p)
    # RSwM0: No memory - always recalculate fresh noise
    # This is appropriate for state-dependent noise like compound Poisson with variable rates
    if adaptive_alg(W) == :RSwM0
        calculate_step!(W, W.dt, u, p)
        return nothing
    end
    if adaptive_alg(W) == :RSwM3
        ResettableStacks.reset!(W.S₂) #Empty W.S₂
    end
    if adaptive_alg(W) == :RSwM1
        if !isempty(W.S₁)
            L₁, L₂, L₃ = pop!(W.S₁)
            W.dt = L₁
            # copy rather than rebind: the popped tuple still points into the
            # stack's storage, which later pushes reuse
            if isinplace(W)
                copyto!(W.dW, L₂)
                if W.Z !== nothing
                    copyto!(W.dZ, L₃)
                end
            else
                W.dW = L₂
                if W.Z !== nothing
                    W.dZ = L₃
                end
            end
        else # Stack is empty
            calculate_step!(W, W.dt, u, p)
        end
    elseif adaptive_alg(W) == :RSwM2 || adaptive_alg(W) == :RSwM3
        if !isinplace(W)
            dttmp = zero(W.dt)
            W.dW = zero(W.dW)
            if W.Z !== nothing
                W.dZ = zero(W.dZ)
            end
        else
            dttmp = zero(W.dt)
            fill!(W.dW, zero(eltype(W.dW)))
            if W.Z !== nothing
                fill!(W.dZ, zero(eltype(W.dZ)))
            end
        end
        while !isempty(W.S₁)
            L₁, L₂, L₃ = pop!(W.S₁)
            qtmp = (W.dt - dttmp) / L₁
            if qtmp > 1
                dttmp += L₁
                if isinplace(W)
                    @.. W.dW += L₂
                    if W.Z !== nothing
                        @.. W.dZ += L₃
                    end
                else
                    W.dW += L₂
                    if W.Z !== nothing
                        W.dZ += L₃
                    end
                end
                if adaptive_alg(W) == :RSwM3
                    if L₁ > W.rswm.discard_length
                        ResettableStacks.copyat_or_push!(W.S₂, (L₁, L₂, L₃))
                    end
                end
            else #Popped too far
                # Generate numbers to bridge and step perfectly
                dttmp += qtmp * L₁
                if isinplace(W)
                    W.bridge(W.dWtilde, W, W.curW, L₂, qtmp, L₁, u, p, W.curt, W.rng)
                    if W.Z !== nothing
                        W.bridge(W.dZtilde, W, W.curZ, L₃, qtmp, L₁, u, p, W.curt, W.rng)
                    end
                else
                    W.dWtilde = W.bridge(W.dW, W, W.curW, L₂, qtmp, L₁, u, p, W.curt, W.rng)
                    if W.Z !== nothing
                        W.dZtilde = W.bridge(
                            W.dZ, W, W.curZ, L₃, qtmp, L₁, u, p, W.curt,
                            W.rng
                        )
                    end
                end
                if isinplace(W)
                    @.. W.dW += W.dWtilde
                    if W.Z !== nothing
                        @.. W.dZ += W.dZtilde
                    end
                else
                    W.dW += W.dWtilde
                    if W.Z !== nothing
                        W.dZ += W.dZtilde
                    end
                end
                if (1 - qtmp) * L₁ > W.rswm.discard_length
                    if isinplace(W)
                        @.. L₂ -= W.dWtilde
                        if W.Z !== nothing
                            @.. L₃ -= W.dZtilde
                        end
                    else
                        L₂ -= W.dWtilde
                        if W.Z !== nothing
                            L₃ -= W.dZtilde
                        end
                    end
                    if W.Z == nothing
                        ResettableStacks.copyat_or_push!(
                            W.S₁, ((1 - qtmp) * L₁, L₂, nothing)
                        )
                    else
                        ResettableStacks.copyat_or_push!(
                            W.S₁, ((1 - qtmp) * L₁, L₂, L₃)
                        )
                    end
                    if length(W.S₁) > W.maxstacksize
                        W.maxstacksize = length(W.S₁)
                    end
                end
                # S₂ must decompose the whole step regardless of whether the
                # right-hand remainder was large enough to keep on S₁.
                if adaptive_alg(W) == :RSwM3 && qtmp * L₁ > W.rswm.discard_length
                    if W.Z == nothing
                        ResettableStacks.copyat_or_push!(
                            W.S₂, (qtmp * L₁, W.dWtilde, nothing)
                        )
                    else
                        ResettableStacks.copyat_or_push!(
                            W.S₂, (qtmp * L₁, W.dWtilde, W.dZtilde)
                        )
                    end
                    if length(W.S₂) > W.maxstacksize2
                        W.maxstacksize2 = length(W.S₂)
                    end
                end
                break
            end
        end #end while empty
        # This is a control variable so do not diff through it
        dtleft = DiffEqBase.ODE_DEFAULT_NORM(W.dt - dttmp, W.curt)
        if dtleft > W.rswm.discard_length #Stack emptied
            if isinplace(W)
                W.dist(W.dWtilde, W, dtleft, u, p, W.curt, W.rng)
                if W.Z !== nothing
                    W.dist(W.dZtilde, W, dtleft, u, p, W.curt, W.rng)
                end
            else
                W.dWtilde = W.dist(W.dW, W, dtleft, u, p, W.curt, W.rng)
                if W.Z !== nothing
                    W.dZtilde = W.dist(W.dZ, W, dtleft, u, p, W.curt, W.rng)
                end
            end
            if isinplace(W)
                @.. W.dW += W.dWtilde
                if W.Z !== nothing
                    @.. W.dZ += W.dZtilde
                end
            else
                W.dW += W.dWtilde
                if W.Z !== nothing
                    W.dZ += W.dZtilde
                end
            end
            if adaptive_alg(W) == :RSwM3
                if W.Z == nothing
                    ResettableStacks.copyat_or_push!(W.S₂, (dtleft, W.dWtilde, nothing))
                else
                    ResettableStacks.copyat_or_push!(W.S₂, (dtleft, W.dWtilde, W.dZtilde))
                end
            end
        end
    end # End RSwM2 and RSwM3
    return nothing
end

"""
    calculate_step!(W::AbstractNoiseProcess, dt, u, p)

Calculate and store the pending noise increment for a proposed step.

# Interface rules
The pending increment must represent the process change over `dt` from the
current state. Implementations must update pending-step state without committing
the step; `accept_step!` performs the commit. In-place processes write into
existing increment buffers, while out-of-place processes may allocate values.

# Arguments
- `W`: Noise process whose increment is prepared.
- `dt`: Proposed step width.
- `u`: Current differential-equation state, or `nothing` when unused.
- `p`: Current parameters, or `nothing` when unused.

# Returns
The concrete process may return `nothing` or the selected step width. Callers
should use the process state rather than depend on this return value.
"""
@inline function calculate_step!(W::NoiseProcess, dt, u, p)
    if isinplace(W)
        W.dist(W.dW, W, dt, u, p, W.curt, W.rng)
        if W.Z !== nothing
            W.dist(W.dZ, W, dt, u, p, W.curt, W.rng)
        end
    else
        W.dW = W.dist(W.dW, W, dt, u, p, W.curt, W.rng)
        if W.Z !== nothing
            W.dZ = W.dist(W.dZ, W, dt, u, p, W.curt, W.rng)
        end
    end
    W.dt = dt
    return nothing
end

"""
    reject_step!(W::AbstractNoiseProcess, dtnew, u, p)

Replace the pending step after an adaptive solver rejects the current proposal.

# Interface rules
The replacement increment must have the same conditional distribution as the
original process over `dtnew`; implementations with rejection memory may retain
the unused portion for later steps. `dtnew` has the sign of the current step and
is normally smaller in magnitude. A process that cannot preserve this contract
must throw an informative error instead of silently reusing an invalid increment.

# Arguments
- `W`: Noise process with a pending step.
- `dtnew`: Replacement step width.
- `u`: Current differential-equation state, or `nothing` when unused.
- `p`: Current parameters, or `nothing` when unused.

# Returns
`nothing`.
"""
@inline function reject_step!(W::NoiseProcess, dtnew, u, p)
    q = dtnew / W.dt
    # RSwM0: Use bridging but DON'T store future values
    # This is appropriate for state-dependent noise (e.g., compound Poisson with variable rates)
    # where stored future values would have been generated with incorrect parameters
    if adaptive_alg(W) == :RSwM0
        if isinplace(W)
            W.bridge(W.dWtilde, W, 0, W.dW, q, W.dt, u, p, W.curt, W.rng)
            if W.Z !== nothing
                W.bridge(W.dZtilde, W, 0, W.dZ, q, W.dt, u, p, W.curt, W.rng)
            end
            copyto!(W.dW, W.dWtilde)
            if W.Z !== nothing
                copyto!(W.dZ, W.dZtilde)
            end
        else
            W.dWtilde = W.bridge(W.dW, W, 0, W.dW, q, W.dt, u, p, W.curt, W.rng)
            if W.Z !== nothing
                W.dZtilde = W.bridge(W.dZ, W, 0, W.dZ, q, W.dt, u, p, W.curt, W.rng)
            end
            W.dW = W.dWtilde
            if W.Z !== nothing
                W.dZ = W.dZtilde
            end
        end
        # Discard the future portion - do NOT store in S₁ or S₂
        W.dt = dtnew
        return nothing
    elseif adaptive_alg(W) == :RSwM1 || adaptive_alg(W) == :RSwM2 ||
            (adaptive_alg(W) == :RSwM3 && isempty(W.S₂))
        # The bridge spans the whole step being shrunk, so its total length is
        # W.dt; q = dtnew/W.dt already carries where inside it the cut lands.
        if isinplace(W)
            W.bridge(W.dWtilde, W, 0, W.dW, q, W.dt, u, p, W.curt, W.rng)
            if W.Z !== nothing
                W.bridge(W.dZtilde, W, 0, W.dZ, q, W.dt, u, p, W.curt, W.rng)
            end
        else
            W.dWtilde = W.bridge(W.dW, W, 0, W.dW, q, W.dt, u, p, W.curt, W.rng)
            if W.Z !== nothing
                W.dZtilde = W.bridge(W.dZ, W, 0, W.dZ, q, W.dt, u, p, W.curt, W.rng)
            end
        end
        cutLength = W.dt - dtnew
        if cutLength > W.rswm.discard_length
            if W.Z == nothing
                ResettableStacks.copyat_or_push!(
                    W.S₁, (cutLength, W.dW - W.dWtilde, nothing)
                )
            else
                ResettableStacks.copyat_or_push!(
                    W.S₁, (cutLength, W.dW - W.dWtilde, W.dZ - W.dZtilde)
                )
            end
        end
        if length(W.S₁) > W.maxstacksize
            W.maxstacksize = length(W.S₁)
        end
        if adaptive_alg(W) == :RSwM3
            cutLength = dtnew
            if cutLength > W.rswm.discard_length
                if W.Z == nothing
                    ResettableStacks.copyat_or_push!(W.S₂, (cutLength, W.dWtilde, nothing))
                else
                    ResettableStacks.copyat_or_push!(
                        W.S₂, (cutLength, W.dWtilde, W.dZtilde)
                    )
                end
            end
            if length(W.S₂) > W.maxstacksize2
                W.maxstacksize2 = length(W.S₂)
            end
        end
        if isinplace(W)
            copyto!(W.dW, W.dWtilde)
            if W.Z !== nothing
                copyto!(W.dZ, W.dZtilde)
            end
        else
            W.dW = W.dWtilde
            if W.Z !== nothing
                W.dZ = W.dZtilde
            end
        end
    else # RSwM3 and W.S₂ not empty
        if !isinplace(W)
            dttmp = zero(W.dt)
            W.dWtmp = zero(W.dW)
            if W.Z !== nothing
                W.dZtmp = zero(W.dZ)
            end
        else
            dttmp = zero(W.dt)
            fill!(W.dWtmp, zero(eltype(W.dWtmp)))
            if W.Z !== nothing
                fill!(W.dZtmp, zero(eltype(W.dZtmp)))
            end
        end
        if length(W.S₂) > W.maxstacksize2
            W.maxstacksize2 = length(W.S₂)
        end
        bridged = false
        while !isempty(W.S₂)
            L₁, L₂, L₃ = pop!(W.S₂)
            dttmp += L₁
            if isinplace(W)
                @.. W.dWtmp += L₂
                if W.Z !== nothing
                    @.. W.dZtmp += L₃
                end
            else
                W.dWtmp += L₂
                if W.Z !== nothing
                    W.dZtmp += L₃
                end
            end
            if dttmp < (1 - q) * W.dt #while the backwards movement is less than chop off
                ResettableStacks.copyat_or_push!(W.S₁, (L₁, L₂, L₃))
                if length(W.S₁) > W.maxstacksize
                    W.maxstacksize = length(W.S₁)
                end
            else
                dtM = (q - 1) * W.dt + dttmp
                qM = dtM / L₁
                if isinplace(W)
                    W.bridge(W.dWtilde, W, 0, L₂, qM, L₁, u, p, W.curt, W.rng)
                    if W.Z !== nothing
                        W.bridge(W.dZtilde, W, 0, L₃, qM, L₁, u, p, W.curt, W.rng)
                    end
                else
                    W.dWtilde = W.bridge(W.dW, W, 0, L₂, qM, L₁, u, p, W.curt, W.rng)
                    if W.Z !== nothing
                        W.dZtilde = W.bridge(W.dZ, W, 0, L₃, qM, L₁, u, p, W.curt, W.rng)
                    end
                end
                # The right part of this chunk must reach S₁ before S₂ reuses the
                # slot L₂ was popped from.
                cutLength = L₁ - dtM
                if cutLength > W.rswm.discard_length
                    if isinplace(W)
                        @.. L₂ -= W.dWtilde
                        W.Z !== nothing && @.. L₃ -= W.dZtilde
                        ResettableStacks.copyat_or_push!(W.S₁, (cutLength, L₂, L₃))
                    elseif W.Z == nothing
                        ResettableStacks.copyat_or_push!(
                            W.S₁, (cutLength, L₂ - W.dWtilde, nothing)
                        )
                    else
                        ResettableStacks.copyat_or_push!(
                            W.S₁, (cutLength, L₂ - W.dWtilde, L₃ - W.dZtilde)
                        )
                    end
                end
                if length(W.S₁) > W.maxstacksize
                    W.maxstacksize = length(W.S₁)
                end
                cutLength = dtM
                if cutLength > W.rswm.discard_length
                    if W.Z == nothing
                        ResettableStacks.copyat_or_push!(
                            W.S₂, (cutLength, W.dWtilde, nothing)
                        )
                    else
                        ResettableStacks.copyat_or_push!(
                            W.S₂, (cutLength, W.dWtilde, W.dZtilde)
                        )
                    end
                end
                if length(W.S₂) > W.maxstacksize2
                    W.maxstacksize2 = length(W.S₂)
                end
                bridged = true
                break
            end
        end # end while
        if !bridged
            # S₂ did not account for the whole step (chunks below discard_length are
            # dropped), so the head [curt, curt+dtK] is still undecomposed. Bridge it
            # directly, exactly as the S₂-empty branch does for the full step.
            dtK = W.dt - dttmp
            qK = dtnew / dtK
            if isinplace(W)
                @.. W.dWtmp = W.dW - W.dWtmp
                W.bridge(W.dWtilde, W, 0, W.dWtmp, qK, dtK, u, p, W.curt, W.rng)
                if W.Z !== nothing
                    @.. W.dZtmp = W.dZ - W.dZtmp
                    W.bridge(W.dZtilde, W, 0, W.dZtmp, qK, dtK, u, p, W.curt, W.rng)
                end
            else
                W.dWtmp = W.dW - W.dWtmp
                W.dWtilde = W.bridge(W.dW, W, 0, W.dWtmp, qK, dtK, u, p, W.curt, W.rng)
                if W.Z !== nothing
                    W.dZtmp = W.dZ - W.dZtmp
                    W.dZtilde = W.bridge(W.dZ, W, 0, W.dZtmp, qK, dtK, u, p, W.curt, W.rng)
                end
            end
            cutLength = dtK - dtnew
            if cutLength > W.rswm.discard_length
                if W.Z == nothing
                    ResettableStacks.copyat_or_push!(
                        W.S₁, (cutLength, W.dWtmp - W.dWtilde, nothing)
                    )
                else
                    ResettableStacks.copyat_or_push!(
                        W.S₁, (cutLength, W.dWtmp - W.dWtilde, W.dZtmp - W.dZtilde)
                    )
                end
            end
            if length(W.S₁) > W.maxstacksize
                W.maxstacksize = length(W.S₁)
            end
            if dtnew > W.rswm.discard_length
                if W.Z == nothing
                    ResettableStacks.copyat_or_push!(W.S₂, (dtnew, W.dWtilde, nothing))
                else
                    ResettableStacks.copyat_or_push!(
                        W.S₂, (dtnew, W.dWtilde, W.dZtilde)
                    )
                end
            end
            if length(W.S₂) > W.maxstacksize2
                W.maxstacksize2 = length(W.S₂)
            end
            # the bridged head *is* the new increment
            if isinplace(W)
                copyto!(W.dW, W.dWtilde)
                if W.Z !== nothing
                    copyto!(W.dZ, W.dZtilde)
                end
            else
                W.dW = W.dWtilde
                if W.Z !== nothing
                    W.dZ = W.dZtilde
                end
            end
        elseif isinplace(W)
            @.. W.dW += W.dWtilde - W.dWtmp
            if W.Z !== nothing
                @.. W.dZ += W.dZtilde - W.dZtmp
            end
        else
            W.dW += W.dWtilde - W.dWtmp
            if W.Z !== nothing
                W.dZ += W.dZtilde - W.dZtmp
            end
        end
    end
    W.dt = dtnew
    return nothing
end

@inline function interpolate!(W::NoiseProcess, u, p, t; reverse = false)
    if sign(W.dt) * t > sign(W.dt) * W.t[end] ||
            (sign(W.dt) * t < sign(W.dt) * W.t[1] && reverse) # Steps past W (forward time || backward time)
        if reverse
            dt = t - W.t[1]
        else
            dt = t - W.t[end]
        end
        if isinplace(W)
            W.dist(W.dW, W, dt, u, p, t, W.rng)
            W.curW .+= W.dW
            if W.Z !== nothing
                W.dist(W.dZ, W, dt, u, p, t, W.rng)
                W.curZ .+= W.dZ
            end
        else
            W.dW = W.dist(W.dW, W, dt, u, p, t, W.rng)
            W.curW += W.dW
            if W.Z !== nothing
                W.dZ = W.dist(W.dZ, W, dt, u, p, t, W.rng)
                W.curZ += W.dZ
            end
        end
        out1 = copy(W.curW)
        if W.save_everystep
            push!(W.t, t)
            push!(W.W, out1)
        end
        if W.Z !== nothing
            out2 = copy(W.curZ)
            if W.save_everystep
                push!(W.Z, out2)
            end
        else
            out2 = nothing
        end
        return out1, out2
    else # Bridge
        if t isa Union{Rational, Integer}
            i = searchsortedfirst(W.t, t)
        else
            i = searchsortedfirst(W.t, t - eps(typeof(t)))
        end
        if t isa Union{Rational, Integer} && t == W.t[i]
            if isinplace(W)
                W.curW .= W.W[i]
            else
                W.curW = W.W[i]
            end
            if W.Z !== nothing
                if isinplace(W)
                    W.curZ .= W.Z[i]
                else
                    W.curZ = W.Z[i]
                end
                return copy(W.curW), copy(W.curZ)
            else
                return copy(W.curW), nothing
            end
        elseif !(t isa Union{Rational, Integer}) &&
                isapprox(t, W.t[i]; atol = 100eps(typeof(t)), rtol = 100eps(t))
            if isinplace(W)
                W.curW .= W.W[i]
            else
                W.curW = W.W[i]
            end
            if W.Z !== nothing
                if isinplace(W)
                    W.curZ .= W.Z[i]
                else
                    W.curZ = W.Z[i]
                end
                return copy(W.curW), copy(W.curZ)
            else
                return copy(W.curW), nothing
            end
        else
            Z0 = Zh = nothing
            if reverse
                W0, Wh = W.W[i], W.W[i - 1] - W.W[i]
                if W.Z !== nothing
                    Z0, Zh = W.Z[i + 1], W.Z[i]
                end
                h = W.t[i - 1] - W.t[i]
                q = (t - W.t[i]) / h
            else
                W0, Wh = W.W[i - 1], W.W[i] - W.W[i - 1]
                if W.Z !== nothing
                    Z0, Zh = W.Z[i - 1], W.Z[i]
                end
                h = W.t[i] - W.t[i - 1]
                q = (t - W.t[i - 1]) / h
            end

            if isinplace(W)
                new_curW = similar(W.dW)
                W.bridge(new_curW, W, W0, Wh, q, h, u, p, W.t[i - 1], W.rng)
                #if iscontinuous(W)
                #    @. new_curW += (1 - q) * W0
                #else
                @. new_curW += W0
                #end
                if W.Z !== nothing
                    new_curZ = similar(W.dZ)
                    W.bridge(new_curZ, W, Z0, Zh, q, h, u, p, W.t[i - 1], W.rng)
                    #if iscontinuous(W)
                    #   @. new_curZ += (1 - q) * Z0
                    #else
                    @. new_curZ += Z0
                    #end
                else
                    new_curZ = nothing
                end
            else
                new_curW = W.bridge(W.dW, W, W0, Wh, q, h, u, p, W.t[i - 1], W.rng)
                #if iscontinuous(W)
                # This should actually be based on the function for computing the mean
                # flow of the noise process, but for now we'll just handle Wiener and
                # Poisson
                #    new_curW += (1 - q) * W0
                #else
                new_curW += W0
                #end
                if W.Z !== nothing
                    new_curZ = W.bridge(W.dZ, W, Z0, Zh, q, h, u, p, W.t[i - 1], W.rng)
                    #if iscontinuous(W)
                    #    new_curZ += (1 - q) * Z0
                    #else
                    new_curZ += Z0
                    #end
                else
                    new_curZ = nothing
                end
            end
            W.curW = new_curW
            if W.save_everystep
                insert!(W.W, i, new_curW)
                insert!(W.t, i, t)
            end
            if W.Z !== nothing
                W.curZ = new_curZ
                if W.save_everystep
                    insert!(W.Z, i, new_curZ)
                end
            end
            return new_curW, new_curZ
        end
    end
end

@inline function interpolate!(out1, out2, W::NoiseProcess, u, p, t; reverse = false)
    if (sign(W.dt) * t > sign(W.dt) * W.t[end] && !reverse) ||
            (sign(W.dt) * t < sign(W.dt) * W.t[1] && reverse) # Steps past W (forward time || backward time)
        if reverse
            dt = t - W.t[1]
        else
            dt = t - W.t[end]
        end
        W.dist(W.dW, W, dt, u, p, t, W.rng)
        out1 .+= W.dW
        if W.Z !== nothing
            W.dist(W.dZ, W, dt, u, p, t, W.rng)
            out2 .+= W.dZ
        end
        if W.save_everystep
            push!(W.t, t)
            push!(W.W, copy(out1))
            if W.Z !== nothing
                push!(W.Z, copy(out2))
            end
        end
        # if abs(dt) < 1e-14
        #   @. out1 = W.curW + W.dW
        #   if W.Z !== nothing
        #     @. out2 = W.curZ + W.dZ
        #   end
        # end

    else # Bridge
        if t isa Union{Rational, Integer}
            i = searchsortedfirst(W.t, t)
        else
            i = searchsortedfirst(W.t, t - eps(typeof(t)))
        end

        if t isa Union{Rational, Integer} && t == W.t[i]
            out1 .= W.W[i]
            if W.Z !== nothing
                out2 .= W.Z[i]
            end
        elseif !(t isa Union{Rational, Integer}) &&
                isapprox(t, W.t[i]; atol = 100eps(typeof(t)), rtol = 100eps(t))
            out1 .= W.W[i]
            if W.Z !== nothing
                out2 .= W.Z[i]
            end
        else
            Z0 = Zh = nothing
            if reverse
                W0, Wh = W.W[i], W.W[i - 1]
                if W.Z !== nothing
                    Z0, Zh = W.Z[i], W.Z[i - 1]
                end
                h = W.t[i - 1] - W.t[i]
                q = (t - W.t[i]) / h
            else
                W0, Wh = W.W[i - 1], W.W[i]
                if W.Z !== nothing
                    Z0, Zh = W.Z[i - 1], W.Z[i]
                end
                h = W.t[i] - W.t[i - 1]
                q = (t - W.t[i - 1]) / h
            end

            W.bridge(out1, W, W0, Wh, q, h, u, p, t, W.rng)

            out1 .+= (1 - q) * W0

            if W.Z !== nothing
                W.bridge(out2, W, Z0, Zh, q, h, u, p, t, W.rng)
                out2 .+= (1 - q) * Z0
            end
            W.curW .= out1
            if W.save_everystep
                insert!(W.W, i, copy(out1))
                insert!(W.t, i, t)
            end
            if W.Z !== nothing
                W.curZ .= out2
                if W.save_everystep
                    insert!(W.Z, i, copy(out2))
                end
            end
        end
    end
    return nothing
end

function resize_stack!(W::NoiseProcess, i)
    for stack in (W.S₁, W.S₂), j in eachindex(stack.data)
        resize!(stack.data[j][2], i)
        stack.data[j][3] !== nothing && resize!(stack.data[j][3], i)
    end
    return nothing
end

"""
    resize!(W::NoiseProcess, n::Integer, m::Union{Integer, Nothing}; u = nothing, p = nothing, t = W.curt)

Resize the primary noise of `W` to `n` components and its auxiliary noise to `m`
components. Pass `m = nothing` if and only if `W` has no auxiliary process. Returns `W`.

The two-argument `resize!(W, k)` is the `AbstractVectorOfArray` method, which resizes
the saved time series to `k` points rather than the number of noise components.

The primary and auxiliary storage are resized independently: every retained
component keeps its value, so growing the primary from 4 to 5 and the auxiliary from
6 to 10 keeps all six auxiliary entries. This covers the current values, the pending
increments, the scratch buffers, and every entry of the rejection-sampling stacks,
both active entries and the inactive backing storage they reuse later.

If only the initial value has been saved, `W.W` and `W.Z` are resized too, with new
components set to zero. A longer saved history is not modified, and `reinit!` then
restarts from the initial value resized to the current lengths.

Newly exposed components are initialized as follows:

  - Active stack entries, including those kept for `reinit!`, get fresh
    increments drawn with `W.dist` over each entry's own time interval.
  - The pending increments `W.dW` and `W.dZ` get fresh increments drawn with `W.dist`
    over `W.dt`. Under `:RSwM3` with a nonempty `S₂`, which splits the pending step,
    they are instead the sum of the new components of the `S₂` entries, plus a draw
    over any part of `W.dt` longer than `discard_length` that `S₂` does not cover.
    They are zero when `W.dt` is zero or no step has been prepared yet.
  - The current values `W.curW` and `W.curZ`, the scratch buffers, and inactive stack
    storage are set to zero.

New increments are drawn by calling `W.dist` on a buffer that holds only the new
components, with `W.rng` and the given `u`, `p` and `t`. This suits distributions with
independent components such as the Wiener processes; a distribution that reads
whole-process state, such as `W.curW`, must not be used with growing dimensions. Draws
happen in this order: the active entries of `S₁`, of `S₂`, and of the stack kept for
`reinit!`, primary before auxiliary within each entry, then `W.dW`, then `W.dZ`. When
no dimension grows, `W.rng` is not used, and resizing to the current lengths leaves the
process unchanged.

In-place processes resize their buffers in place. Out-of-place processes replace them
with resized copies, so arrays previously returned by the process are not modified.
An `ArgumentError` is thrown, before `W` is changed, for processes that are not
vector-valued, for a length change of a correlated process (`W.covariance !== nothing`),
and for a length change of vectors that cannot be resized, such as static arrays.
"""
function Base.resize!(
        W::NoiseProcess, n::Integer, m::Union{Integer, Nothing};
        u = nothing, p = nothing, t = W.curt
    )
    W.curW isa AbstractVector && (W.Z === nothing || W.curZ isa AbstractVector) ||
        throw(ArgumentError("only vector-valued noise processes can be resized"))
    (m === nothing) == (W.Z === nothing) || throw(
        ArgumentError("pass `m = nothing` exactly when there is no auxiliary process")
    )
    (n < 0 || (m !== nothing && m < 0)) &&
        throw(ArgumentError("noise lengths must be nonnegative"))
    n == length(W.curW) && (m === nothing || m == length(W.curZ)) && return W
    W.covariance === nothing ||
        throw(ArgumentError("cannot resize a NoiseProcess with a covariance matrix"))
    _isresizable(W, W.curW, n) && (m === nothing || _isresizable(W, W.curZ, m)) ||
        throw(ArgumentError("the vectors of this NoiseProcess cannot be resized"))

    # A new process holds `dt == t0` and `dW == W0` as placeholders.
    unprepared = W.iter == 0 && W.dt == first(W.t) && W.dW == first(W.W)
    pending = !iszero(W.dt) && !unprepared

    # Buffers can be shared (`S₁` and `reinitS₁` hold the same bridge endpoints,
    # out-of-place steps rebind fields to stack entries), so each distinct buffer
    # is resized once. Sampled buffers must be visited before zeroed ones.
    done = IdDict{Any, Any}()
    sample(x, len, h) = _resized_buffer!(done, W, x, len, h, u, p, t)
    zeroed(x, len) = _resized_buffer!(done, W, x, len, nothing, u, p, t)

    function increment(x, len, i)
        haskey(done, x) && return done[x]
        pending || return zeroed(x, len)
        adaptive_alg(W) == :RSwM3 && !isempty(W.S₂) || return sample(x, len, W.dt)
        covered = sum(first, W.S₂)
        covers = isapprox(covered, W.dt)
        # `calculate_step!` can leave a longer, outdated `S₂` behind
        covers || abs(covered) < abs(W.dt) || return sample(x, len, W.dt)
        old = length(x)
        y = zeroed(x, len)
        len > old || return y
        new = @view y[(old + 1):len]
        for e in W.S₂
            new .+= @view e[i][(old + 1):len]
        end
        dtleft = DiffEqBase.ODE_DEFAULT_NORM(W.dt - covered, W.curt)
        if !covers && dtleft > W.rswm.discard_length
            new .+= _draw!(fill!(similar(new), zero(eltype(new))), W, dtleft, u, p, t)
        end
        return y
    end

    stacks = (W.S₁, W.S₂, W.reinitS₁)
    for S in stacks, j in 1:length(S)
        h, x, z = S.data[j]
        S.data[j] = (h, sample(x, n, h), m === nothing ? z : sample(z, m, h))
    end
    dW = increment(W.dW, n, 2)
    dZ = m === nothing ? W.dZ : increment(W.dZ, m, 3)
    for S in stacks, j in (length(S) + 1):length(S.data)
        h, x, z = S.data[j]
        S.data[j] = (h, zeroed(x, n), m === nothing ? z : zeroed(z, m))
    end

    curW, dWtilde, dWtmp = zeroed(W.curW, n), zeroed(W.dWtilde, n), zeroed(W.dWtmp, n)
    if !isinplace(W)
        W.dW, W.curW, W.dWtilde, W.dWtmp = dW, curW, dWtilde, dWtmp
    end
    if m !== nothing
        curZ, dZtilde, dZtmp = zeroed(W.curZ, m), zeroed(W.dZtilde, m), zeroed(W.dZtmp, m)
        if !isinplace(W)
            W.dZ, W.curZ, W.dZtilde, W.dZtmp = dZ, curZ, dZtilde, dZtmp
        end
    end
    if length(W.t) == 1
        W.W[1] = _zero_extended(first(W.W), n)
        m === nothing || (W.Z[1] = _zero_extended(first(W.Z), m))
    end
    return W
end

function _isresizable(W, x, n)
    return isinplace(W) ? applicable(resize!, x, n) : similar(x, n) isa typeof(x)
end

function _zero_extended(x, n)
    y = fill!(similar(x, n), zero(eltype(x)))
    copyto!(y, 1, x, 1, min(length(x), n))
    return y
end

function _draw!(x, W, h, u, p, t)
    if isinplace(W)
        W.dist(x, W, h, u, p, t, W.rng)
    else
        copyto!(x, W.dist(x, W, h, u, p, t, W.rng))
    end
    return x
end

# `h === nothing` zeroes the new components instead of sampling them.
function _resized_buffer!(done, W, x, n, h, u, p, t)
    haskey(done, x) && return done[x]
    old = length(x)
    if isinplace(W)
        y = resize!(x, n)
        n > old && fill!(@view(y[(old + 1):n]), zero(eltype(y)))
    else
        y = _zero_extended(x, n)
    end
    done[x] = y
    h !== nothing && n > old && _draw!(@view(y[(old + 1):n]), W, h, u, p, t)
    return y
end

function deleteat_stack!(W::NoiseProcess, i)
    for j in eachindex(W.S₂.data)
        deleteat!(W.S₂.data[j][2], i)
        W.S₂.data[j][3] !== nothing && deleteat!(W.S₂.data[j][3], i)
    end
    return nothing
end

#=
function addat_stack!(W::NoiseProcess,i)
  for j in eachindex(W.S₂.data)
    resize!(W.S₂.data[j],i)
    W.S₂.data[j][3] !== nothing && resize!(W.S₂.data[j][3],i)
  end
end
=#

iscontinuous(W::NoiseProcess) = W.continuous
