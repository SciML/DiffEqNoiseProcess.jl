function save_noise!(W::VirtualBrownianTree)
end

function interpolate!(W::VirtualBrownianTree, u, p, t)
    ts, timeseries, timeseries2 = W.t, W.W, W.Z

    if t > ts[end] ≥ ts[1] || t < ts[end] < ts[1]
        error("Bridge cannot extrapolate past the final timepoint. Build a longer VBT to cover the integration.")
    end

    if t < ts[1] ≤ ts[end] || t > ts[1] ≥ ts[end]
        error("Bridge cannot extrapolate before the first timepoint. Build a longer VBT to cover the integration.")
    end

    tdir = sign(ts[end] - ts[1])

    if t isa Union{Rational, Integer}
        @inbounds i = searchsortedfirst(ts, t, rev = tdir < 0) # It's in the interval ts[i-1] to ts[i]
    else
        @inbounds i = searchsortedfirst(ts, t - tdir * 10eps(typeof(t)), rev = tdir < 0)
    end

    @inbounds if (t isa Union{Rational, Integer} && ts[i] == t) ||
            (isapprox(t, ts[i]; atol = 100eps(typeof(t)), rtol = 100eps(t)))
        val1 = timeseries[i]
        W.dZ !== nothing ? val2 = timeseries2[i] : val2 = nothing
    elseif ts[i - 1] == t # Can happen if it's the first value!
        val1 = timeseries[i - 1]
        W.dZ !== nothing ? val2 = timeseries2[i - 1] : val2 = nothing
    else
        if W.dZ !== nothing
            val1,
                val2 = search_VBT(
                t, W.seeds[i - 1], ts[i - 1], ts[i], timeseries[i - 1],
                timeseries[i],
                timeseries2[i - 1], timeseries2[i], W, W.rng
            )
        else
            val1,
                val2 = search_VBT(
                t, W.seeds[i - 1], ts[i - 1], ts[i], timeseries[i - 1],
                timeseries[i],
                nothing, nothing, W, W.rng
            )
        end
    end
    return val1, val2
end

function interpolate!(out1, out2, W::VirtualBrownianTree, u, p, t)
    ts, timeseries, timeseries2 = W.t, W.W, W.Z
    sign(W.dt) * t > sign(W.dt) * ts[end] &&
        error("Bridge cannot extrapolate past the final timepoint. Build a longer VBT to cover the integration.")
    sign(W.dt) * t < sign(W.dt) * ts[1] &&
        error("Bridge cannot extrapolate before the first timepoint. Build a longer VBT to cover the integration.")
    tdir = sign(ts[end] - ts[1])

    if t isa Union{Rational, Integer}
        @inbounds i = searchsortedfirst(ts, t, rev = tdir < 0) # It's in the interval ts[i-1] to ts[i]
    else
        @inbounds i = searchsortedfirst(ts, t - tdir * 10eps(typeof(t)), rev = tdir < 0)
    end

    @inbounds if (t isa Union{Rational, Integer} && ts[i] == t) ||
            (isapprox(t, ts[i]; atol = 100eps(typeof(t)), rtol = 100eps(t)))
        copyto!(out1, timeseries[i])
        W.dZ !== nothing && copyto!(out2, timeseries2[i])
    elseif ts[i - 1] == t # Can happen if it's the first value!
        copyto!(out1, timeseries[i - 1])
        W.dZ !== nothing && copyto!(out2, timeseries2[i - 1])
    else
        if W.dZ !== nothing
            search_VBT!(
                out1, out2, t, W.seeds[i - 1], ts[i - 1], ts[i], timeseries[i - 1],
                timeseries[i],
                timeseries2[i - 1], timeseries2[i], W, W.rng
            )
        else
            search_VBT!(
                out1, out2, t, W.seeds[i - 1], ts[i - 1], ts[i], timeseries[i - 1],
                timeseries[i],
                nothing, nothing, W, W.rng
            )
        end
    end
    return nothing
end

function calculate_step!(W::VirtualBrownianTree, dt, u, p)
    t = W.curt + dt
    if t isa AbstractFloat && abs(t - W.t[end]) < 100eps(typeof(dt))
        t = W.t[end]
    end
    if isinplace(W)
        interpolate!(W.dW, W.dZ, W, u, p, t)
        W.dW .-= W.curW
        if W.dZ !== nothing
            W.dZ .-= W.curZ
        end
    else
        new_W, new_Z = interpolate!(W, u, p, t)
        W.dW = new_W - W.curW
        if W.dZ !== nothing
            W.dZ = new_Z - W.curZ
        end
    end
    W.dt = dt
    return nothing
end

function accept_step!(W::VirtualBrownianTree, dt, u, p, setup_next = true)
    W.step_setup == false && error("Stepped past the defined domain for the VBT.")

    if isinplace(W)
        W.curW .+= W.dW
    else
        W.curW += W.dW
    end
    W.curt += W.dt
    if W.dZ !== nothing
        if isinplace(W)
            W.curZ .+= W.dZ
        else
            W.curZ += W.dZ
        end
    end

    W.dt = dt #dtpropose
    t_min, t_max = extrema((W.t[begin], W.t[end]))
    t = W.curt + W.dt
    if (W.dt isa Union{Rational, Integer})
        if t < t_min || t > t_max
            setup_next = false
            W.step_setup = false
        end
    else
        if t < t_min - 10eps(typeof(dt)) || t > t_max + 10eps(typeof(dt))
            setup_next = false
            W.step_setup = false
        end
    end

    if setup_next
        calculate_step!(W, dt, u, p)
    end
    return nothing
end

function reject_step!(W::VirtualBrownianTree, dtnew, u, p)
    calculate_step!(W, dtnew, u, p)
    return nothing
end

function setup_next_step!(W::VirtualBrownianTree, u, p)
    calculate_step!(W, W.dt, u, p)
    return nothing
end

# split seeds

# For deterministic seeding with integer seeds.
# Each tree node gets a unique integer seed derived from its parent's seed
# and position in the tree. This allows reproducible random number generation
# for each node regardless of traversal order.
function split_VBT_seed(rng::AbstractRNG, parent_seed::Integer, current_depth, Nt)
    # Compute child seeds by splitting the seed range
    # Each level halves the range, ensuring non-overlapping seeds.
    # Use Int64 for the power so 2^(depth+1) does not overflow Int32 (which
    # wraps to 0 and then DivideError on ÷).
    offset = (Int64(Nt) - 1) ÷ (Int64(2)^(current_depth + 1))
    seed_l = Int64(parent_seed) - offset
    seed_r = Int64(parent_seed) + offset

    # Set RNG to deterministic state based on parent seed
    Random.seed!(rng, parent_seed)
    return seed_l, seed_r, Int64(parent_seed)
end

# create the cache of the VBT with depth tree_depth
function create_VBT_cache(
        bridge, t0, W0, Z0, tend, Wend, Zend, rng::AbstractRNG,
        tree_depth, search_depth, iip
    )
    # total number of cached time steps and W values.
    # Must use Int64: on 32-bit Julia, 2^35 (default search_depth for atol=1e-10)
    # wraps Int32 to 0, collapsing Nt to 1 and zeroing all seed offsets.
    Nt = Int64(2)^Int64(search_depth) + one(Int64)

    ts = [t0, tend]
    Ws = [W0, Wend]

    dW = Wend - W0 # for input of bridges
    dZ = Z0 === nothing ? nothing : Zend - Z0

    if Z0 !== nothing
        Zs = [Z0, Zend]
    else
        Zs = [nothing]
    end

    # Use an integer seed for the root node. We generate a random initial seed
    # from the RNG and add an offset to center the seed range.
    # This allows child seeds to be computed by adding/subtracting offsets.
    # Int64 keeps the seed space wide enough on 32-bit Julia (Int === Int32).
    initial_seed = abs(rand(rng, Int64)) % (Int64(Nt) * 1000) + (Int64(Nt) + 1) ÷ 2
    seeds = Int64[initial_seed]

    q = 1 // 2

    for depth in 1:Int(tree_depth)
        new_ts = Vector{typeof(t0)}(undef, 0)
        new_Ws = Vector{typeof(W0)}(undef, 0)
        if Z0 !== nothing
            new_Zs = Vector{typeof(Z0)}(undef, 0)
        else
            new_Zs = Nothing[]
        end
        new_seeds = similar(seeds, 0)
        for (i, parent) in enumerate(seeds)
            seed_l, seed_r, seed_v = split_VBT_seed(rng, parent, depth, Nt)
            push!(new_seeds, seed_l, seed_r)

            t0, t1 = ts[i], ts[i + 1]
            W0tmp, W1tmp = Ws[i], Ws[i + 1]
            t = (t0 + t1) / 2
            h = t1 - t0
            #q = (t-t0)/h # == 1//2 defined above

            w = bridge(vbt_buffer(iip, dW), nothing, W0tmp, W1tmp, q, h, nothing, nothing, nothing, rng)
            if Z0 !== nothing
                Z0tmp, Z1tmp = Zs[i], Zs[i + 1]
                proto = vbt_zproto(bridge, iip, dW, dZ, Z0tmp, Z1tmp, q, h, rng)
                z = bridge(vbt_buffer(iip, proto), nothing, Z0tmp, Z1tmp, q, h, nothing, nothing, nothing, rng)
                push!(new_Zs, Z0tmp, z)
            end

            push!(new_ts, t0, t)
            push!(new_Ws, W0tmp, w)
        end
        push!(new_ts, tend)
        push!(new_Ws, Wend)

        if Z0 !== nothing
            push!(new_Zs, Zend)
            Zs = new_Zs
        end

        ts = new_ts
        Ws = new_Ws

        seeds = new_seeds
    end

    return ts, Ws, Zs, seeds
end

# in-place bridges write into and return their first argument, out-of-place ones only read it
vbt_buffer(iip, x) = iip ? copy(x) : x

# `dW` is the prototype bridges have always been given for Z, typed bridges included. `dZ` is
# needed when Z has another shape, or when an in-place bridge has to write a Z into it.
function vbt_zproto(bridge, iip, dW, dZ, Z0, Z1, q, h, rng)
    (iip || axes(dZ) != axes(dW)) &&
        applicable(bridge, dZ, nothing, Z0, Z1, q, h, nothing, nothing, nothing, rng) &&
        return dZ
    return dW
end

function search_VBT(
        t, seed, t0, t1, W0, W1, Z0, Z1, W::VirtualBrownianTree,
        rng::AbstractRNG
    )
    Nt = Int64(2)^Int64(W.search_depth) + one(Int64)
    depth = Int(W.tree_depth + 1)
    seed_l, seed_r, seed_v = split_VBT_seed(rng, seed, depth, Nt)

    tmid = (t0 + t1) / 2
    h = t1 - t0
    q = 1 // 2

    out1 = W.bridge(vbt_buffer(isinplace(W), W.dW), nothing, W0, W1, q, h, nothing, nothing, nothing, rng)

    if Z0 !== nothing
        proto = vbt_zproto(W.bridge, isinplace(W), W.dW, W.dZ, Z0, Z1, q, h, rng)
        out2 = W.bridge(vbt_buffer(isinplace(W), proto), nothing, Z0, Z1, q, h, nothing, nothing, nothing, rng)
    else
        out2 = nothing
    end

    # create a buffer
    W0tmp, W1tmp = copy(W0), copy(W1)
    Z0tmp = Z1tmp = nothing
    if Z0 !== nothing
        Z0tmp, Z1tmp = copy(Z0), copy(Z1)
    end

    while (abs(t - tmid) > W.atol && depth < W.search_depth)
        depth += 1
        if t < tmid
            t1 = tmid
            W0tmp, W1tmp = W0tmp, out1
            seed_v = seed_l
            if Z0 !== nothing
                Z0tmp, Z1tmp = Z0tmp, out2
            end
        else
            t0 = tmid
            W0tmp, W1tmp = out1, W1tmp
            seed_v = seed_r
            if Z0 !== nothing
                Z0tmp, Z1tmp = out2, Z1tmp
            end
        end

        seed_l, seed_r, seed_v = split_VBT_seed(rng, seed_v, depth, Nt)
        tmid = (t0 + t1) / 2
        h = t1 - t0

        out1 = W.bridge(vbt_buffer(isinplace(W), W.dW), nothing, W0tmp, W1tmp, q, h, nothing, nothing, nothing, rng)
        if Z0 !== nothing
            proto = vbt_zproto(W.bridge, isinplace(W), W.dW, W.dZ, Z0tmp, Z1tmp, q, h, rng)
            out2 = W.bridge(
                vbt_buffer(isinplace(W), proto), nothing, Z0tmp, Z1tmp, q, h, nothing, nothing,
                nothing, rng
            )
        end
    end

    return out1, out2
end

# Writes into `out`. Custom in-place bridges may take a `dW` scratch array after `out`, which
# must not be `W.dW`: that holds the pending step. The built-in bridge has the signature of the
# cache construction, whose bridges may only return the value.
function vbt_bridge!(W::VirtualBrownianTree, out, W0, W1, q, h, rng)
    args = (W0, W1, q, h, nothing, nothing, nothing, rng)
    if applicable(W.bridge, out, W.dWtmp, nothing, args...)
        copyto!(W.dWtmp, W.dW)
        W.bridge(out, W.dWtmp, nothing, args...)
    else
        val = W.bridge(out, nothing, args...)
        val === nothing || val === out || copyto!(out, val)
    end
    return nothing
end

function search_VBT!(
        out1, out2, t, seed, t0, t1, W0, W1, Z0, Z1, W::VirtualBrownianTree,
        rng::AbstractRNG
    )
    Nt = Int64(2)^Int64(W.search_depth) + one(Int64)
    depth = Int(W.tree_depth + 1)
    seed_l, seed_r, seed_v = split_VBT_seed(rng, seed, depth, Nt)

    tmid = (t0 + t1) / 2
    h = t1 - t0
    q = 1 // 2

    # create a buffer
    copyto!(W.W0tmp, W0)
    copyto!(W.W1tmp, W1)
    if Z0 !== nothing
        copyto!(W.Z0tmp, Z0)
        copyto!(W.Z1tmp, Z1)
    end

    vbt_bridge!(W, out1, W.W0tmp, W.W1tmp, q, h, rng)

    if Z0 !== nothing
        vbt_bridge!(W, out2, W.Z0tmp, W.Z1tmp, q, h, rng)
    end

    while (abs(t - tmid) > W.atol && depth < W.search_depth)
        depth += 1
        if t < tmid
            t1 = tmid
            copyto!(W.W1tmp, out1)
            seed_v = seed_l
            if Z0 !== nothing
                copyto!(W.Z1tmp, out2)
            end
        else
            t0 = tmid
            copyto!(W.W0tmp, out1)
            seed_v = seed_r
            if Z0 !== nothing
                copyto!(W.Z0tmp, out2)
            end
        end

        seed_l, seed_r, seed_v = split_VBT_seed(rng, seed_v, depth, Nt)
        tmid = (t0 + t1) / 2
        h = t1 - t0

        vbt_bridge!(W, out1, W.W0tmp, W.W1tmp, q, h, rng)
        if Z0 !== nothing
            vbt_bridge!(W, out2, W.Z0tmp, W.Z1tmp, q, h, rng)
        end
    end

    return nothing
end
