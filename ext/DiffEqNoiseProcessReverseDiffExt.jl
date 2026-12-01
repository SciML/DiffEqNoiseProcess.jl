module DiffEqNoiseProcessReverseDiffExt

using DiffEqNoiseProcess: DiffEqNoiseProcess
using Random: AbstractRNG
using SciMLBase: value
import ReverseDiff

# TrackedArray forbids in-place mutation (setindex!, broadcast destinations),
# while in-place noise processes require mutable buffers. collect produces a
# plain Array whose TrackedReal elements keep their tape origin, matching the
# Array{TrackedReal} convention used for u0. Out-of-place processes keep
# TrackedArray storage: they rebind rather than mutate, and wiener_randn on a
# TrackedArray prototype produces the draws.
@inline collect_tracked(x::ReverseDiff.TrackedArray) = collect(x)
@inline collect_tracked(x) = x

@inline function DiffEqNoiseProcess.NoiseProcess{true}(
        t0, W0::ReverseDiff.TrackedArray, Z0, dist, bridge; kwargs...
    )
    return DiffEqNoiseProcess.NoiseProcess{true}(
        t0, collect_tracked(W0), collect_tracked(Z0), dist, bridge; kwargs...
    )
end

@inline function DiffEqNoiseProcess.NoiseProcess{true}(
        t0, W0, Z0::ReverseDiff.TrackedArray, dist, bridge; kwargs...
    )
    return DiffEqNoiseProcess.NoiseProcess{true}(
        t0, collect_tracked(W0), collect_tracked(Z0), dist, bridge; kwargs...
    )
end

@inline function DiffEqNoiseProcess.NoiseProcess{true}(
        t0, W0::ReverseDiff.TrackedArray, Z0::ReverseDiff.TrackedArray,
        dist, bridge; kwargs...
    )
    return DiffEqNoiseProcess.NoiseProcess{true}(
        t0, collect_tracked(W0), collect_tracked(Z0), dist, bridge; kwargs...
    )
end

@inline function DiffEqNoiseProcess.wiener_randn(
        rng::AbstractRNG,
        proto::ReverseDiff.TrackedArray
    )
    return ReverseDiff.track(convert.(eltype(proto.value), randn(rng, size(proto))))
end
# Draws are stored as plain Reals so convert yields tape-free TrackedReals;
# ReverseDiff.track would attach a fresh tape that can capture later operations
# and silently drop gradients of the active tape.
@inline function DiffEqNoiseProcess.wiener_randn!(
        rng::AbstractRNG,
        rand_vec::Array{<:ReverseDiff.TrackedReal{T}}
    ) where {T}
    draws = DiffEqNoiseProcess.wiener_randn!(rng, Array{T}(undef, size(rand_vec)))
    return copyto!(rand_vec, draws)
end
@inline function DiffEqNoiseProcess.wiener_randn!(
        rng::AbstractRNG,
        rand_vec::AbstractArray{
            <:ReverseDiff.TrackedReal,
        }
    )
    return rand_vec .= randn.((rng,), typeof.(value.(rand_vec)))
end

end
