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

@inline function DiffEqNoiseProcess.noise_increment_zero(
        ::Type{ReverseDiff.TrackedReal{T, D}}
    ) where {T, D}
    return ReverseDiff.TrackedReal(zero(T), zero(D))
end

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
# Construct tape-free TrackedReals directly: ReverseDiff.track would attach a
# fresh tape that can capture later ops and drop active-tape gradients, while
# converting raw Reals fails on UnionAll TrackedReal{V, D} element types.
@inline function DiffEqNoiseProcess.wiener_randn!(
        rng::AbstractRNG,
        rand_vec::Array{<:ReverseDiff.TrackedReal{T, D}}
    ) where {T, D}
    draws = DiffEqNoiseProcess.wiener_randn!(rng, Array{T}(undef, size(rand_vec)))
    @inbounds for i in eachindex(rand_vec, draws)
        rand_vec[i] = ReverseDiff.TrackedReal(draws[i], zero(D))
    end
    return rand_vec
end
@inline function DiffEqNoiseProcess.wiener_randn!(
        rng::AbstractRNG,
        rand_vec::AbstractArray{
            <:ReverseDiff.TrackedReal,
        }
    )
    @inbounds for i in eachindex(rand_vec)
        x = rand_vec[i]
        rand_vec[i] = ReverseDiff.TrackedReal(
            randn(rng, typeof(value(x))), zero(getfield(x, :deriv))
        )
    end
    return rand_vec
end

end
