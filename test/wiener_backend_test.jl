using DiffEqNoiseProcess, Random, Test

struct BackendArray{T, N} <: AbstractArray{T, N}
    data::Array{T, N}
end

Base.size(array::BackendArray) = size(array.data)
Base.getindex(array::BackendArray, index::Int) = getindex(array.data, index)
Base.IndexStyle(::Type{<:BackendArray}) = IndexLinear()
const backend_randn_called = Ref(false)
function Base.similar(::BackendArray, ::Type{T}, dimensions::Dims) where {T}
    return BackendArray(Array{T}(undef, dimensions))
end
function Random.randn!(rng::AbstractRNG, array::BackendArray)
    backend_randn_called[] = true
    randn!(rng, array.data)
    return array
end

@testset "Wiener samples preserve the prototype backend" begin
    seed = UInt64(0x5eed)
    prototype = BackendArray(zeros(Float32, 2, 3))
    sample = DiffEqNoiseProcess.wiener_randn(Xoshiro(seed), prototype)

    @test backend_randn_called[]
    @test sample isa BackendArray
    @test sample.data == randn(Xoshiro(seed), Float32, size(prototype))
end

struct OffsetAxesVector{T} <: AbstractVector{T}
    data::Vector{T}
end

Base.size(array::OffsetAxesVector) = size(array.data)
Base.axes(array::OffsetAxesVector) = (0:(length(array.data) - 1),)
Base.axes1(array::OffsetAxesVector) = axes(array, 1)
Base.getindex(array::OffsetAxesVector, index::Int) = array.data[index + 1]
Base.setindex!(array::OffsetAxesVector, value, index::Int) = array.data[index + 1] = value
Base.IndexStyle(::Type{<:OffsetAxesVector}) = IndexLinear()
Base.similar(array::OffsetAxesVector, ::Type{T}) where {T} =
    OffsetAxesVector(similar(array.data, T))

@testset "Wiener samples preserve the prototype axes" begin
    prototype = OffsetAxesVector(zeros(Float64, 4))
    sample = DiffEqNoiseProcess.wiener_randn(Xoshiro(0x5eed), prototype)

    @test axes(sample) == axes(prototype)
    @test all(!iszero, sample)
end
