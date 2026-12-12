@testset "Remake" begin
    using SciMLBase, DiffEqNoiseProcess, Test, Random
    W = WienerProcess(0.0, 1.0, 1.0, rng = Random.Xoshiro(42))
    dt = 0.1
    W.dt = dt
    u = nothing
    p = nothing # for state-dependent distributions
    calculate_step!(W, dt, u, p)
    for i in 1:10
        accept_step!(W, dt, u, p)
    end
    W2 = copy(W)
    for prop in propertynames(W)
        original = getfield(W, prop)
        copied = getfield(W2, prop)
        if original isa RSWM
            @test (original.discard_length, original.adaptivealg) == (copied.discard_length, copied.adaptivealg)
        elseif ismutable(original)
            @test original !== copied
        else
            @test original === copied
        end
    end
    rng2 = Random.Xoshiro(43)
    W3 = remake(W2, rng = rng2)
    @test W3.rng === rng2
    for prop in propertynames(W2)
        prop === :rng && continue
        original = getfield(W2, prop)
        remade = getfield(W3, prop)
        if ismutable(original)
            @test original !== remade
        else
            @test original === remade
        end
    end
end

@testset "NoiseProcess remake state" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: reinit!, remake

    dt = 0.25
    source = WienerProcess(0.0, 1.0, 1.0; rng = MersenneTwister(42), rswm = RSWM(adaptivealg = :RSwM3))
    calculate_step!(source, dt, nothing, nothing)
    accept_step!(source, dt, nothing, nothing, false)
    calculate_step!(source, dt, nothing, nothing)
    reject_step!(source, dt / 2, nothing, nothing)
    history = deepcopy((source.t, source.W, source.Z))
    stack_state(W) = map(s -> (length(s), s.numResets, copy(s.data)), (W.S₁, W.S₂))
    stacks = stack_state(source)
    @test (length(source.S₁), length(source.S₂)) == (1, 1)
    next_draw = randn(copy(source.rng))

    @testset "Fresh initial data" begin
        for (overrides, initial) in (
                ((; t0 = 2.0, W0 = 5.0, Z0 = 7.0), (2.0, 5.0, 7.0)),
                ((; t0 = 2.0), (2.0, 1.0, 1.0)),
                ((; W0 = 5.0), (0.0, 5.0, 1.0)),
                ((; Z0 = 7.0), (0.0, 1.0, 7.0)),
                ((; Z0 = nothing), (0.0, 1.0, nothing)),
            )
            rebuilt = remake(source; overrides...)
            t0, W0, Z0 = initial
            @test (rebuilt.curt, rebuilt.curW, rebuilt.curZ) == initial
            @test (rebuilt.t, rebuilt.W, rebuilt.Z) == ([t0], [W0], Z0 === nothing ? nothing : [Z0])
            @test rebuilt.u === rebuilt.W
            @test isempty(rebuilt.S₁) && isempty(rebuilt.S₂)

            reference = copy(source.rng)
            calculate_step!(rebuilt, dt, nothing, nothing)
            accept_step!(rebuilt, dt, nothing, nothing, false)
            @test rebuilt.curt == t0 + dt
            @test rebuilt.curW ≈ W0 + sqrt(dt) * randn(reference)
            if Z0 !== nothing
                @test rebuilt.curZ ≈ Z0 + sqrt(dt) * randn(reference)
            end
            @test (source.t, source.W, source.Z) == history
            @test stack_state(source) == stacks
            @test randn(copy(source.rng)) == next_draw
        end
    end

    @testset "Add auxiliary noise" begin
        primary_only = WienerProcess(0.0, 1.0; rng = MersenneTwister(42))
        rebuilt = remake(primary_only; Z0 = 7.0)
        @test rebuilt.Z == [7.0]
        @test rebuilt.curZ == 7.0
        reference = MersenneTwister(42)
        calculate_step!(rebuilt, dt, nothing, nothing)
        accept_step!(rebuilt, dt, nothing, nothing, false)
        @test rebuilt.curW ≈ 1.0 + sqrt(dt) * randn(reference)
        @test rebuilt.curZ ≈ 7.0 + sqrt(dt) * randn(reference)
        @test primary_only.Z === nothing
    end

    @testset "Continue and reinitialize independently" begin
        continued = remake(source)
        @test continued.u === continued.W
        @test (continued.t, continued.W, continued.Z) == history
        @test stack_state(continued) == stacks
        @test randn(copy(continued.rng)) == next_draw
        calculate_step!(continued, dt, nothing, nothing)
        accept_step!(continued, dt, nothing, nothing, false)
        @test (source.t, source.W, source.Z) == history
        @test randn(copy(source.rng)) == next_draw
        reinit!(continued, dt)
        @test isempty(continued.S₁) && isempty(continued.S₂)
        @test (source.t, source.W, source.Z) == history
        @test stack_state(source) == stacks
    end

    @testset "Reuse a rejected increment" begin
        continued = remake(source)
        saved_dt, saved_W, saved_Z = only(source.S₁.data)
        continued.dt = saved_dt
        setup_next_step!(continued, nothing, nothing)
        @test (continued.dt, continued.dW, continued.dZ) == (saved_dt, saved_W, saved_Z)
        @test isempty(continued.S₁)
        accept_step!(continued, dt, nothing, nothing, false)
        @test (continued.curt, continued.curW, continued.curZ) ==
            (source.curt + saved_dt, source.curW + saved_W, source.curZ + saved_Z)
        @test stack_state(source) == stacks
        @test (source.t, source.W, source.Z) == history
        @test randn(copy(source.rng)) == next_draw
    end

    @testset "Replacement RNG" begin
        replacement = Xoshiro(43)
        continued = remake(source; rng = replacement)
        @test continued.rng === replacement
        @test (continued.t, continued.W, continued.Z) == history
        @test stack_state(continued) == stacks
        t, W, Z = continued.curt, continued.curW, continued.curZ
        reference = Xoshiro(43)
        calculate_step!(continued, dt, nothing, nothing)
        accept_step!(continued, dt, nothing, nothing, false)
        @test continued.curt == t + dt
        @test continued.curW ≈ W + sqrt(dt) * randn(reference)
        @test continued.curZ ≈ Z + sqrt(dt) * randn(reference)
        reinit!(continued, dt)
        @test (source.t, source.W, source.Z) == history
        @test stack_state(source) == stacks
        @test randn(copy(source.rng)) == next_draw

        rebuilt = remake(source; rng = Xoshiro(44), t0 = 2.0, W0 = 5.0, Z0 = 7.0)
        reference = Xoshiro(44)
        calculate_step!(rebuilt, dt, nothing, nothing)
        accept_step!(rebuilt, dt, nothing, nothing, false)
        @test rebuilt.curt == 2.0 + dt
        @test rebuilt.curW ≈ 5.0 + sqrt(dt) * randn(reference)
        @test rebuilt.curZ ≈ 7.0 + sqrt(dt) * randn(reference)
    end

    @testset "Distribution cache" begin
        poisson = CompoundPoissonProcess((u, p, t) -> u, 0.0, 1.0; rng = MersenneTwister(42))
        for overrides in ((;), (; t0 = 2.0))
            rebuilt = remake(poisson; overrides...)
            @test rebuilt.cache === rebuilt.dist
            calculate_step!(rebuilt, dt, 20.0, nothing)
            @test rebuilt.cache.currate == 20.0
            @test poisson.cache.currate == 1.0
        end
    end
end

@testset "NoiseProcess array allocation" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: remake

    for (constructor, W0) in (
            (WienerProcess!, zeros(Float32, 2)),
            (WienerProcess, zeros(2, 3)),
            (WienerProcess, 0.0f0),
        )
        T = eltype(W0)
        noise = constructor(zero(T), W0; rng = Xoshiro(42))
        dt = T(0.25)
        calculate_step!(noise, dt, nothing, nothing)
        accept_step!(noise, dt, nothing, nothing, false)
        shape = (size(W0)..., 2)

        values = similar(noise)
        @test values isa Array
        @test size(values) == shape
        @test eltype(values) === T

        slots = similar(noise, NoiseProcess)
        @test slots isa Array
        @test size(slots) == shape
        @test eltype(slots) === NoiseProcess

        for clone in (copy(noise), remake(noise))
            @test typeof(clone) === typeof(noise)
            @test size(clone) == shape
        end
    end
end

@testset "Bridge conditioning" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: reinit!, remake

    bridge = BrownianBridge(0.0, 1.0, 0.0, 10.0, 2.0, 12.0; rng = Xoshiro(42))
    rebuilt = remake(bridge; t0 = 0.0)
    rebuilt.dt = 1.0
    setup_next_step!(rebuilt, nothing, nothing)
    accept_step!(rebuilt, 1.0, nothing, nothing, false)
    @test (rebuilt.curt, rebuilt.curW, rebuilt.curZ) == (1.0, 10.0, 12.0)
    reinit!(rebuilt, 1.0; setup_next = true)
    accept_step!(rebuilt, 1.0, nothing, nothing, false)
    @test (rebuilt.curt, rebuilt.curW, rebuilt.curZ) == (1.0, 10.0, 12.0)
    @test bridge.t == [0.0]
    @test length(bridge.S₁) == length(bridge.reinitS₁) == 1

    for overrides in ((; t0 = 0.25), (; W0 = 3.0), (; Z0 = nothing))
        @test_throws "initial conditions of a conditioned NoiseProcess" remake(bridge; overrides...)
    end

    initial = [1.0, 2.0]
    endpoint = [4.0, 5.0]
    inplace = BrownianBridge!(0.0, 1.0, initial, copy(endpoint); rng = Xoshiro(42))
    rebuilt = remake(inplace; W0 = copy(initial))
    rebuilt.dt = 0.5
    setup_next_step!(rebuilt, nothing, nothing)
    accept_step!(rebuilt, 0.5, nothing, nothing)
    accept_step!(rebuilt, 0.5, nothing, nothing, false)
    @test rebuilt.curW ≈ endpoint
    @test only(inplace.reinitS₁.data)[2] == endpoint - initial

    reinit!(rebuilt, 0.5; setup_next = true)
    accept_step!(rebuilt, 0.5, nothing, nothing)
    accept_step!(rebuilt, 0.5, nothing, nothing, false)
    @test rebuilt.curW ≈ endpoint

    reinit!(rebuilt, 1.0; setup_next = true)
    accept_step!(rebuilt, 1.0, nothing, nothing, false)
    @test rebuilt.curW == endpoint
end

@testset "NoiseProcess remake keywords" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: remake

    source = WienerProcess(0.0, 1.0; rng = Xoshiro(42))
    @test_throws "unsupported NoiseProcess remake keyword: W" remake(source; W = [2.0])
    @test_throws "unsupported NoiseProcess remake keyword: W" remake(source; W0 = 2.0, W = [3.0])

    zero_covariance = zeros(2, 2)
    correlated = CorrelatedWienerProcess(zero_covariance, 0.0, zeros(2); rng = Xoshiro(42))
    @test_throws "unsupported NoiseProcess remake keyword: covariance" remake(
        correlated; covariance = [1.0 0.0; 0.0 1.0]
    )

    for overrides in ((;), (; W0 = 2.0))
        rebuilt = remake(source; save_everystep = false, reset = false, reseed = false, overrides...)
        @test !(rebuilt.save_everystep || rebuilt.reset || rebuilt.reseed)
        @test source.save_everystep && source.reset && source.reseed
    end
end

@testset "In-place bridge checkpoint ownership" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: reinit!, remake

    @testset "Step before restarting" begin
        initial = [1.0, 2.0]
        endpoint = [4.0, 5.0]
        original = BrownianBridge!(0.0, 1.0, initial, copy(endpoint); rng = Xoshiro(42))
        continued = remake(original)
        for process in (original, continued)
            @test only(process.S₁.data)[2] !== only(process.reinitS₁.data)[2]
            process.dt = 0.5
            setup_next_step!(process, nothing, nothing)
            accept_step!(process, 0.5, nothing, nothing)
            accept_step!(process, 0.5, nothing, nothing, false)
            @test process.curt == 1.0
            @test process.curW ≈ endpoint
            @test only(process.reinitS₁.data)[2] == endpoint - initial
        end

        rebuilt = remake(original; t0 = 0.0)
        for process in (continued, original, rebuilt)
            reinit!(process, 1.0; setup_next = true)
            accept_step!(process, 1.0, nothing, nothing, false)
            @test process.curt == 1.0
            @test process.curW == endpoint
        end
    end

    @testset "Primary and auxiliary buffers" begin
        for process in (
                BrownianBridge!(0.0, 1.0, zeros(2), ones(2), zeros(2), ones(2)),
                GeometricBrownianBridge!(0.1, 0.2, 0.0, 1.0, ones(2), fill(2.0, 2), ones(2), fill(2.0, 2)),
                CompoundPoissonBridge!((out, u, p, t) -> fill!(out, 1.0), 0.0, 1.0, zeros(2), ones(2)),
                OrnsteinUhlenbeckBridge!(0.1, 0.0, 0.2, 0.0, 1.0, zeros(2), ones(2)),
            )
            active = only(process.S₁.data)
            checkpoint = only(process.reinitS₁.data)
            @test active == checkpoint
            @test active[2] !== checkpoint[2]
            if active[3] !== nothing
                @test active[3] !== checkpoint[3]
            end
        end
    end
end

@testset "Correlated remake prototypes" begin
    using DiffEqNoiseProcess, Random, Test
    using SciMLBase: remake

    covariance = [1.0 0.3; 0.3 1.0]
    dt = 0.25
    for constructor in (CorrelatedWienerProcess, CorrelatedWienerProcess!)
        source = constructor(covariance, 0.0, zeros(2); rng = Xoshiro(42))
        @test_throws DimensionMismatch remake(source; W0 = zeros(3))
        @test_throws DimensionMismatch remake(source; Z0 = zeros(3))
        @test_throws DimensionMismatch remake(source; W0 = zeros(1, 2))
        @test_throws DimensionMismatch remake(source; Z0 = zeros(2, 1, 1))

        for dims in ((2,), (2, 1))
            W0, Z0 = fill(2.0, dims), fill(3.0, dims)
            rebuilt = remake(source; W0, Z0)
            reference = constructor(covariance, 0.0, W0, Z0; rng = Xoshiro(42))
            calculate_step!(rebuilt, dt, nothing, nothing)
            calculate_step!(reference, dt, nothing, nothing)
            accept_step!(rebuilt, dt, nothing, nothing, false)
            accept_step!(reference, dt, nothing, nothing, false)
            @test rebuilt.curW == reference.curW
            @test rebuilt.curZ == reference.curZ
        end

        with_aux = constructor(covariance, 0.0, zeros(2), zeros(2); rng = Xoshiro(42))
        rebuilt = remake(with_aux; Z0 = nothing)
        calculate_step!(rebuilt, dt, nothing, nothing)
        @test rebuilt.Z === nothing
    end

    inplace = CorrelatedWienerProcess!(covariance, 0.0, zeros(2); rng = Xoshiro(42))
    @test_throws DimensionMismatch remake(inplace; W0 = zeros(2, 3))
    @test_throws DimensionMismatch remake(inplace; Z0 = zeros(2, 3))

    source = CorrelatedWienerProcess(covariance, 0.0, zeros(2); rng = Xoshiro(42))
    rebuilt = remake(source; W0 = zeros(2, 3), Z0 = zeros(2, 4))
    calculate_step!(rebuilt, dt, nothing, nothing)
    @test size(rebuilt.dW) == (2, 3)
    @test size(rebuilt.dZ) == (2, 4)

    metadata_only = WienerProcess(0.0, zeros(2); covariance, rng = Xoshiro(42))
    rebuilt = remake(metadata_only; W0 = zeros(3), Z0 = zeros(4))
    calculate_step!(rebuilt, dt, nothing, nothing)
    @test size(rebuilt.dW) == (3,)
    @test size(rebuilt.dZ) == (4,)
end

using Random
struct RemakeCopyOnlyRNG <: AbstractRNG
    rng::Xoshiro
end
Base.copy(rng::RemakeCopyOnlyRNG) = RemakeCopyOnlyRNG(copy(rng.rng))
Base.deepcopy_internal(::RemakeCopyOnlyRNG, ::IdDict) = error("RNG must be copied")
Random.randn(rng::RemakeCopyOnlyRNG, ::Type{Float64}) = randn(rng.rng)
Random.randn(rng::RemakeCopyOnlyRNG, ::Type{T}, dims::Dims) where {T} = randn(rng.rng, T, dims)
Random.randn!(rng::RemakeCopyOnlyRNG, output::AbstractArray) = randn!(rng.rng, output)
Random.rng_native_52(::RemakeCopyOnlyRNG) = UInt64
Base.rand(rng::RemakeCopyOnlyRNG) = rand(rng.rng)
Base.rand(rng::RemakeCopyOnlyRNG, ::Type{T}) where {T} = rand(rng.rng, T)

@testset "Copy-only RNG remake" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    source = WienerProcess(0.0, 1.0; rng = RemakeCopyOnlyRNG(Xoshiro(42)))
    dt = 0.25
    calculate_step!(source, dt, nothing, nothing)
    accept_step!(source, dt, nothing, nothing, false)
    stream = copy(source.rng)
    history = copy(source.W)

    for initial in ((;), (; W0 = 5.0)), rng in (source.rng, Xoshiro(43), RemakeCopyOnlyRNG(Xoshiro(44)))
        @testset "initial=$(!isempty(initial)), rng=$(typeof(rng))" begin
            rebuilt = remake(source; initial..., rng)
            if rng === source.rng
                @test rebuilt.rng !== rng
            else
                @test rebuilt.rng === rng
            end
            expected = rebuilt.curW + sqrt(dt) * randn(copy(rng), Float64)
            calculate_step!(rebuilt, dt, nothing, nothing)
            accept_step!(rebuilt, dt, nothing, nothing, false)
            @test rebuilt.curW == expected
            @test source.W == history
            @test randn(copy(source.rng), Float64) == randn(copy(stream), Float64)
        end
    end
    continued = remake(source)
    @test continued.rng !== source.rng
    @test randn(continued.rng, Float64) == randn(copy(stream), Float64)
end

@testset "Compound Poisson remake buffers" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    function component_rates!(out, u, p, t)
        for i in eachindex(out)
            out[i] = 250_000.0 * (i - 1)
        end
        return nothing
    end

    for old_length in (1, 2)
        @testset "Resize from $old_length components" begin
            source = CompoundPoissonProcess!(component_rates!, 0.0, zeros(old_length); rng = Xoshiro(42))
            rebuilt = remake(source; W0 = zeros(3))
            reference = CompoundPoissonProcess!(component_rates!, 0.0, zeros(3); rng = Xoshiro(42))
            @test rebuilt.dist === rebuilt.cache
            @test size(rebuilt.cache.currate) == (3,)
            calculate_step!(rebuilt, 1.0, nothing, nothing)
            calculate_step!(reference, 1.0, nothing, nothing)
            @test rebuilt.dW == reference.dW
            @test rebuilt.dW[1] == 0 < rebuilt.dW[2] < rebuilt.dW[3]
            @test source.cache.currate == zeros(old_length)
            @test_throws DimensionMismatch remake(source; W0 = zeros(3), Z0 = zeros(2))
            with_aux = remake(source; W0 = zeros(3), Z0 = zeros(3))
            calculate_step!(with_aux, 1.0, nothing, nothing)
            @test with_aux.dW == reference.dW
            @test with_aux.dZ[1] == 0 < with_aux.dZ[2] < with_aux.dZ[3]
        end
    end

    fixed = CompoundPoissonProcess!(nothing, 0.0, [0.0, 250_000.0]; computerates = false, rng = Xoshiro(42))
    @test_throws DimensionMismatch remake(fixed; W0 = zeros(3))
    rebuilt = remake(fixed; W0 = ones(2))
    calculate_step!(rebuilt, 1.0, nothing, nothing)
    @test rebuilt.cache.currate == [0.0, 250_000.0]
    @test rebuilt.dW[1] == 0 < rebuilt.dW[2]
    for source in (
            CompoundPoissonProcess((u, p, t) -> [0.0, 250_000.0], 0.0, zeros(2)),
            CompoundPoissonProcess(nothing, 0.0, [0.0, 250_000.0]; computerates = false),
        )
        @test_throws DimensionMismatch remake(source; W0 = zeros(3))
        @test_throws DimensionMismatch remake(source; Z0 = zeros(1))
    end
end

@testset "Seeded correlated increments" begin
    using DiffEqNoiseProcess, Test
    using LinearAlgebra: Diagonal
    using SciMLBase: remake

    for constructor in (CorrelatedWienerProcess, CorrelatedWienerProcess!)
        w = constructor(Diagonal([9.0, 4.0]), 0.0, zeros(2))
        r = remake(w; W0 = [1.0, 3.0], Z0 = [2.0, 4.0], rng = Xoshiro(42))
        reference = Xoshiro(42)
        calculate_step!(r, 0.25, nothing, nothing)
        @test r.dW ≈ [1.5, 1.0] .* randn(reference, 2)
        @test r.dZ ≈ [1.5, 1.0] .* randn(reference, 2)
    end
end

@testset "Bridge restart reuses active storage" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: reinit!

    Wend = ones(64)
    Zend = fill(2.0, 64)
    bridge = BrownianBridge!(0.0, 1.0, zeros(64), Wend, zeros(64), Zend; rng = Xoshiro(42))
    active = only(bridge.S₁.data)
    checkpoint = only(bridge.reinitS₁.data)
    @test active[2] !== Wend && active[3] !== Zend
    for _ in 1:3
        reinit!(bridge, 0.5; setup_next = true)
        @test only(bridge.S₁.data)[2] === active[2]
        @test only(bridge.S₁.data)[3] === active[3]
        accept_step!(bridge, 0.5, nothing, nothing)
        accept_step!(bridge, 0.5, nothing, nothing, false)
        @test bridge.curW ≈ ones(64)
        @test bridge.curZ ≈ fill(2.0, 64)
        @test checkpoint[2] == ones(64)
        @test checkpoint[3] == fill(2.0, 64)
    end
end

@testset "Bridge restart after resizing" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: reinit!, remake

    for (old_length, new_length, expected_W, expected_Z) in (
            (3, 2, [1.0, 2.0], [2.0, 4.0]),
            (1, 2, [1.0, 6.0], [2.0, 6.0]),
        )
        @testset "$old_length to $new_length components" begin
            endpoint = collect(1.0:old_length)
            bridge = BrownianBridge!(
                0.0, 1.0, zeros(old_length), copy(endpoint),
                zeros(old_length), 2 .* endpoint; rng = Xoshiro(42)
            )
            for buffer in (
                    first(bridge.W), bridge.curW, bridge.dW, bridge.dWtilde, bridge.dWtmp,
                    first(bridge.Z), bridge.curZ, bridge.dZ, bridge.dZtilde, bridge.dZtmp,
                )
                resize!(buffer, new_length)
                if old_length < new_length
                    buffer[new_length] = 6.0
                end
            end
            DiffEqNoiseProcess.resize_stack!(bridge, new_length)
            checkpoint = only(bridge.reinitS₁.data)
            @test size(checkpoint[2]) == size(checkpoint[3]) == (new_length,)
            for process in (bridge, remake(bridge), remake(bridge; t0 = 0.0))
                @testset "Restart" begin
                    reinit!(process, 1.0; setup_next = true)
                    accept_step!(process, 1.0, nothing, nothing, false)
                    @test process.curW == expected_W
                    @test process.curZ == expected_Z
                end
            end
        end
    end

    @testset "Step immediately after BigFloat growth" begin
        bridge = BrownianBridge!(
            0.0, 1.0, BigFloat[0], BigFloat[3], BigFloat[0], BigFloat[4]; rng = Xoshiro(42)
        )
        for buffer in (
                first(bridge.W), bridge.curW, bridge.dW, bridge.dWtilde, bridge.dWtmp,
                first(bridge.Z), bridge.curZ, bridge.dZ, bridge.dZtilde, bridge.dZtmp,
            )
            push!(buffer, BigFloat(6))
        end
        DiffEqNoiseProcess.resize_stack!(bridge, 2)
        bridge.dt = 1.0
        setup_next_step!(bridge, nothing, nothing)
        accept_step!(bridge, 1.0, nothing, nothing, false)
        @test bridge.curW == BigFloat[3, 6]
        @test bridge.curZ == BigFloat[4, 6]
    end

    @testset "Replace an incompatible active slot" begin
        bridge = BrownianBridge!(
            0.0, 1.0, zeros(2), [1.0, 2.0], zeros(2), [3.0, 4.0]; rng = Xoshiro(42)
        )
        for (component, len) in ((2, 1), (3, 3))
            @testset "Slot component $component" begin
                process = remake(bridge)
                mismatched = resize!(only(process.S₁.data)[component], len)
                reinit!(process, 1.0; setup_next = true)
                @test only(process.S₁.data)[component] !== mismatched
                accept_step!(process, 1.0, nothing, nothing, false)
                @test process.curW == [1.0, 2.0]
                @test process.curZ == [3.0, 4.0]
            end
        end
    end
end

@testset "Distribution prototype checks" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    wiener = WienerProcess!(0.0, ones(2))
    @test_throws ArgumentError remake(wiener; W0 = 1.0)
    @test_throws ArgumentError remake(wiener; Z0 = 1.0)

    gbm = GeometricBrownianMotionProcess(0.2, 0.3, 0.0, 1.0)
    @test_throws ArgumentError remake(gbm; W0 = ones(2))
    @test_throws ArgumentError remake(gbm; Z0 = ones(2))

    for source in (
            GeometricBrownianMotionProcess!(0.2, 0.3, 0.0, ones(2), ones(2)),
            OrnsteinUhlenbeckProcess(0.4, 1.0, 0.3, 0.0, ones(2), ones(2)),
            OrnsteinUhlenbeckProcess!(0.4, 1.0, 0.3, 0.0, ones(2), ones(2)),
        )
        @test_throws ArgumentError remake(source; W0 = ones(3))
        @test_throws ArgumentError remake(source; Z0 = ones(3))
        rebuilt = remake(source; t0 = 2.0, W0 = ones(2))
        calculate_step!(rebuilt, 0.25, nothing, nothing)
        @test size(rebuilt.dW) == size(rebuilt.dZ) == (2,)
        @test_throws ArgumentError remake(source; W0 = ones(1), Z0 = ones(3))
    end

    legacy = OrnsteinUhlenbeckProcess(0.4, 1.0, 0.3, 0.0, ones(1), ones(3))
    broadcastable = remake(legacy; t0 = 2.0)
    calculate_step!(broadcastable, 0.25, nothing, nothing)
    @test size(broadcastable.dW) == (1,)
    @test size(broadcastable.dZ) == (3,)

    for source in (
            GeometricBrownianMotionProcess!([0.1, 0.2], 0.3, 0.0, ones(2)),
            OrnsteinUhlenbeckProcess(0.4, ones(2), 0.3, 0.0, ones(2)),
            OrnsteinUhlenbeckProcess!(0.4, ones(2), 0.3, 0.0, ones(2)),
        )
        @test_throws DimensionMismatch remake(source; W0 = ones(3))
        rebuilt = remake(source; W0 = fill(2.0, 2))
        calculate_step!(rebuilt, 0.25, nothing, nothing)
        @test size(rebuilt.dW) == (2,)
        @test rebuilt.dZ === nothing
    end
end

@testset "OU and GBM auxiliary remake values" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    for (constructor, parameters, inplace, dt, growth) in (
            (OrnsteinUhlenbeckProcess, (1.0, 0.0, 0.0), false, 0.25, exp(-0.25)),
            (OrnsteinUhlenbeckProcess!, (1.0, 0.0, 0.0), true, 0.25, exp(-0.25)),
            (GeometricBrownianMotionProcess, (0.2, 0.0), false, 1.0, exp(0.2)),
            (GeometricBrownianMotionProcess!, (0.2, 0.0), true, 1.0, exp(0.2)),
        )
        @testset "$constructor" begin
            W0 = inplace ? [1.0] : 1.0
            different = 2 .* W0
            primary_only = constructor(parameters..., 0.0, W0; rng = Xoshiro(42))
            equal = constructor(parameters..., 0.0, W0, copy(W0); rng = Xoshiro(42))
            for (source, overrides) in (
                    (primary_only, (; Z0 = different)),
                    (primary_only, (; Z0 = copy(W0))),
                    (primary_only, (; Z0 = nothing)),
                    (equal, (; Z0 = different)),
                    (equal, (; Z0 = copy(W0))),
                    (equal, (; Z0 = nothing)),
                    (equal, (; W0 = different, Z0 = copy(different))),
                    (equal, (; W0 = different)),
                    (equal, (; W0 = different, Z0 = copy(W0))),
                )
                @test_throws "auxiliary increments use the primary state" remake(source; overrides...)
            end
            for r in (
                    remake(equal),
                    remake(equal; t0 = 2.0),
                    remake(equal; W0 = copy(W0)),
                )
                expected = growth .* r.curW
                calculate_step!(r, dt, nothing, nothing)
                accept_step!(r, dt, nothing, nothing, false)
                @test r.curW ≈ expected
                @test r.curZ ≈ expected
            end

            legacy = constructor(parameters..., 0.0, W0, different; rng = Xoshiro(42))
            for r in (
                    remake(legacy), remake(legacy; t0 = 2.0),
                    remake(legacy; W0 = copy(W0)),
                    remake(legacy; rng = Xoshiro(43)),
                )
                @test r.curW == W0
                @test r.curZ == different
            end
            @test_throws "auxiliary increments use the primary state" remake(legacy; Z0 = copy(different))
            @test_throws "auxiliary increments use the primary state" remake(legacy; W0 = different, Z0 = nothing)
        end
    end
end

@testset "Two seeded OU transitions" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    dt = 0.25
    for (constructor, W0, W1) in (
            (OrnsteinUhlenbeckProcess, 1.0, 2.0),
            (OrnsteinUhlenbeckProcess!, [1.0], [2.0]),
        )
        source = constructor(1.0, 0.0, 1.0, 0.0, W0; rng = Xoshiro(41))
        @test_throws ArgumentError("cannot override Z0 for Ornstein–Uhlenbeck or geometric Brownian noise because auxiliary increments use the primary state") remake(
            source; Z0 = W0, rng = Xoshiro(42)
        )
        rebuilt = remake(source; W0 = W1, rng = Xoshiro(42))
        reference = Xoshiro(42)
        expected = 2.0
        for step in 1:2
            expected = exp(-dt) * expected + sqrt((1 - exp(-2dt)) / 2) * randn(reference)
            calculate_step!(rebuilt, dt, nothing, nothing)
            accept_step!(rebuilt, dt, nothing, nothing, false)
            @test rebuilt.curW ≈ (W0 isa Number ? expected : [expected])
            @test rebuilt.curt == step * dt
            @test rebuilt.curZ === nothing
        end
    end
end

@testset "Remake preserves a captured RNG alias" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    shared = Xoshiro(42)
    dist = (dW, W, dt, u, p, t, rng) -> randn(shared) + randn(rng)
    source = NoiseProcess{false}(0.0, 0.0, nothing, dist, nothing; rng = shared, cache = (; shared))
    expected_stream = Xoshiro(42)
    expected_next = randn(expected_stream) + randn(expected_stream)
    for r in (remake(source), remake(source; t0 = 2.0), remake(source; rng = Xoshiro(42)))
        @test r.cache.shared === r.rng
        @test r.rng !== shared
        calculate_step!(r, 0.25, nothing, nothing)
        accept_step!(r, 0.25, nothing, nothing, false)
        @test r.curW == expected_next
        @test randn(copy(r.rng)) == randn(copy(expected_stream))
        @test randn(copy(shared)) == randn(Xoshiro(42))
    end
    @test_throws "captured by the noise process" remake(source; rng = MersenneTwister(42))
end

@testset "Remake preserves a process self-reference" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    link = Ref{Any}()
    dist = (dW, W, dt, u, p, t, rng) -> link[].curW
    source = NoiseProcess{false}(0.0, 1.0, nothing, dist, nothing; rng = Xoshiro(42), cache = (; link))
    link[] = source

    dt = 0.25
    for (process, t0) in ((remake(source), 0.0), (remake(source; t0 = 2.0), 2.0))
        @test process.cache.link[] === process
        for _ in 1:2
            calculate_step!(process, dt, nothing, nothing)
            accept_step!(process, dt, nothing, nothing, false)
        end
        @test process.W == [1.0, 2.0, 4.0]
        @test process.curt == t0 + 2dt
        @test link[] === source
        @test (source.curt, source.curW, source.W) == (0.0, 1.0, [1.0])
    end
    @test_throws ArgumentError("cannot change the NoiseProcess type when its state captures the source process") remake(source; t0 = 2.0f0)
end

@testset "Fractional Poisson rates with integer counts" begin
    using DiffEqNoiseProcess, Test
    using PoissonRandom: pois_rand
    using SciMLBase: remake

    function fractional_rates!(out, u, p, t)
        for i in eachindex(out)
            out[i] = u * i + 0.5
        end
        return nothing
    end
    source = CompoundPoissonProcess!(fractional_rates!, 0.0, zeros(2); rng = Xoshiro(42))
    calculate_step!(source, 1.0, 1.0, nothing)
    for n in (2, 3)
        @testset "$n integer components" begin
            rebuilt = remake(source; W0 = zeros(Int, n), rng = Xoshiro(43))
            @test rebuilt.dist === rebuilt.cache
            @test eltype(rebuilt.cache.currate) === Float64
            @test axes(rebuilt.cache.currate) == axes(rebuilt.curW)
            if n == 2
                @test rebuilt.cache.currate == [1.5, 2.5]
                @test rebuilt.cache.currate !== source.cache.currate
            end

            reference = Xoshiro(43)
            dt = 0.75
            rates = [2 * i + 0.5 for i in 1:n]
            expected = [pois_rand(reference, dt * rate) for rate in rates]
            calculate_step!(rebuilt, dt, 2.0, nothing)
            accept_step!(rebuilt, dt, 2.0, nothing, false)
            @test rebuilt.curW isa Vector{Int}
            @test rebuilt.curW == expected
            @test rebuilt.cache.currate == rates
            @test source.cache.currate == [1.5, 2.5]
        end
    end
end

@testset "Remake time storage and callback copying" begin
    using DiffEqNoiseProcess, Test
    using SciMLBase: remake

    source = WienerProcess(0.0, 0.0; rng = Xoshiro(42))
    fractional = remake(source; t0 = 1.0f0)
    calculate_step!(fractional, 0.25f0, nothing, nothing)
    accept_step!(fractional, 0.25f0, nothing, nothing, false)
    @test fractional.curt === 1.25f0
    @test fractional.dt === 0.25f0

    integer = remake(source; t0 = 1)
    @test integer.curt === 1
    @test integer.dt isa Int
    @test_throws InexactError calculate_step!(integer, 0.25, nothing, nothing)

    random_module = Random
    dist = (dW, W, dt, u, p, t, rng) -> sqrt(dt) * random_module.randn(rng)
    custom = NoiseProcess{false}(0.0, 0.0, nothing, dist, nothing; rng = Xoshiro(42))
    cloned = copy(custom)
    calculate_step!(cloned, 0.25, nothing, nothing)
    @test cloned.dW == 0.5 * randn(Xoshiro(42))
    @test_throws "deepcopy of Modules not supported" remake(custom)
    @test_throws "deepcopy of Modules not supported" remake(custom; t0 = 2.0)
end
