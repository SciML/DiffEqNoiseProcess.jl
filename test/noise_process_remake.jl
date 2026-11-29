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
