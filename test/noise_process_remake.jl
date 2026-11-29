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
