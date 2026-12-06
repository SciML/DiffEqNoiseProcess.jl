@testset "Independent primary and auxiliary resize" begin
    using DiffEqNoiseProcess, Test, Random, Statistics

    function drive!(W; seed = 3, nops = 12)
        rng = Xoshiro(seed)
        calculate_step!(W, 0.2, nothing, nothing)
        for _ in 1:nops
            if rand(rng) < 0.5
                reject_step!(W, (0.2 + 0.6 * rand(rng)) * W.dt, nothing, nothing)
            else
                accept_step!(W, (1.0 + rand(rng)) * W.dt, nothing, nothing)
            end
        end
        return W
    end

    stacks(W) = (W.S₁, W.S₂, W.reinitS₁)
    snapshot(W) = [
        [(copy(e[2]), e[3] === nothing ? nothing : copy(e[3])) for e in S.data]
            for S in stacks(W)
    ]
    allbuffers(W) = (
        (W.curW, W.dW, W.dWtilde, W.dWtmp),
        W.Z === nothing ? () : (W.curZ, W.dZ, W.dZtilde, W.dZtmp),
    )

    function check_resized(W, before, n, m)
        primary, auxiliary = allbuffers(W)
        @test all(length(x) == n for x in primary)
        @test all(length(x) == m for x in auxiliary)
        for (S, old) in zip(stacks(W), before), (j, e) in enumerate(S.data)
            @test length(e[2]) == n
            k = min(n, length(old[j][1]))
            @test e[2][1:k] == old[j][1][1:k]
            if m !== nothing
                @test length(e[3]) == m
                k = min(m, length(old[j][2]))
                @test e[3][1:k] == old[j][2][1:k]
            end
        end
        return nothing
    end

    for (T, iip) in ((Float64, true), (Float64, false), (BigFloat, true), (BigFloat, false))
        @testset "$T, iip = $iip" begin
            make = iip ? WienerProcess! : WienerProcess
            W = make(
                zero(T), zeros(T, 4), zeros(T, 6);
                rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(11)
            )
            @test applicable(resize!, W, 5, 10)
            drive!(W)
            @test !isempty(W.S₁) || !isempty(W.S₂)
            # Expose an inactive backing entry alongside the active ones.
            pop!(isempty(W.S₂) ? W.S₁ : W.S₂)
            @test any(length(S.data) > length(S) for S in stacks(W))

            before = snapshot(W)
            curW, curZ = copy(W.curW), copy(W.curZ)
            @test resize!(W, 5, 10) === W
            check_resized(W, before, 5, 10)
            @test eltype(W.curW) === eltype(W.curZ) === T
            @test W.curW == [curW; zero(T)]
            @test W.curZ == [curZ; zeros(T, 4)]
            for S in (W.S₁, W.S₂), e in S
                @test !iszero(e[2][5])
                @test !any(iszero, e[3][7:10])
            end
            @test !iszero(W.dW[5]) && !any(iszero, W.dZ[7:10])
            # Out-of-place inactive entries may share a buffer with `W.dW`.
            if iip
                for S in stacks(W), j in (length(S) + 1):length(S.data)
                    @test iszero(S.data[j][2][5]) && all(iszero, S.data[j][3][7:10])
                end
            end

            drive!(W; seed = 5)
            for S in stacks(W), e in S.data
                @test length(e[2]) == 5 && length(e[3]) == 10
            end
            @test length(W.curW) == 5 && length(W.curZ) == 10

            before = snapshot(W)
            resize!(W, 3, 2)
            check_resized(W, before, 3, 2)
            drive!(W; seed = 7)
            @test length(W.curW) == 3 && length(W.curZ) == 2

            before = snapshot(W)
            resize!(W, 4)
            check_resized(W, before, 4, 4)
        end
    end

    @testset "auxiliary-free processes" begin
        for iip in (true, false)
            make = iip ? WienerProcess! : WienerProcess
            W = make(0.0, zeros(4); rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(2))
            drive!(W)
            before = snapshot(W)
            resize!(W, 6)
            check_resized(W, before, 6, nothing)
            @test W.Z === nothing && W.curZ === nothing
            @test_throws ArgumentError resize!(W, 6, 6)
            drive!(W; seed = 9)
            @test length(W.curW) == 6
            resize!(W, 2)
            @test length(W.curW) == length(W.dW) == 2
        end
    end

    @testset "unchanged dimensions leave the process and RNG untouched" begin
        for iip in (true, false)
            make = iip ? WienerProcess! : WienerProcess
            W1 = make(0.0, zeros(4), zeros(6); rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(4))
            W2 = make(0.0, zeros(4), zeros(6); rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(4))
            drive!(W1)
            drive!(W2)
            resize!(W1, 4, 6)
            @test W1.rng == W2.rng
            @test W1.dW == W2.dW && W1.dZ == W2.dZ && W1.curW == W2.curW
            drive!(W1; seed = 8)
            drive!(W2; seed = 8)
            @test W1.curW == W2.curW && W1.curZ == W2.curZ
            @test W1.W == W2.W && W1.Z == W2.Z
        end
    end

    @testset "out-of-place resize leaves saved history alone" begin
        W = WienerProcess(0.0, zeros(3), zeros(3); rng = Xoshiro(6))
        drive!(W)
        W(W.t[2])
        saved = deepcopy(W.W)
        resize!(W, 5, 4)
        @test W.W == saved
    end

    @testset "shared stack buffers stay shared" begin
        W = BrownianBridge!(0.0, 1.0, zeros(2), ones(2), zeros(2), ones(2); rng = Xoshiro(1))
        resize!(W, 3, 4)
        @test W.S₁.data[1][2] === W.reinitS₁.data[1][2]
        @test W.S₁.data[1][3] === W.reinitS₁.data[1][3]
        @test length(W.S₁.data[1][2]) == 3 && length(W.S₁.data[1][3]) == 4
    end

    @testset "new stack components are N(0, h)" begin
        nsamples = 4000
        zW = zeros(nsamples)
        zZ = zeros(nsamples)
        for k in 1:nsamples
            W = WienerProcess!(
                0.0, zeros(1), zeros(1);
                rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(k)
            )
            calculate_step!(W, 0.5, nothing, nothing)
            reject_step!(W, 0.3 * W.dt, nothing, nothing)
            resize!(W, 2, 2)
            h, x, z = first(W.S₁)
            zW[k] = x[2] / sqrt(h)
            zZ[k] = z[2] / sqrt(h)
        end
        # Standard errors of the mean and variance of 4000 N(0, 1) draws are
        # about 0.016 and 0.022; the bounds are 5 standard errors.
        for z in (zW, zZ)
            @test abs(mean(z)) < 0.08
            @test abs(var(z) - 1) < 0.11
        end
        @test abs(cor(zW, zZ)) < 0.08
    end

    @testset "invalid resizes" begin
        W = WienerProcess!(0.0, zeros(2), zeros(2))
        @test_throws ArgumentError resize!(W, -1, 2)
        @test_throws ArgumentError resize!(W, 2, -1)
        @test_throws ArgumentError resize!(WienerProcess(0.0, 0.0), 2)
    end
end
