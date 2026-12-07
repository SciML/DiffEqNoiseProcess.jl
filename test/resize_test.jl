@testset "Independent primary and auxiliary resize" begin
    using DiffEqNoiseProcess, Test, Random, Statistics
    using DiffEqBase: solve, reinit!
    using SciMLBase: NoiseProblem
    using StaticArrays: SVector, MVector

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
            resize!(W, 4, 4)
            check_resized(W, before, 4, 4)
        end
    end

    @testset "auxiliary-free processes" begin
        for iip in (true, false)
            make = iip ? WienerProcess! : WienerProcess
            W = make(0.0, zeros(4); rswm = RSWM(adaptivealg = :RSwM3), rng = Xoshiro(2))
            drive!(W)
            before = snapshot(W)
            resize!(W, 6, nothing)
            check_resized(W, before, 6, nothing)
            @test W.Z === nothing && W.curZ === nothing
            @test_throws ArgumentError resize!(W, 6, 6)
            drive!(W; seed = 9)
            @test length(W.curW) == 6
            resize!(W, 2, nothing)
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
        @test_throws ArgumentError resize!(W, 2, nothing)
        @test_throws ArgumentError resize!(WienerProcess(0.0, 0.0), 2, nothing)
    end

    @testset "one-length resize! still truncates the saved time series" begin
        for W in (WienerProcess(0.0, 0.0), WienerProcess!(0.0, zeros(2)))
            calculate_step!(W, 0.1, nothing, nothing)
            accept_step!(W, 0.1, nothing, nothing)
            resize!(W, 1)
            @test length(W.u) == length(W.t) == 1
            @test length(W.curW) == length(W.dW)
            @test W.curW isa Number || length(W.curW) == 2
        end
    end

    suffix(S, i, r) = sum(e[i][r] for e in S)

    @testset "RSwM3 pending increment is the sum of S₂, iip = $iip" for iip in (true, false)
        make = iip ? WienerProcess! : WienerProcess
        W = make(0.0, zeros(2), zeros(2); rng = Xoshiro(21))
        calculate_step!(W, 0.5, nothing, nothing)
        reject_step!(W, 0.3, nothing, nothing)
        reject_step!(W, 0.1, nothing, nothing)
        accept_step!(W, 0.45, nothing, nothing)
        @test length(W.S₂) > 1
        resize!(W, 4, 5)
        @test suffix(W.S₂, 2, 1:4) ≈ W.dW
        @test suffix(W.S₂, 3, 1:5) ≈ W.dZ
        reject_step!(W, 0.05, nothing, nothing)
        @test suffix(W.S₂, 2, 1:4) ≈ W.dW
        @test suffix(W.S₂, 3, 1:5) ≈ W.dZ
    end

    @testset "S₂ keeps splitting the step, $T, iip = $iip" for T in (Float32, Float64),
            iip in (true, false)
        make = iip ? WienerProcess! : WienerProcess
        for seed in 1:50
            rng = Xoshiro(seed)
            W = make(zero(T), zeros(T, 1), zeros(T, 1); rng = Xoshiro(seed))
            calculate_step!(W, T(0.5), nothing, nothing)
            for n in 2:12
                if rand(rng) < 0.6
                    reject_step!(W, T(0.1 + 0.8rand(rng)) * W.dt, nothing, nothing)
                else
                    accept_step!(W, T(0.5 + rand(rng)) * W.dt, nothing, nothing)
                end
                resize!(W, n, n + 1)
                isempty(W.S₂) && continue
                @test suffix(W.S₂, 2, 1:n) ≈ W.dW
                @test suffix(W.S₂, 3, 1:(n + 1)) ≈ W.dZ
            end
        end
    end

    @testset "rejection after a resize has the Wiener law, iip = $iip" for iip in (true, false)
        make = iip ? WienerProcess! : WienerProcess
        nsamples, dtold, dtnew = 4000, 0.5, 0.001
        accepted = zeros(nsamples, 2)
        remainder = zeros(nsamples, 2)
        for k in 1:nsamples
            W = make(0.0, zeros(1), zeros(1); rng = Xoshiro(k))
            calculate_step!(W, dtold, nothing, nothing)
            accept_step!(W, dtold, nothing, nothing)
            resize!(W, 2, 2)
            reject_step!(W, dtnew, nothing, nothing)
            accepted[k, :] .= (W.dW[2], W.dZ[2]) ./ sqrt(dtnew)
            accept_step!(W, dtold - dtnew, nothing, nothing)
            remainder[k, :] .= (W.dW[2], W.dZ[2]) ./ sqrt(dtold - dtnew)
        end
        for i in 1:2, x in (accepted[:, i], remainder[:, i])
            @test abs(mean(x)) < 0.08
            @test abs(var(x) - 1) < 0.11
        end
        for i in 1:2
            @test abs(cor(accepted[:, i], remainder[:, i])) < 0.08
        end
    end

    @testset "S₂ left over from an overwritten step, dt = $dt" for dt in (0.01, 0.9)
        nsamples = 4000
        x = zeros(nsamples)
        for k in 1:nsamples
            W = WienerProcess!(0.0, zeros(1), zeros(1); rng = Xoshiro(k))
            calculate_step!(W, 0.5, nothing, nothing)
            reject_step!(W, 0.4, nothing, nothing)
            calculate_step!(W, dt, nothing, nothing)
            resize!(W, 2, 2)
            x[k] = W.dW[2] / sqrt(dt)
        end
        @test abs(var(x) - 1) < 0.11
    end

    @testset "pending increment sharing a popped stack buffer" begin
        W = WienerProcess(
            0.0, zeros(2), zeros(2); rswm = RSWM(adaptivealg = :RSwM1), rng = Xoshiro(7)
        )
        calculate_step!(W, 0.5, nothing, nothing)
        reject_step!(W, 0.2, nothing, nothing)
        accept_step!(W, 0.1, nothing, nothing)
        @test W.dW === W.S₁.data[1][2]
        resize!(W, 5, 6)
        @test !any(iszero, W.dW[3:5])
        @test !any(iszero, W.dZ[3:6])
    end

    @testset "resize before any step draws nothing, t0 = $t0" for t0 in (0.0, 10.0, -2.0)
        for make in (WienerProcess, WienerProcess!)
            W = make(t0, zeros(2), zeros(2); rng = Xoshiro(1))
            resize!(W, 4, 5)
            resize!(W, 6, 7)
            @test W.rng == Xoshiro(1)
            @test W.dW == zeros(6) && W.dZ == zeros(7)
        end
    end

    @testset "first step as wide as t0 is still pending" begin
        for make in (WienerProcess, WienerProcess!)
            W = make(0.5, zeros(2), zeros(2); rng = Xoshiro(1))
            calculate_step!(W, 0.5, nothing, nothing)
            resize!(W, 3, 3)
            @test !iszero(W.dW[3]) && !iszero(W.dZ[3])
        end
    end

    @testset "reinit! and solve after resize, iip = $iip" for iip in (true, false)
        bridge = iip ? BrownianBridge! : BrownianBridge
        make = iip ? WienerProcess! : WienerProcess
        for W in (
                bridge(0.0, 1.0, zeros(2), ones(2), zeros(2), ones(2); rng = Xoshiro(1)),
                make(0.0, zeros(2), zeros(2); rng = Xoshiro(1)),
            )
            resize!(W, 3, 4)
            @test length.(W.W) == [3] && length.(W.Z) == [4]
            reinit!(W, 0.25; setup_next = true)
            accept_step!(W, 0.25, nothing, nothing)
            sol = solve(NoiseProblem(W, (0.0, 1.0)); dt = 0.25)
            @test all(==(3), length.(sol.W)) && all(==(4), length.(sol.Z))
        end
        W = bridge(0.0, 1.0, zeros(2), ones(2), zeros(2), ones(2); rng = Xoshiro(1))
        resize!(W, 3, 4)
        sol = solve(NoiseProblem(W, (0.0, 1.0)); dt = 0.25)
        @test sol.curW[1:2] ≈ ones(2) && sol.curZ[1:2] ≈ ones(2)

        W = make(0.0, [1.0, 2.0], [3.0, 4.0]; rng = Xoshiro(1))
        calculate_step!(W, 0.25, nothing, nothing)
        accept_step!(W, 0.25, nothing, nothing)
        resize!(W, 3, 1)
        @test length.(W.W) == [2, 2] && length.(W.Z) == [2, 2]
        reinit!(W, 0.25; erase_sol = false)
        @test W.curW == [1.0, 2.0, 0.0] && W.curZ == [3.0]
        @test W.W[1] == [1.0, 2.0] && W.Z[1] == [3.0, 4.0]
        reinit!(W, 0.25; setup_next = true)
        @test W.W == [[1.0, 2.0, 0.0]] && W.Z == [[3.0]]
        accept_step!(W, 0.25, nothing, nothing)
        @test length.(W.W) == [3, 3] && length.(W.Z) == [1, 1]
    end

    @testset "correlated processes keep both lengths" begin
        Γ = [1.0 0.3; 0.3 1.0]
        for make in (CorrelatedWienerProcess, CorrelatedWienerProcess!)
            W = make(Γ, 0.0, zeros(2), zeros(2); rng = Xoshiro(1))
            for (n, m) in ((3, 2), (2, 5), (2, 4))
                @test_throws ArgumentError resize!(W, n, m)
            end
            @test resize!(W, 2, 2) === W
            @test W.rng == Xoshiro(1)
            calculate_step!(W, 0.1, nothing, nothing)
            @test length(W.dW) == length(W.dZ) == 2
        end
    end

    @testset "non-resizable buffers are rejected before any change" begin
        for W in (
                WienerProcess(0.0, SVector(0.0, 0.0), SVector(0.0, 0.0); rng = Xoshiro(1)),
                WienerProcess!(0.0, MVector(0.0, 0.0), MVector(0.0, 0.0); rng = Xoshiro(1)),
            )
            calculate_step!(W, 0.2, nothing, nothing)
            rng = copy(W.rng)
            dW = copy(W.dW)
            @test_throws ArgumentError resize!(W, 3, 2)
            @test_throws ArgumentError resize!(W, 2, 3)
            @test W.rng == rng && W.dW == dW
            @test resize!(W, 2, 2) === W
        end
    end
end
