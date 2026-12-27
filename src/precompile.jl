@setup_workload begin
    process = WienerProcess(0.0, 0.0; rng = Xoshiro(0))

    @compile_workload begin
        calculate_step!(process, 0.1, nothing, nothing)
        accept_step!(process, 0.1, nothing, nothing, false)
        process(0.05)
        reject_step!(process, 0.05, nothing, nothing)
        accept_step!(process, 0.05, nothing, nothing, false)
        process(0.1)

        for W in (
                WienerProcess(0.0, 0.0, 0.0),
                WienerProcess(0.0, 0.0),
                WienerProcess!(0.0, zeros(2), zeros(2)),
                WienerProcess!(0.0, zeros(2)),
            )
            sol = DiffEqBase.solve(SciMLBase.NoiseProblem(W, (0.0, 1.0)); dt = 0.1)
            sol(0.55)
        end
    end
end
