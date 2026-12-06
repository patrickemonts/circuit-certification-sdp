# SDP bounds for the noisy Trotter circuit vs exact density matrix and MPS trajectories.
#
#   julia --project=. scripts/compare_noise.jl      (N = 4; writes results/noise_N4.csv)
#
# Environment: P (noise probability per site and Trotter step, 0.02), STEPS (8),
# LEVEL (1), RANGE (3), NTRAJ (200).

using CircuitSDP
using DelimitedFiles
using Printf

N, dt = 4, 0.25
steps = parse(Int, get(ENV, "STEPS", "8"))
p = parse(Float64, get(ENV, "P", "0.02"))
level = parse(Int, get(ENV, "LEVEL", "1"))
range = parse(Int, get(ENV, "RANGE", "3"))
ntraj = parse(Int, get(ENV, "NTRAJ", "200"))
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
models = [("none", PauliChannel[]), ("depolarizing", depolarizing(N, p)), ("dephasing", dephasing(N, p))]

rows = Any[["noise" "p" "level" "range" "layer" "time" "observable" "density" "traj_mean" "traj_se" "lower" "upper" "status"]]
for (name, noise) in models
    circ = trotter_heisenberg(N; dt, steps, noise)
    ρv = simulate_density(circ, ψ0, last.(obs))
    tm, ts = simulate_trajectories(circ, ψ0, last.(obs); ntraj)
    sym = default_symmetries(circ, ψ0)
    rel = relaxation(circ, ψ0; level, range)
    @printf("\n== %s (p = %.3f): %d decaying/conserved invariants, %d annihilators; max |traj - ρ|/se = %.1f\n",
            name, isempty(noise) ? 0.0 : p, length(sym.conserved), length(sym.annihilators),
            maximum(abs.(tm .- ρv) ./ max.(ts, 1e-12)))
    for t in 1:nlayers(circ), (k, (oname, O)) in enumerate(obs)
        lo, hi, st = bounds(rel, O, t)
        flag = (lo - 1e-5 ≤ ρv[t+1, k] ≤ hi + 1e-5) ? "" : "  <-- outside"
        iseven(t) && @printf("%3d %5.2f %-5s ρ %8.5f  traj %8.5f±%.3f  [%8.5f, %8.5f]%s\n",
                             t, circ.times[t+1], oname, ρv[t+1, k], tm[t+1, k], ts[t+1, k], lo, hi, flag)
        push!(rows, [name (isempty(noise) ? 0.0 : p) level range t circ.times[t+1] oname ρv[t+1, k] tm[t+1, k] ts[t+1, k] lo hi string(st)])
    end
    flush(stdout)
end
writedlm("results/noise_N4.csv", reduce(vcat, rows), ',')
println("\nwrote results/noise_N4.csv")
