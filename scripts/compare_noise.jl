# SDP bounds for the noisy Trotter circuit vs exact density matrix and MPS trajectories.
#
#   julia --project=. scripts/compare_noise.jl      (writes results/noise_N$N.csv)
#
# Environment: N (4), P (noise probability per site and Trotter step, 0.02),
# STEPS (8), CONFIGS (level:range[:every], default "1:N-1"; with `every` = k only
# every k-th layer is bounded, to save time at high levels), NTRAJ (200).

using CircuitSDP
using DelimitedFiles
using Printf

N = parse(Int, get(ENV, "N", "4"))
dt = 0.25
steps = parse(Int, get(ENV, "STEPS", "8"))
p = parse(Float64, get(ENV, "P", "0.02"))
configs = map(split(get(ENV, "CONFIGS", "1:$(N-1)"), ",")) do c
    v = parse.(Int, split(c, ":"))
    (v[1], v[2], length(v) > 2 ? v[3] : 1)
end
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
    for (level, range, every) in configs
    tc = time()
    rel = relaxation(circ, ψ0; level, range)
    @printf("\n== %s (p = %.3f), level %d, range %d: %d decaying/conserved invariants, %d annihilators; max |traj - ρ|/se = %.1f\n",
            name, isempty(noise) ? 0.0 : p, level, range, length(sym.conserved), length(sym.annihilators),
            maximum(abs.(tm .- ρv) ./ max.(ts, 1e-12)))
    for t in 1:nlayers(circ), (k, (oname, O)) in enumerate(obs)
        t % every == 0 || continue
        lo, hi, st = bounds(rel, O, t)
        flag = (lo - 1e-5 ≤ ρv[t+1, k] ≤ hi + 1e-5) ? "" : "  <-- outside"
        (every > 1 || t % 4 == 0) && @printf("%3d %5.2f %-5s ρ %8.5f  traj %8.5f±%.3f  [%8.5f, %8.5f]%s\n",
                             t, circ.times[t+1], oname, ρv[t+1, k], tm[t+1, k], ts[t+1, k], lo, hi, flag)
        push!(rows, [name (isempty(noise) ? 0.0 : p) level range t circ.times[t+1] oname ρv[t+1, k] tm[t+1, k] ts[t+1, k] lo hi string(st)])
    end
    @printf("   total %.0fs\n", time() - tc)
    flush(stdout)
    writedlm("results/noise_N$N.csv", reduce(vcat, rows), ',')
    end
end
println("\nwrote results/noise_N$N.csv")
