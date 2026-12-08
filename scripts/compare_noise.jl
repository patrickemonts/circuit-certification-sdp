# SDP bounds for the noisy Trotter circuit vs exact density matrix and MPS trajectories.
#
#   julia --project=. scripts/compare_noise.jl --N 4 --steps 8 --p 0.02
#   julia --project=. scripts/compare_noise.jl --N 6 --steps 4 --configs 1:5,2:1
#   julia --project=. scripts/compare_noise.jl --N 6 --steps 8 --configs 2:1:8 --remainder none,spectral
#   julia --project=. scripts/compare_noise.jl --help

using CircuitSDP
using DelimitedFiles
using Printf
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("SDP bounds for the noisy Trotter circuit vs exact density matrix and MPS trajectories (Néel state).")
add_circuit_args!(s; N = 4, steps = 8)
add_solver_args!(s)
@add_arg_table! s begin
    "--p"
        help = "noise probability per site and Trotter step"
        arg_type = Float64
        default = 0.02
    "--noise"
        help = "comma-separated noise models: none, depolarizing, dephasing"
        default = "none,depolarizing,dephasing"
    "--configs"
        help = "comma-separated level:range[:every] (default: 1:N-1); with every = k only every k-th layer is bounded"
        default = ""
    "--no-prenoise"
        help = "do not impose positivity of the pre-noise state"
        action = :store_true
    "--remainder"
        help = "comma-separated treatments of open dynamics constraints: none, norm, spectral (see relaxation)"
        default = "none"
    "--ntraj"
        help = "number of MPS trajectories"
        arg_type = Int
        default = 200
    "--out"
        help = "output CSV (default: results/noise_N{N}.csv)"
        default = ""
end
args = parse_cli(s)
N, steps, dt, p = args[:N], args[:steps], args[:dt], args[:p]
configs = parse_configs(isempty(args[:configs]) ? "1:$(N-1)" : args[:configs]; triples = true)
ntraj = args[:ntraj]
optimizer = optimizer_by_name(args[:solver])
symmetries = args[:symmetries]
prenoise_psd = !args[:no_prenoise]
remainders = Symbol.(strip.(split(args[:remainder], ",")))
outfile = isempty(args[:out]) ? "results/noise_N$N.csv" : args[:out]
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
available = Dict("none" => PauliChannel[], "depolarizing" => depolarizing(N, p), "dephasing" => dephasing(N, p))
models = [(m, available[m]) for m in strip.(split(args[:noise], ","))]

rows = Any[["noise" "p" "level" "range" "layer" "time" "observable" "density" "traj_mean" "traj_se" "lower" "upper" "status" "remainder"]]
for (name, noise) in models
    circ = trotter_heisenberg(N; dt, steps, noise)
    ρv = simulate_density(circ, ψ0, last.(obs))
    tm, ts = simulate_trajectories(circ, ψ0, last.(obs); ntraj)
    sym = default_symmetries(circ, ψ0)
    for (level, range, every) in configs, remainder in remainders
    tc = time()
    rel = relaxation(circ, ψ0; level, range, symmetries, prenoise_psd, remainder)
    @printf("\n== %s (p = %.3f), level %d, range %d, remainder %s: %d decaying/conserved invariants, %d annihilators; max |traj - ρ|/se = %.1f\n",
            name, isempty(noise) ? 0.0 : p, level, range, remainder, length(sym.conserved), length(sym.annihilators),
            maximum(abs.(tm .- ρv) ./ max.(ts, 1e-12)))
    for t in 1:nlayers(circ), (k, (oname, O)) in enumerate(obs)
        t % every == 0 || continue
        lo, hi, st = bounds(rel, O, t; optimizer)
        flag = (lo - 1e-5 ≤ ρv[t+1, k] ≤ hi + 1e-5) ? "" : "  <-- outside"
        (every > 1 || t % 4 == 0) && @printf("%3d %5.2f %-5s ρ %8.5f  traj %8.5f±%.3f  [%8.5f, %8.5f]%s\n",
                             t, circ.times[t+1], oname, ρv[t+1, k], tm[t+1, k], ts[t+1, k], lo, hi, flag)
        push!(rows, [name (isempty(noise) ? 0.0 : p) level range t circ.times[t+1] oname ρv[t+1, k] tm[t+1, k] ts[t+1, k] lo hi string(st) string(remainder)])
    end
    @printf("   total %.0fs\n", time() - tc)
    flush(stdout)
    writedlm(outfile, reduce(vcat, rows), ',')
    end
end
println("\nwrote $outfile")
