# SDP bounds vs exact state-vector simulation for a small Heisenberg chain.
#
#   julia --project=. scripts/compare_exact.jl --N 4 --steps 8 --configs 1:3,2:1
#   julia --project=. scripts/compare_exact.jl --help

using CircuitSDP
using Printf
using DelimitedFiles
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("SDP bounds vs exact state-vector simulation of the Trotterised Heisenberg chain (Néel state).")
add_circuit_args!(s; N = 4, steps = 6)
add_solver_args!(s)
@add_arg_table! s begin
    "--configs"
        help = "comma-separated level:range pairs (default: 1:N-1,2:1)"
        default = ""
    "--split"
        help = "circuit layers: brick (two per Trotter step) or gate (one gate per layer)"
        default = "brick"
        range_tester = x -> x in ("brick", "gate")
    "--out"
        help = "output CSV (default: results/exact_N{N}_{split}_{solver}.csv)"
        default = ""
end
args = parse_cli(s)
N, steps, dt = args[:N], args[:steps], args[:dt]
configs = parse_configs(isempty(args[:configs]) ? "1:$(N-1),2:1" : args[:configs])
solver = lowercase(args[:solver])
optimizer = optimizer_by_name(solver)
symmetries = args[:symmetries]
split_mode = Symbol(args[:split])

circ = trotter_heisenberg(N; J = 1.0, dt, steps, split = split_mode)
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
exact = simulate_exact(circ, ψ0, last.(obs))

mkpath("results")
outfile = isempty(args[:out]) ? "results/exact_N$(N)_$(split_mode)_$(solver).csv" : args[:out]
rows = Any[["level" "range" "layer" "time" "observable" "exact" "lower" "upper" "status"]]

for (level, range) in configs
    t0 = time()
    rel = relaxation(circ, ψ0; level, range, symmetries)
    st = summary_stats(rel)
    @printf("\n== level %d, range %d: %d generators, %d moments per layer, %d/%d dynamics constraints closed/open (build %.1fs)\n",
            level, range, st.gens[1], st.strings[1], sum(st.closed), sum(st.open), time() - t0)
    @printf("%5s %6s  %-8s %9s %9s %9s %8s\n", "layer", "time", "obs", "exact", "lower", "upper", "width")
    for t in 1:nlayers(circ), (k, (name, O)) in enumerate(obs)
        lo, hi, status = bounds(rel, O, t; optimizer)
        ex = exact[t+1, k]
        flag = (lo - 1e-5 ≤ ex ≤ hi + 1e-5) ? "" : "  <-- exact outside band"
        @printf("%5d %6.3f  %-8s %9.5f %9.5f %9.5f %8.5f%s\n", t, circ.times[t+1], name, ex, lo, hi, hi - lo, flag)
        push!(rows, [level range t circ.times[t+1] name ex lo hi string(status)])
        flush(stdout)
    end
    @printf("   total %.1fs\n", time() - t0)
    writedlm(outfile, reduce(vcat, rows), ',')
end
println("\nwrote $outfile")
