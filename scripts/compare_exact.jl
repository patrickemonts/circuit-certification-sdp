# SDP bounds vs exact state-vector simulation for a small Heisenberg chain.
#
#   SOLVER=scs julia --project=. scripts/compare_exact.jl
#
# Environment: SOLVER (mosek|scs|clarabel), SYMMETRIES (1|0), N (default 4), STEPS (6), DT (0.25),
# CONFIGS (e.g. "1:3,2:1,2:3", level:range pairs), SPLIT (brick|gate).

using CircuitSDP
using Printf
using DelimitedFiles

N = parse(Int, get(ENV, "N", "4"))
steps = parse(Int, get(ENV, "STEPS", "6"))
dt = parse(Float64, get(ENV, "DT", "0.25"))
configs = [Tuple(parse.(Int, split(c, ":"))) for c in split(get(ENV, "CONFIGS", "1:$(N-1),2:1"), ",")]
solver = lowercase(get(ENV, "SOLVER", "mosek"))
symmetries = get(ENV, "SYMMETRIES", "1") == "1"   # exact SU(2) constraints (default on)
split_mode = Symbol(get(ENV, "SPLIT", "brick"))

circ = trotter_heisenberg(N; J = 1.0, dt, steps, split = split_mode)
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
exact = simulate_exact(circ, ψ0, last.(obs))

mkpath("results")
outfile = "results/exact_N$(N)_$(split_mode)_$(solver).csv"
rows = Any[["level" "range" "layer" "time" "observable" "exact" "lower" "upper" "status"]]

for (level, range) in configs
    t0 = time()
    rel = relaxation(circ, ψ0; level, range, symmetries)
    st = summary_stats(rel)
    @printf("\n== level %d, range %d: %d generators, %d moments per layer, %d/%d dynamics constraints closed/open (build %.1fs)\n",
            level, range, st.gens[1], st.strings[1], sum(st.closed), sum(st.open), time() - t0)
    @printf("%5s %6s  %-8s %9s %9s %9s %8s\n", "layer", "time", "obs", "exact", "lower", "upper", "width")
    for t in 1:nlayers(circ), (k, (name, O)) in enumerate(obs)
        lo, hi, status = bounds(rel, O, t)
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
