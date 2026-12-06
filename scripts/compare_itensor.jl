# SDP bounds vs ITensor MPS (TEBD) simulation of the same Trotter circuit.
#
#   N=4 julia --project=. scripts/compare_itensor.jl
#
# Environment: SOLVER (mosek|scs|clarabel), SYMMETRIES (1|0), N (default 4), STEPS (4), DT (0.25),
# CONFIGS (level:range pairs, default "1:3,2:1"), MAXDIM (MPS bond
# dimension, 512), LIGHTCONE (1 = build one program per final layer t with
# generators restricted to the backward light cone of the observable, plus
# MARGIN sites on each side; 0 = one program over all layers and all sites).
# For N ≤ 14 the exact state-vector result is added as a cross-check.

using CircuitSDP
using Printf
using DelimitedFiles

N = parse(Int, get(ENV, "N", "4"))
steps = parse(Int, get(ENV, "STEPS", "4"))
dt = parse(Float64, get(ENV, "DT", "0.25"))
configs = [Tuple(parse.(Int, split(c, ":"))) for c in split(get(ENV, "CONFIGS", "1:3,2:1"), ",")]
maxdim = parse(Int, get(ENV, "MAXDIM", "512"))
lightcone = get(ENV, "LIGHTCONE", "0") == "1"
margin = parse(Int, get(ENV, "MARGIN", "1"))
solver = lowercase(get(ENV, "SOLVER", "mosek"))
symmetries = get(ENV, "SYMMETRIES", "1") == "1"   # exact SU(2) constraints (default on)

circ = trotter_heisenberg(N; J = 1.0, dt, steps)
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]

t0 = time()
mps, chi = simulate_mps(circ, ψ0, last.(obs); maxdim)
@printf("MPS: N = %d, %d layers, max bond dimension %d (cap %d), %.1fs\n", N, nlayers(circ), maximum(chi), maxdim, time() - t0)
exact = N ≤ 14 ? simulate_exact(circ, ψ0, last.(obs)) : fill(NaN, size(mps))
N ≤ 14 && @printf("max |MPS - exact| = %.2e\n", maximum(abs.(mps - exact)))

mkpath("results")
tag = lightcone ? "lc$(margin)" : "full"
outfile = "results/itensor_N$(N)_$(tag)_$(solver).csv"
rows = Any[["level" "range" "layer" "time" "observable" "mps" "exact" "lower" "upper" "status"]]

for (level, range) in configs
    tc = time()
    @printf("\n== level %d, range %d, %s\n", level, range, lightcone ? "light-cone windows, margin $margin" : "all sites")
    rel = lightcone ? nothing : relaxation(circ, ψ0; level, range, symmetries)
    if rel !== nothing
        st = summary_stats(rel)
        @printf("   %d generators, %d moments per layer, %d/%d dynamics constraints closed/open (build %.1fs)\n",
                st.gens[1], st.strings[1], sum(st.closed), sum(st.open), time() - tc)
    end
    @printf("%5s %6s  %-8s %9s %9s %9s %8s %7s\n", "layer", "time", "obs", "MPS", "lower", "upper", "width", "sec")
    for t in 1:nlayers(circ), (k, (name, O)) in enumerate(obs)
        ts = time()
        r = rel
        if lightcone
            r = relaxation(circ, ψ0; level, range, symmetries, layers = t,
                           windows = lightcone_windows(circ, O, t; margin))
        end
        lo, hi, status = bounds(r, O, t)
        ref = mps[t+1, k]
        flag = (lo - 1e-5 ≤ ref ≤ hi + 1e-5) ? "" : "  <-- MPS outside band"
        @printf("%5d %6.3f  %-8s %9.5f %9.5f %9.5f %8.5f %7.1f%s\n", t, circ.times[t+1], name, ref, lo, hi, hi - lo, time() - ts, flag)
        push!(rows, [level range t circ.times[t+1] name ref exact[t+1, k] lo hi string(status)])
        flush(stdout)
    end
    @printf("   total %.1fs\n", time() - tc)
    writedlm(outfile, reduce(vcat, rows), ',')
end
println("\nwrote $outfile")
