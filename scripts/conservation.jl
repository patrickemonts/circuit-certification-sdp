# Effect of conservation-law constraints on the SDP bounds (N = 4, level 1).
#
#   julia --project=. scripts/conservation.jl --N 4 --steps 8 --level 1 --eps 0.03
#
# Symmetries are switched off explicitly (`symmetries = false`) and added by
# hand so that each variant is controlled. Variants:
#   base      — dynamics + positivity only
#   symmetry  — ⟨S²⟩, ⟨S^x,y,z_tot⟩ conserved (exact SU(2) invariants of every gate)
#               and S^z_tot|ψ_t⟩ = 0 (Néel is an S^z_tot = 0 eigenstate; pure case)
#   energy=ε  — |⟨H⟩_t − E0| ≤ ε at every layer; ε = 0 is infeasible for the
#               circuit, ε = 0.03 just covers the observed Trotter drift (not rigorous)

using CircuitSDP
using DelimitedFiles
using Printf
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("Effect of conservation-law constraints (symmetries, energy window) on the SDP bounds.")
add_circuit_args!(s; N = 4, steps = 8)
@add_arg_table! s begin
    "--level"
        help = "NPA level"
        arg_type = Int
        default = 1
    "--range"
        help = "maximal generator span (default: N-1)"
        arg_type = Int
        default = -1
    "--eps"
        help = "half-width ε of the (non-rigorous) energy window"
        arg_type = Float64
        default = 0.03
    "--solver"
        help = "SDP solver: mosek (dualised), scs or clarabel"
        default = "mosek"
    "--out"
        help = "output CSV (default: results/conservation_N{N}.csv)"
        default = ""
end
args = parse_cli(s)
N, steps, dt = args[:N], args[:steps], args[:dt]
level = args[:level]
rng = args[:range] < 0 ? N - 1 : args[:range]
ε = args[:eps]
optimizer = optimizer_by_name(args[:solver])
circ = trotter_heisenberg(N; dt, steps)
ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
exact = simulate_exact(circ, ψ0, last.(obs))
H = heisenberg_energy(N)
E0 = expectation(ψ0, H)
sym = (conserved = Observable[total_spin_squared(N), (total_spin(N, a) for a in "XYZ")...],
       annihilators = [total_spin(N, 'Z')])
nosym = (symmetries = false,)
variants = [("base", nosym), ("symmetry", merge(nosym, sym)),
            ("energy=$ε", merge(nosym, (windows_on = [(H, E0, ε)],))),
            ("symmetry+energy=$ε", merge(nosym, sym, (windows_on = [(H, E0, ε)],)))]

rows = Any[["variant" "layer" "time" "observable" "exact" "lower" "upper" "status"]]
for (name, kw) in variants
    rel = relaxation(circ, ψ0; level, range = rng, kw...)
    @printf("\n== %s (extra constraints per layer: %d)\n", name, rel.extra[1])
    for t in 1:nlayers(circ), (k, (oname, O)) in enumerate(obs)
        lo, hi, st = bounds(rel, O, t; optimizer)
        ex = exact[t+1, k]
        flag = (lo - 1e-5 ≤ ex ≤ hi + 1e-5) ? "" : "  <-- exact outside band"
        iseven(t) && @printf("%3d %5.2f %-5s exact %8.5f  [%8.5f, %8.5f] width %.4f%s\n",
                             t, circ.times[t+1], oname, ex, lo, hi, hi - lo, flag)
        push!(rows, [name t circ.times[t+1] oname ex lo hi string(st)])
    end
    flush(stdout)
end
out = isempty(args[:out]) ? "results/conservation_N$N.csv" : args[:out]
writedlm(out, reduce(vcat, rows), ',')
println("\nwrote $out")
