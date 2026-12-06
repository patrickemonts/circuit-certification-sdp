# Effect of conservation-law constraints on the SDP bounds (N = 4, level 1).
#
#   julia --project=. scripts/conservation.jl     (writes results/conservation_N4.csv)
#
# Symmetries are switched off explicitly (`symmetries = false`) and added by
# hand so that each variant is controlled. Variants:
#   base      — dynamics + positivity only
#   symmetry  — ⟨S²⟩, ⟨S^x,y,z_tot⟩ conserved (exact SU(2) invariants of every gate)
#               and S^z_tot|ψ_t⟩ = 0 (Néel is an S^z_tot = 0 eigenstate; pure case)
#   energy=   — |⟨H⟩_t − E0| ≤ ε at every layer; ε = 0 is infeasible for the
#               circuit, ε = 0.03 just covers the observed Trotter drift (not rigorous)

using CircuitSDP
using DelimitedFiles
using Printf

N, steps, dt = 4, 8, 0.25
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
            ("energy=0.03", merge(nosym, (windows_on = [(H, E0, 0.03)],))),
            ("symmetry+energy=0.03", merge(nosym, sym, (windows_on = [(H, E0, 0.03)],)))]

rows = Any[["variant" "layer" "time" "observable" "exact" "lower" "upper" "status"]]
for (name, kw) in variants
    rel = relaxation(circ, ψ0; level = 1, kw...)
    @printf("\n== %s (extra constraints per layer: %d)\n", name, rel.extra[1])
    for t in 1:nlayers(circ), (k, (oname, O)) in enumerate(obs)
        lo, hi, st = bounds(rel, O, t)
        ex = exact[t+1, k]
        flag = (lo - 1e-5 ≤ ex ≤ hi + 1e-5) ? "" : "  <-- exact outside band"
        iseven(t) && @printf("%3d %5.2f %-5s exact %8.5f  [%8.5f, %8.5f] width %.4f%s\n",
                             t, circ.times[t+1], oname, ex, lo, hi, hi - lo, flag)
        push!(rows, [name t circ.times[t+1] oname ex lo hi string(st)])
    end
    flush(stdout)
end
writedlm("results/conservation_N4.csv", reduce(vcat, rows), ',')
println("\nwrote results/conservation_N4.csv")
