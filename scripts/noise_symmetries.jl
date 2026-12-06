# Which symmetries of the Heisenberg Trotter circuit survive Pauli noise?
#
#   julia --project=. scripts/noise_symmetries.jl --N 4 --steps 8 --p 0.05
#
# For each noise model (applied after every Trotter step) and each candidate
# Q ∈ {S^x_tot, S^y_tot, S^z_tot, W = Σ_{i<j} σ_i·σ_j, S²}:
#   weak   — U† E†(Q) U = λ Q per Trotter step: λ = 1 conserved, λ < 1 decays
#            by a known factor (still a linear constraint), "broken" otherwise
#   strong — gates and every Kraus Pauli commute with Q, so Qρ = 0 is preserved
#            (needed for the annihilator constraint M(t) q = 0)
# and checks numerically with the exact density matrix (N = 4):
#   ⟨Q⟩_t vs λ^steps ⟨Q⟩_0 for a tilted product state, and ⟨(S^z_tot)²⟩_t for Néel.

using CircuitSDP
using Printf
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("Which symmetries of the Heisenberg Trotter circuit survive Pauli noise (with density-matrix check)?")
add_circuit_args!(s; N = 4, steps = 8)
@add_arg_table! s begin
    "--p"
        help = "noise probability per site (per bond for 2-qubit noise) and Trotter step"
        arg_type = Float64
        default = 0.05
end
args = parse_cli(s)
N, dt, steps, p = args[:N], args[:dt], args[:steps], args[:p]
models = [("none", PauliChannel[]),
          ("depolarizing", depolarizing(N, p)),
          ("dephasing (Z)", dephasing(N, p)),
          ("bit flip (X)", bitflip(N, p)),
          ("Y flip", local_pauli_noise(N, 0, p, 0)),
          ("XY noise", local_pauli_noise(N, p / 2, p / 2, 0)),
          ("2q depol. on bonds", [depolarizing2(i, i + 1, p) for i in 1:N-1])]
cands = [("Sx", total_spin(N, 'X')), ("Sy", total_spin(N, 'Y')), ("Sz", total_spin(N, 'Z')),
         ("W", spin_pairs(N)), ("S²", total_spin_squared(N))]
tilted = ProductState([(sin(0.4k), 0.3 * cos(0.4k), sqrt(1 - sin(0.4k)^2 - 0.09cos(0.4k)^2)) for k in 1:N])

@printf("N = %d, p = %.2f per site and Trotter step, dt = %.2f, %d steps\n\n", N, p, dt, steps)
@printf("%-20s", "noise")
foreach(c -> @printf(" %-22s", c[1] * ": weak / strong"), cands)
println()
for (name, noise) in models
    circ = trotter_heisenberg(N; dt, steps, noise)
    @printf("%-20s", name)
    for (qn, Q) in cands
        λs = [layer_eigenvalue(Q, circ, t) for t in 1:nlayers(circ)]
        weak = any(isnothing, λs) ? "broken" :
               (prod(λs) ≈ 1 ? "conserved" : @sprintf("λ=%.4f", prod(λs[1:2])))
        strong = all(is_strongly_conserved(Q, circ, t) for t in 1:nlayers(circ)) ? "yes" : "no"
        @printf(" %-22s", "$weak / $strong")
    end
    println()
end

println("\nNumerical check with the density matrix (deviation from the predicted value at the final layer):")
@printf("%-20s %12s %12s %12s %12s %16s\n", "noise", "Sx", "Sy", "Sz", "W", "⟨Sz²⟩ Néel")
for (name, noise) in models
    circ = trotter_heisenberg(N; dt, steps, noise)
    vals = simulate_density(circ, tilted, last.(cands[1:4]))
    devs = String[]
    for (k, (_, Q)) in enumerate(cands[1:4])
        λs = [layer_eigenvalue(Q, circ, t) for t in 1:nlayers(circ)]
        if any(isnothing, λs)
            push!(devs, @sprintf("(%.3f)", abs(vals[end, k] - vals[1, k])))   # drift, no prediction
        else
            push!(devs, @sprintf("%.1e", abs(vals[end, k] - prod(λs) * vals[1, k])))
        end
    end
    sz2 = simulate_density(circ, neel(N), [Observable([(c1 * c2, mul(P1, P2)[2]) for (c1, P1) in total_spin(N, 'Z') for (c2, P2) in total_spin(N, 'Z')])])
    @printf("%-20s %12s %12s %12s %12s %16.2e\n", name, devs..., maximum(abs.(sz2)))
end
println("\n(parentheses: no linear law exists; the number is the drift |⟨Q⟩_T - ⟨Q⟩_0|)")
