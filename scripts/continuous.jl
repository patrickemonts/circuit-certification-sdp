# Exact continuous-time evolution exp(-iHt)|Néel⟩ (no Trotter error) on a fine
# time grid, for the observables of the comparison scripts.
#
#   julia --project=. scripts/continuous.jl      (writes results/continuous_N{4,6}.csv)

using CircuitSDP
using DelimitedFiles

for (N, tmax) in ((4, 2.0), (6, 1.0))
    c = N ÷ 2
    names = ["Z$c", "Z$(c)Z$(c+1)", "X$(c)X$(c+1)"]
    obs = [observable(pauli(c => 'Z')), observable(pauli(c => 'Z', c + 1 => 'Z')),
           observable(pauli(c => 'X', c + 1 => 'X'))]
    times = collect(range(0, tmax; length = 401))
    vals = simulate_continuous(N, neel(N), obs, times)
    writedlm("results/continuous_N$N.csv", vcat(permutedims(["time"; names]), hcat(times, vals)), ',')
    println("wrote results/continuous_N$N.csv")
end
