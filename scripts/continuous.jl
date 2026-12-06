# Exact continuous-time evolution exp(-iHt)|Néel⟩ (no Trotter error) on a fine
# time grid, for the observables of the comparison scripts.
#
#   julia --project=. scripts/continuous.jl --N 4 --tmax 2.0
#   julia --project=. scripts/continuous.jl --N 6 --tmax 1.0

using CircuitSDP
using DelimitedFiles
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("Exact continuous-time evolution exp(-iHt)|Néel⟩ of the Heisenberg chain on a fine time grid.")
@add_arg_table! s begin
    "--N"
        help = "number of sites"
        arg_type = Int
        default = 4
    "--tmax"
        help = "final time"
        arg_type = Float64
        default = 2.0
    "--points"
        help = "number of time points"
        arg_type = Int
        default = 401
    "--out"
        help = "output CSV (default: results/continuous_N{N}.csv)"
        default = ""
end
args = parse_cli(s)
let N = args[:N], tmax = args[:tmax]
    c = N ÷ 2
    names = ["Z$c", "Z$(c)Z$(c+1)", "X$(c)X$(c+1)"]
    obs = [observable(pauli(c => 'Z')), observable(pauli(c => 'Z', c + 1 => 'Z')),
           observable(pauli(c => 'X', c + 1 => 'X'))]
    times = collect(range(0, tmax; length = args[:points]))
    vals = simulate_continuous(N, neel(N), obs, times)
    out = isempty(args[:out]) ? "results/continuous_N$N.csv" : args[:out]
    writedlm(out, vcat(permutedims(["time"; names]), hcat(times, vals)), ',')
    println("wrote $out")
end
