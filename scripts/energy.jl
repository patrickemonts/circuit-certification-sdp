# Energy and symmetry generators along the Trotter circuit, for several dt.
#
#   julia --project=. scripts/energy.jl --N 4 --T 2.0

using CircuitSDP
using DelimitedFiles
using Printf
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("Energy and total-spin observables along the Trotter circuit for several dt (Néel state, exact).")
@add_arg_table! s begin
    "--N"
        help = "number of sites"
        arg_type = Int
        default = 4
    "--T"
        help = "final time"
        arg_type = Float64
        default = 2.0
    "--dts"
        help = "comma-separated Trotter steps"
        default = "0.25,0.125,0.0625,0.03125,0.015625"
    "--out"
        help = "output CSV (default: results/energy_N{N}.csv)"
        default = ""
end
args = parse_cli(s)
N, T = args[:N], args[:T]
ψ0 = neel(N)
H = heisenberg_energy(N)
obs = [H, total_spin_squared(N), total_spin(N, 'Z')]
E0, S20, Sz0 = expectation.(Ref(ψ0), obs)
@printf("N = %d, Néel: E0 = %.6f, <S²> = %.6f, <Sz> = %.6f\n", N, E0, S20, Sz0)

c1 = trotter_heisenberg(N; dt = 0.1, steps = 1)
@printf("exactly conserved by the brickwork layers: H %s, S² %s, Sz %s, Sx %s\n",
        all(is_conserved(H, l) for l in c1.layers), all(is_conserved(total_spin_squared(N), l) for l in c1.layers),
        all(is_conserved(total_spin(N, 'Z'), l) for l in c1.layers), all(is_conserved(total_spin(N, 'X'), l) for l in c1.layers))

rows = Any[["dt" "layer" "time" "energy" "S2" "Sz"]]
@printf("\n%7s %14s %14s %14s %10s %10s\n", "dt", "max|ΔE| all", "max|ΔE| steps", "|ΔE| at T", "max|ΔS²|", "max|ΔSz|")
for dt in parse_list(Float64, args[:dts])
    circ = trotter_heisenberg(N; dt, steps = round(Int, T / dt))
    v = simulate_exact(circ, ψ0, obs)
    dE = abs.(v[:, 1] .- E0)
    full = 1:2:size(v, 1)                      # t = 0 and ends of full Trotter steps
    @printf("%7.4f %14.2e %14.2e %14.2e %10.1e %10.1e\n", dt, maximum(dE), maximum(dE[full]), dE[end],
            maximum(abs.(v[:, 2] .- S20)), maximum(abs.(v[:, 3] .- Sz0)))
    for t in 0:nlayers(circ)
        push!(rows, [dt t circ.times[t+1] v[t+1, 1] v[t+1, 2] v[t+1, 3]])
    end
end
out = isempty(args[:out]) ? "results/energy_N$N.csv" : args[:out]
writedlm(out, reduce(vcat, rows), ',')
println("\nwrote $out")
