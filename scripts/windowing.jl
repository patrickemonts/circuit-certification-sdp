# Cheaper programs for bounding layer t: cut the program at t, and restrict it
# to the backward light cone of the observable. Compared with the full program.
#
#   julia --project=. scripts/windowing.jl --N 6 --steps 4 --configs 1:5,2:1 --noise none,depolarizing
#   julia --project=. scripts/windowing.jl --help
#
# Modes (all are relaxations of the full program, hence valid bounds):
#   full   — one program over all layers, objective swapped per (t, O)
#   cut    — for each t one program over layers 1..t (later layers dropped)
#   lc<m>  — for each (t, O) one program over layers 1..t whose generators at
#            layer s are restricted to the backward light cone of O, widened by
#            m sites (lightcone_windows)

using CircuitSDP
using DelimitedFiles
using Printf
include(joinpath(@__DIR__, "cli.jl"))

s = cli_settings("Full program vs time cut vs light-cone windows for the noisy Trotter circuit (Néel state).")
add_circuit_args!(s; N = 6, steps = 4)
add_solver_args!(s)
@add_arg_table! s begin
    "--p"
        help = "noise probability per site and Trotter step"
        arg_type = Float64
        default = 0.02
    "--noise"
        help = "comma-separated noise models: none, depolarizing, dephasing"
        default = "none,depolarizing"
    "--configs"
        help = "comma-separated level:range pairs"
        default = "1:5,2:1"
    "--margins"
        help = "comma-separated light-cone margins (empty: no light-cone runs)"
        default = "0"
    "--modes"
        help = "comma-separated subset of full, cut, lc (light cone, one run per margin)"
        default = "full,cut,lc"
    "--reference"
        help = "reference values: density (exact, N ≲ 12), mps (MPS; trajectories with noise), none, or auto (density for N ≤ 10, else mps)"
        default = "auto"
        range_tester = x -> x in ("auto", "density", "mps", "none")
    "--ntraj"
        help = "number of MPS trajectories for the noisy mps reference"
        arg_type = Int
        default = 400
    "--out"
        help = "output CSV (default: results/windowing_N{N}.csv)"
        default = ""
end
args = parse_cli(s)
N, steps, dt, p = args[:N], args[:steps], args[:dt], args[:p]
configs = parse_configs(args[:configs])
margins = isempty(args[:margins]) ? Int[] : parse_list(Int, args[:margins])
optimizer = optimizer_by_name(args[:solver])
symmetries = args[:symmetries]
modes = Set(strip.(split(args[:modes], ",")))
reference = args[:reference] == "auto" ? (N ≤ 10 ? "density" : "mps") : args[:reference]
outfile = isempty(args[:out]) ? "results/windowing_N$N.csv" : args[:out]

ψ0 = neel(N)
c = N ÷ 2
obs = [("Z$c", observable(pauli(c => 'Z'))),
       ("Z$(c)Z$(c+1)", observable(pauli(c => 'Z', c + 1 => 'Z'))),
       ("X$(c)X$(c+1)", observable(pauli(c => 'X', c + 1 => 'X')))]
available = Dict("none" => PauliChannel[], "depolarizing" => depolarizing(N, p), "dephasing" => dephasing(N, p))
models = [(m, available[m]) for m in strip.(split(args[:noise], ","))]

"""Reference values (layers × observables) and their tolerance for the inside-band check."""
function reference_values(circ, ψ0, O)
    reference == "density" && return simulate_density(circ, ψ0, O), 1e-5
    reference == "none" && return fill(NaN, nlayers(circ) + 1, length(O)), Inf
    isempty(circ.noise[end]) && return first(simulate_mps(circ, ψ0, O)), 1e-5
    m, se = simulate_trajectories(circ, ψ0, O; ntraj = args[:ntraj])
    return m, 4 * maximum(se) + 1e-5     # statistical: allow four standard errors
end

size_of(rel) = (sum(length(b.strings) for b in rel.bases), maximum(length(b) for b in rel.bases))

rows = Any[["noise" "p" "level" "range" "mode" "layer" "time" "observable" "exact" "reference" "lower" "upper" "status" "build_s" "solve_s" "moments" "max_gens"]]
function record!(name, level, range, mode, t, circ, k, ex, tol, r, build, solve, rel)
    lo, hi, st = r
    mom, mg = size_of(rel)
    flag = (isnan(ex) || lo - tol ≤ ex ≤ hi + tol) ? "" : "  <-- outside"
    @printf("%-6s %3d %5.2f %-5s exact %8.5f [%8.5f, %8.5f] width %.2e  build %5.1fs solve %6.1fs  moments %6d gens %4d%s\n",
            mode, t, circ.times[t+1], obs[k][1], ex, lo, hi, hi - lo, build, solve, mom, mg, flag)
    push!(rows, [name (isempty(circ.noise[end]) ? 0.0 : p) level range mode t circ.times[t+1] obs[k][1] ex reference lo hi string(st) build solve mom mg])
    flush(stdout)
end

# warm-up: compile every code path on a tiny circuit so that the timings below
# measure building and solving, not Julia compilation
let wc = trotter_heisenberg(2; dt, steps = 1, noise = depolarizing(2, 0.01)), wO = observable(pauli(1 => 'Z'))
    for kw in ((;), (layers = 1,), (layers = 1, windows = lightcone_windows(wc, wO, 1)))
        bounds(relaxation(wc, neel(2); level = 1, kw...), wO, 1; optimizer)
    end
end

for (name, noise) in models, (level, range) in configs
    circ = trotter_heisenberg(N; dt, steps, noise)
    tr = @elapsed exact, tol = reference_values(circ, ψ0, last.(obs))
    @printf("reference (%s) computed in %.1f s\n", reference, tr)
    L = nlayers(circ)
    @printf("\n===== %s (p = %.3f), level %d, range %d, %d layers\n", name, isempty(noise) ? 0.0 : p, level, range, L)
    totals = Dict{String,Float64}()

    # full program
    if "full" in modes
    tb = @elapsed rel = relaxation(circ, ψ0; level, range, symmetries)
    totals["full"] = tb
    for t in 1:L, k in eachindex(obs)
        ts = @elapsed r = bounds(rel, obs[k][2], t; optimizer)
        totals["full"] += ts
        record!(name, level, range, "full", t, circ, k, exact[t+1, k], tol, r, (t == 1 && k == 1) ? tb : 0.0, ts, rel)
    end
    end

    # cut at t
    if "cut" in modes
    totals["cut"] = 0.0
    for t in 1:L
        tb = @elapsed relt = relaxation(circ, ψ0; level, range, symmetries, layers = t)
        totals["cut"] += tb
        for k in eachindex(obs)
            ts = @elapsed r = bounds(relt, obs[k][2], t; optimizer)
            totals["cut"] += ts
            record!(name, level, range, "cut", t, circ, k, exact[t+1, k], tol, r, k == 1 ? tb : 0.0, ts, relt)
        end
    end
    end

    # backward light cone, per observable
    for m in ("lc" in modes ? margins : Int[])
        mode = "lc$m"
        totals[mode] = 0.0
        for t in 1:L, k in eachindex(obs)
            tb = @elapsed rell = relaxation(circ, ψ0; level, range, symmetries, layers = t,
                                            windows = lightcone_windows(circ, obs[k][2], t; margin = m))
            ts = @elapsed r = bounds(rell, obs[k][2], t; optimizer)
            totals[mode] += tb + ts
            record!(name, level, range, mode, t, circ, k, exact[t+1, k], tol, r, tb, ts, rell)
        end
    end
    println("   total seconds per mode: ", join(("$k = $(round(v, digits = 1))" for (k, v) in sort(collect(totals))), ", "))
    writedlm(outfile, reduce(vcat, rows), ',')
end
println("\nwrote $outfile")
