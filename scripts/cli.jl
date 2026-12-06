# Shared command-line handling for the data-producing scripts.
#
# Usage in a script:
#     include(joinpath(@__DIR__, "cli.jl"))
#     s = cli_settings("description")
#     add_circuit_args!(s; N = 4, steps = 6)      # --N --steps --dt
#     add_solver_args!(s)                         # --solver --no-symmetries
#     @add_arg_table! s begin ... end             # script-specific options
#     args = parse_cli(s)

using ArgParse

cli_settings(description) = ArgParseSettings(; description, autofix_names = true)

function add_circuit_args!(s; N = 4, steps = 6, dt = 0.25)
    @add_arg_table! s begin
        "--N"
            help = "number of sites"
            arg_type = Int
            default = N
        "--steps"
            help = "number of Trotter steps (two brickwork layers each)"
            arg_type = Int
            default = steps
        "--dt"
            help = "Trotter step"
            arg_type = Float64
            default = dt
    end
    return s
end

function add_solver_args!(s)
    @add_arg_table! s begin
        "--solver"
            help = "SDP solver: mosek (dualised), scs or clarabel"
            default = "mosek"
            range_tester = x -> lowercase(x) in ("mosek", "scs", "clarabel")
        "--no-symmetries"
            help = "do not add the exact symmetry constraints (default_symmetries)"
            action = :store_true
    end
    return s
end

"""Parse \"1:3,2:1\" (or \"level:range:every\" triples) into a vector of tuples."""
function parse_configs(str::AbstractString; triples = false)
    map(split(str, ",")) do c
        v = parse.(Int, split(strip(c), ":"))
        length(v) in (2, 3) || error("config '$c' must be level:range" * (triples ? "[:every]" : ""))
        triples ? (v[1], v[2], length(v) > 2 ? v[3] : 1) : (v[1], v[2])
    end
end

"""Parse a comma-separated list of numbers."""
parse_list(T, str::AbstractString) = parse.(T, strip.(split(str, ",")))

"""Parse the command line; symbols as keys, `--no-symmetries` turned into `symmetries`."""
function parse_cli(s)
    args = parse_args(s; as_symbols = true)
    if haskey(args, :no_symmetries)
        args[:symmetries] = !pop!(args, :no_symmetries)
    end
    return args
end
