# The layered moment-matrix relaxation of notes/setup.md, built with JuMP.
#
# Variables: for every layer t = 1..L a real vector y_t with one entry per Pauli
# string appearing in M(t), y_t[P] = ⟨P⟩ after layer t. Pauli strings are
# Hermitian, so these are real, and M(t)_{uv} = ⟨u v⟩ = phase(u,v) y_t[P(u,v)].
# Layer 0 is the known product state and enters as constants.
#
# The constraints are built once into a JuMP model that the relaxation keeps;
# `bound` only replaces the objective and re-solves.

"""
Index data for one moment matrix: generators, the Pauli strings that appear
as entries, and the sparse map from y to the real embedding
[Re M  -Im M; Im M  Re M] (vectorised column-major).
"""
struct MomentBasis
    gens::Vector{Pauli}
    strings::Vector{Pauli}
    index::Dict{Pauli,Int}
    A::SparseMatrixCSC{Float64,Int}
end

function MomentBasis(gens::Vector{Pauli})
    n = length(gens)
    index = Dict{Pauli,Int}()
    strings = Pauli[]
    I = Int[]; J = Int[]; V = Float64[]
    dim = 2n
    vecidx(r, c) = r + (c - 1) * dim
    for l in 1:n, k in 1:n
        ph, P = mul(gens[k], gens[l])
        idx = get!(index, P) do
            push!(strings, P)
            length(strings)
        end
        re, im_ = real(ph), imag(ph)
        if re != 0
            push!(I, vecidx(k, l)); push!(J, idx); push!(V, re)
            push!(I, vecidx(k + n, l + n)); push!(J, idx); push!(V, re)
        end
        if im_ != 0
            push!(I, vecidx(k + n, l)); push!(J, idx); push!(V, im_)
            push!(I, vecidx(k, l + n)); push!(J, idx); push!(V, -im_)
        end
    end
    A = sparse(I, J, V, dim * dim, length(strings))
    return MomentBasis(gens, strings, index, A)
end

Base.length(b::MomentBasis) = length(b.gens)

"""
The relaxation for a fixed circuit and initial state. `model` holds the
normalisation, PSD and dynamics constraints of all layers (built once);
`bound` sets the objective and re-solves it.
"""
struct CircuitRelaxation
    circuit::Circuit
    state::ProductState
    bases::Vector{MomentBasis}          # bases[t] for layer t = 1..L
    y::Vector{Vector{JuMP.VariableRef}}
    model::JuMP.Model
    closed::Vector{Int}                 # dynamics constraints imposed per layer
    open::Vector{Int}                   # strings of M(t) whose dynamics does not close
    halfclosed::Vector{Int}             # open strings bounded through their remainder
    extra::Vector{Int}                  # conservation / annihilator / window rows per layer
    prenoise::BitVector                 # layers with a pre-noise PSD block
    optimizer::Base.RefValue{Any}       # optimizer constructor currently set on `model`
end

"""
    relaxation(circuit, ψ0; level = 1, range = N - 1, layers = nlayers(circuit),
               windows = nothing, gens = nothing, symmetries = true,
               conserved = [], annihilators = [], windows_on = [])

Build the relaxation over the first `layers` circuit layers.

- `level`  — NPA level: generators are Pauli strings of weight ≤ `level`.
- `range`  — generators spanning more than `range` sites (last − first) are
  dropped, which removes monomials that cover a large part of the system.
- `windows` — optional function `t -> site range` restricting the generators
  of M(t) to a window (e.g. the backward light cone, see `lightcone_windows`).
- `gens`   — optional function `t -> Vector{Pauli}` overriding all of the above.
- `symmetries` — if true (default), add the exact SU(2) constraints found by
  `default_symmetries`: S^{x,y,z}_tot and S² wherever every layer conserves
  them, and annihilator constraints for the S^a_tot that annihilate ψ0.
  These are exact, so the relaxation stays rigorous.
- `conserved` — observables Q that every (noisy) layer maps to a multiple of
  itself, U† E†(Q) U = λ_t Q (checked; λ_t = 1 without noise). Imposes
  ⟨Q⟩_t = (λ_1 ⋯ λ_t) ⟨Q⟩_0 whenever all strings of Q are moments of M(t).
- `annihilators` — strong symmetries Q (gates and all noise Kraus Paulis
  commute with Q; checked) with Q|ψ0⟩ = 0 (checked through ⟨Q²⟩_0 = 0). Then
  Qρ_t = 0 at all t, which gives the localizing constraints ⟨u Q⟩_t = 0 (real
  and imaginary part) for every generator u, i.e. M(t) q = 0 for the
  coefficient vector q of Q.
- `prenoise_psd` — if true (default), for every layer t followed by Pauli
  noise also require the moment matrix of the state *before* the noise,
  σ_t = U ρ_{t-1} U†, to be PSD. Its moments are y_t[P] / λ_P, because the
  channel only rescales Pauli strings, so this is one more linear matrix
  inequality on y_t. It states that ρ_t lies in the image of the channel and
  is not implied by positivity of the truncated M(t) and M(t-1).
- `windows_on` — tuples (Q, center, ε) imposing |⟨Q⟩_t − center| ≤ ε at every
  layer. Not checked: only valid if the true trajectory satisfies it. Off by
  default; e.g. an energy window |⟨H⟩ − E0| ≤ ε is NOT rigorous for a Trotter
  circuit unless ε bounds the Trotter energy drift.

- `remainder` — what to do with open dynamics constraints (see below):
  `:none` (default) drops them, `:norm` and `:spectral` half-close them.
- `remainder_maxsites` — largest support (sites) on which `:spectral`
  diagonalises the remainder exactly; larger ones fall back to `:norm`.

For every Pauli string P in M(t) the dynamics constraint
y_t[P] = Σ_Q c_Q y_{t-1}[Q], with U† P U = Σ_Q c_Q Q, is imposed when every Q
is available at layer t-1 (always true for t = 1, where the product state
fixes every string). Strings whose back-propagated operator leaves M(t-1) are
*open*. With `remainder = :none` they are only controlled by positivity.

**Half-closed constraints.** Otherwise the open constraint is split into the
part inside M(t-1) and the remainder R = Σ_{Q ∉ M(t-1)} c_Q Q:
y_t[P] = Σ_{Q ∈ M(t-1)} c_Q y_{t-1}[Q] + ⟨R⟩_{t-1}. For any state,
λ_min(R) ≤ ⟨R⟩ ≤ λ_max(R), which gives two linear inequalities. If Pauli noise
𝓔 acts after layer t-1, then ρ_{t-1} = 𝓔(σ) for a valid state σ and
⟨R⟩_{t-1} = ⟨𝓔†(R)⟩_σ, so the spectrum of 𝓔†(R) = Σ c_Q λ_Q Q is used instead.
`:spectral` computes the spectrum exactly (`spectral_interval`), `:norm` uses
the cruder |⟨R⟩| ≤ Σ |c_Q| λ_Q. Both are rigorous.
"""
function relaxation(circ::Circuit, ψ0::ProductState; level::Int = 1, range::Int = circ.N - 1,
                    layers::Int = nlayers(circ), windows = nothing, gens = nothing,
                    symmetries::Bool = true, prenoise_psd::Bool = true,
                    conserved = Observable[], annihilators = Observable[],
                    windows_on = Tuple{Observable,Float64,Float64}[],
                    remainder::Symbol = :none, remainder_maxsites::Int = 10)
    remainder in (:none, :norm, :spectral) || error("remainder must be :none, :norm or :spectral")
    N = circ.N
    if symmetries
        sym = default_symmetries(circ, ψ0; layers)
        conserved = vcat(Observable[conserved...], sym.conserved)
        annihilators = vcat(Observable[annihilators...], sym.annihilators)
    end
    # ⟨Q⟩_t = decay[Q][t] ⟨Q⟩_0 for Q that each noisy layer maps to a multiple of itself
    decay = Dict{Int,Vector{Float64}}()
    for (k, Q) in enumerate(conserved)
        λs = [layer_eigenvalue(Q, circ, t) for t in 1:layers]
        any(isnothing, λs) && error("observable $k is not an eigen-operator of every (noisy) layer")
        decay[k] = cumprod(Float64.(λs))
    end
    for Q in annihilators
        all(is_strongly_conserved(Q, circ, t) for t in 1:layers) ||
            error("annihilator must be a strong symmetry (gates and every noise Kraus Pauli commute with it)")
        abs(expectation_squared(ψ0, Q)) < 1e-10 || error("initial state is not annihilated by the observable")
    end
    genfun = if gens !== nothing
        gens
    elseif windows !== nothing
        t -> monomials(N, level; range, window = windows(t))
    else
        g = monomials(N, level; range)
        t -> g
    end
    bases = MomentBasis[]
    cache = Dict{Vector{Pauli},MomentBasis}()
    for t in 1:layers
        g = genfun(t)
        push!(bases, get!(() -> MomentBasis(g), cache, g))
    end

    model = JuMP.Model()
    y = [JuMP.@variable(model, [1:length(b.strings)]) for b in bases]
    closed = zeros(Int, layers)
    open = zeros(Int, layers)
    halfclosed = zeros(Int, layers)
    extra = zeros(Int, layers)
    prenoise = falses(layers)
    backcache = Dict{Tuple{Int,Pauli},Dict{Pauli,Float64}}()

    for t in 1:layers
        b = bases[t]
        n = length(b)
        ns = length(b.strings)
        # normalisation ⟨I⟩ = 1
        JuMP.@constraint(model, y[t][b.index[IDENTITY]] == 1)
        # positivity of the (complex Hermitian) moment matrix via its real embedding
        JuMP.@constraint(model, Symmetric(reshape(b.A * y[t], 2n, 2n)) in JuMP.PSDCone())
        # positivity of the pre-noise state: moments y_t[P] / λ_P
        if prenoise_psd && !isempty(circ.noise[t])
            λ = [noise_factor(circ.noise[t], P) for P in b.strings]
            minimum(λ) > 1e-12 || error("pre-noise positivity needs λ_P > 0 for all moments (layer $t)")
            JuMP.@constraint(model, Symmetric(reshape(b.A * (y[t] ./ λ), 2n, 2n)) in JuMP.PSDCone())
            prenoise[t] = true
        end

        # linear functionals of y_t: rows (coefficients over b.strings)
        linrow(terms) = sparsevec([b.index[R] for (_, R) in terms], [c for (c, _) in terms], ns)
        has(Q) = all(haskey(b.index, P) for (_, P) in Q)
        lin(Q) = sum(c * y[t][b.index[P]] for (c, P) in Q)
        for (kq, Q) in enumerate(conserved)
            has(Q) || continue
            JuMP.@constraint(model, lin(Q) == decay[kq][t] * expectation(ψ0, Q))
            extra[t] += 1
        end
        for (Q, center, ε) in windows_on
            has(Q) || continue
            JuMP.@constraint(model, lin(Q) <= center + ε)
            JuMP.@constraint(model, lin(Q) >= center - ε)
            extra[t] += 2
        end
        krows = SparseVector{Float64,Int}[]
        for Q in annihilators, u in b.gens
            prods = [(c, mul(u, P)...) for (c, P) in Q]
            all(haskey(b.index, R) for (_, _, R) in prods) || continue
            for part in (real, imag)
                r = linrow([(c * part(ph), R) for (c, ph, R) in prods if part(ph) != 0])
                nnz(dropzeros(r)) > 0 && push!(krows, r)
            end
        end
        if !isempty(krows)
            K = permutedims(reduce(hcat, krows))
            JuMP.@constraint(model, K * y[t] .== 0)
            extra[t] += size(K, 1)
        end

        # dynamics
        rowsD = Int[]; colsD = Int[]
        rowsE = Int[]; colsE = Int[]; valsE = Float64[]
        rhs = Float64[]
        rowsH = Int[]; colsH = Int[]                      # half-closed: y_t[P] ...
        rowsF = Int[]; colsF = Int[]; valsF = Float64[]   # ... minus the part inside M(t-1)
        lo = Float64[]; hi = Float64[]
        for (k, P) in enumerate(b.strings)
            P == IDENTITY && continue
            back = get!(() -> backpropagate(circ, t, P), backcache, (t, P))
            if t == 1
                push!(rowsD, length(rhs) + 1); push!(colsD, k)
                push!(rhs, sum(c * expectation(ψ0, Q) for (Q, c) in back; init = 0.0))
            else
                prev = bases[t-1].index
                if !all(haskey(prev, Q) for Q in keys(back))
                    open[t] += 1
                    remainder === :none && continue
                    # remainder, damped by the noise acting after layer t-1
                    μ(Q) = noise_factor(circ.noise[t-1], Q)
                    out = [(c * μ(Q), Q) for (Q, c) in back if !haskey(prev, Q)]
                    a, z = spectral_interval(out; maxsites = remainder === :spectral ? remainder_maxsites : 0)
                    r = length(lo) + 1
                    push!(lo, a); push!(hi, z)
                    push!(rowsH, r); push!(colsH, k)
                    for (Q, c) in back
                        haskey(prev, Q) || continue
                        push!(rowsF, r); push!(colsF, prev[Q]); push!(valsF, c)
                    end
                    continue
                end
                r = length(rhs) + 1
                push!(rhs, 0.0)
                push!(rowsD, r); push!(colsD, k)
                for (Q, c) in back
                    push!(rowsE, r); push!(colsE, prev[Q]); push!(valsE, c)
                end
            end
        end
        if !isempty(lo)
            h = length(lo)
            G = sparse(rowsH, colsH, ones(h), h, ns)
            F = sparse(rowsF, colsF, valsF, h, length(bases[t-1].strings))
            JuMP.@constraint(model, G * y[t] .- F * y[t-1] .>= lo)
            JuMP.@constraint(model, G * y[t] .- F * y[t-1] .<= hi)
            halfclosed[t] = h
        end
        m = length(rhs)
        closed[t] = m
        m == 0 && continue
        D = sparse(rowsD, colsD, ones(length(rowsD)), m, ns)
        if t == 1
            JuMP.@constraint(model, D * y[t] .== rhs)
        else
            E = sparse(rowsE, colsE, valsE, m, length(bases[t-1].strings))
            JuMP.@constraint(model, D * y[t] .== E * y[t-1])
        end
    end
    return CircuitRelaxation(circ, ψ0, bases, y, model, closed, open, halfclosed, extra, prenoise,
                             Ref{Any}(nothing))
end

"""
    spectral_interval(terms; maxsites = 10) -> (λ_min, λ_max)

Interval containing the spectrum of the Hermitian operator Σ c_Q Q, for
`terms` a list of (c_Q, Q). Exact (dense diagonalisation on the joint
support) when the support has at most `maxsites` sites; otherwise, and for
`maxsites = 0`, the norm bound ±Σ|c_Q|. Hence λ_min ≤ ⟨Σ c_Q Q⟩ ≤ λ_max in
every state.
"""
function spectral_interval(terms; maxsites::Int = 10)
    isempty(terms) && return (0.0, 0.0)
    l1 = sum(abs(c) for (c, _) in terms)
    supp = sort!(unique!(reduce(vcat, (sites(Q) for (_, Q) in terms))))
    (isempty(supp) || length(supp) > maxsites) && return (-l1, l1)
    d = 2^length(supp)
    H = zeros(ComplexF64, d, d)
    for (c, Q) in terms
        H .+= c .* foldl(kron, (SIGMA[code(Q, i)+1] for i in supp))
    end
    ev = eigvals(Hermitian(H))
    return (ev[1], ev[end])
end

"""
    default_symmetries(circuit, ψ0; layers = nlayers(circuit))

Exact symmetry constraints for `relaxation`. Candidates are S^x_tot, S^y_tot,
S^z_tot and the pair part of S², W = Σ_{i<j} σ_i·σ_j (equivalent to S²
without noise). `conserved` holds the candidates that every (noisy) layer maps
to a multiple of themselves (conserved, or decaying by a known factor under
Pauli noise); `annihilators` holds the S^a_tot that are strong symmetries of
every layer and annihilate ψ0. Circuits or noise without these symmetries
simply get fewer or no constraints.
"""
function default_symmetries(circ::Circuit, ψ0::ProductState; layers::Int = nlayers(circ))
    N = circ.N
    spins = Observable[total_spin(N, a) for a in "XYZ"]
    cands = vcat(spins, [spin_pairs(N)])
    cons = filter(Q -> all(!isnothing(layer_eigenvalue(Q, circ, t)) for t in 1:layers), cands)
    ann = filter(Q -> all(is_strongly_conserved(Q, circ, t) for t in 1:layers) &&
                      abs(expectation_squared(ψ0, Q)) < 1e-10, spins)
    return (conserved = cons, annihilators = ann)
end

"""
    lightcone_windows(circuit, O, T; margin = 0)

Site windows for M(t), t = 1..T, covering the backward light cone of the
observable `O` measured after layer T: the support of O widened by one site
per remaining layer (each two-qubit layer grows supports by at most one site
on each side) plus `margin`.
"""
function lightcone_windows(circ::Circuit, O::Observable, T::Int; margin::Int = 0)
    s = reduce(vcat, (sites(P) for (_, P) in O))
    lo, hi = minimum(s), maximum(s)
    return t -> max(1, lo - margin - (T - t)):min(circ.N, hi + margin + (T - t))
end

"""
    bound(rel, O, t; sense = :max, optimizer = nothing, warmstart = false) -> (value, status)

Maximise (`sense = :max`) or minimise ⟨O⟩ after layer t subject to all
constraints of the relaxation. Later layers stay in the program: the dynamics
is invertible, so positivity at later layers also constrains earlier ones.

The constraints are not rebuilt: only the objective of `rel.model` changes.
`optimizer = nothing` keeps the optimizer used by the previous call (or
`default_optimizer()` on the first call); passing a different constructor
sets a new solver. Pass the same object on every call to avoid that.

`warmstart = true` starts the solver from the previous solution
(`JuMP.set_start_values`), for the start attributes the solver supports. It
helps SCS. Mosek's interior-point method ignores starting points, so there it
only costs time; hence off by default.
"""
function bound(rel::CircuitRelaxation, O::Observable, t::Int; sense = :max,
               optimizer = nothing, silent = true, warmstart = false)
    t == 0 && return (expectation(rel.state, O), :EXACT)
    b = rel.bases[t]
    for (_, P) in O
        haskey(b.index, P) || error("observable term $P is not an entry of M($t); raise level/range")
    end
    model = rel.model
    if optimizer === nothing
        rel.optimizer[] === nothing && _set_optimizer!(rel, default_optimizer())
    elseif optimizer !== rel.optimizer[]
        _set_optimizer!(rel, optimizer)
    end
    silent ? JuMP.set_silent(model) : JuMP.unset_silent(model)
    obj = sum(c * rel.y[t][b.index[P]] for (c, P) in O)
    JuMP.@objective(model, sense == :max ? JuMP.MAX_SENSE : JuMP.MIN_SENSE, obj)
    if warmstart && JuMP.has_values(model)
        bk = JuMP.backend(model)
        supports(attr, T) = MOI.supports(bk, attr, T)
        types = JuMP.list_of_constraint_types(model)
        cidx(F, S) = MOI.ConstraintIndex{JuMP.moi_function_type(F),S}
        JuMP.set_start_values(model;
            variable_primal_start = supports(MOI.VariablePrimalStart(), MOI.VariableIndex) ? JuMP.value : nothing,
            constraint_primal_start = all(supports(MOI.ConstraintPrimalStart(), cidx(F, S)) for (F, S) in types) ? JuMP.value : nothing,
            constraint_dual_start = JuMP.has_duals(model) &&
                all(supports(MOI.ConstraintDualStart(), cidx(F, S)) for (F, S) in types) ? JuMP.dual : nothing)
    end
    JuMP.optimize!(model)
    status = JuMP.termination_status(model)
    value = JuMP.result_count(model) > 0 ? JuMP.objective_value(model) : NaN
    return (value, status)
end

function _set_optimizer!(rel::CircuitRelaxation, optimizer)
    JuMP.set_optimizer(rel.model, optimizer)
    rel.optimizer[] = optimizer
    return
end

"""Lower and upper bound on ⟨O⟩ after layer t."""
function bounds(rel::CircuitRelaxation, O::Observable, t::Int; kwargs...)
    lo, s1 = bound(rel, O, t; sense = :min, kwargs...)
    hi, s2 = bound(rel, O, t; sense = :max, kwargs...)
    return (lo, hi, (s1, s2))
end
"""
    default_optimizer()

Solver chosen by the environment variable `SOLVER` (default `mosek`):

- `mosek`    — Mosek applied to the dual problem (`mosek()`).
- `scs`      — SCS, first-order, no licence needed (`scs()`).
- `clarabel` — Clarabel; only usable for small moment matrices.
"""
default_optimizer() = optimizer_by_name(get(ENV, "SOLVER", "mosek"))

"""Optimizer from its name: \"mosek\" (dualised), \"scs\" or \"clarabel\"."""
function optimizer_by_name(name::AbstractString)
    s = lowercase(name)
    s == "mosek" && return mosek()
    s == "scs" && return scs()
    s == "clarabel" && return clarabel()
    error("unknown solver $name (mosek, scs, clarabel)")
end

_attrs(kwargs) = (string(k) => v for (k, v) in kwargs)

"""
Mosek on the dualised problem. The model states M(t) ⪰ 0 as an affine map of y
into a PSD cone, which Mosek would receive as a slack PSD matrix with one
equality per matrix entry. The
dual has the PSD matrix as variable and one equality per moment y_P, which is
the cheap form for moment relaxations.
"""
mosek(; kwargs...) = Dualization.dual_optimizer(
    MOI.OptimizerWithAttributes(MosekTools.Optimizer, _attrs(kwargs)...))

"""SCS with tightened tolerances (default 1e-7)."""
scs(; eps = 1e-7, kwargs...) = MOI.OptimizerWithAttributes(SCS.Optimizer,
    "eps_abs" => eps, "eps_rel" => eps, _attrs(kwargs)...)

"""
Clarabel with chordal decomposition switched off (its PSD completion fails on
the moment-matrix sparsity pattern in Clarabel v0.11). Clarabel factorises a
dense block of size n(n+1)/2 per n×n PSD cone, so keep n ≲ 50.
"""
clarabel(; kwargs...) = MOI.OptimizerWithAttributes(Clarabel.Optimizer,
    "chordal_decomposition_enable" => false, _attrs(kwargs)...)

"""Size summary of a relaxation."""
function summary_stats(rel::CircuitRelaxation)
    return (layers = length(rel.bases),
            gens = [length(b) for b in rel.bases],
            strings = [length(b.strings) for b in rel.bases],
            closed = rel.closed, open = rel.open, halfclosed = rel.halfclosed, extra = rel.extra,
            prenoise_blocks = count(rel.prenoise))
end
