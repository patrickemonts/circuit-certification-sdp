# Two-qubit gate circuits and their Heisenberg-picture action on Pauli strings.

"""
A two-qubit gate on `sites = (i, j)`. `U` is written in the basis
kron(site i, site j). `rules[4a + b + 1]` lists the expansion
U† (σ_a ⊗ σ_b) U = Σ coef σ_c ⊗ σ_d as tuples `(c, d, coef)`.
"""
struct Gate
    sites::Tuple{Int,Int}
    U::Matrix{ComplexF64}
    rules::Vector{Vector{Tuple{Int,Int,Float64}}}
end

function Gate(i::Int, j::Int, U::AbstractMatrix; tol = 1e-13)
    U = Matrix{ComplexF64}(U)
    rules = [Tuple{Int,Int,Float64}[] for _ in 1:16]
    for a in 0:3, b in 0:3
        conj_ab = U' * kron(SIGMA[a+1], SIGMA[b+1]) * U
        for c in 0:3, d in 0:3
            coef = tr(kron(SIGMA[c+1], SIGMA[d+1]) * conj_ab) / 4
            @assert abs(imag(coef)) < 1e-10 "Heisenberg coefficients must be real"
            abs(coef) > tol && push!(rules[4a+b+1], (c, d, real(coef)))
        end
    end
    return Gate((i, j), U, rules)
end

"""
A circuit on `N` qubits. Each layer is a list of gates on disjoint sites;
layer t maps the state at step t-1 to step t. `times[t+1]` is the physical
time reached after layer t (for Trotter circuits).
"""
struct Circuit
    N::Int
    layers::Vector{Vector{Gate}}
    times::Vector{Float64}
    noise::Vector{Vector{PauliChannel}}   # Pauli channels applied after layer t
end

Circuit(N, layers, times) = Circuit(N, layers, times, [PauliChannel[] for _ in layers])

isnoisy(c::Circuit) = any(!isempty, c.noise)

nlayers(c::Circuit) = length(c.layers)

const XX = kron(SIGMA[2], SIGMA[2])
const YY = kron(SIGMA[3], SIGMA[3])
const ZZ = kron(SIGMA[4], SIGMA[4])

"""Two-site Heisenberg propagator exp(-i τ J S_i·S_j) with S = σ/2."""
heisenberg_gate(τ, J) = exp(-im * τ * J / 4 * (XX + YY + ZZ))

"""
    trotter_heisenberg(N; J = 1.0, dt = 0.1, steps = 10, split = :brick)

First-order Trotter circuit for the open Heisenberg chain
H = J Σ_j S_j · S_{j+1}. One Trotter step is a layer of gates on bonds
(1,2), (3,4), … followed by a layer on bonds (2,3), (4,5), ….

`split = :brick` makes each brickwork sublayer a circuit layer (two layers
per Trotter step). `split = :gate` makes every gate its own layer, which gives
more intermediate moment matrices and lets more dynamics constraints close.

`noise` is a list of Pauli channels (e.g. `depolarizing(N, p)`) applied after
every Trotter step (`noise_after = :step`, the default) or after every layer
(`noise_after = :layer`).
"""
function trotter_heisenberg(N::Int; J = 1.0, dt = 0.1, steps = 10, split = :brick,
                            noise = PauliChannel[], noise_after = :step)
    U = heisenberg_gate(dt, J)
    even = [Gate(i, i + 1, U) for i in 1:2:N-1]
    odd = [Gate(i, i + 1, U) for i in 2:2:N-1]
    layers = Vector{Vector{Gate}}()
    times = [0.0]
    for s in 1:steps
        for (k, sub) in enumerate((even, odd))
            isempty(sub) && continue
            if split == :brick
                push!(layers, sub)
                push!(times, (s - 1) * dt + (k == 1 ? dt / 2 : dt))
            elseif split == :gate
                for (m, g) in enumerate(sub)
                    push!(layers, [g])
                    # only the last gate of the Trotter step reaches t = s·dt
                    frac = (k - 1 + m / length(sub)) / 2
                    push!(times, (s - 1 + frac) * dt)
                end
            else
                error("split must be :brick or :gate")
            end
        end
    end
    perstep = length(layers) ÷ steps
    attach(t) = noise_after == :layer || (noise_after == :step && t % perstep == 0)
    noise_after in (:step, :layer) || error("noise_after must be :step or :layer")
    noisevec = [attach(t) ? Vector{PauliChannel}(noise) : PauliChannel[] for t in eachindex(layers)]
    return Circuit(N, layers, times, noisevec)
end

"""
    heisenberg(P, layer) -> Dict{Pauli,Float64}

Expansion of U† P U in Pauli strings for the layer unitary U, so that
⟨P⟩ after the layer equals Σ_Q c_Q ⟨Q⟩ before it.
"""
function heisenberg(P::Pauli, layer::Vector{Gate}; tol = 1e-13)
    terms = Dict{Pauli,Float64}(P => 1.0)
    for g in layer
        i, j = g.sites
        # gates in a layer act on disjoint sites, so the original P decides
        code(P, i) == 0 && code(P, j) == 0 && continue
        new = Dict{Pauli,Float64}()
        for (Q, c) in terms
            for (cc, dd, coef) in g.rules[4code(Q, i)+code(Q, j)+1]
                R = setcode(setcode(Q, i, cc), j, dd)
                new[R] = get(new, R, 0.0) + c * coef
            end
        end
        terms = new
    end
    filter!(kv -> abs(kv[2]) > tol, terms)
    return terms
end

"""
    backpropagate(circuit, t, P) -> Dict{Pauli,Float64}

Heisenberg image of P through layer t including its noise:
⟨P⟩_t = ⟨U† E†(P) U⟩_{t-1} = λ_P ⟨U† P U⟩_{t-1}, since Pauli channels act
diagonally (E†(P) = λ_P P).
"""
function backpropagate(circ::Circuit, t::Int, P::Pauli)
    back = heisenberg(P, circ.layers[t])
    λ = noise_factor(circ.noise[t], P)
    λ == 1 && return back
    return Dict(Q => λ * c for (Q, c) in back)
end

# ---------------------------------------------------------------------------
# Pure product states

"""Pure product state given by unit Bloch vectors (r_x, r_y, r_z) per site."""
struct ProductState
    bloch::Vector{NTuple{3,Float64}}
end

neel(N::Int) = ProductState([(0.0, 0.0, isodd(i) ? 1.0 : -1.0) for i in 1:N])

"""⟨P⟩ in the product state."""
function expectation(ψ::ProductState, P::Pauli)
    v = 1.0
    for i in sites(P)
        v *= ψ.bloch[i][code(P, i)]
        v == 0 && return 0.0
    end
    return v
end

expectation(ψ::ProductState, O::Observable) = sum(c * expectation(ψ, P) for (c, P) in O)

"""Single-qubit state vector (amplitudes of |0⟩, |1⟩) with Bloch vector r."""
function bloch_vector_state(r::NTuple{3,Float64})
    θ = acos(clamp(r[3], -1, 1))
    φ = atan(r[2], r[1])
    return ComplexF64[cos(θ / 2), cis(φ) * sin(θ / 2)]
end

# ---------------------------------------------------------------------------
# Observables of the Heisenberg chain and its symmetries (S = σ/2)

"""H = J Σ_j S_j·S_{j+1} (open chain) as an Observable."""
heisenberg_energy(N::Int; J = 1.0) =
    Observable([(J / 4, pauli(j => c, j + 1 => c)) for j in 1:N-1 for c in "XYZ"])

"""Total spin component S^a_tot = ½ Σ_j σ^a_j, a ∈ 'X','Y','Z'."""
total_spin(N::Int, a::Char) = Observable([(0.5, pauli(j => a)) for j in 1:N])

"""Total spin squared S² = 3N/4 + ½ Σ_{i<j} σ_i·σ_j."""
total_spin_squared(N::Int) =
    Observable(vcat([(3N / 4, IDENTITY)],
                    [(0.5, pauli(i => c, j => c)) for i in 1:N for j in i+1:N for c in "XYZ"]))

"""Q as a Dict Pauli => coefficient (merging repeated strings)."""
function todict(Q::Observable)
    d = Dict{Pauli,Float64}()
    for (c, P) in Q
        d[P] = get(d, P, 0.0) + c
    end
    return filter!(kv -> abs(kv[2]) > 1e-13, d)
end

"""Whether U† Q U = Q for the unitary of `layer`."""
function is_conserved(Q::Observable, layer::Vector{Gate}; tol = 1e-10)
    out = Dict{Pauli,Float64}()
    for (c, P) in Q, (R, v) in heisenberg(P, layer)
        out[R] = get(out, R, 0.0) + c * v
    end
    q = todict(Q)
    return all(abs(get(out, R, 0.0) - get(q, R, 0.0)) < tol for R in union(keys(out), keys(q)))
end

"""
    layer_eigenvalue(Q, circuit, t; tol) -> λ or nothing

If the noisy layer t maps Q to a multiple of itself in the Heisenberg picture,
U† E†(Q) U = λ Q, return λ (then ⟨Q⟩_t = λ ⟨Q⟩_{t-1}); otherwise `nothing`.
λ = 1 means Q is conserved (weak symmetry).
"""
function layer_eigenvalue(Q::Observable, circ::Circuit, t::Int; tol = 1e-10)
    out = Dict{Pauli,Float64}()
    for (c, P) in Q, (R, v) in backpropagate(circ, t, P)
        out[R] = get(out, R, 0.0) + c * v
    end
    q = todict(Q)
    isempty(q) && return nothing
    P0, c0 = first(q)
    λ = get(out, P0, 0.0) / c0
    ok = all(abs(get(out, R, 0.0) - λ * get(q, R, 0.0)) < tol for R in union(keys(out), keys(q)))
    return ok ? λ : nothing
end

"""
Whether Q is a strong symmetry of layer t: the gates conserve Q and every Kraus
Pauli of the noise commutes with Q (K Q K = Q). Then Q|ψ⟩ = 0, or more
generally Qρ = 0, is preserved by the layer.
"""
function is_strongly_conserved(Q::Observable, circ::Circuit, t::Int)
    is_conserved(Q, circ.layers[t]) || return false
    q = todict(Q)
    return all(!anticommute(K, P) for ch in circ.noise[t] for K in ch.paulis for P in keys(q))
end

"""Pair part of S²: W = Σ_{i<j} σ_i·σ_j = 2 S² - 3N/2."""
spin_pairs(N::Int) = Observable([(1.0, pauli(i => c, j => c)) for i in 1:N for j in i+1:N for c in "XYZ"])

"""⟨Q²⟩ in the product state; zero iff Q|ψ⟩ = 0 for Hermitian Q."""
function expectation_squared(ψ::ProductState, Q::Observable)
    acc = 0.0 + 0.0im
    for (c1, P1) in Q, (c2, P2) in Q
        ph, R = mul(P1, P2)
        acc += c1 * c2 * ph * expectation(ψ, R)
    end
    return real(acc)
end
