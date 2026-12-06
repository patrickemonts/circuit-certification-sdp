# Reference simulations of the same circuits: exact state vector and MPS (ITensors).

# ---------------------------------------------------------------------------
# Exact state vector. Basis index b (0-based); site k is bit k-1 of b.

function statevector(ψ::ProductState)
    N = length(ψ.bloch)
    loc = [bloch_vector_state(r) for r in ψ.bloch]
    v = ones(ComplexF64, 2^N)
    for b in 0:2^N-1, k in 1:N
        v[b+1] *= loc[k][((b >> (k - 1)) & 1) + 1]
    end
    return v
end

function apply_gate!(v::Vector{ComplexF64}, g::Gate)
    i, j = g.sites
    bi, bj = 1 << (i - 1), 1 << (j - 1)
    U = g.U
    for b in 0:length(v)-1
        (b & bi) == 0 && (b & bj) == 0 || continue
        # local index 2 s_i + s_j  (site i is the first Kronecker factor)
        idx = (b, b | bj, b | bi, b | bi | bj) .+ 1
        a = (v[idx[1]], v[idx[2]], v[idx[3]], v[idx[4]])
        for r in 1:4
            v[idx[r]] = U[r, 1] * a[1] + U[r, 2] * a[2] + U[r, 3] * a[3] + U[r, 4] * a[4]
        end
    end
    return v
end

"""⟨v| P |v⟩ using P|b⟩ = i^{#Y} (-1)^{|b ∧ z|} |b ⊻ x⟩."""
function expectation(v::Vector{ComplexF64}, P::Pauli)
    ny = count_ones(P.x & P.z)
    iy = im^ny
    acc = zero(ComplexF64)
    for b in 0:length(v)-1
        s = isodd(count_ones(UInt64(b) & P.z)) ? -1 : 1
        acc += conj(v[(b⊻P.x)+1]) * iy * s * v[b+1]
    end
    return real(acc)
end

expectation(v::Vector{ComplexF64}, O::Observable) = sum(c * expectation(v, P) for (c, P) in O)

"""
    simulate_exact(circuit, ψ0, observables) -> Matrix

⟨O_k⟩ after layer t in row t+1 (row 1 is the initial state).
"""
function simulate_exact(circ::Circuit, ψ0::ProductState, obs::Vector{Observable})
    v = statevector(ψ0)
    out = zeros(nlayers(circ) + 1, length(obs))
    out[1, :] = [expectation(v, O) for O in obs]
    for (t, layer) in enumerate(circ.layers)
        foreach(g -> apply_gate!(v, g), layer)
        out[t+1, :] = [expectation(v, O) for O in obs]
    end
    return out
end

# ---------------------------------------------------------------------------
# MPS simulation with ITensors (TEBD on the same gates).

const ITENSOR_LETTERS = ("Id", "X", "Y", "Z")

function mps_expectation(ψ::ITensorMPS.MPS, s, P::Pauli)
    P == IDENTITY && return real(ITensors.inner(ψ, ψ))
    φ = copy(ψ)
    for i in sites(P)
        φ = ITensors.apply(ITensors.op(ITENSOR_LETTERS[code(P, i)+1], s[i]), φ)
    end
    return real(ITensors.inner(ψ, φ))
end

mps_expectation(ψ, s, O::Observable) = sum(c * mps_expectation(ψ, s, P) for (c, P) in O)

"""
    simulate_mps(circuit, ψ0, observables; maxdim = 256, cutoff = 1e-12)

Same output format as `simulate_exact`, plus the maximal bond dimension and the
summed truncation error per layer.
"""
function simulate_mps(circ::Circuit, ψ0::ProductState, obs::Vector{Observable};
                      maxdim = 256, cutoff = 1e-12)
    N = circ.N
    s = ITensors.siteinds("Qubit", N)
    ψ = ITensorMPS.MPS(s, "0")
    for k in 1:N
        u = bloch_vector_state(ψ0.bloch[k])
        R = [u[1] -conj(u[2]); u[2] conj(u[1])]   # unitary with R|0⟩ = u
        ψ = ITensors.apply(ITensors.op(R, s[k]), ψ)
    end
    # ITensors reads the matrix with its first site index fastest (kron(s2, s1)),
    # while Gate.U is written in kron(site i, site j): pass the sites swapped.
    gate_tensor(g) = ITensors.op(g.U, s[g.sites[2]], s[g.sites[1]])
    out = zeros(nlayers(circ) + 1, length(obs))
    chi = zeros(Int, nlayers(circ) + 1)
    out[1, :] = [mps_expectation(ψ, s, O) for O in obs]
    chi[1] = ITensorMPS.maxlinkdim(ψ)
    for (t, layer) in enumerate(circ.layers)
        ψ = ITensors.apply([gate_tensor(g) for g in layer], ψ; maxdim, cutoff)
        ITensors.normalize!(ψ)
        out[t+1, :] = [mps_expectation(ψ, s, O) for O in obs]
        chi[t+1] = ITensorMPS.maxlinkdim(ψ)
    end
    return out, chi
end

# ---------------------------------------------------------------------------
# Continuous-time evolution (no Trotter error)

"""Matrix of the Pauli string `P` in the state-vector basis (site k = bit k-1)."""
function pauli_matrix(P::Pauli, N::Int)
    d = 2^N
    M = zeros(ComplexF64, d, d)
    iy = im^count_ones(P.x & P.z)
    for b in 0:d-1
        s = isodd(count_ones(UInt64(b) & P.z)) ? -1 : 1
        M[(b⊻P.x)+1, b+1] = iy * s
    end
    return M
end

"""Dense H = J Σ_j S_j·S_{j+1} (open chain, S = σ/2) in the state-vector basis."""
function heisenberg_hamiltonian(N::Int; J = 1.0)
    H = zeros(ComplexF64, 2^N, 2^N)
    for j in 1:N-1, c in ('X', 'Y', 'Z')
        H .+= (J / 4) .* pauli_matrix(pauli(j => c, j + 1 => c), N)
    end
    return Hermitian(H)
end

"""
    simulate_continuous(N, ψ0, observables, times; J = 1.0)

⟨O_k⟩ at each time in `times` (rows) under exp(-iHt), the dt → 0 limit of the
Trotter circuit.
"""
function simulate_continuous(N::Int, ψ0::ProductState, obs::Vector{Observable}, times; J = 1.0)
    E, V = eigen(heisenberg_hamiltonian(N; J))
    c0 = V' * statevector(ψ0)
    out = zeros(length(times), length(obs))
    for (i, t) in enumerate(times)
        v = V * (cis.(-E .* t) .* c0)
        out[i, :] = [expectation(v, O) for O in obs]
    end
    return out
end
