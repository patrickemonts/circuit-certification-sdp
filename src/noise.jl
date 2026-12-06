# Pauli noise channels.
#
# A Pauli channel E(ρ) = (1 - Σ_k p_k) ρ + Σ_k p_k Q_k ρ Q_k with Pauli strings
# Q_k is self-adjoint and diagonal in the Pauli basis:
#
#     E†(P) = λ_P P,   λ_P = 1 - 2 Σ_{k : {P, Q_k} = 0} p_k.
#
# So noise never maps a Pauli string to a different one: the operator support
# and the locality structure of the relaxation are unchanged, only the
# dynamics constraints get rescaled.

"""
A Pauli channel with non-identity Kraus Pauli strings `paulis` applied with
probabilities `probs` (the identity carries 1 - sum(probs)).
"""
struct PauliChannel
    paulis::Vector{Pauli}
    probs::Vector{Float64}
    function PauliChannel(paulis::Vector{Pauli}, probs::Vector{Float64})
        length(paulis) == length(probs) || error("one probability per Pauli")
        all(probs .≥ 0) && sum(probs) ≤ 1 + 1e-12 || error("invalid probabilities")
        any(==(IDENTITY), paulis) && error("leave the identity implicit")
        return new(paulis, probs)
    end
end

"""Whether two Pauli strings anticommute (symplectic product)."""
anticommute(P::Pauli, Q::Pauli) = isodd(count_ones((P.x & Q.z) ⊻ (P.z & Q.x)))

"""Pauli-transfer eigenvalue λ_P of one channel."""
function fidelity(ch::PauliChannel, P::Pauli)
    s = 0.0
    for (Q, p) in zip(ch.paulis, ch.probs)
        anticommute(P, Q) && (s += p)
    end
    return 1 - 2s
end

"""λ_P of a list of channels (Pauli channels commute, so the order is irrelevant)."""
noise_factor(noise::Vector{PauliChannel}, P::Pauli) = prod((fidelity(ch, P) for ch in noise); init = 1.0)

"""Single-qubit Pauli channel on site i with probabilities of X, Y, Z errors."""
function pauli_channel(i::Int, px, py, pz)
    ps = Pauli[]; pr = Float64[]
    for (c, p) in zip("XYZ", (px, py, pz))
        p > 0 && (push!(ps, pauli(i => c)); push!(pr, p))
    end
    return PauliChannel(ps, pr)
end

"""Independent single-qubit Pauli channels with the same (px, py, pz) on every site."""
local_pauli_noise(N::Int, px, py, pz) = [pauli_channel(i, px, py, pz) for i in 1:N]

"""Single-qubit depolarizing noise ρ → (1-p)ρ + p/3 (XρX + YρY + ZρZ) on every site."""
depolarizing(N::Int, p) = local_pauli_noise(N, p / 3, p / 3, p / 3)

"""Dephasing ρ → (1-p)ρ + p ZρZ on every site."""
dephasing(N::Int, p) = local_pauli_noise(N, 0, 0, p)

"""Bit flips ρ → (1-p)ρ + p XρX on every site."""
bitflip(N::Int, p) = local_pauli_noise(N, p, 0, 0)

"""
Two-qubit depolarizing noise on a bond: each of the 15 non-identity Pauli
strings on (i, j) with probability p/15.
"""
function depolarizing2(i::Int, j::Int, p)
    ps = [pauli(i => a, j => b) for a in "IXYZ" for b in "IXYZ" if !(a == 'I' && b == 'I')]
    return PauliChannel(ps, fill(p / 15, 15))
end
