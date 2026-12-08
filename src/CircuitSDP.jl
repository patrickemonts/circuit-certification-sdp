"""
CircuitSDP — SDP bounds on observables of quantum circuits (see notes/setup.md
and notes/implementation.md).
"""
module CircuitSDP

using LinearAlgebra
using SparseArrays
import Random
import JuMP
const MOI = JuMP.MOI
import Clarabel
import SCS
import Dualization
import MosekTools
import ITensors
import ITensorMPS

include("pauli.jl")
include("noise.jl")
include("circuit.jl")
include("relaxation.jl")
include("simulate.jl")

export Pauli, IDENTITY, pauli, label, sites, weight, diameter, mul, dense, monomials
export Observable, observable
export Gate, Circuit, nlayers, heisenberg_gate, trotter_heisenberg, heisenberg
export ProductState, neel, expectation, statevector
export heisenberg_energy, total_spin, total_spin_squared, spin_pairs, is_conserved, expectation_squared
export PauliChannel, anticommute, fidelity, noise_factor, pauli_channel, local_pauli_noise
export depolarizing, dephasing, bitflip, depolarizing2
export isnoisy, backpropagate, layer_eigenvalue, is_strongly_conserved
export MomentBasis, CircuitRelaxation, relaxation, lightcone_windows, bound, bounds, spectral_interval
export default_optimizer, optimizer_by_name, mosek, scs, clarabel, summary_stats, default_symmetries
export simulate_exact, simulate_mps, simulate_continuous, heisenberg_hamiltonian
export simulate_density, simulate_trajectories

end
