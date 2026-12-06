"""
CircuitSDP — SDP bounds on observables of quantum circuits (see notes/setup.md
and notes/implementation.md).
"""
module CircuitSDP

using LinearAlgebra
using SparseArrays
import Convex
using Convex: ⪰
import Clarabel
import SCS
import Dualization
import MosekTools
import ITensors
import ITensorMPS

include("pauli.jl")
include("circuit.jl")
include("relaxation.jl")
include("simulate.jl")

export Pauli, IDENTITY, pauli, label, sites, weight, diameter, mul, dense, monomials
export Observable, observable
export Gate, Circuit, nlayers, heisenberg_gate, trotter_heisenberg, heisenberg
export ProductState, neel, expectation, statevector
export heisenberg_energy, total_spin, total_spin_squared, is_conserved, expectation_squared
export MomentBasis, CircuitRelaxation, relaxation, lightcone_windows, bound, bounds
export default_optimizer, optimizer_by_name, mosek, scs, clarabel, summary_stats, default_symmetries
export simulate_exact, simulate_mps, simulate_continuous, heisenberg_hamiltonian

end
