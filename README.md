# CircuitSDP

Rigorous upper and lower bounds on expectation values of many-body quantum
circuits from a layered semidefinite (moment-matrix) relaxation.

The test case is a Trotterised Heisenberg XXX chain started in the Néel state,
with or without Pauli noise after every Trotter step. For each circuit layer
the program has one moment matrix over Pauli strings (an NPA-type hierarchy
with a *level* and a *range*). Consecutive layers are linked by linear
constraints obtained by back-propagating Pauli strings through the gates
(Heisenberg picture). Minimising and maximising ⟨O⟩ at layer t gives an
interval that contains the true value.

The idea and the formulation are in [`notes/setup.md`](notes/setup.md). The
implementation and results are in [`notes/implementation.md`](notes/implementation.md)
and [`notes/noise.md`](notes/noise.md). Open ideas are in
[`notes/improvements.md`](notes/improvements.md).

## Repository layout

| Path | Content |
|---|---|
| `src/` | Julia package `CircuitSDP`: Pauli algebra (`pauli.jl`), circuits and Trotterisation (`circuit.jl`), Pauli channels (`noise.jl`), the relaxation in JuMP (`relaxation.jl`), reference simulations by exact state vector, density matrix, MPS and MPS trajectories (`simulate.jl`) |
| `scripts/` | Data-producing scripts with a command-line interface (`*.jl`) and plot scripts (`*.py`) |
| `results/` | CSV data and logs of the runs, figures in `results/plots/` |
| `slurm/` | Job scripts for the ALICE cluster (Leiden), see [`slurm/README.md`](slurm/README.md) |
| `test/` | Unit tests |
| `notes/` | Project notes |

## Installation

### Julia

You need Julia 1.12; `Manifest.toml` was resolved with 1.12.6. The easiest
installer is [juliaup](https://github.com/JuliaLang/juliaup):

```bash
curl -fsSL https://install.julialang.org | sh
juliaup add 1.12
```

Clone the repository and install the dependencies into the project environment:

```bash
git clone git@github.com:patrickemonts/circuit-certification-sdp.git
cd circuit-certification-sdp
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

### SDP solver

The default solver is **Mosek**, used through its dual formulation, which is
much faster for these programs. Mosek needs a licence; academic licences are
free from [mosek.com](https://www.mosek.com/products/academic-licenses/). Put
the file at `~/mosek/mosek.lic`, or point `MOSEKLM_LICENSE_FILE` to it. Check
the setup with:

```bash
julia --project=. -e 'using CircuitSDP, Mosek; println(Mosek.getversion())'
```

Without a licence, use **SCS**: pass `--solver scs` to the scripts, or
`optimizer = scs()` in Julia. SCS is slower and less accurate (tolerance
1e-7) but needs no licence. Clarabel is installed but not recommended for
these problem sizes.

### Python (plots only)

The plot scripts need matplotlib and numpy:

```bash
python3 -m venv .venv
.venv/bin/pip install matplotlib numpy
```

### Tests

The tests use SCS, so they run without a Mosek licence:

```bash
julia --project=. test/runtests.jl
```

## Quick start in Julia

Bound ⟨Z₂Z₃⟩ for four sites and four Trotter steps (eight layers up to t = 1),
then compare with the exact values:

```julia
using CircuitSDP

N = 4
circ = trotter_heisenberg(N; dt = 0.25, steps = 4)          # 8 brickwork layers, t = 1
ψ0   = neel(N)
O    = observable(pauli(2 => 'Z', 3 => 'Z'))                # ⟨Z₂Z₃⟩

rel = relaxation(circ, ψ0; level = 1, range = 3)            # build once
for t in 1:nlayers(circ)
    lo, hi, status = bounds(rel, O, t; optimizer = scs())   # or mosek()
    println("t = ", circ.times[t+1], ":  ", lo, " ≤ ⟨Z₂Z₃⟩ ≤ ", hi)
end
simulate_exact(circ, ψ0, [O])                               # exact values, rows = layers 0..8

# with depolarizing noise, p = 0.02 per site after every Trotter step
noisy = trotter_heisenberg(N; dt = 0.25, steps = 4, noise = depolarizing(N, 0.02))
bounds(relaxation(noisy, ψ0; level = 1), O, 4; optimizer = scs())
simulate_density(noisy, ψ0, [O])                            # exact density-matrix reference
```

Level 1 gives intervals that widen quickly with t. At N = 4, level 2 with range
1 (`level = 2, range = 1`) already reproduces the exact values. Useful options
of `relaxation`:

| Option | Meaning |
|---|---|
| `level`, `range` | Generators are Pauli strings of weight ≤ `level` spanning ≤ `range + 1` neighbouring sites |
| `layers` | Keep only layers 1..`layers`; enough to bound layer t, and cheaper |
| `windows` | Restrict generators per layer, e.g. `lightcone_windows(circ, O, t; margin = 1)` |
| `symmetries` | Exact SU(2) invariants and the S^z annihilator, where valid (default `true`) |
| `prenoise_psd` | Positivity of the state before each noise layer (default `true`) |
| `remainder` | `:none` drops open dynamics constraints; `:spectral` keeps them as half-closed inequalities |

## Running the simulations

Each script prints its options with `--help`. The common ones are `--N`,
`--steps`, `--dt`, `--solver mosek|scs|clarabel` and `--no-symmetries`. The
level and range are set with `--configs level:range[,level:range...]`. Results
are written as CSV files to `results/` (change with `--out`). The examples
below use N = 4 and finish in seconds to minutes; N = 6 at level 2 takes
minutes to hours.

**Noiseless circuit vs exact and MPS simulation**

```bash
julia --project=. scripts/compare_exact.jl --N 4 --steps 8 --configs 1:3,2:1
julia --project=. scripts/compare_itensor.jl --N 4 --steps 4 --configs 1:3,2:1
julia --project=. scripts/continuous.jl --N 4 --tmax 2.0      # exact e^{-iHt}, no Trotter error
.venv/bin/python scripts/plot_comparison.py
```

**Energy drift and conservation constraints**

```bash
julia --project=. scripts/energy.jl --N 4 --T 2.0
julia --project=. scripts/conservation.jl --N 4 --steps 8 --level 1 --eps 0.03
.venv/bin/python scripts/plot_energy.py
```

**Pauli noise**

```bash
julia --project=. scripts/noise_symmetries.jl --N 4 --steps 8 --p 0.05   # which symmetries survive
julia --project=. scripts/compare_noise.jl --N 4 --steps 8 --p 0.02      # bounds vs density matrix and trajectories
.venv/bin/python scripts/plot_noise.py 4
```

**Cheaper programs: cut at t and light-cone windows**

```bash
julia --project=. scripts/windowing.jl --N 4 --steps 4 --configs 1:3 --noise none,depolarizing --margins 0,1
.venv/bin/python scripts/plot_windowing.py 4
```

Without a Mosek licence, add `--solver scs` to any of the Julia commands. The
default output names are those of the committed data, so these commands
overwrite files in `results/`; pass `--out` to write elsewhere. The
exact commands behind every committed CSV and figure are listed in
[`notes/implementation.md`](notes/implementation.md) and
[`notes/noise.md`](notes/noise.md).

## Cluster runs

The larger-N light-cone runs (level 1 up to N = 24, level 2 at N = 10) are set
up as SLURM array jobs for ALICE. Set `CIRCUITSDP_DIR` to the code checkout,
create a run directory on data storage with `slurm/new_run.sh`, and submit
from there; data and logs are written next to the job scripts. Details are in
[`slurm/README.md`](slurm/README.md).

## Branches

The history is linear: each branch builds on the previous one.

| Branch | Adds |
|---|---|
| `main` | Noiseless relaxation, comparisons with ED and MPS, energy and conservation |
| `pauli-noise` | Pauli noise, density-matrix and trajectory references, pre-noise positivity |
| `reuse-model` | Long-time and noise-strength runs at N = 6, JuMP model built once |
| `half-closed` | Half-closed dynamics constraints |
| `windowing` | Time cut and light-cone windows, MPS reference, ALICE jobs |
| `manuscript` | Draft manuscript in `manuscript/` |
