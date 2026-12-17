# Implementation notes — layered SDP for Trotterised Heisenberg circuits

Julia package `CircuitSDP` (in `src/`) implementing the discrete-layer program of
[setup.md](setup.md) as a JuMP model. This file covers pure (noiseless) circuits; Pauli noise is described in [noise.md](noise.md).

## Layout

| File | Content |
|---|---|
| `src/pauli.jl` | Pauli strings as bit masks, products with phases, NPA generator sets (`monomials`) |
| `src/circuit.jl` | Two-qubit gates, their Pauli transfer rules, Trotter circuit, Heisenberg back-propagation, product states |
| `src/noise.jl` | Pauli channels and their Pauli-transfer eigenvalues (see noise.md) |
| `src/relaxation.jl` | Moment matrices, the JuMP model (built once, objective swapped per bound), warm starts, solver choice |
| `src/simulate.jl` | Exact state-vector and ITensor MPS simulation of the same circuit |
| `test/runtests.jl` | Algebra, transfer rules, simulator agreement, exactness and validity of the relaxation |
| `scripts/compare_exact.jl` | SDP bounds vs exact simulation (default N = 4) |
| `scripts/compare_itensor.jl` | SDP bounds vs MPS (default N = 4) |
| `scripts/compare_noise.jl` | Noisy circuits: SDP bounds vs density matrix and MPS trajectories (see noise.md) |
| `scripts/noise_symmetries.jl` | Which symmetries survive which noise (see noise.md) |
| `scripts/energy.jl`, `scripts/conservation.jl`, `scripts/continuous.jl` | Energy drift, conservation constraints, continuous-time reference |
| `scripts/cli.jl` | Shared command-line handling |
| `scripts/plot_*.py` | Figures (need `.venv` with matplotlib) |

Run: `julia --project=. test/runtests.jl`. The Manifest is resolved with Julia 1.12 (`julia +1.12 --project=. …` with juliaup); Julia 1.13 also works but warns about the version mismatch. Re-resolving the environment under 1.13 (e.g. `Pkg.add`) bumps the standard libraries and failed with an unknown package in the registry, so add packages with 1.12. All data-producing scripts take command-line options (`--help` lists them; shared handling in `scripts/cli.jl`), e.g. `julia --project=. scripts/compare_itensor.jl --N 4 --steps 4 --configs 1:3,2:1` (Mosek by default, `--solver scs` without licence).

Commands that produced the committed data:

| data | command |
|---|---|
| `results/exact_N4_brick_mosek.csv` | `scripts/compare_exact.jl --steps 8 --no-symmetries` |
| `results/exact_N4_gate_mosek.csv` | `scripts/compare_exact.jl --steps 8 --split gate --configs 1:3 --no-symmetries` |
| `results/itensor_N6_full_mosek.csv` | `scripts/compare_itensor.jl --N 6 --steps 4 --configs 1:5,2:1 --no-symmetries` |
| `results/continuous_N4.csv`, `_N6.csv` | `scripts/continuous.jl --N 4 --tmax 2.0`, `--N 6 --tmax 1.0` |
| `results/energy_N4.csv` | `scripts/energy.jl` |
| `results/conservation_N4.csv` | `scripts/conservation.jl` |

(`--no-symmetries` reproduces runs made before symmetries became the default.)

## Model and circuit

- $H = J\sum_j \vec S_j\cdot\vec S_{j+1}$, open chain, $\vec S = \vec\sigma/2$.
- First-order Trotter step of length $dt$: gates $e^{-i\,dt\,J\,\vec S_j\cdot\vec S_{j+1}}$ on bonds $(1,2),(3,4),\dots$, then on $(2,3),(4,5),\dots$.
- A **circuit layer** is one brickwork sublayer (two layers per Trotter step). With `split = :gate`, every gate is a layer of its own.
- Initial state: Néel product state $|0101\dots\rangle$ (any pure product state is supported through Bloch vectors).
- The program certifies the **Trotter circuit**, not the continuous-time evolution. Trotter error is not part of the bounds.

## The program

**Variables.** For each layer $t=1,\dots,L$ a real vector $y_t$ with one entry $y_t[P]=\langle P\rangle_t$ per Pauli string $P$ that appears in $M(t)$. Pauli strings are Hermitian, so the $y_t$ are real. Layer 0 is the product state and enters as constants.

**Moment matrix.** For generators $u_k$ (Pauli strings), $u_k u_l = \phi_{kl} P_{kl}$ with $\phi_{kl}\in\{\pm1,\pm i\}$, so
$M(t)_{kl} = \phi_{kl}\, y_t[P_{kl}]$. The algebra constraints $\mathrm{tr}(A_iM)=0$ of setup.md are built in by giving equal strings the same variable. $M(t)\succeq0$ is imposed through the real embedding $\begin{pmatrix}\mathrm{Re}\,M & -\mathrm{Im}\,M\\ \mathrm{Im}\,M & \mathrm{Re}\,M\end{pmatrix}\succeq 0$, written as `reshape(A*y, 2n, 2n) ⪰ 0` with a precomputed sparse `A`. Normalisation: $y_t[I]=1$.

**Generators (hierarchy).** `monomials(N, level; range)` returns the identity and every Pauli string of weight $\le$ `level` whose support spans at most `range` sites (last minus first site). Same-site products reduce to a single Pauli, so this is the NPA level-`level` set up to phases. `range` removes monomials that stretch over a large part of the chain. The entries of $M(t)$ then contain strings of weight up to $2\,$`level`.

**Dynamics.** With $U$ the layer unitary, $\langle P\rangle_t = \langle U^\dagger P U\rangle_{t-1} = \sum_Q c_Q\langle Q\rangle_{t-1}$. `heisenberg(P, layer)` computes the expansion from per-gate rules $U^\dagger(\sigma_a\otimes\sigma_b)U = \sum c_{ab}^{cd}\sigma_c\otimes\sigma_d$ (real coefficients). For every $P$ in $M(t)$ the constraint $y_t[P]=\sum_Q c_Q\,y_{t-1}[Q]$ is imposed **iff every $Q$ is a moment of $M(t-1)$**. At $t=1$ every constraint closes, because the product state fixes all $\langle Q\rangle_0$. Strings whose back-propagated operator leaves $M(t-1)$ stay free and are controlled only by positivity. `summary_stats` reports the closed/open counts per layer.

**Objective.** `bounds(rel, O, t)` minimises and maximises $\sum_P o_P\, y_t[P]$. The program always keeps **all** $L$ layers, also when bounding an earlier layer $t<L$. This is still a valid relaxation, and because the dynamics is invertible, positivity at later layers can tighten earlier bounds.

**Half-closed constraints (optional, `remainder = :norm | :spectral`).** An open dynamics constraint is split into the part inside M(t−1) and the remainder $R=\sum_{Q\notin M(t-1)} c_Q Q$: $y_t[P] = \sum_{Q\in M(t-1)} c_Q\, y_{t-1}[Q] + \langle R\rangle_{t-1}$, and $\lambda_\min(R)\le\langle R\rangle\le\lambda_\max(R)$ in every state gives two linear inequalities instead of none. If Pauli noise acts after layer t−1, the spectrum of $\mathcal E^\dagger(R)=\sum c_Q\lambda_Q Q$ is used instead (the state is $\mathcal E(\sigma)$ for a valid σ). `:spectral` diagonalises the remainder on its support (`spectral_interval`, up to `remainder_maxsites = 10` sites), `:norm` uses $\pm\sum|c_Q|\lambda_Q$. No new variables; rigorous. `summary_stats(rel).halfclosed` counts them. Default `:none`.

Effect (N = 6, Mosek, band width; `none → norm → spectral`):

| run | observable, layer | p = 0 | depolarizing p = 0.02 |
|---|---|---|---|
| level 1, range 5 | $Z_3Z_4$, layer 4 | 0.862 → 0.846 → 0.773 | 0.943 → 0.840 → 0.771 |
| | $Z_3Z_4$, layer 6 | 1.596 → 1.426 → 1.286 | 1.645 → 1.404 → 1.272 |
| | $Z_3Z_4$, layer 8 | 1.997 → 1.978 → 1.777 | 1.895 → 1.895 → 1.732 |
| | $X_3X_4$, layer 6 | 1.697 → 1.663 → 1.640 | 1.683 → 1.649 → 1.630 |
| | $Z_3$, layer 4 | 0.246 → 0.246 → 0.246 | 0.280 → 0.273 → 0.255 |
| level 2, range 1 | all three, layers ≤ 6 | — | unchanged (e.g. $Z_3Z_4$: 0.0624 at layer 6) |

- At level 1 the correlator bands narrow by up to 20–25 %; ⟨Z⟩ barely changes. `:spectral` is clearly better than `:norm`. All exact / density-matrix values stay inside.
- At level 2 positivity already pins the open moments more tightly than the remainder intervals: nothing changes for t ≤ 0.75, and at the weak-noise hump (t = 2, depolarizing p = 0.02 and 0.05) the widths shrink by at most 1 % (noise.md, `results/hump_N6_*`).
- Cost: building the intervals takes 0.1 s (level 1) and 5 s (level 2, about 600 half-closed strings per layer); solve times are essentially unchanged.

**Light-cone windows (optional).** `relaxation(...; layers = t, windows = lightcone_windows(circ, O, t; margin))` restricts the generators of $M(s)$ to the support of $O$ widened by $(t-s)+$`margin` sites. This is a sub-program of the full one, hence still valid (possibly looser), and its size does not grow with $N$.

## Checks

- Pauli products, Heisenberg rules and product-state expectations against dense matrices.
- Exact simulator vs ITensor MPS on a 5-site circuit with non-symmetric gates (catches index-order mistakes; ITensors reads a two-site matrix as `kron(s2, s1)`, so gates are passed with swapped sites).
- **Full level is exact:** for N = 3, level 3 (all 64 strings), upper and lower bounds coincide with the exact value at every layer.
- **Validity:** for N = 4, level 1, the exact value lies inside the band at every layer.

## Solvers

- The model states $M(t)\succeq0$ as an affine map of y into a PSD cone (`Symmetric(reshape(A*y)) in PSDCone()`; JuMP passes the upper triangle). Handed to Mosek directly, this becomes a slack PSD matrix plus one equality per matrix entry. `mosek()` therefore wraps Mosek in `Dualization.dual_optimizer`: the dual has the PSD matrix as variable and one equality per moment, the standard cheap form for moment SDPs.
- Mosek (dualised) is the default and is used for the results below. On N = 6, level 2, range 1 (8 PSD blocks of 128×128 in real form, 1072 moments per layer) one bound takes ≈ 20 s with Mosek, while SCS needs minutes and stalls near 1e-7 accuracy.
- Mosek often ends with `SLOW_PROGRESS` instead of `OPTIMAL`. A likely cause is that the feasible set has no strictly feasible point: once enough dynamics constraints close, the moments are fixed to those of a pure state, whose moment matrices are singular. The values agree with SCS and with the exact result to ~1e-5, but the solver status is stored with every bound and should be checked.
- `scs()` (first-order, tolerance 1e-7) is the licence-free fallback.
- **Model reuse and warm starts.** `relaxation` builds the JuMP model once; `bound` only replaces the objective, and the solver stays attached between calls (pass the same optimizer object each time). `bound(...; warmstart = true)` starts from the previous solution (`JuMP.set_start_values`). Measured (bounds of $\langle Z_cZ_{c+1}\rangle$ over all layers, depolarizing p = 0.02, after compilation):

  | case | Convex (old) | JuMP | JuMP, warm start |
  |---|---|---|---|
  | N = 6, level 1, 4 steps, Mosek (14 solves) | 5.0 s | 4.4 s | — |
  | N = 6, level 2, range 1, 2 steps, Mosek (6 solves) | 34.2 s | 33.0 s | — |
  | N = 4, level 1, 4 steps, SCS (14 solves) | 19.6 s | 20.5 s | 20.7 s |

  About 95 % of the time is spent inside the solver, so reusing the model saves little; a full script run is still faster (e.g. 70 s → 50 s for 32 bounds at N = 6, level 1), mostly because less code is compiled (Convex.jl compiled its reformulation on first use). Bounds agree with the Convex version to 2e-8.

  **Warm starts currently have no effect.** Mosek's interior-point method ignores starting points. SCS accepts them (all start attributes are supported), but even re-solving the identical problem from its own solution takes the same time (0.78 s vs 0.83 s, N = 4). An earlier hand-written MOI version that passed per-sense starts cut SCS solver time by about 20 %, so the starts probably do not reach SCS through JuMP's caching/bridge layers here; not investigated further. Off by default.
- Clarabel is unsuitable beyond small matrices: it factorises a dense $n(n+1)/2$ block per $n\times n$ PSD cone (a 128×128 moment matrix already takes minutes per iteration). Its chordal decomposition also crashes on these sparsity patterns (v0.11), so `clarabel()` switches it off.
- Select with `--solver mosek|scs|clarabel` in the scripts, `optimizer_by_name(name)` in code (`default_optimizer()` still reads the `SOLVER` environment variable for interactive use).
- Bounds are floating-point solver outputs, not rigorous yet (see Naceur et al. in setup.md).

## Results

These runs were made before symmetries became the default, i.e. with dynamics + positivity only (`--no-symmetries` reproduces them). Setup for all runs: $J = 1$, $dt = 0.25$, Néel initial state, brickwork layers (two per Trotter step), observables on the central bond $c = N/2$: $\langle Z_c\rangle$, $\langle Z_cZ_{c+1}\rangle$, $\langle X_cX_{c+1}\rangle$. Solver: Mosek (dualised). Raw data in `results/*.csv` and `results/*.log`.

**Validity.** In every run, the exact value (N = 4) or the MPS value (N = 6) lies inside the SDP band. The largest violation is 4e-10, at solver precision. MPS and exact simulation agree to 2e-15 at N = 6.

**Figures** (`.venv/bin/python scripts/plot_comparison.py`, which needs a venv with matplotlib):

![SDP bounds vs ED and MPS](../results/plots/bounds.png)

Blue: level-1 band. Green dashed: level 1 with one gate per layer (N = 4). Orange: level-2, range-1 band, drawn as a wide line because it is narrower than the line width. Black: ED (N = 4) or MPS (N = 6), with ED as white crosses on the MPS points. Violet: exact continuous-time evolution $e^{-iHt}$ (`scripts/continuous.jl`, `simulate_continuous`), i.e. the $dt\to0$ limit without Trotter error.

![Band widths](../results/plots/widths.png)

Widths below 1e-6 are shown at 1e-6 (exact to solver precision).

**Band width** (upper − lower; the trivial width is 2):

| run | moments / layer | closed / open constraints | t = 0.5 ($Z$, $ZZ$, $XX$) | t = 1.0 | t = 2.0 |
|---|---|---|---|---|---|
| N = 4, level 1 | 67 | 516 / 540 | 0.25, 0.56, 0.73 | 0.94, 1.83, 1.87 | 1.99, 2, 2 |
| N = 4, level 2, range 1 | 256 | 4080 / 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |
| N = 6, level 1 | 154 | 468 / 756 | 0.25, 0.86, 1.14 | 0.98, 2.00, 2.00 | — |
| N = 6, level 2, range 1 | 1072 | 5031 / 3537 | 0, 0, 1e-5 | 3e-5, 4e-4, 8e-4 | — |

(N = 4 ran for 16 layers, up to t = 2; N = 6 for 8 layers, up to t = 1. The N = 6 level-2, range-2 run was stopped, because development runs are kept to N ≤ 4.)

**Findings.**

1. **The first two layers are always exact.** Layer 1 is fixed completely by the product state. At layer 2, every one- and two-site moment back-propagates into the two-site moments of layer 1.
2. **Level 1 widens fast.** Bands open at layer 3 and become trivial for the two-site correlators by t ≈ 1.1 (about 9 layers). One side of $\langle Z_c\rangle$ sticks to the trivial value ±1 throughout; only the side towards the dynamics carries information.
3. **At N = 4, level 2 with range 1 is exact.** Its moments already contain all 256 Pauli strings, so every dynamics constraint closes and the program reduces to exact Heisenberg propagation; positivity plays no role. N = 4 is therefore too small to test level 2 non-trivially.
4. **At N = 6, level 2 with range 1 is nearly tight up to t = 1,** with width below 1e-3, even though 41 % of the dynamics constraints are open. Here positivity does real work: it pins the unconstrained moments almost completely. This is the most encouraging result so far, and it should be checked at longer times and in a case where level 2 is not close to complete.
5. **Splitting the circuit gate by gate does not help at level 1.** The N = 4 bands agree with the brickwork split at equal times to about 1e-3, while 50 % more moment matrices are needed.
6. **Some rows repeat.** $\langle Z_cZ_{c+1}\rangle$ and $\langle X_cX_{c+1}\rangle$ on the bond acted on by the second sublayer do not change under that sublayer. The Heisenberg gate is $a\,\mathbb 1 + b\,\mathrm{SWAP}$ and these operators are swap-symmetric, so they are conserved, and both the exact values and the bounds repeat.
7. **The bounds certify the circuit, not the continuous dynamics.** At the ends of full Trotter steps, the circuit deviates from $e^{-iHt}$ by up to 0.05–0.07 at N = 4 (t ≤ 2) and up to 0.045 at N = 6 (t ≤ 1); a test confirms first-order convergence in $dt$. The level-2 bands are far narrower than this, so the continuous curve lies outside them at almost every full step. To bound the true evolution, the Trotter error has to be added (e.g. a commutator bound per step), or a smaller $dt$ / higher-order Trotter circuit has to be used.
8. **Cost.** At N = 4, level 1 needs about 0.5 s per bound and the full 16-layer sweep about 25 s. At N = 6, level 2, range 1 needs about 10–20 s per bound over 8 layers. Each bound re-solves the whole program over all layers. (These runs used Convex.jl, which reformulated the program for every bound; the model is now built once, see the Solvers section.)

## Energy and conservation laws (pure case)

Scripts: `scripts/energy.jl`, `scripts/conservation.jl`, plots from `scripts/plot_energy.py`. N = 4 throughout.

**Energy along the circuit.** The Trotter circuit does **not** conserve $\langle H\rangle$. Only $H_\text{even}$ is invariant under an even layer and only $H_\text{odd}$ under an odd layer. At dt = 0.25 the drift reaches 0.026 by t = 2 (with $E_0 = -0.75$). It oscillates, its envelope grows slowly with t, and it converges at first order in dt: the maximum over t ≤ 2 is 2.6e-2, 9.7e-3, 4.0e-3, 1.8e-3, 8.4e-4 for dt = 0.25 … 0.0156.

![Energy drift](../results/plots/energy.png)

**What the circuit conserves exactly.** Each gate is $a\,\mathbb 1 + b\,\mathrm{SWAP}$ and therefore SU(2) invariant. So $S^{x,y,z}_\text{tot}$ and $S^2$ are conserved to machine precision. `is_conserved(Q, layer)` checks $U^\dagger QU = Q$ in the Pauli basis.

**Defaults.** `relaxation(...; symmetries = true)` is the default. It adds the exact constraints found by `default_symmetries`: $S^{x,y,z}_\text{tot}$ and $S^2$ for every invariant the circuit conserves, and the annihilator constraint for each $S^a_\text{tot}$ with $S^a_\text{tot}|\psi_0\rangle = 0$. Circuits without these symmetries simply get fewer constraints. The **energy window is off by default** because it is not rigorous; it can only be requested explicitly through `windows_on`. `symmetries = false` (scripts: `--no-symmetries`) recovers the plain program.

**Constraint types added to `relaxation`:**

- `conserved = [Q…]` — $\langle Q\rangle_t = \langle Q\rangle_0$ at every layer where all strings of Q are moments. Valid only for exact invariants; this is checked, so passing $H$ raises an error.
- `annihilators = [Q…]` — **pure case only.** If the conserved Q annihilates the initial state, it annihilates the state at every t, so $\langle uQ\rangle_t = 0$ for every generator u, i.e. $M(t)\,q = 0$. The Néel state has $S^z_\text{tot}|\psi\rangle = 0$. The condition $\langle Q^2\rangle_0 = 0$ is checked.
- `windows_on = [(Q, c, ε)…]` — $|\langle Q\rangle_t - c| \le ε$, unchecked.

**Can energy be a constraint?** For the circuit, not as an equality: $\langle H\rangle_t = E_0$ makes the program **infeasible**. Layer 1 is fixed exactly by the product state, and there $\langle H\rangle_1 \ne E_0$; a test covers this. Energy is a valid equality only for the continuous-time problem. For the circuit it can enter as a window $|\langle H\rangle_t - E_0| \le ε(dt, t)$, but ε must be a rigorous Trotter-error bound. A crude norm bound $2\|H\|\,\|U_\text{Trot}^n - e^{-iHt}\| \lesssim 2\|H\|\, n\,\tfrac{dt^2}{2}\|[H_\text{e},H_\text{o}]\|$ gives 0.70 at N = 4, t = 2, dt = 0.25 ($\|H\| = 1.62$, $\|[H_\text{e},H_\text{o}]\| = 0.87$), about 27 times the observed drift of 0.026, and it would not constrain anything. A tight commutator-based bound on the energy drift is an open task.

**Effect on the bounds** (N = 4, level 1, dt = 0.25; band width at t = 0.5 / 1.0):

| constraints | $Z_2$ | $Z_2Z_3$ | $X_2X_3$ |
|---|---|---|---|
| dynamics + positivity | 0.25 / 0.94 | 0.56 / 1.83 | 0.73 / 1.87 |
| + SU(2) invariants, $S^z_\text{tot}\lvert\psi\rangle = 0$ | 0.25 / 0.92 | 0.45 / 1.39 | 0.70 / 1.84 |
| + $\lvert\langle H\rangle - E_0\rvert \le 0.03$ (not rigorous) | 0.25 / 0.94 | 0.56 / 1.83 | 0.61 / 1.81 |
| + both | 0.25 / 0.92 | 0.45 / 1.38 | 0.54 / 1.77 |

![Conservation constraints](../results/plots/conservation.png)

- **Symmetries** narrow $\langle Z_2Z_3\rangle$ by about 25 % and $\langle X_2X_3\rangle$ and $\langle Z_2\rangle$ by a few percent. They are exact and essentially free (25 extra linear rows per layer).
- **The energy window** helps only $\langle X_2X_3\rangle$ (≈ 15 % at early times). This is plausible: at level 1, $H$ is the only constraint coupling the XX and YY correlators of different bonds.
- **Neither stops the widening:** at level 1 all bands still become trivial by t ≈ 1.25–1.5. The constraints shift the curves; they do not change the qualitative behaviour. All exact values stay inside all bands.
- **What symmetry is really useful for** is reducing cost: block-diagonalising $M(t)$ by $S^z_\text{tot}$ charge, as in Scheer's approach. This is not implemented yet; the constraints above only add rows.

## Cheaper programs: time cut and light cone

To bound layer t, the full program carries all L layers and all sites. Two reductions are relaxations of it, so both still give rigorous bounds, possibly looser:

- **Cut at t** (`relaxation(...; layers = t)`): drop the layers after t. One program per t.
- **Light cone** (`layers = t, windows = lightcone_windows(circ, O, t; margin = m)`): additionally restrict the generators of M(s) to the backward light cone of O, i.e. its support widened by one site per remaining layer, plus m sites. One program per (t, O).

Setup: N = 6, 4 Trotter steps (8 layers, t ≤ 1), Néel state, no noise and depolarizing p = 0.02 with pre-noise positivity, default symmetries, Mosek. Timings come after a warm-up solve, so they exclude Julia compilation.

```
julia --project=. scripts/windowing.jl --N 6 --steps 4 --configs 1:5,2:1 --noise none,depolarizing --margins 0
julia --project=. scripts/windowing.jl --N 6 --steps 4 --configs 1:5 --noise none,depolarizing --margins 0,1,2 --out results/windowing_N6_margins.csv
julia --project=. scripts/windowing.jl --N 6 --steps 4 --configs 1:5 --noise none,depolarizing --margins 0,1,2 --no-symmetries --out results/windowing_N6_margins_nosym.csv
julia --project=. scripts/windowing.jl --N 6 --steps 4 --configs 2:1 --noise none,depolarizing --modes lc --margins 1 --out results/windowing_N6_lc1_level2.csv
.venv/bin/python scripts/plot_windowing.py 6
```

![Band widths](../results/plots/windowing_N6_widths.png)

![Cost](../results/plots/windowing_N6_cost.png)

**Total time to bound all 8 layers** (3 observables, lower and upper bound; seconds):

| | full | cut at t | light cone m = 0 | m = 1 | m = 2 |
|---|---|---|---|---|---|
| level 1, no noise | 5.2 | 3.4 | 2.1 | 2.5 | 3.2 |
| level 1, depolarizing | 6.9 | 4.1 | 2.6 | 3.1 | 3.8 |
| level 2, range 1, no noise | 280 | 183 | 128 | 146 | — |
| level 2, range 1, depolarizing | 327 | 185 | 97 | 132 | — |

**Largest increase in band width relative to the full program** (over all layers and the three observables):

| | cut at t | m = 0 | m = 1 | m = 2 |
|---|---|---|---|---|
| level 1, no noise | 2e-8 | 0.18 | 3e-4 | 2e-8 |
| level 1, depolarizing | 5e-8 | 0.20 | 2e-5 | 7e-8 |
| level 2, range 1, no noise | 2e-6 | 1.4e-2 | 1.4e-4 | — |
| level 2, range 1, depolarizing | 1e-8 | 9e-3 | 9e-5 | — |

All bands contain the exact density-matrix value (largest violation 7e-10).

**Findings.**

1. **Cutting at t loses nothing,** with or without noise and at both levels: the bands agree with the full program to solver precision. The later layers carry no information about earlier ones in these runs, which settles item 8 of improvements.md also for the noiseless case. It saves 35–45 % of the time at level 2. That saving grows with depth, because the full sweep scales roughly quadratically in L and the cut sweep is dominated by its last programs.
2. **The strict light cone (m = 0) is too narrow for the relaxation.** Exact dynamics inside the cone does not depend on anything outside it. The relaxation, however, uses positivity of moment matrices that mix in-cone and out-of-cone operators, and that information is lost. At level 1 the ⟨X₃X₄⟩ band widens by up to 0.2. At noiseless level 2 the correlator bands get up to about 20 times wider in relative terms (absolute ≤ 1.4e-2). With noise the loss is about 5 %.
3. **One extra site (m = 1) recovers essentially everything.** Without symmetry constraints, m = 1 matches the full program to 1e-7 at level 1. With symmetries the remaining differences (≤ 3e-4 at level 1; ≤ 1.4e-4, about 20 % for ⟨X₃X₄⟩ at t = 1 in the noiseless level-2 case) come from the symmetry constraints. They involve the whole chain, so the light-cone programs silently skip them. With noise, m = 1 agrees with the full program at level 2. m = 2 agrees everywhere.
4. **The symmetry loss is not the main effect at m = 0:** without symmetries, m = 0 loses exactly as much (0.18 / 0.20).
5. **Limits of this test:** at N = 6 the light cone covers the whole chain except in the last one or two layers before t, so the size reduction is modest: about 20–25 % fewer moments for m = 0 at t = 1, level 2. Even so, the light-cone sweeps take 45–70 % less time than the full program and 20–50 % less than the cut at t. The point of the light cone is that, for N > 2·(layers) + |supp O| + 2m, the program size stops depending on N. That regime is not reached here.

**Recommendation.**
- Use the cut at t for every sweep.
- For larger N, use light-cone windows with margin m ≥ 1.
  The large-N check (level 1 up to N = 24, level 2 at N = 10) is prepared as
  SLURM jobs for ALICE in `slurm/` (see `slurm/README.md`; code location from
  `CIRCUITSDP_DIR`, data and logs in a run directory outside the repository); `windowing.jl
  --reference` selects density-matrix, MPS or MPS-trajectory reference values.
- The whole-chain symmetry constraints are lost inside a window. A windowed version of the total spin is not conserved, so it would need its own validity argument; until then, accept the small loss.
- **Next test:** level 1 at N = 10–20 and level 2 at N = 10 with m = 1, to confirm that time and bands become independent of N at fixed depth.

## Observations and next steps

- Test level 2 and 3 non-trivially without leaving N ≤ 4. For example, use level 2 with range 0 (no nearest-neighbour pairs), or the light-cone windows with margin 0, so that the moment set is not complete.
- Solve only for layers ≤ t when bounding layer t. With noise, later layers barely matter: the 40-layer and 16-layer programs give the same level-2 widths at t ≤ 1 to four digits (noise.md, long-time runs); the noiseless case is not checked.
- ~~Re-use the formulation between solves~~ done (JuMP, see Solvers). Formulation was not the bottleneck: the solver itself is. Further ideas in [improvements.md](improvements.md).
- Exploit symmetries (Scheer): the Néel state and the Heisenberg circuit conserve $\sum_j Z_j$, and the chain has reflection symmetry. Imposing $\langle P\rangle = 0$ for strings with non-zero U(1) charge and block-diagonalising $M(t)$ should cut the cost substantially.
- Fix the `SLOW_PROGRESS` statuses: drop the moments already fixed exactly by closed constraints (substitute constants), which removes the lack of a strictly feasible point, or relax equalities by a tiny tolerance.
- Rigorous rounding of the numerical bounds (Naceur et al.).
- Noise channels (next stage): replace the unitary transfer rules by Pauli transfer matrices of noisy gates. The constraints stay linear, so the program stays an SDP.
