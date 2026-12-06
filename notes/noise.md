# Pauli noise — implementation notes (branch `pauli-noise`)

Extends [implementation.md](implementation.md) to noisy circuits. Only **Pauli channels** are supported, i.e. noise that maps Pauli operators to Pauli operators. General Kraus channels are deliberately left out for now.

## Model

- A Pauli channel is $\mathcal E(\rho) = (1-\sum_k p_k)\,\rho + \sum_k p_k\, Q_k\rho Q_k$ with Pauli strings $Q_k$ (`PauliChannel(paulis, probs)`).
- **Placement:** the noise acts **after every application of the Trotter step**, i.e. after the odd sublayer that completes the step. `trotter_heisenberg(N; noise, noise_after = :step)` is the default; `noise_after = :layer` puts it after every brickwork layer instead. `Circuit.noise[t]` holds the channels applied after layer t.
- **Helpers:** `depolarizing(N, p)` ($p/3$ for each of X, Y, Z per site), `dephasing(N, p)`, `bitflip(N, p)`, `local_pauli_noise(N, px, py, pz)`, `depolarizing2(i, j, p)` (two-qubit, $p/15$ each).

## Why locality is preserved

A Pauli channel is self-adjoint and diagonal in the Pauli basis,

$$\mathcal E^\dagger(P) = \lambda_P\,P,\qquad \lambda_P = 1 - 2\sum_{k:\,\{P,Q_k\}=0} p_k ,$$

so it never maps a Pauli string to another one. The noisy dynamics constraint is just the unitary one rescaled:

$$\langle P\rangle_t = \lambda_P\,\langle U^\dagger P U\rangle_{t-1}$$

(`backpropagate(circ, t, P)`). The operator sets, the closed/open structure and the cost of the relaxation are therefore **identical** to the noiseless case. Positivity of $M(t)$ still holds, because the state stays a density matrix.

## References for comparison

- `simulate_density` — exact density matrix (dense, $4^N$ memory).
- `simulate_trajectories` — MPS quantum trajectories with ITensor. A Pauli channel unravels exactly into a random Pauli kick per channel, so the trajectory average converges to the density matrix. It returns the mean and standard error.
- `simulate_exact` and `simulate_mps` refuse noisy circuits.

## Do the symmetries survive?

`scripts/noise_symmetries.jl` (N = 4, p = 0.05 per site and step). Two notions apply:

- **Weak / eigen-operator:** $U^\dagger\mathcal E^\dagger(Q)U = \lambda Q$ for every layer (`layer_eigenvalue`). If λ = 1, ⟨Q⟩ is conserved. If λ < 1, ⟨Q⟩ decays by a **known factor**, $\langle Q\rangle_t = \lambda^{n}\langle Q\rangle_0$, which is still an exact linear constraint.
- **Strong:** the gates and **every Kraus Pauli** commute with Q (`is_strongly_conserved`). Only then is $Q\rho = 0$ preserved, which is what the annihilator constraint $M(t)\,q = 0$ needs. For example, $S^z_\text{tot}\rho = 0$ for the Néel state.

| noise | $S^x_\text{tot}$ | $S^y_\text{tot}$ | $S^z_\text{tot}$ | $W=\sum_{i<j}\vec\sigma_i\cdot\vec\sigma_j$ | $S^2$ |
|---|---|---|---|---|---|
| none | conserved, strong | conserved, strong | conserved, strong | conserved, strong | conserved, strong |
| depolarizing | decays $1-\tfrac43p$ | decays $1-\tfrac43p$ | decays $1-\tfrac43p$ | decays $(1-\tfrac43p)^2$ | broken |
| dephasing (Z) | decays $1-2p$ | decays $1-2p$ | **conserved, strong** | broken | broken |
| bit flip (X) | **conserved, strong** | decays $1-2p$ | decays $1-2p$ | broken | broken |
| Y flip | decays $1-2p$ | **conserved, strong** | decays $1-2p$ | broken | broken |
| XY noise ($p_x=p_y$) | decays | decays | decays | broken | broken |
| 2-qubit depolarizing on bonds (open chain) | broken | broken | broken | broken | broken |

- **$S^2$ breaks under all noise,** because its identity part does not decay while its pair part W does. Under uniform local depolarizing, W itself still decays with a single factor, so `default_symmetries` uses W instead of $S^2$ (equivalent without noise).
- **W breaks under anisotropic noise:** ZZ, XX and YY decay with different factors.
- **Two-qubit bond noise on an open chain breaks even the total spins.** End sites are hit by one bond channel and bulk sites by two, so the single-site factors differ. With periodic boundaries the total spins would decay uniformly again.
- **The pure-state annihilator survives only strong symmetries.** For the Néel state, $S^z_\text{tot}\rho_t = 0$ survives dephasing but not depolarizing, bit-flip or Y-flip noise. The density matrix confirms this: $\langle (S^z_\text{tot})^2\rangle_t$ stays at $10^{-33}$ under dephasing and grows to 0.6–0.8 otherwise.
- **The density matrix confirms every predicted decay law** to $10^{-15}$.

`relaxation(...; symmetries = true)` (the default) now picks these up automatically. `conserved` holds the invariants and decaying eigen-operators with their known factors; `annihilators` holds only strong symmetries. Requesting an invalid annihilator raises an error.

## Results (N = 4, level 1, range 3, default symmetries, p = 0.02)

`scripts/compare_noise.jl`, plot from `scripts/plot_noise.py`:

![SDP bounds with noise](../results/plots/noise_N4.png)

- **Validity:** in all three cases the density-matrix value lies inside the band at every layer, and the trajectories (200) agree with the density matrix within 1.6 standard errors.
- **Same widening as without noise:** the bands open in the same way as in the noiseless case; at level 1 noise does not make the problem easier or harder.
- **New feature — the bound shrinks after each noise layer:** right after a noise layer, $|\langle P\rangle| \le \lambda_P$, because the dynamics constraint carries the factor $\lambda_P$. Under depolarizing noise the late-time band of $\langle Z_2Z_3\rangle$ is therefore $[-0.947, 0.947]$, where $0.947 = (1-\tfrac43 \cdot 0.02)^2$, instead of $[-1, 1]$. This produces the zig-zag in the plot. With stronger noise or longer circuits these factors compound and give non-trivial bounds even where the noiseless band is trivial.
- **Dephasing keeps the $S^z_\text{tot}$ annihilator;** depolarizing only keeps the decaying total spins. At level 1 neither difference is visible in the bands.

## Results (N = 6, 4 Trotter steps, p = 0.02, default symmetries)

`N=6 STEPS=4 CONFIGS=1:5,2:1 julia --project=. scripts/compare_noise.jl`; plot: `.venv/bin/python scripts/plot_noise.py 6`. Runtime ≈ 20 min, almost all of it in the three level-2 sweeps (300–530 s each).

![SDP bounds with noise, N = 6](../results/plots/noise_N6.png)

Band width at t = 0.5 / 0.75 / 1.0:

| | $\langle Z_3\rangle$ | $\langle Z_3Z_4\rangle$ | $\langle X_3X_4\rangle$ |
|---|---|---|---|
| level 1, no noise | 0.25 / 0.56 / 0.98 | 0.86 / 1.60 / 2.00 | 1.14 / 1.70 / 1.99 |
| level 1, depolarizing | 0.28 / 0.64 / 1.09 | 1.06 / 1.77 / 2.00 | 1.34 / 1.83 / 2.00 |
| level 2, range 1, no noise | 2e-9 / 1e-6 / 3e-5 | 1e-6 / 4e-5 / 4e-4 | 4e-6 / 9e-5 / 8e-4 |
| level 2, range 1, dephasing | 6e-5 / 3e-3 / 0.018 | 8e-3 / 0.044 / 0.135 | 7e-3 / 0.036 / 0.108 |
| level 2, range 1, depolarizing | 1e-3 / 0.014 / 0.057 | 0.020 / 0.094 / 0.245 | 0.023 / 0.100 / 0.252 |

- **Validity:** the density matrix lies inside every band (largest violation 5e-10). Trajectories agree with the density matrix within 1.1 standard errors.
- **Noise destroys the near-exactness of level 2.** Without noise the level-2 band is below 1e-3 up to t = 1. With p = 0.02 it grows to 0.1–0.25 for the correlators. Level 1 widens only slightly with noise.
- **Likely mechanism:** in the pure case the true moment matrices are rank-deficient and sit on the boundary of the PSD cone. There, positivity pins the moments left free by open dynamics constraints almost completely. Noise makes the state mixed, which pushes the moment matrices into the interior of the cone, so positivity constrains the open moments much less.
- **Strong symmetries help:** dephasing, which keeps the strong $S^z_\text{tot}$ symmetry and the annihilator constraint $S^z_\text{tot}\rho = 0$, gives bands about half as wide as depolarizing, which only keeps decaying total spins.
- **Symmetries change little without noise at level 2** (e.g. 4.3e-4 → 4.2e-4 for ⟨Z₃Z₄⟩ at t = 1, relative to the earlier run without symmetries). They make the level-2 solve slower (532 s vs 308 s).
- **Solver status:** Mosek reports `SLOW_PROGRESS` for 15 of 24 level-2 rows with noise and for 13 of 24 without noise; the values are nevertheless consistent with the reference.

**Consequence.** Certifying noisy circuits needs either higher levels or constraints that use the structure of the noise. One option is to include the known purity decay, $\mathrm{tr}\rho_t^2$, which is not linear in the moments. Another is to bound the distance from the noiseless trajectory.

## Next steps

- **More useful level:** at N = 4, level 2 (range 1) is exact even with noise, because all strings are moments. Test level 2 with a smaller operator set (range 0, light-cone windows) to see whether noise changes how fast the band widens.
- **Noise after every layer,** and noise rates up to the regime where $\lambda^n$ dominates.
- **Two-qubit Pauli noise attached to the gates** (gate-dependent channels per bond).
- **Later:** general (non-Pauli) channels such as amplitude damping. They map Z to a mixture of I and Z, which still preserves support, so the program stays local and is still an SDP. They are not implemented yet, as agreed.
