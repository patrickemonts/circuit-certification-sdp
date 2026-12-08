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

`julia --project=. scripts/noise_symmetries.jl --N 4 --steps 8 --p 0.05` (the defaults). Two notions apply:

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

`julia --project=. scripts/compare_noise.jl --no-prenoise` (N = 4, 8 steps, p = 0.02 are the defaults), plot from `.venv/bin/python scripts/plot_noise.py 4`. These runs predate the pre-noise positivity constraint, hence `--no-prenoise`:

![SDP bounds with noise](../results/plots/noise_N4.png)

- **Validity:** in all three cases the density-matrix value lies inside the band at every layer, and the trajectories (200) agree with the density matrix within 1.6 standard errors.
- **Same widening as without noise:** the bands open in the same way as in the noiseless case; at level 1 noise does not make the problem easier or harder.
- **New feature — the bound shrinks after each noise layer:** right after a noise layer, $|\langle P\rangle| \le \lambda_P$, because the dynamics constraint carries the factor $\lambda_P$. Under depolarizing noise the late-time band of $\langle Z_2Z_3\rangle$ is therefore $[-0.947, 0.947]$, where $0.947 = (1-\tfrac43 \cdot 0.02)^2$, instead of $[-1, 1]$. This produces the zig-zag in the plot. With stronger noise or longer circuits these factors compound and give non-trivial bounds even where the noiseless band is trivial.
- **Dephasing keeps the $S^z_\text{tot}$ annihilator;** depolarizing only keeps the decaying total spins. At level 1 neither difference is visible in the bands.

## Results (N = 6, 4 Trotter steps, p = 0.02, default symmetries)

`julia --project=. scripts/compare_noise.jl --N 6 --steps 4 --configs 1:5,2:1 --no-prenoise` (made before the pre-noise constraint existed); plot: `.venv/bin/python scripts/plot_noise.py 6`. Runtime ≈ 20 min, almost all of it in the three level-2 sweeps (300–530 s each).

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

## Noise-specific constraints

### Implemented: positivity of the pre-noise state (`prenoise_psd = true`, default)

**Idea.** The state after a noisy layer is $\rho_t = \mathcal E(\sigma_t)$, where $\sigma_t = U\rho_{t-1}U^\dagger$ is a valid state. A Pauli channel only rescales Pauli strings, so the moments of $\sigma_t$ are $\tilde y_t[P] = y_t[P]/\lambda_P$. The moment matrix built from them, with the same generators as $M(t)$, must be PSD:

$$\tilde M(t)_{uv} = \phi_{uv}\, y_t[P_{uv}]/\lambda_{P_{uv}} \succeq 0 .$$

This is one extra linear matrix inequality per noisy layer, still linear in $y_t$. It expresses that $\rho_t$ lies in the image of the channel. It is **not** implied by positivity of the truncated $M(t)$ and $M(t-1)$: the generators $u$ at layer t correspond to $U^\dagger u U$ at layer t−1, which are not in the truncated set. Under depolarizing noise it excludes moment patterns that are "too pure" to have been produced by the channel.

**Implementation.** In `relaxation`: `Symmetric(reshape(A * (y_t ./ λ), 2n, 2n)) in PSDCone()` for every layer with noise. It requires $\lambda_P > 0$ for all moments (otherwise an error is raised; e.g. single-site depolarizing with p = 3/4 has $\lambda = 0$). `summary_stats(rel).prenoise_blocks` counts the extra blocks. It is on by default because it is rigorous; `prenoise_psd = false` switches it off.

**Tests.** The density matrix stays inside the band, and the band is never looser than without the constraint (N = 4, depolarizing p = 0.1).

**First results** (N = 4, level 1, depolarizing, 4 Trotter steps; band width without → with):

| | p = 0.02 | p = 0.1 |
|---|---|---|
| $\langle Z_2Z_3\rangle$, layer 4 | 0.672 → 0.596 | 0.859 → 0.674 |
| $\langle Z_2\rangle$, layer 8 | 1.038 → 1.011 | 1.193 → 1.036 |
| $\langle X_2X_3\rangle$, layer 6 | 1.461 → 1.448 | 1.401 → 1.353 |

- **The gain grows with noise strength,** as expected: stronger noise means a smaller channel image.
- **Correlators that are already trivial** (band = $\pm\lambda^2$) do not improve at level 1.
- **At N = 6, level 2** it narrows the bands by 30–60 % but does not recover the noiseless tightness; see [the N = 6 results with pre-noise positivity](#results-n--6-with-pre-noise-positivity-long-times-and-noise-strength).

### Further options (not implemented)

1. **Split off the error-free part.** For local Pauli noise, $\rho_t = w_t\,\rho^\text{ideal}_t + (1-w_t)\,\rho^\text{err}_t$ with $w_t = (1-p)^{N\cdot\text{steps}}$, the probability that no error occurred. Use two coupled sets of moment matrices with $y = w\,y^\text{ideal} + (1-w)\,y^\text{err}$: $y^\text{ideal}$ gets the noiseless dynamics, including the pure-state annihilators and the near-exact level-2 behaviour; $y^\text{err}$ gets positivity and the decaying symmetries. This is linear and valid, but useful only while $w_t$ is not small (p = 0.02, N = 6: $w \approx 0.62$ after 4 steps, $0.09$ after 20). It can be refined by splitting by the number of errors.
2. **Lower bound on mixedness.** For global depolarizing, $\rho \succeq q\,\mathbb 1/2^N$, i.e. $M(t) \succeq q\,M_{\mathbb 1}$ with $M_{\mathbb 1}$ the moment matrix of the maximally mixed state; a linear matrix inequality. For local noise the pre-noise positivity above is the exact analogue.
3. **Purity / contraction.** Unital Pauli noise never increases purity and contracts the Pauli vector, $|y_t[P]| \le \lambda_P |\tilde y_t[P]|$ (already implied by pre-noise positivity). The global statement $\sum_P \langle P\rangle^2 = 2^N\,\mathrm{tr}\rho^2 \le \dots$ is a convex (second-order cone) constraint but needs all Pauli strings, so it is not local. Local purities are not monotone, because gates can increase them, so they need care.
4. **Symmetries** (already implemented): decaying invariants $\langle Q\rangle_t = \lambda^n\langle Q\rangle_0$, and annihilators for strong symmetries (e.g. $S^z_\text{tot}\rho = 0$ under dephasing).
5. **Long-time / steady-state constraints.** At long times the state approaches the fixed point of the noise ($\mathbb 1/2^N$ for depolarizing). Steady-state constraints in the style of Mortimer et al. could bound the approach.
6. **Uncertain noise rates.** In experiments p is itself estimated from data. Treat λ as an interval and require the constraints for all λ in it (robust SDP), possibly together with measured expectation values with shot-noise confidence intervals (Mortimer, Zambrano et al.).

## Results (N = 6, with pre-noise positivity): long times and noise strength

All runs: N = 6, Néel state, dt = 0.25, default symmetries and pre-noise positivity (both on by default), Mosek. Level 2 is bounded only after every Trotter step (`--configs 2:1:2`), i.e. right after a noise layer.

### Effect of pre-noise positivity at level 2

Same circuit as the [earlier N = 6 run](#results-n--6-4-trotter-steps-p--002-default-symmetries) (p = 0.02), band width without → with the constraint:

| | t | $\langle Z_3\rangle$ | $\langle Z_3Z_4\rangle$ | $\langle X_3X_4\rangle$ |
|---|---|---|---|---|
| depolarizing | 0.5 | 1.2e-3 → 4e-9 | 0.020 → 0.011 | 0.023 → 0.010 |
| depolarizing | 1.0 | 0.057 → 0.032 | 0.245 → 0.178 | 0.252 → 0.179 |
| dephasing | 0.5 | 6e-5 → 4e-9 | 7.7e-3 → 4.2e-3 | 6.7e-3 → 2.6e-3 |
| dephasing | 1.0 | 0.018 → 0.010 | 0.135 → 0.095 | 0.108 → 0.069 |

- **The constraint helps, but not enough:** the correlator bands are 30–60 % narrower (⟨Z₃⟩ at t = 0.5 becomes essentially exact), still two to three orders of magnitude wider than without noise (4e-4 for $\langle Z_3Z_4\rangle$ at t = 1).
- **At level 1 the gain is small** (≤ 15 %, mostly for $\langle X_3X_4\rangle$).
- **Later layers barely matter:** the 40-layer (t ≤ 5) and 16-layer (t ≤ 2) programs give the same widths at t ≤ 1 to four digits.

### Long times: level 2, range 1, up to t = 5, p = 0.02

`julia --project=. scripts/compare_noise.jl --N 6 --steps 20 --configs 2:1:2 --noise <model> --out results/noise_N6_t5_<model>.csv` for `<model>` = none, depolarizing, dephasing; plot: `.venv/bin/python scripts/plot_noise.py 6 t5`.

![SDP bounds up to t = 5, N = 6](../results/plots/noise_N6_t5.png)

Band width:

| t | no noise | depolarizing | dephasing |
|---|---|---|---|
| 1.0 | 3e-5 / 4e-4 / 8e-4 | 0.032 / 0.18 / 0.18 | 0.010 / 0.095 / 0.069 |
| 1.5 | 0.002 / 0.012 / 0.014 | 0.23 / 0.60 / 0.62 | 0.10 / 0.43 / 0.33 |
| 2.0 | 0.023 / 0.099 / 0.099 | 0.65 / 1.08 / 1.14 | 0.38 / 0.95 / 0.71 |
| 3.0 | 0.42 / 0.71 / 0.69 | 1.47 / 1.63 / 1.69 | 1.30 / 1.67 / 1.27 |
| 5.0 | 1.96 / 1.78 / 1.78 | 1.85 / 1.87 / 1.87 | 1.97 / 2.00 / 1.69 |

(entries: $\langle Z_3\rangle$ / $\langle Z_3Z_4\rangle$ / $\langle X_3X_4\rangle$)

- **Validity:** the density matrix lies inside every band (largest violation 1e-10). Trajectories (200) agree with the density matrix within 3.2 standard errors over all 40 layers.
- **Without noise, level 2 is near-exact up to t ≈ 1.5,** opens at t ≈ 2–2.5 and is close to trivial at t = 5.
- **With p = 0.02 the opening comes about one time unit earlier;** the noiseless width at t = 2 is reached at t ≈ 1. Depolarizing is worse than dephasing, which keeps the strong $S^z_\text{tot}$ annihilator.
- **Late times:** with dephasing, $\langle Z_3Z_4\rangle$ is trivial ($[-1, 1]$) from t ≈ 4.5. $\langle X_3X_4\rangle$ stays at ±0.85, consistent with the cap $|\langle X_3X_4\rangle| \le \lambda = (1-2p)^2 = 0.92$ after a noise layer combined with positivity (not checked in detail).
- **Solver status:** at least one of the two solves ends in `SLOW_PROGRESS` for 55–56 of 60 rows per run; values are nevertheless consistent with the reference.
- **Cost:** 4.8 h per noise model (13 000–17 500 s), 4–6 GB each. Three in parallel exceed 16 GB; one was killed by the OOM killer.

### Noise strength: t ≤ 2, p from 0.01 to 0.6

Hypothesis: strong noise drives the state towards a trivial one, so the bounds should become tight again.

`julia --project=. scripts/compare_noise.jl --N 6 --steps 8 --configs 1:5,2:1:2 --noise <model> --p <p> --out results/pscan_N6_<model>_p<p>.csv` for depolarizing p ∈ {0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6}, dephasing p ∈ {0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4} and the noiseless baseline (`--noise none --p 0`). Pre-noise positivity needs $\lambda_P > 0$, i.e. p < 3/4 (depolarizing) and p < 1/2 (dephasing). Plots: `.venv/bin/python scripts/plot_pscan.py 6`. About 40 min per p (level 1: ~3 min, level 2: ~37 min).

![SDP band width vs noise strength, N = 6](../results/plots/pscan_N6_widths.png)

![SDP level-2 bands for several p, N = 6](../results/plots/pscan_N6_bands.png)

Level-2 band width at t = 2 ($\langle Z_3\rangle$ / $\langle Z_3Z_4\rangle$ / $\langle X_3X_4\rangle$):

| p | depolarizing | dephasing |
|---|---|---|
| 0 | 0.023 / 0.099 / 0.099 | 0.023 / 0.099 / 0.099 |
| 0.01 | 0.51 / 0.92 / 0.96 | 0.31 / 0.75 / 0.62 |
| 0.05 | 0.67 / 1.1 / 1.1 | 0.37 / 1.1 / 0.60 |
| 0.1 | 0.43 / 0.70 / 0.71 | 0.23 / 0.99 / 0.30 |
| 0.2 | 0.12 / 0.23 / 0.23 | 0.061 / 0.63 / 0.058 |
| 0.4 | 6.8e-3 / 0.024 / 0.024 | 2.6e-3 / 0.32 / 1.6e-3 |
| 0.6 | 1.9e-4 / 2.7e-3 / 2.7e-3 | — |

- **Validity:** density matrix inside every band (largest violation 4e-10).
- **The width is not monotonic in p.** Weak noise is the worst case: already p = 0.01 widens the level-2 band 10–20× relative to p = 0; the maximum is around p ≈ 0.05. Only above p ≈ 0.2 (depolarizing) does the band become narrower than without noise.
- **Depolarizing confirms the hypothesis at strong noise,** but part of it is trivial. Right after a noise layer $|\langle P\rangle| \le \lambda_P$ (grey line $2\lambda_P$ in the width plot; $\lambda = 1-\tfrac43 p$ per site). Level 1 sits exactly on this cap for the correlators, so it gains nothing beyond the noise factor. Level 2 lies 20× (p = 0.4) and 30× (p = 0.6) below it, so positivity does exploit the mixedness.
- **Dephasing does not make the dynamics trivial.** The Néel state is Z-diagonal and dephasing only removes X/Y coherences; strong dephasing gives slow classical hopping of the Z configuration (Zeno-like), visible as the slower decay of $\langle Z_3\rangle$.
  - $\langle X_3X_4\rangle$ becomes tight, helped by the cap $\lambda = (1-2p)^2$.
  - $\langle Z_3\rangle$ has no cap ($\lambda = 1$) and still becomes tight (2.6e-3 at p = 0.4, 10× narrower than without noise), a genuine gain from positivity and the $S^z_\text{tot}$ annihilator.
  - $\langle Z_3Z_4\rangle$ stays wide (0.32 at p = 0.4, 3× the noiseless value). Not understood yet.
- **Solver status:** `SLOW_PROGRESS` for 13–21 of 24 level-2 rows per run, fewest at p = 0.6.

## Next steps

- **More useful level:** at N = 4, level 2 (range 1) is exact even with noise, because all strings are moments. Test level 2 with a smaller operator set (range 0, light-cone windows) to see whether noise changes how fast the band widens.
- **Range dependence at N = 6, level 2** (ranges 0–5, moment matrices 19–154): to be run on the cluster, one job per range and noise model (`--configs 2:<r>:2 --out results/ranges_N6_r<r>_<model>.csv`); overlay with `.venv/bin/python scripts/plot_ranges.py results/ranges_N6_r*_*.csv --level 2`.
- **Why $\langle Z_3Z_4\rangle$ stays loose under strong dephasing** while $\langle Z_3\rangle$ becomes tight.
- **Half-closed dynamics constraints at the hump** (implementation.md, `remainder = :spectral`): at level 1 they narrow the correlator bands by 20–25 %, at level 2 they do **not** fix the hump. `scripts/compare_noise.jl --N 6 --steps 8 --noise depolarizing --p <p> --configs 2:1:8 --remainder none,spectral --ntraj 50 --out results/hump_N6_depolarizing_p<p>.csv` (about 10 min without, 15 min with half-closing): at t = 2 the level-2 widths change from 0.646 / 1.075 / 1.136 to 0.646 / 1.073 / 1.136 (p = 0.02) and from 0.667 / 1.054 / 1.095 to 0.665 / 1.042 / 1.092 (p = 0.05), i.e. by at most 1 %. The remainder intervals are much looser than what positivity already enforces at level 2. Density matrix inside every band.
- **More ideas** (noise-specific and general) in [improvements.md](improvements.md).
- **Noise after every layer,** and noise rates up to the regime where $\lambda^n$ dominates.
- **Two-qubit Pauli noise attached to the gates** (gate-dependent channels per bond).
- **Later:** general (non-Pauli) channels such as amplitude damping. They map Z to a mixture of I and Z, which still preserves support, so the program stays local and is still an SDP. They are not implemented yet, as agreed.
