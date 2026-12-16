# Possible improvements

Ideas collected from the N = 6 results (level 2, range 1; `noise_N6_t5_*`, `pscan_N6_*`). None of them is implemented unless stated. See [implementation.md](implementation.md) and [noise.md](noise.md) for the current program.

## What the data suggest

- **Noiseless band:** width about 1e-4 at t = 1, about 0.1 at t = 2, close to trivial by t = 5.
- **Width vs noise strength has a hump.** At t = 2 the depolarizing band is about 1.07 wide for p = 0.02–0.05, ten times the noiseless width. For p ≥ 0.2 it narrows again (0.003 at p = 0.6), because the λⁿ factors push all moments towards zero. The regime relevant for hardware (weak noise) is where the method does worst.
- **Dephasing leaves ⟨ZZ⟩ wide even at p = 0.4** (width 0.33), because ZZ commutes with the channel and is not contracted.

## Tighter bounds

1. **Half-close the open dynamics constraints** — *implemented on branch `half-closed`* (`remainder = :spectral`, see implementation.md): up to 20–25 % narrower correlator bands at level 1, but at level 2 at most 1 % at the hump (t = 2, p = 0.02–0.05). Does not solve the hump; possibly still useful as dual information for idea 4. Currently an open constraint is dropped. Instead split the back-propagated operator into the part inside M(t−1) and a remainder:
   $y_t[P] = \sum_{Q\in M} c_Q\, y_{t-1}[Q] + r$, with $|r| \le \sum_{Q\notin M} |c_Q|\,\lambda_Q$,
   which is rigorous because $|\langle Q\rangle| \le \lambda_Q$ right after a noise layer (and $\le 1$ without noise). Linear, no new variables beyond r. Heavy strings carry small λ, so this should act most strongly at moderate noise, i.e. on the hump. Cheapest idea to try.
2. **Forward-evolved annihilators.** The Néel state is annihilated by $Z_j - z_j$ for every site, not only by $S^z_\text{tot}$. Then $K_j(t) = U (Z_j - z_j) U^\dagger$ annihilates the state at layer t; whenever $K_j(t)$ lies in the generator span, impose $M(t)q = 0$. Generalises the current $S^z_\text{tot}$ constraint and may explain the near-exactness of the pure case.
   - **Noisy version:** with $\rho = w\,\rho_\text{no error} + (1-w)\,\rho_\text{err}$, $\langle K^\dagger K\rangle \le (1-w)\lVert K\rVert^2$, a linear inequality on M(t). Only errors inside the backward light cone of K count in w.
3. **Light-cone error-free split** (refines option 1 of noise.md). Pauli kicks outside the backward light cone of O do not change ⟨O⟩, so the relevant weight is $w_\text{LC} = (1-p)^{|\text{LC}|}$, not $(1-p)^{N\cdot\text{steps}}$. Pays off for large N.
4. **Dual-guided generators.** Read the multipliers of the open constraints and PSD blocks, and add monomials where the dual weight sits. An adaptive hierarchy instead of fixed level/range, since level 3 is out of reach.
5. **Quick diagnostic:** locate the hump maximum p\* as a function of steps and N. If p\* ≈ 1/(N·steps), it supports the "mixed state leaves the PSD boundary" explanation in noise.md.

## Cost and larger systems

The program couples y_t only to y_{t−1}; everything else is per layer. Dropping constraints always leaves a valid (looser) relaxation.

6. **Reuse the model, warm start** — *done on branch `reuse-model`* (see the Solvers section of implementation.md). Constraints are built once into a JuMP model; `bound` only swaps the objective; `warmstart = true` passes the previous solution as start values. Gains are small: whole-script runs are faster mostly through less compilation (70 s → 50 s for 32 bounds at N = 6, level 1). Warm starts do nothing for Mosek and, through JuMP, currently nothing measurable for SCS either (open: check whether the starts reach SCS).
7. **Profile** — *done:* about 95 % of the time is spent inside Mosek, not in formulation. Speed-ups therefore have to come from smaller programs (8–13), not from engineering around the solver. Still open: whether the Schur complement (one equality per moment over all layers, about 43k for N = 6, level 2, 40 layers) or memory is what limits larger runs.
8. **Drop the layers after t when bounding layer t** (`relaxation(...; layers = t)`). — *tested (implementation.md, "Cheaper programs"): no loss with or without noise at N = 6, levels 1 and 2; 35–45 % faster at level 2.* Valid; it only loses the backward tightening from later layers. With noise that loss is already known to be negligible: the 40-layer and 16-layer level-2 programs agree at t ≤ 1 to four digits (noise.md). Check the noiseless case, then make it the default in the scripts: a sweep over L layers would cost about half as much.
9. **Substitute fixed moments as constants (facial reduction).** Moments pinned exactly by closed constraints become constants. Smaller program, and likely removes the missing strictly feasible point behind `SLOW_PROGRESS`.
10. **Symmetry block-diagonalisation** of M(t) by $S^z$ charge (Scheer). Valid without noise and under dephasing (strong $S^z_\text{tot}$ symmetry).
11. **Lagrangian decomposition in time (no loss at convergence).** Dualise the coupling constraints $D y_t = E y_{t-1}$ with multipliers $\mu_t$. For fixed μ the problem splits into L independent single-layer SDPs
    $\max_{y_t}\ c_t\cdot y_t + \mu_t\cdot D y_t - \mu_{t+1}\cdot E y_t$ s.t. $M(t)\succeq 0$, $\langle I\rangle = 1$, symmetries, pre-noise PSD.
    - Each subproblem is bounded: the diagonal of M(t) is 1, so $|y| \le 1$.
    - **Every μ gives a rigorous bound** by weak duality; stopping early still certifies, just more loosely.
    - Optimise μ by subgradient / bundle / ADMM. Layers solve in parallel, memory of one layer. Risk: slow convergence.
12. **Sliding windows (lossy).** Solve [t−k, t] and replace everything before t−k by an outer approximation of the feasible set of $y_{t-k}$:
    - keep $M(t-k)\succeq 0$ plus interval anchors $\ell \le y_{t-k} \le u$ from earlier windows;
    - bound only the moments entering closed constraints of layer t−k+1, and treat moments with interval below ε as constants (in the noiseless level-2 regime early layers are fixed to ~1e-5, so little is lost there);
    - cost: two small SDPs per anchored moment, embarrassingly parallel;
    - loss: PSD at layers before t−k no longer combines with dynamics inside the window. Test k = 1, 2, 4 at N = 6 against the full runs.
13. **Space, not only time.** — *tested at N = 6 (implementation.md, "Cheaper programs"): the strict light cone (margin 0) loses up to 0.2 at level 1; margin 1 recovers the full bounds up to the dropped whole-chain symmetry constraints. Large-N test still open.* Splitting in time removes the factor L; for large N the block size dominates (level 2, range 1 at N = 20: ~230 generators, a 460×460 real block). For local observables `lightcone_windows` already makes block sizes independent of N; combine it with 11 or 12.

## Applications / paper story

14. **Refute approximate simulators:** show truncated MPS (small χ) or truncated Pauli propagation landing outside the band.
15. **Certify noise models:** data generated at p = 0.05 vs the p = 0.02 model; scanning p gives a certified set of consistent noise rates. Combine with the robust-λ SDP (noise.md, option 6).
16. **Mid-circuit data:** insert a few measured ⟨P⟩ at an intermediate layer with shot-noise intervals and see how far they tighten later bands.
17. **Infinite chain:** light-cone windows plus translation invariance give fixed-depth bounds for N → ∞; compare with Araújo–Garner–Navascués.
