# SDP certification of many-body circuits — board notes

## The idea

Certify the output of a many-body quantum circuit by computing rigorous upper and lower bounds on an observable $\langle O\rangle$ at the final layer $T$, using a semidefinite program instead of simulating the state.

The SDP carries one relaxed moment matrix $M(\ell)$ per circuit layer. Consecutive layers are tied together by linear constraints that encode the Heisenberg-picture action of the gates, and every $M(\ell)$ must be positive semidefinite. Maximising and minimising $\mathrm{tr}(O\,M(T))$ gives an interval that any valid circuit output must fall in, so a measured or simulated value outside it is refuted.

This is the discrete-time, circuit version of the real-time bootstrap of Lawrence et al., built on the NPA moment-matrix machinery of Acín and co-workers, and it can borrow the symmetry reductions of Scheer's Hamiltonian bootstrap (see [Related work](#related-work)).

## Setup: circuit and Heisenberg picture

The circuit is a sequence of layers of two-qubit gates acting on a qubit register (drawn as a staircase / brickwork of boxes next to the register). Layer $\ell$ takes the state from step $\ell$ to step $\ell+1$: $1\to2,\ 2\to3,\ \dots$, up to the final time $T$.

**Operator basis.** On each qubit use the Pauli basis $A^0 = I$, $A^1 = S_x$, $A^2 = S_y$, $A^3 = S_z$. Products of these over sites give a basis $\{O_\alpha\}$ of many-body operators, labelled by Pauli strings.

**Heisenberg picture.** In continuous time an operator evolves as

$$\dot O = -i\,[H, O].$$

For a discrete layer $U$, expanding $U O_\alpha U^\dagger$ back in the basis gives a linear map on operators:

$$O_\beta(\ell+1) = \sum_\alpha U_{\alpha\beta}\, O_\alpha(\ell), \qquad U_{\alpha\beta} = \mathrm{tr}\big(O_\beta\, U O_\alpha U^\dagger\big)$$

(with normalised Paulis). $U_{\alpha\beta}$ is the transfer matrix of the layer in the Pauli basis. Because each gate is local, $U_{\alpha\beta}$ is sparse and only mixes strings whose supports overlap the gate.

**Consequence for expectation values.** Taking expectations, the vector of Pauli expectation values at layer $\ell+1$ is a fixed linear function of the one at layer $\ell$. This linear relation is what the SDP imposes between consecutive moment matrices.

## The SDP (discrete layers)

The central program on the board, one moment matrix $M(t)$ per layer $t = 0,\dots,T$:

$$
\begin{aligned}
\max_{\{M(t)\}} \quad & \mathrm{tr}\big(O\, M(T)\big) \\
\text{s.t.} \quad & \mathrm{tr}\big(A_i\, M(t)\big) = 0 && \forall i,\ \forall t \\
& \mathrm{tr}\big(B_i\, M(t-1)\big) = \mathrm{tr}\big(C_i\, M(t)\big) && \forall i,\ \forall t \\
& M(t) \succeq 0 && \forall t
\end{aligned}
$$

The minimum of the same objective gives the lower bound. Reading of each piece:

- **$M(t)$** — a moment matrix indexed by a chosen set of operators (Pauli strings up to some size/support), with entries $M(t)_{\alpha\beta} = \langle O_\alpha^\dagger O_\beta\rangle$ at layer $t$. For a true state it is PSD.
- **$\mathrm{tr}(A_i M(t)) = 0$** — static consistency of a single layer: Pauli algebra (entries that are the same operator must be equal, e.g. $S_xS_y = iS_z$), normalisation $\langle I\rangle = 1$, and any known symmetries.
- **$\mathrm{tr}(B_i M(t-1)) = \mathrm{tr}(C_i M(t))$** — the dynamics. Each constraint states that one expectation value at layer $t$ equals the combination $\sum_\alpha U_{\alpha\beta}\langle O_\alpha\rangle$ at layer $t-1$ fixed by the transfer matrix. $B_i$ picks out the coefficients on the earlier matrix, $C_i$ the entry on the later one. (Circled on the board as the key new ingredient.)
- **$M(t) \succeq 0$** — every intermediate layer must look like a quantum state, not just the last one. This is what keeps the bounds from collapsing to trivial values.
- **Initial condition** — $M(0)$ is fixed (or constrained) by the known input state, e.g. a product state.

The program is a relaxation: any true circuit trajectory gives a feasible point, so the optimum is a valid bound on $\langle O\rangle$ at time $T$.

## Locality, light cones and the hierarchy

The exact moment matrix is exponentially large, so $M(\ell)$ only holds operators of bounded support. That creates the main technical tension.

- **Operator growth.** Under a layer of two-qubit gates, a Pauli string on $k$ sites maps to strings on up to $k+2$ sites. So a local expectation at layer $\ell+1$ is a combination of slightly less local expectations at layer $\ell$.
- **Closing the constraints.** The update $M(\ell)\to M(\ell+1)$ can only be imposed for entries whose back-propagated operators still live inside the moment matrix of layer $\ell$. Entries that leave it are left free, and PSD has to control them.
- **Hierarchy.** Larger operator sets give tighter bounds at higher cost. The board's $B_n \,|\, B_{n+1} = (B_n\ \dots)$ is read as nesting: the level-$n$ block sits inside the level-$(n+1)$ matrix, as in NPA / Lasserre hierarchies. A natural choice is to grow the support at earlier layers so that the backward light cone of $O$ is covered, e.g. support at layer $\ell \approx \mathrm{supp}(O) + 2(T-\ell)$.
- **Scaling.** For geometrically local circuits the light cone of a local $O$ at depth $T$ contains $O(T)$ sites in 1D, so certification of local observables should be possible for large system size $N$ at fixed depth, with cost set by $T$ and the level, not by $N$.

One mark next to the $M(\ell)\to M(\ell+1)$ line looks like "$\forall \ell \le \dots\ \Delta$"; it may be a bound on the light-cone width or on the allowed depth, see open questions.

## Expected behaviour of the bounds

The sketch on the board plots the upper and lower SDP bounds on $\langle O\rangle$ against time $t$: they start together at $t = 0$ (initial state known) and open into a widening band as depth grows. Lawrence, McPeak and Neill report exactly this behaviour in continuous time: at a fixed level the bounds are tightest at short times and loosen with time, while raising the level tightens them at a fixed time.

- The band widens because each layer pushes information outside the truncated operator set; raising the hierarchy level should slow the widening.
- **Certification test:** a value of $\langle O\rangle$ measured on hardware or produced by an approximate simulator (tensor networks, Pauli propagation) that falls outside the band is certified wrong. A value inside is consistent but not proven.
- The useful regime is the depth up to which the band stays narrower than the spread between competing predictions.

## Continuous-time variant

For Hamiltonian dynamics ($\dot O = -i[H,O]$) the board sketches the same program with a time-dependent moment matrix. In the form used by Lawrence:

$$
\begin{aligned}
\min / \max \quad & \mathrm{tr}\big(O\, M(T)\big) \\
\text{s.t.} \quad & M(t) \succeq 0 && \forall t\\
& \mathrm{tr}\big(A^{(i)} M(t)\big) = 0 && \text{(algebra)}\\
& \mathrm{tr}\big(B^{(j)} M(0)\big) = b_j && \text{(initial state)}\\
& \mathrm{tr}\Big[\big(D^{(k)} - C^{(k)}\tfrac{d}{dt}\big) M(t)\Big] = 0 && \text{(equations of motion)}
\end{aligned}
$$

- The board's "$[D - c\,\tfrac{d}{dt}]\,M(t) \ge 0$" is most likely this equations-of-motion constraint: $C^{(k)}$ picks out $\tfrac{d}{dt}\langle O_k\rangle$, and $D^{(k)}$ picks out the moments of $i[H,O_k]$. The discrete constraint $\mathrm{tr}(B_i M(t-1)) = \mathrm{tr}(C_i M(t))$ is its finite-step analogue, with $d/dt$ replaced by the exact layer map $U_{\alpha\beta}$.
- Lawrence makes the continuous problem finite through the dual: the Lagrange multipliers $\lambda(t)$ are restricted to quadratic splines with $K$ knots, which gives a finite SDP whose solutions are still rigorous bounds.
- For circuits no discretisation error appears at all: time is already discrete, which is a structural advantage of the circuit setting.

## Related work

- S. Lawrence, B. McPeak, D. Neill, *Bootstrapping time-evolution in quantum mechanics*, [arXiv:2412.08721](https://arxiv.org/abs/2412.08721) (2024).
- S. Lawrence, *Real-time dynamics from convex geometry*, [arXiv:2502.01880](https://arxiv.org/abs/2502.01880) (2025); [talk slides](https://indico.global/event/9559/contributions/91539/attachments/55767/107060/convexq.pdf).
- S. Lawrence, *Bootstrapping lattice vacua*, [arXiv:2111.13007](https://arxiv.org/abs/2111.13007).
- M. Navascués, S. Pironio, A. Acín, NPA hierarchy, [PRL 98, 010401 (2007)](https://doi.org/10.1103/PhysRevLett.98.010401); [New J. Phys. 10, 073013 (2008)](https://doi.org/10.1088/1367-2630/10/7/073013).
- S. Pironio, M. Navascués, A. Acín, non-commutative polynomial optimisation, [SIAM J. Optim. 20, 2157 (2010)](https://doi.org/10.1137/090760155).
- J. Wang, J. Surace, I. Frérot, B. Legat, M.-O. Renou, V. Magron, A. Acín, *Certifying ground-state properties of many-body systems*, PRX 14, 031006 (2024).
- L. Mortimer, D. Farina, G. Di Bello, D. Jansen, A. Leitherer, P. Mujal, A. Acín, *Certifying steady-state properties of open quantum systems*, [PRR 7, 033237 (2025)](https://doi.org/10.1103/hbrt-cn8q).
- L. Mortimer, L. Zambrano, A. Acín, D. Farina, *Bounding many-body properties under partial information and finite measurement statistics*, [arXiv:2601.10408](https://arxiv.org/abs/2601.10408) (2026).
- Y. Naceur, J. Wang, V. Magron, A. Acín, *Certified bounds on optimization problems in quantum theory*, [arXiv:2512.17713](https://arxiv.org/abs/2512.17713).
- M. Araújo, A. J. P. Garner, M. Navascués, *Non-commutative optimization problems with differential constraints*, [Quantum 10, 2169 (2026)](https://quantum-journal.org/papers/q-2026-07-22-2169/).
- M. G. Scheer, *Hamiltonian Bootstrap*, [arXiv:2410.00810](https://arxiv.org/abs/2410.00810).
- M. G. Scheer, *Bootstrapping quantum Hamiltonians with symmetry*, PRL 136, 246501 (2026).
- M. G. Scheer, N. Chadha, D.-C. Lu, E. Khalaf, *Defect Bootstrap: Tight ground state bounds in spontaneous symmetry breaking phases*, [arXiv:2511.20860](https://arxiv.org/abs/2511.20860).

**Relations.** Our program is the discrete-time, many-qubit version of Lawrence's real-time bootstrap: the exact Pauli transfer matrix replaces the time discretisation, and gate locality gives a light-cone-adapted hierarchy. The NPA hierarchy supplies the moment matrices and their nesting; the ICFO certification papers are the static (ground and steady state) counterparts, and show how to add noise channels, measurement data with shot noise, and rigorous rounding of numerical solutions. Araújo–Garner–Navascués is the continuous-time many-body benchmark. Scheer's symmetry reduction can block-diagonalise each $M(t)$ for translation-invariant or U(1)-conserving circuits, with cost set by $\sum_i D_i^2$, and the defect bootstrap suggests adding circuit-specific constraints such as causality.

## Open questions and unclear board items

**Research questions**

- [ ] Which operator set per layer: fixed support everywhere, or a backward light cone that shrinks towards $T$?
- [ ] How fast does the band widen with depth for random brickwork vs structured (e.g. Trotter) circuits? Compare with Araújo–Garner–Navascués for the same quench.
- [ ] Can symmetries (translation invariance, U(1) charge such as $\sum_j n_j$) shrink the SDP enough to reach useful depths (Scheer)?
- [ ] Is there a dual certificate we can read off, i.e. an explicit Heisenberg-evolved operator inequality that proves the bound (cf. Lawrence's dual with spline multipliers)?
- [ ] Does adding noise channels to $U_{\alpha\beta}$ keep the program an SDP, so noisy hardware can be certified directly (cf. Mortimer et al. for Lindbladians)?
- [ ] How should mid-circuit or final measurement data with shot noise enter the program (Mortimer, Zambrano, Acín, Farina)?