# What Is Still Horseshit Here

A candid audit of where the proofs, models, and numerics in this repository still cut corners, wave hands, or stop one rung short of the real theorem.

---

## 1. The Lean 4 Proofs Cover the Algebraic Skeletons, Not the Flagship Continuum Theorems

`lean/` (`1,737` lines, zero `sorry`) is real as far as it goes, and every theorem in it is non-vacuous. What it **does not** yet prove is just as important:

1. **Leading blowup ansatz $\neq$ an ODE blowup proof (`lean/Orthogonal/Dirac.lean`):**
   - We proved in Lean that the leading Laurent profile $A_x(\tau) = \frac{2}{e\tau}$, $N(\tau) = K(\tau) = \frac{6}{m e^2 \tau^4}$, $J(\tau) = -\frac{4}{e^2 \tau^3}$ ($\tau = t_* - t$) balances the leading-order Stokes–Proca derivatives and cancels the $O(\tau^{-4})$ pole in $\frac{1}{2}\dot A_x^2 + m N + e A_x J = 0$.
   - We **did not** prove in Lean that an actual solution of the *full* $k = 0$ ODE (retaining the subleading $-m_{\text{ph}}^2 A_x$ and $+2m J$ terms) blows up in finite time from smooth initial data. The prose in `notes/interacting-1d.md` and the comparison inequality ($Y' \ge e A_x Y$ coupled to positivity of the third-order Proca Green kernel $(1 - \cos(m_{\text{ph}} s))/m_{\text{ph}}^2 \ge 0$) give a genuine paper proof, which is completely formalisable in Mathlib—and until it is in `Dirac.lean`, Lean only certifies the asymptotic ansatz and the sub-saddle barrier, not finite-time blowup itself.

2. **The flagship *Dichronauts* theorems are in `notes/dichronauts-matter.md`, not in `Dichronauts.lean`:**
   - `lean/Orthogonal/Dichronauts.lean` proves the 20-line $SO(2,1)$-**isotropic** Lamé ultrahyperbolic no-go theorem.
   - It **does not** yet formalise **Theorem 3.2** (that *no* stress-free $S^{AB} = 0$, $SO^+(d-1, 1)$-objective hyperelastic tensor $C^{ABCD}$—even arbitrarily anisotropic—is strongly hyperbolic in 2D or 3D), nor **Theorem 3.3** (the prestressed $b$-matrix grained solid with separated positive speeds $\omega_1^2 > \omega_2^2 > \omega_3^2 \ge 1$ on $S^2$), nor **Theorem 4.1** (Kelvin–Voigt UV blowup under strictly passive viscosity $H(n) \succ 0$). Notice that the 2D zero-stress no-go ($4 > 3$) doesn't even need Stiefel–Whitney cohomology in Mathlib—it reduces to an elementary homotopy/winding contradiction on $S^1$.

3. **No compile-time axiom/vacuity gate in `lean/`:**
   - We checked `#print axioms` manually over `lake env lean --stdin`, rather than wiring an automated umbrella `#assert_axioms` target and mutation checks that fail `lake build` if a hypothesis becomes dead.

---

## 2. The Skyhook Prestress Cheat and Missing Free-Surface Analysis in *Dichronauts*

1. **Invisible boundary dead-loads in `dichronauts/deformable_matter.py` (`compensate_prestress_forces=True`):**
   - Theorem 3.2 proves that a single-sublattice $SO^+(1,1)$-objective solid *cannot* be hyperbolic at zero prestress ($S^{AB} = 0$). In `simulate_deformable_lattice_2d`, when we unpinned the sides of the tall column to watch it topple and fracture on a corner pivot, we set `compensate_prestress_forces=True`—which applies constant external dead-load tractions `f_dead = -f0` to the side boundary nodes so `tension_prestress > 0` doesn't immediately snap or implode the column at $t = 0$.
   - Physically, that is a skyhook cheat! A genuinely free-standing block in vacuum has **zero** traction on its side faces ($P_i{}^A N_A = 0$). In `notes/dichronauts-matter.md` we pointed out the real physical escape hatch—a **multi-sublattice (ionic / optical+acoustic / tensegrity) crystal** where internal attractive and repulsive sublattice bonds self-equilibrate at zero macroscopic external traction while keeping $\sum_e T_e g \succ 0$ on acoustic modes—but **we have not built or simulated that self-equilibrated multi-sublattice unit cell yet**.

2. **Kreiss–Lopatinskii–Shapiro (Rayleigh surface waves) on traction-free faces is completely open:**
   - Theorem 3.3 proves bulk hyperbolicity on $\mathbb{R}^3$ and Lyapunov stability under **Dirichlet (pinned)** boundary conditions.
   - In classical Euclidean elasticity, bulk hyperbolicity + strong ellipticity still leaves nontrivial Rayleigh surface waves along a traction-free half-space, governed by the Lopatinskii determinant. In *Dichronauts*, a free cliff face (`y` vertical, `u` timelike horizontal) or the horizontal ground $y = 0$ itself has indefinite boundary metric $(+, -)$. Does a free boundary support **exponentially growing Rayleigh/kelvin surface modes** ($\operatorname{Re} s > 0$, Hadamard ill-posedness localised to the boundary even when the bulk is strictly hyperbolic)? Nobody has computed the Dichronauts Lopatinskii determinant yet.

3. **Full $(2, 2)$ relativistic elasticity vs. single-observer-$t$ elasticity:**
   - Following Egan (`00/DPDM.html`, `03/TopplingExtra.html`), our continuum model fixes one observer time $t$ and uses non-relativistic kinetic energy $\frac{1}{2}\rho(v_x^2 + v_y^2 - v_u^2)$. In genuine $(+,+,-,-)$ relativistic elasticity (`ds^2 = dx^2 + dy^2 - du^2 - dt^2`), worldlines with large $v_u = du/dt$ remain timelike (`ds^2 = -(1 + v_u^2 - v_x^2 - v_y^2)dt^2 < 0`!), so unlike Lorentzian relativity, kinematics does *not* cap $|v_u| < c$; instead $\gamma_{(2,2)} = (1 + v_u^2 - v_x^2 - v_y^2)^{-1/2}$ **shrinks** inertia as $|v_u| \to \infty$, potentially *accelerating* rather than saturating toppling blowup! That full relativistic $(2,2)$ Lagrangian has not been worked out here.

---

## 3. Classical Commuting Spinors vs. Quantum / Euclidean Path-Integral *Orthogonal*

1. **Commuting $\mathbb{C}^2$ spinors in `orthogonal/riemannian_1d.py`:**
   - Our 1+1D Dirac–Proca blowup $N(t) \sim \frac{6}{m e^2(t_* - t)^4}$ evolves a **classical commuting** spinor field $\psi : S^1 \to \mathbb{C}^2$ (the mean-field / bosonic-spinor limit).
   - In an honest *quantum* fermionic theory on a finite spatial mode set $K_3$, Pauli exclusion makes the fermion Fock space finite-dimensional ($2^{2|K_3|}$), bounding $\|\hat\psi\|_{\text{op}} < \infty$ so $N$ cannot diverge to $\infty$. Instead, as the Spin-Statistics Trilemma (`#CQD`) shows, Pauli exclusion on a positive-norm Hilbert space flips antiparticle energies negative ($\hat H = \sum E_{\mathbf{k}}(a^\dagger a - b^\dagger b)$). What actually happens to the *quantum* coupled Dirac–Proca Hamiltonian on a finite $T^2$ shell—or to the exact 1+1D massless/massive **Riemannian Schwinger model** (bosonisation in $(+,+)$ signature!)—has not been solved yet.

2. **Failure of Euclidean path-integral convergence and Osterwalder–Schrader reflection positivity:**
   - Standard Euclidean QFT lives in $(+,+,+,+)$ signature too, **but** with kinetic operator $-\Delta + m^2 \succ 0$ (whose Gaussian measure $e^{-\frac{1}{2}\int \varphi(-\Delta + m^2)\varphi}$ is positive and reflection-positive, analytic-continuing to Lorentzian physics).
   - Egan's *Orthogonal* has kinetic operator $+\Delta + m^2$ (symbol $m^2 - |k|^2$, indefinite across $|k| = m$). Neither $e^{-S_{\text{Egan}}}$ nor $e^{+S_{\text{Egan}}}$ is a damped Gaussian on $H^1(T^4)$, and $(m^2 - |k|^2)^{-1}$ violates Osterwalder–Schrader reflection positivity! So "exists as a 4D Euclidean boundary-value problem" holds classically (via Fredholm / Implicit Function Theorem) and perturbatively around non-resonant backgrounds, **not** non-perturbatively as a convergent real-action path integral without contour rotation.

3. **2D $T^2$ floating-point FFTs instead of validated 4D $T^4$ (`N = 1872`) and computer-assisted bounds:**
   - `solve_coupled_dirac_proca_t2` uses `float64` `gmres` on $24\times 24$ / $32\times 32$ 2D grids without $2/3$-rule dealiasing padding or a Newton–Kantorovich / Radii-Polynomial contraction proof, and we have not yet simulated Egan's actual **4D resonant torus** ($L_i = 1, \nu_{\max} = \sqrt{90}$, `1,872` free modes in `04/EMExtra.html#FTORSP`) to compute its nonlinear Lyapunov–Schmidt mode-coupling table.
