# What Is Still Horseshit Here

A candid audit of where the proofs, models, and numerics in this repository still cut corners, wave hands, or stop one rung short of the real theorem.

---

## 1. The Lean 4 Proofs Cover the Algebraic Skeletons, Not the Flagship Continuum Theorems

`lean/` (zero `sorry`) is real as far as it goes—and after fixing a Wave-1 vacuity slip where `riemannian_spin_statistics_trilemma` discarded its first hypothesis `{b, b*} = 1` and reduced to a 2-way dilemma (caught in colleague review; now replaced in `Dirac.lean` by the true 3-horn trilemma with explicit 2-out-of-3 consistency witnesses, alongside deriving `Dichronauts.lean`'s isotropic symbols directly from Hookean strain energy), what it **still does not** prove is just as important:

1. **Leading blowup ansatz $\neq$ an ODE blowup proof in Lean (`lean/Orthogonal/Dirac.lean`):**
   - We proved in Lean that the leading Laurent profile $A_x(\tau) = \frac{2}{e\tau}$, $N(\tau) = K(\tau) = \frac{6}{m e^2 \tau^4}$, $J(\tau) = -\frac{4}{e^2 \tau^3}$ ($\tau = t_* - t$) balances the leading-order Stokes–Proca derivatives and cancels the $O(\tau^{-4})$ pole in $\frac{1}{2}\dot A_x^2 + m N + e A_x J = 0$.
   - We **did not** yet prove in Lean that an actual solution of the *full* $k = 0$ ODE (retaining $-m_{\text{ph}}^2 A_x$ and $+2m J$) blows up in finite time from smooth initial data. (Note also that Wave-1 `notes/interacting-1d.md` omitted the comparison proof itself; GPT-6.2 Astra's Volterra comparison proof via $(1 - \cos(m_{\text{ph}} s))/m_{\text{ph}}^2 \ge 0$ in `reviews/wave1-astra-orthogonal.md` is now included in `notes/interacting-1d.md`, and still awaits formalisation in `Dirac.lean`.)

2. **The flagship *Dichronauts* theorems are in `notes/dichronauts-matter.md`, not in `Dichronauts.lean`:**
   - `lean/Orthogonal/Dichronauts.lean` derives the $SO(2,1)$-**isotropic** Lamé acoustic quadratic form and proves its ultrahyperbolic no-go theorem.
   - It **does not** yet formalise **Theorem 3.2** (that *no* stress-free $S^{AB} = 0$, $SO^+(d-1, 1)$-objective hyperelastic tensor $C^{ABCD}$ has spectrum avoiding $(-\infty, 0]$ across $S^{d-1}$—for which GPT-6.2 Astra's blind review `reviews/wave2-blind-astra-thm32.md` now supplies a 5-line purely algebraic proof in 2D!), nor GPT-6.2 Astra's **Theorem 3.3** ($b$-matrix speeds $\omega_1^2 > \omega_2^2 > \omega_3^2 \ge 1$) and **Theorem 4.1** (Kelvin–Voigt UV blowup and $H(n)v_-(n) = 0$).

3. **No compile-time axiom/vacuity gate in `lean/`:**
   - We checked `#print axioms` manually over `lake env lean --stdin`, rather than wiring an automated umbrella `#assert_axioms` target and mutation checks that fail `lake build` if a hypothesis becomes dead.

---

## 2. The Skyhook Prestress Cheat and Missing Free-Surface Analysis in *Dichronauts*

1. **Hand-chosen spring signs and invisible boundary dead-loads in `dichronauts/deformable_matter.py` (`axial_k_u = -15`, `compensate_prestress_forces=True`):**
   - As GPT-6.2 Astra noted in `reviews/wave1-astra-dichronauts.md` (§6), the prestress $S = 3I$ in Theorem 3.3 is held by boundary tractions or a periodic cell. In `build_grained_block_lattice_2d` and `simulate_deformable_lattice_2d`, we picked `axial_k_u = -15` and `tension_prestress = 15` by hand and set `compensate_prestress_forces=True`—applying constant external dead-load tractions `f_dead = -f0` to side boundary nodes so `tension_prestress > 0` doesn't snap the unconfined column at $t = 0$.
   - Physically, both the hand-chosen spring signs and `f_dead` are cheats: we have not yet derived equilibrium prestress and acoustic moduli from *Dichronauts*' own force laws (the ultrahyperbolic gravitational Green's function of `01/WorldExtra.html#GRAVITY` plus $SO(2,1)$-invariant short-range repulsion), nor tested a 3D free-standing block, slope, or compressive **masonry arch** with zero boundary skyhooks.

2. **Kreiss–Lopatinskii–Shapiro (Rayleigh surface waves) on traction-free faces is completely open:**
   - Theorem 3.3 proves bulk hyperbolicity on $\mathbb{R}^3$ and Lyapunov stability under **Dirichlet (pinned)** boundary conditions (and even in Lorentzian relativistic elasticity, Beig & Schmidt 2003 §5 noted the traction-free boundary problem was subtle).
   - In *Dichronauts*, a free cliff face (`y` vertical, `x` horizontal) or the horizontal ground $y = 0$ (`x` spacelike, `u` timelike) has mixed boundary signature. Does a traction-free face support **exponentially growing Rayleigh surface modes** ($\operatorname{Re} s > 0$, boundary Hadamard ill-posedness despite bulk hyperbolicity)?

3. **Two-time $(u, t)$ compact rotation vs. single-observer-$t$ elasticity, and John / Craig–Weinstein constraints:**
   - Following Egan (`00/DPDM.html`, `03/TopplingExtra.html`), our Wave-1 continuum and lattice models fix one observer time $t$ and non-relativistic kinetic energy $\frac{1}{2}\rho(v_x^2 + v_y^2 - v_u^2)$. In $(+,+,-,-)$ spacetime (`ds^2 = dx^2 + dy^2 - du^2 - dt^2`), the symmetry mixing the two timelike axes $(u, t)$ is a **compact $SO(2)$ rotation** $\theta = \arctan(v_u)$, not a boost: at $\theta = 90^\circ$, a moving body's proper time *is* lab $u$! Theorem 3.4 only checked boosts in $(y, u)$; we have not yet determined the critical $(u, t)$ rotation angle $\theta_{\text{crit}}$ where a moving relativistic prestressed solid loses hyperbolicity with respect to lab time $t$, nor tested whether nonlinear $(2, 2)$ wave interactions preserve Fritz John's / Craig & Weinstein's (2009) nonlocal spectral constraint $X^C = \{|\eta'| < |\xi|\}$.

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
