# What Is Still Horseshit Here

A candid audit of where the proofs, models, and numerics in this repository still cut corners, rely on simplifying idealizations, or stop one rung short of the deepest theorem after Wave 2.

---

## 1. Prose Theorems vs. What Is Actually in Lean 4

Wave 2 closed the main Wave-1 Lean gaps (`lean/Orthogonal/{DichronautsContinuum,DiracBlowup,DiracQuantum,AxiomAudit}.lean`, 3,553 build jobs with `warningAsError = true` and 32 `#guard_msgs` axiom checks): Lean now checks the full 3-horn spin-statistics trilemma, Hookean strain-derived isotropic no-go, arbitrary-anisotropy 2D zero-stress and nonpositive-prestress no-go (`S ≤ 0`, including compressive arch thrust), Astra's golden-ratio rational-direction boundary tensor, 3D $b$-solid wave speeds, passive damper UV blowup, the $(u, t)$ compact rotation theorem + disjoint-clock bound, Volterra ODE blowup before $T = 1/2$ at $k = 0$ and $k = 1/2$, the quantum $k = 0$ displaced-oscillator lower bound (plus its noncommuting counterexample), and the exact 4D Weyl-basis source-free periodic Dirac–Proca wave.

What **still lives only in prose and Python tests**, not in Lean:

1. **All-dimension ($d \ge 3$) zero-stress obstruction & null-covector prestress iff theorem:** `DichronautsContinuum.lean` proves the algebraic 2D plane no-go (`d = 2`). The 3D Stiefel–Whitney proof ($7 > 6$), GPT-6.2 Astra's all-dimension Borsuk–Ulam reciprocity proof (`h(n) = n · f(f(n))` on $S^{d-1}$), the dynamic Schur-complement multilattice relaxation theorem, and the necessity/sufficiency of $\exists\,\ell \ne 0$ null with $\ell^T S\ell > 0$ are prose proofs in `notes/dichronauts-matter.md` and `notes/dichronauts-crystal-and-arch.md`.
2. **Exact blowup time $t_*$ and $(t_* - t)^{-4}$ asymptotics:** `DiracBlowup.lean` proves by Volterra comparison that explicit smooth super-barrier data cannot extend as a regular solution through $T = 1/2$, and `Dirac.lean` checks the algebraic Laurent coefficient balances, but Lean does not construct the local maximal Picard interval $[0, t_*)$ or prove $K(t) \sim \frac{6}{m e^2}(t_* - t)^{-4}$ as $t \uparrow t_*$. Likewise, the Branch II bosonic $(\infty, \infty)$ deficiency wavepacket construction in `notes/orthogonal-ignition.md` is an analytic PDE proof not formalized in Lean.
3. **Free-surface Lopatinskii determinants, sliding-contact instability, & Craig–Weinstein $L^4(\mathbb{R}^{2,2})$ scattering:** All Kreiss–Lopatinskii–Shapiro root-locus continuations, the $\mathbb{R}^{2,2}$ Kenig–Ruiz–Sogge / Jeong–Kwon–Lee uniform resolvent contraction, and the rational-interval $T^4(90)$ branch counts live in prose + `scipy` / `fractions` certificates, and `lean/` still has no automated hypothesis-mutation test harness.

---

## 2. Unresolved Physical Obstructions in *Dichronauts* (`(+,+,-,-)`)

Wave 2 replaced the Wave-1 2D dead-load skyhooks (`dichronauts/deformable_matter.py` still retains `compensate_prestress_forces=True` as a legacy baseline, while `dichronauts/crystal_and_arch.py` and `dichronauts/two_time_physics.py` run with zero interior dead loads), and doing so exposed three genuine physical problems that remain open:

1. **Finite self-bound bodies with stable vacuum faces:**
   - Every gapped multi-sublattice crystal at zero macroscopic stress reduces via $W_{\text{eff}} = E_{FF} - E_{Fw} E_{ww}^{-1} E_{wF}$ to Theorem 3.2 and fails bulk hyperbolicity (while the 4-sublattice gapless escape in `dichronauts-crystal-and-arch.md` §2 relies on four decoupled/quartically-touching boosted sub-graphs and cannot bind a cut specimen).
   - Conversely, bulk-hyperbolic tensile solids require external boundary grips, periodic cells, or infinite planetary extent (`S(X) = \frac{1}{2}\rho\alpha(X X^T - D g)` on Egan's infinite hyperboloid), **and** cutting a spacelike-normal face ($x$ or horizontal ground $y$) on Astra's $b$-solid excites an **exponentially growing oblique Rayleigh surface mode** ($\operatorname{Re} s \propto |k_\parallel| \to +\infty$). Even two subluminal compressive-contact grains with *no* surface instability at rest suffer a Hadamard slip instability ($\gamma \propto |k|$) when sliding past one another in $(u, t)$ inside their shared clock window!
   - **What is missing:** Does second-gradient surface capillarity / flexural shell stiffness ($+\sigma_{\text{surf}} |k_\parallel|^4$, analogous to `RingBending` on arches) cutoff short-wave Rayleigh and sliding-contact instabilities so a finite, self-gravitating or cohesively bound *Dichronauts* pebble can exist with well-posed vacuum faces? We have not proved or falsified that yet.

2. **Microscopic origin of the frame-selecting bond graph:**
   - As proved in `dichronauts-crystal-and-arch.md` §2, *any* nonzero $SO^+(2,1)$-invariant pair potential $\phi(x^2 + y^2 - u^2)$ diverges on rational lattices (Pell orbits), irrational lattices (Oppenheim density), and uniform continua (shell volume $4\pi U(b-a)$). Our 3D crystal and arch solvers therefore impose either a fixed reference neighbor graph or a rest-frame overlap envelope $e^{-(x^2+y^2+u^2)/\xi^2}$. Deriving such a localized electronic/Wannier envelope from a well-posed $(2,2)$ quantum chemistry—without circularly assuming a preferred time axis—is completely open.

3. **Nonlinear elastodynamic breakdown of an unguided body tumbling past $\theta_* = \arctan(1/c_*)$:**
   - In `two_time_physics.py` (§1–§2.1), a guided rotating pulse and a boundary-driven slab ($a\ell < 1/(6e)$) evolve smoothly in **proper time $\tau$** right across the lab-clock wall $\theta_*$ because the background motion is prescribed along a clean Rindler tube. What happens in $(2,2)$ spacetime to a *freely self-interacting* finite body whose parts cross mutual common-clock walls ($N \ge \lceil\pi/(2\arctan c_*)\rceil$)—whether characteristics focus into caustics or global BVP compatibility restricts initial states—remains open, as does large-data dynamics off the small-data $L^4(\mathbb{R}^{2,2})$ Craig–Weinstein center manifold.

---

## 3. Idealizations Still Inside *Orthogonal* (`(+,+,+,+)`)

1. **Factorized single-site quantum wells vs. entangled multi-mode quantum RQED:**
   - Wave 2 solved the exact $k = 0$ Fock sector across all spin-statistics branches and demonstrated genuine threshold nucleation into linearly stable cold rock in a 1+1D 3-level neutral ladder chain (`orthogonal-ignition.md` §3).
   - However, both the 2-level Bloch ring and the 3-level ladder chain evolve **product states of pinned single-site quantum wells coupled to a classical Proca field**: there is no inter-site fermion hopping, no multi-site photon-matter entanglement, and no mechanical acoustic phonons recoil-Broadening the wells. Solving the genuinely quantum, translation-invariant 1+1D coupled Dirac–Proca field theory on a multi-mode shell (or the massless/massive $(+,+)$ **Riemannian Schwinger model** via Euclidean bosonisation) is still unbuilt.

2. **Indefinite Euclidean action and non-perturbative QFT:**
   - Unlike Wick-rotated Lorentzian QFT (where $-\Delta + m^2 \succ 0$ defines a damped Gaussian measure satisfying Osterwalder–Schrader reflection positivity), Egan's *Orthogonal* kinetic operator $+\Delta + m^2$ has symbol $m^2 - |k|^2$, which changes sign across $|k| = m$. Neither $e^{-S}$ nor $e^{+S}$ is integrable on $H^1(T^4)$ along real field contours, and as shown on $T^4(90)$ in `orthogonal-resonant-torus.md` §6, splitting $K_4(90)$ into $k_t > 0$ (`876` modes, omitting `120` static $k_t = 0$ modes) breaks $SO(4)$ invariance so tilted clocks see spontaneous vacuum excitation, whereas the $SO(4)$-invariant shell ensemble has no ground state ($R(\Omega) = R(-\Omega)$). How to formulate an interacting non-perturbative quantum theory on $T^4$ without picking a preferred time axis remains an open foundational problem in Egan's cosmos.

3. **Algebraic shell certificates vs. full-PDE $H^s(T^4)$ Radii-Polynomial balls and true thermalisation:**
   - In `orthogonal/resonant_torus.py` (`OrbitCubic.certify`), exact rational arithmetic (`fractions.Fraction`) certifies contraction of the **reduced 9D and 30D cubic bifurcation systems** ($\ge 715$ $B_4$ and $\ge 1{,}144$ $O_h\times\mathbb{Z}_2$ branch germs on $T^4(90)$), and the Local Range Theorem proves analytic continuation to small amplitude $a > 0$, while finite-$a$ runs ($a = 0.05, B = 18$) check float64 differential residuals ($< 2\times 10^{-7}$). A computer-assisted **Radii Polynomial** certificate enclosing a concrete *finite-amplitude* solution together with its infinite-dimensional $H^s(T^4)$ tail in one ball is not yet implemented.
   - Likewise, the sourceless and two-oscillator Janus solutions in `orthogonal-resonant-torus.md` §5 rigorously prove simultaneous coarse-grained participation-entropy growth and outward Noether energy flux over finite epochs of a periodic $T^2$ / $T^4(90)$ universe, **not** Boltzmann molecular chaos or irreversible material thermalisation of a many-particle gas.
