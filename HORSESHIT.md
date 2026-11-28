# What Is Still Horseshit Here

A candid audit of where the proofs, models, and numerics in this repository still cut corners, rely on simplifying idealizations, or stop one rung short of the deepest theorem, after Wave 3. The short list of what remains open is in [`OPEN.md`](./OPEN.md).

---

## 1. Prose Theorems vs. What Is Actually in Lean 4

Wave 2 added `lean/Orthogonal/{DichronautsContinuum,DiracBlowup,DiracQuantum,AxiomAudit}.lean` (3,553 build jobs, `warningAsError = true`; rebuilt in wave 3). Wave 3 read every statement in those files ([`reviews/wave3-lean-statement-audit.md`](./reviews/wave3-lean-statement-audit.md)). Of 60 statements, 13 do real work, 15 are textbook facts, 23 unfold definitions, 8 are computations on literals and 1 has its conclusion in its hypothesis. What Lean checks, in plain terms:

- the 2D zero-stress and nonpositive-prestress no-go for every symmetric $3\times3$ Voigt modulus (general, as named);
- one explicit integer tensor that is degenerate exactly at golden-ratio slopes; the three speeds of one $b$-matrix with prestress $3I$;
- that $(4T/m)\sin^2(q\pi/2N) < 0$ for $T < 0$ (the file calls this arch buckling; there is no arch, chain or eigenproblem in Lean);
- a root bound for one scalar quadratic (called passive damper UV blowup);
- discriminant signs for one quadratic whose coefficients are entered as definitions (called the compact rotation theorem; the material pencil, $\theta_* = \arctan(1/c_*)$ and the iff are in the notes only), and that two inequalities cannot both hold for $c > 1$ (called disjoint clocks);
- that the five-variable real Stokes–Proca ODE system at $e = m = m_{\rm ph} = 1$ has no differentiable solution on the closed interval $[0, 1/2]$ from stated data (no local existence, no spinor, no diverging quantity; "blowup no later than $1/2$" is the reading, and it needs Picard from outside Lean);
- a completing-the-square lower bound for abstract linear maps on an inner-product space under a commutation hypothesis, with a $2\times2$ example showing the hypothesis is needed (no CCR or CAR; the link to the quantised $k = 0$ Hamiltonian is not in Lean);
- that an explicit ansatz solves the spatially homogeneous, time-only Dirac–Proca ODEs.

The 32 `#guard_msgs` checks assert that 32 of these theorems use only the three standard axioms. They do not check content and do not cover `Classical.lean`, `Dirac.lean` or `Dichronauts.lean`. Six hypothesis mutations were run on the build host: two removed hypotheses that turned out to be redundant, the others broke the proofs as they should.

What **still lives only in prose and Python tests**, not in Lean:

1. **All-dimension ($d \ge 3$) zero-stress obstruction & null-covector prestress iff theorem:** `DichronautsContinuum.lean` proves the algebraic 2D plane no-go (`d = 2`). The 3D Stiefel–Whitney proof ($7 > 6$), GPT-6.2 Astra's all-dimension Borsuk–Ulam reciprocity proof (`h(n) = n · f(f(n))` on $S^{d-1}$), the dynamic Schur-complement multilattice relaxation theorem, and the necessity/sufficiency of $\exists\,\ell \ne 0$ null with $\ell^T S\ell > 0$ are prose proofs in `notes/dichronauts-matter.md` and `notes/dichronauts-crystal-and-arch.md`.
2. **Exact blowup time $t_*$ and $(t_* - t)^{-4}$ asymptotics:** `DiracBlowup.lean` proves by Volterra comparison that explicit smooth super-barrier data cannot extend as a regular solution through $T = 1/2$, and `Dirac.lean` checks the algebraic Laurent coefficient balances, but Lean does not construct the local maximal Picard interval $[0, t_*)$ or prove $K(t) \sim \frac{6}{m e^2}(t_* - t)^{-4}$ as $t \uparrow t_*$. Likewise, the Branch II bosonic $(\infty, \infty)$ deficiency wavepacket construction in `notes/orthogonal-ignition.md` is an analytic PDE proof not formalized in Lean.
3. **Free-surface Lopatinskii determinants, sliding-contact instability, & the $L^4(\mathbb{R}^{2,2})$ scattering construction** (ours, built on Kenig–Ruiz–Sogge; Craig and Weinstein's paper contains no scattering, no $L^4$ estimate and no nonlinearity)**:** All Kreiss–Lopatinskii–Shapiro root-locus continuations, the $\mathbb{R}^{2,2}$ Kenig–Ruiz–Sogge / Jeong–Kwon–Lee uniform resolvent contraction, and the rational-interval $T^4(90)$ branch counts live in prose + `scipy` / `fractions` certificates, and `lean/` still has no automated hypothesis-mutation test harness.

---

## 2. Unresolved Physical Obstructions in *Dichronauts* (`(+,+,-,-)`)

Wave 2 replaced the Wave-1 2D dead-load skyhooks (`dichronauts/deformable_matter.py` still retains `compensate_prestress_forces=True` as a legacy baseline, while `dichronauts/crystal_and_arch.py` and `dichronauts/two_time_physics.py` run with zero interior dead loads), and doing so exposed three genuine physical problems that remain open:

1. **Finite self-bound bodies with stable vacuum faces:**
   - Every gapped multi-sublattice crystal at zero macroscopic stress reduces via $W_{\text{eff}} = E_{FF} - E_{Fw} E_{ww}^{-1} E_{wF}$ to Theorem 3.2 and fails bulk hyperbolicity (while the 4-sublattice gapless escape in `dichronauts-crystal-and-arch.md` §2 relies on four decoupled/quartically-touching boosted sub-graphs and cannot bind a cut specimen).
   - Conversely, bulk-hyperbolic tensile solids require external boundary grips, periodic cells, or infinite planetary extent (`S(X) = \frac{1}{2}\rho\alpha(X X^T - D g)` on Egan's infinite hyperboloid), **and** cutting a spacelike-normal face ($x$ or horizontal ground $y$) on Astra's $b$-solid excites an **exponentially growing oblique Rayleigh surface mode** ($\operatorname{Re} s \propto |k_\parallel| \to +\infty$). Even two subluminal compressive-contact grains with *no* surface instability at rest suffer a Hadamard slip instability ($\gamma \propto |k|$) when sliding past one another in $(u, t)$ inside their shared clock window!
   - **What is missing:** Does second-gradient surface capillarity / flexural shell stiffness ($+\sigma_{\text{surf}} |k_\parallel|^4$, analogous to `RingBending` on arches) cutoff short-wave Rayleigh and sliding-contact instabilities so a finite, self-gravitating or cohesively bound *Dichronauts* pebble can exist with well-posed vacuum faces? We have not proved or falsified that yet.

2. **Matter from the world's own field (wave 3, `notes/dichronauts-own-force-law.md`):**
   - Wave 2 found that invariant pair sums diverge and imposed a reference graph or a rest-frame envelope by hand. Wave 3 derived what replaces them: point particles are excluded by Earnshaw's theorem, structureless rational crystals are isotropic, and extensive static matter has to consist of neutral non-radiating clouds $\rho = L\gamma$ whose contact energy $4\pi\sigma\int\gamma_a L\gamma_b$ is the envelope. It then found that this matter is **not** a solid: no free-standing Gaussian crystal is stable, and held ones are stable only with $\sigma = +1$ and a grain that is not allowed to turn.
   - What is horseshit-adjacent in that note: only Gaussian $\gamma$ and one species were computed; "stable" is a test on 120 wavevectors per lattice, not a proof; the stationary lattices come from random starts, so the list is a sample; the resonance theorem is for the instantaneous static law and the field's dynamics in $t$ were not solved; the cloud is rigid by assumption, and nothing derives its shape.

3. **Nonlinear elastodynamic breakdown of an unguided body tumbling past $\theta_* = \arctan(1/c_*)$:**
   - In `two_time_physics.py` (§1–§2.1), a guided rotating pulse and a boundary-driven slab ($a\ell < 1/(6e)$) evolve smoothly in **proper time $\tau$** right across the lab-clock wall $\theta_*$ because the background motion is prescribed along a clean Rindler tube. What happens in $(2,2)$ spacetime to a *freely self-interacting* finite body whose parts cross mutual common-clock walls ($N \ge \lceil\pi/(2\arctan c_*)\rceil$)—whether characteristics focus into caustics or global BVP compatibility restricts initial states—remains open, as does large-data dynamics off the small-data $L^4(\mathbb{R}^{2,2})$ center manifold ("center subspace" is Craig and Weinstein's term for the linear object; the nonlinear manifold is this repository's).

---

## 3. Idealizations Still Inside *Orthogonal* (`(+,+,+,+)`)

1. **Factorized single-site quantum wells vs. entangled multi-mode quantum RQED:**
   - Wave 2 solved the exact $k = 0$ Fock sector across all spin-statistics branches and demonstrated genuine threshold nucleation into linearly stable cold rock in a 1+1D 3-level neutral ladder chain (`orthogonal-ignition.md` §3).
   - Wave 3 recomputed the 3-level front (`reviews/wave3-flare-front-recomputation.md`). The corrections have **not** been applied to `notes/orthogonal-ignition.md`: its undamped hit-time table is not converged beyond cell 10, its undamped speed "about 0.58" is a transient (the locked speed is 0.6356), its free group-speed bound 0.6951 should be 0.7298, its undamped energy error at $dt = 0.04$ is 0.28 and not 0.06, and the damped second-level modes are neutral, not decaying. The existing unit test asserts only that 48 cells ignite in order.
   - However, both the 2-level Bloch ring and the 3-level ladder chain evolve **product states of pinned single-site quantum wells coupled to a classical Proca field**: there is no inter-site fermion hopping, no multi-site photon-matter entanglement, and no mechanical acoustic phonons recoil-Broadening the wells. Solving the genuinely quantum, translation-invariant 1+1D coupled Dirac–Proca field theory on a multi-mode shell (or the massless/massive $(+,+)$ **Riemannian Schwinger model** via Euclidean bosonisation) is still unbuilt.

2. **Indefinite Euclidean action and non-perturbative QFT:**
   - Unlike Wick-rotated Lorentzian QFT (where $-\Delta + m^2 \succ 0$ defines a damped Gaussian measure satisfying Osterwalder–Schrader reflection positivity), Egan's *Orthogonal* kinetic operator $+\Delta + m^2$ has symbol $m^2 - |k|^2$, which changes sign across $|k| = m$. Neither $e^{-S}$ nor $e^{+S}$ is integrable on $H^1(T^4)$ along real field contours, and as shown on $T^4(90)$ in `orthogonal-resonant-torus.md` §6, splitting $K_4(90)$ into $k_t > 0$ (`876` modes, omitting `120` static $k_t = 0$ modes) breaks $SO(4)$ invariance so tilted clocks see spontaneous vacuum excitation, whereas the $SO(4)$-invariant shell ensemble has no ground state ($R(\Omega) = R(-\Omega)$). How to formulate an interacting non-perturbative quantum theory on $T^4$ without picking a preferred time axis remains an open foundational problem in Egan's cosmos.

3. **Algebraic shell certificates vs. full-PDE $H^s(T^4)$ Radii-Polynomial balls and true thermalisation:**
   - In `orthogonal/resonant_torus.py` (`OrbitCubic.certify`), exact rational arithmetic (`fractions.Fraction`) certifies contraction of the **reduced 9D and 30D cubic bifurcation systems** ($\ge 715$ $B_4$ and $\ge 1{,}144$ $O_h\times\mathbb{Z}_2$ branch germs on $T^4(90)$), and the Local Range Theorem proves analytic continuation to small amplitude $a > 0$, while finite-$a$ runs ($a = 0.05, B = 18$) check float64 differential residuals ($< 2\times 10^{-7}$). A computer-assisted **Radii Polynomial** certificate enclosing a concrete *finite-amplitude* solution together with its infinite-dimensional $H^s(T^4)$ tail in one ball is not yet implemented.
   - Likewise, the sourceless and two-oscillator Janus solutions in `orthogonal-resonant-torus.md` §5 rigorously prove simultaneous coarse-grained participation-entropy growth and outward Noether energy flux over finite epochs of a periodic $T^2$ / $T^4(90)$ universe, **not** Boltzmann molecular chaos or irreversible material thermalisation of a many-particle gas.
