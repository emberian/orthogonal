# Cross-Family Reviews & Constructive Reports

Independent audits, constructive theorem derivations, and cold counterexample searches run across model families (`GPT-6.2 Astra`, `Claude Opus 5.5`, and `Grok`). Local filesystem paths from scratch workspaces have been replaced with canonical `gregegan.net` URLs.

## Wave 1: Primary-Source & Physics Audits (2026-11-27)

- [`wave1-astra-orthogonal.md`](./wave1-astra-orthogonal.md) (**GPT-6.2 Astra**): Full chapter-by-chapter verification of *Orthogonal* `02`–`07`, independent derivation of the `#CQD` antisymmetrisation error (`H_k = E(N_a - N_b)` under uniform graded antisymmetrisation vs. `E(N_a - N_b + 1)` without), small-data Paley–Wiener trapping, and the **Volterra kernel comparison proof** of finite-time blowup (`a''' + M^2 a' = 2emY` via `(1 - cos Ms)/M^2 ≥ 0`) for classical commuting spinors at $k = 0$ and $k \neq 0$. *(Note: this prompt was partially framed—it explicitly asked to test $k = 0$ and $k \neq 0$ sectors.)*
- [`wave1-astra-dichronauts.md`](./wave1-astra-dichronauts.md) (**GPT-6.2 Astra**): Full audit of *Dichronauts* `00`–`03` and `DichronautsInteractive.js`, plus the original constructions of the $3\times 3$ prestressed $b$-matrix grained solid (`b = [[4,3,2],[3,2,1],[2,1,1]]`), the Dirichlet-supported loaded block (`h(Y) = 3 + ρ γ Y`) with explicit boundary-traction/periodic-cell prestress caveats, the passive Kelvin–Voigt boundedness iff criterion (`H(n) v_-(n) = 0`, `D^{xxxx} = D^{yyyy} = η`), and rigid spatial-boost covariance (`λ_crit = +∞`).
- [`wave1-grok-partial.md`](./wave1-grok-partial.md) (**Grok**): Independent check of `07/QMExtra.html` and `03/TopplingExtra.html`, catching the `rev_S(Q_V)` quaternion invariance slip in `#QDE`, the missing Lorenz/Proca divergence term in `#CEM`, the `#CQD` antisymmetrisation sign flip, classical $k = 0$ blowup vs. small-data boundedness, and the $L = w$ prism inertia sign flip.

## Wave 2: Cold Blind Adversarial Audits of Theorem 3.2 (2026-11-28)

Both reviewers below were given **only** the bare mathematical definitions and the 5-step proof of the zero-prestress hyperbolicity obstruction, with zero framing or mention of *Dichronauts*, and asked to search for a 2D counterexample tensor $C$ and audit every proof step:

- [`wave2-blind-astra-thm32.md`](./wave2-blind-astra-thm32.md) (**GPT-6.2 Astra**, blind): Confirms all 5 steps; discovers by exhaustive integer grid search ($7^6 = 117,649$ matrices) a boundary tensor $M = \begin{pmatrix}3&1&0\\1&0&-1\\0&-1&-3\end{pmatrix}$ that is strictly hyperbolic on **every rational wavevector** in $\mathbb{Z}^2\setminus\{0\}$ and touches $\det B = (x^2 + 3xy + y^2)^2 = 0$ only along the two golden-ratio irrational slopes $y/x = (-3\pm\sqrt{5})/2$; proves an **all-dimension ($d \ge 2$) strengthening** via elastic reciprocity $h(n) = n \cdot f(f(n))$ (excluding complex and defective eigenvalues off $(-\infty, 0]$ as well); and gives a **5-line purely algebraic proof in $d = 2$** from the six entries of $M$ alone.
- [`wave2-blind-claude-thm32.md`](./wave2-blind-claude-thm32.md) (**Claude Opus 5.5**, blind): Confirms all 5 steps; exhibits an explicit twisted Möbius-eigenbundle reflection example ($C_{1111}=C_{2222}=1, C_{1122}=3, C_{1212}=-1$, where $A(n)$ has inertia $(1,1)$ everywhere yet $B(n) = A(n)g$ is a $2\theta$ rotation with complex eigenvalues) showing why Step 3's bundle trivialisation is essential; proves a bundle-free 2D proof via IVT on $S^1$; and connects the Stiefel–Whitney step to **Adams–Lax–Phillips (1965)**, **Friedland–Robbin–Sylvester (1984)**, and **Hopf–Stiefel** nonsingular bilinear maps.

## Wave 2: Blind Whole-Project Framing Critique (2026-11-28)

- [`wave2-blind-astra-framing.md`](./wave2-blind-astra-framing.md) (**GPT-6.2 Astra**, read-only framing critique): Challenges hidden framing assumptions across both halves of the repository and derives three falsifiable predictions:
  1. **Multilattice Cauchy–Born relaxation & $(2,1)$ infinite valency:** Eliminating gapped optical sublattices ($D^2 W_{\text{rel}} = W_{FF} - W_{Fp} W_{pp}^{-1} W_{pF}$) preserves frame indifference at zero cell stress, returning two-sublattice crystals to Theorem 3.2; moreover, any strictly $SO(2,1)$-invariant pair potential $V(x^2 + y^2 - u^2)$ on a cubic lattice couples $(0,0,0)$ to infinitely many points $(N, 1, N)$ at unit squared interval (`Bombelli–Henson–Sorkin`).
  2. **Rotated-clock vacuum disagreement on $S^3_m$ and $T^4(90)$:** Fixing positive frequency by $n_t > 0$ selects 876 of Egan's 1,872 torus modes; tilting a second inertial observer's clock to $(e_t + e_x)/\sqrt{2}$ flips the frequency sign of **189** of those 876 modes (with 32 hitting zero), giving an inertial rotational detector response on $0 < \Omega < m\sin\theta$.
  3. **Source-free circularly-polarised 4D Dirac–Proca wave & the $m_{\text{ph}} = 2m$ isolation threshold:** Constructs an exact periodic $F_{\mu\nu} \neq 0$ solution of Egan's 4-component `#CEM` equations and predicts that at fixed $m > 0$ off Proca resonance, $\psi = A = 0$ is isolated when $m_{\text{ph}} > 2m$ ($\langle J, \mathcal{P}^{-1}J\rangle < 0$ on $|q| \le 2m$), whereas Egan's physical $m_{\text{ph}} < 2m$ regime allows sign-changing self-coupling.

## Wave 2: Expedition Worker Reports (2026-11-28)

- [`wave2-astra-lane-reports.md`](./wave2-astra-lane-reports.md) (**GPT-6.2 Astra**): the final reports of expeditions A (quantised $k = 0$ Dirac–Proca and ignition), B (crystals, free surfaces, arches), C passes 1 and 2 ($(u, t)$ rotation, ultrahyperbolic waves, rotating hoop, slab, common clocks, sliding contact), D (resonant torus bifurcations and local arrows of time) and F (Lean formalisation).
- [`wave2-gemini-pass2-completion.md`](./wave2-gemini-pass2-completion.md) (**Gemini 4 Carbon** subagents): the second passes of A, B, D and F, which Astra wrote most of before its quota ran out and which these subagents finished, audited, tested and committed.


## Wave 3: Independent Re-derivations and Statement Audit (2026-11-28)

By **Claude Fable 5.2** and its subagents, none of which wrote any of the wave-2 work.

- [`wave3-independent-rederivations.md`](./wave3-independent-rederivations.md): the 4 / 40 / 364 torus branch counts re-derived and recounted (correct; $(3^p-1)/2$ sign patterns, 2 / 10 / 64 modulo symmetry); the critical rotation angle $\arctan(1/c_*)$ re-derived and checked on random pencils (correct; Gårding's hyperbolicity cone); Craig and Weinstein 2009 read in full and every attribution to it checked; Fritz John 1938 not obtained.
- [`wave3-flare-front-recomputation.md`](./wave3-flare-front-recomputation.md): the travelling flare front in the chain of three-level wells recomputed with an independent integrator.
- [`wave3-lean-statement-audit.md`](./wave3-lean-statement-audit.md): every statement in `DichronautsContinuum.lean`, `DiracBlowup.lean` and `DiracQuantum.lean` with its names removed and classified, six hypothesis mutations run on the build host, and the README sentences the statements do not support.
