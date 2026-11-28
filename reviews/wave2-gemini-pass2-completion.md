# Wave-2 Pass-2 Completion Reports (Gemini 4 Carbon subagents)

> **Provenance:** GPT-6.2 Astra wrote most of Pass 2 of expeditions A, B, D and F, then its Codex quota ran out mid-turn (about 05:41 local, 2026-11-28) before it could commit or report. The supervising session then sent one **Gemini 4 Carbon (High)** subagent into each worktree to finish, audit, test and commit the work. These are those subagents' returns, copied from the session transcript with local paths and host names redacted. Their commits were cherry-picked onto `dev` as f61ffd2 -> 1cf8e1d (A), 9530122 -> f23157c (B), b4f006e -> c6955c6 (F), dda0712 -> 5118ef6 (D). The audits and timings are the subagents' own claims.

## Expedition A, pass 2 (quantum branches and ignition ladder)

Expedition A Pass 2 is complete, audited, verified, and committed locally in `(session scratch path)` (not pushed).

### Commit & Test Summary
- **Commit SHA (the a-ignition worktree branch)**: `f61ffd256e3756575fee63cbf5aecf3b886c5ac4` (`f61ffd2`)
- **Files modified (3 only, working tree clean)**:
  - `orthogonal/quantum_and_ignition.py`
  - `notes/orthogonal-ignition.md`
  - `tests/test_quantum_and_ignition.py`
- **Unit test suite**: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -m unittest tests/test_quantum_and_ignition.py -v` — **14/14 tests passed in `0.522s`**.
- **Public hygiene**: the subagent reported a clean forbidden-string scan (local paths, host names, account names) on the touched files.

### Mathematical & Code Audit Findings (`orthogonal/quantum_and_ignition.py`)
Zero bugs found — GPT-6.2 Astra's implementation is mathematically exact throughout:
1. **`boson_range_distance(..., return_smin=True)`**:
   - Parity conservation of $r + n \pmod 2$ splits $M = A + i J$ orthogonally; the interior block $J^T A$ is real symmetric, so imaginary cross-terms in $M^* M = I + A^T A$ cancel identically.
   - Verified against independent dense `np.linalg.lstsq` / `np.linalg.svd` to $< 10^{-13}$ (distances) and $< 10^{-10}$ (`smin`) across charges $q \in \{0, -1, -2, 2\}$, cutoffs, and both parities, confirming `smin > 1` and strictly decreasing $d_B$ (`B = 48, 96, 160` give $d_B = 0.25069845, 0.23151454, 0.21998105$ and $\sigma_{\min} = 1.30826852, 1.29182125, 1.28180751$ at $m = 0.5, M = L = 1, e = 1.4$).
2. **Three-level bistable neutral ladder (`ladder_potential`, `ladder_spark`, `ladder_energy`, `ladder_evolution`)**:
   - **Gauss & canonical brackets**: Each neutral well has $j^t \equiv 0$ (no onsite charge variance), so eliminating $b = D_x F / M^2$ gives the exact Gauss density $-\frac{1}{2M^2}(D_x F)^2$; canonical field pair $(a_j, \Delta F_j)$ and Schrödinger bracket $i\dot\psi_j = \partial H / \partial\bar\psi_j$ match `ladder_energy` exactly (verified against `DOP853` at `rtol=1e-12` to $1.3 \times 10^{-11}$).
   - **Exact Strang subflows**: In `drift()`, $a$ advances by $\frac{1 - e^{-\gamma\tau}}{\gamma}(1 + G D_x / M^2) F(0)$ before $F \mapsto e^{-\gamma\tau} F$, which is exact for $\dot a = K F, \dot F = -\gamma F$. In the kick, $a_j$ and the dark superposition $(-f u_j + d w_j)/\sqrt{d^2+f^2}$ are conserved while the bright superposition $B_j = (d u_j + f w_j)/\sqrt{d^2+f^2}$ rotates with $v_j$ under $\exp(-i\,\delta t\,e\sqrt{d^2+f^2}\,a_j\sigma_x)$; because $J_j = 2\sqrt{d^2+f^2}\operatorname{Re}(\bar B_j v_j) \propto \langle\sigma_x\rangle$ commutes with $\sigma_x$, **$J_j$ is strictly constant during the kick**, making both subflows exact, preserving $|u_j|^2 + |v_j|^2 + |w_j|^2 = 1$ to $\sim 10^{-13}$, and giving exact $4.00\times$ second-order convergence at both `loss = 0` and `loss > 0`.
   - **Linear stability & nonlinear barrier**: Under $2/\Delta < M$ ($\beta_k = 1 - \hat k^2 / M^2 > 0$), momentum damping $-\gamma F$ strictly dissipates $H$, and every Bloch mode around cold rock $(1, 0, 0, 0, 0)$ is linearly stable ($\omega_\pm^2(k) > 0$ at $\gamma = 0$; strictly Routh–Hurwitz damped $\operatorname{Re} s < 0$ at $\gamma > 0$) iff $M^2 - \frac{2 e^2 d^2}{m \Delta} > 0$. Setting $\lambda_{\min} = -m t$ yields the exact rational ground-sheet parametrization $a^2(t) = \frac{m^2}{e^2}\frac{t(1+t)(2+t)}{2d^2 + (d^2+f^2)t}$, $V(a(t)) = \frac{1}{2}M^2 a^2(t) - \frac{m}{\Delta}t$, with quartic softening whenever $f > \sqrt{2}\,d$, plus an unconditional all-time nonlinear trapping bound: $H(0) < \Delta V_{\rm bar}$ traps $|a_j(t)| < a_{\rm bar}$ for all $j, t \ge 0$.

### Key Numbers (`m = e = dx = 2.1, M = 1, dipoles = (0.66, 2.0)`)
- **Adiabatic double well**:
  - Origin curvature: $V''(0) = M^2 - \frac{2e^2 d^2}{m\Delta} = +0.1288 > 0$ (linearly stable dark state).
  - Symmetric barriers: $a_{\rm bar} = \pm 0.21170$, $V_{\rm bar} = 1.46715 \times 10^{-3}$ ($\Delta V_{\rm bar} = 3.08101 \times 10^{-3}$).
  - Polarized global minima: $a_* = \pm 2.06686$, $V(a_*) = -0.88409$ ($\Delta V(a_*) = -1.85659$).
- **Nucleation dichotomy on $N_x = 160$ staggered ring** (free photon group velocity bound $1 - \sqrt{1 - 4/\Delta^2} = 0.6951$):
  - **Sub-threshold (`impulse = 0.035`)**: $H(0) = 7.029 \times 10^{-4} = 0.228\,\Delta V_{\rm bar} < \Delta V_{\rm bar}$; unconditionally trapped ($\max_{t,j}|a_j| = 0.0611$ at $\gamma = 0$, $0.0419$ at $\gamma = 0.16$) with **0** matter or light crossings.
  - **Super-threshold (`impulse = 0.22`)**: $H(0) = 2.777 \times 10^{-2} = 9.01\,\Delta V_{\rm bar}$; nucleates symmetric ballistic fronts across the cold chain in both regimes:
    - Conservative ($\gamma = 0$): matter crossings $(|v|^2+|w|^2 = 0.3)$ at $|j - j_0| = 0, 10, 20, 30, 40, 50, 60$ are `5.31, 41.66, 76.96, 113.05, 149.80, 185.69, 222.60` ($v_{\rm front} \simeq 0.58$), leaving an energetic oscillatory Rabi–Proca wake.
    - Passively damped ($\gamma = 0.16$): matter crossings are `7.29, 40.80, 74.73, 108.67, 142.61, 176.55, 210.49` — consecutive 10-cell transit intervals lock to $33.93 \pm 0.01$ ($v_{\rm front} = 0.6190 < 0.6951$), leaving a steady polarized wake $a_j \simeq 1.99 \approx a_*$ and releasing $\Delta H = -214.4$ by $t = 240$.

## Expedition B, pass 2 (shell obstructions, cables, bending arches)

Expedition B Pass 2 is complete, audited by hand and numerically, tested, scanned, and committed locally on the b-crystal-arch worktree branch.

### Commit
- **Worktree:** `(session scratch path)`
- **SHA:** `9530122cc2ee3fa7c5742446247eb448f1991c68` (`Prove all-pairs shell obstructions and evolve 3D suspension cables and bending-stiffened arches`)
- **Files changed (3):** `dichronauts/crystal_and_arch.py`, `tests/test_crystal_and_arch.py`, `notes/dichronauts-crystal-and-arch.md` (`+363 / -14`, working tree clean, not pushed).

### Hand & Numerical Audit Summary
1. **`FunicularJoint`, `funicular_ring`, reactions, and 27-mode cable spectra (`height = -0.6, L = 4, N = 10, d = 0.4, γ = 0.04, m = 1`):**
   - Second difference $\Delta^2 y = -8f/N^2 = +0.048$ gives coordinate tension $T = m\gamma/\Delta^2 y = +5/6 > 0$ and horizontal thrust $H = Td = 1/3$ on both spans. Pin reactions (`-force[[0, -1]]`) are $+0.22$ vertically ($9\times 0.04/2 + 0.04$) and $\mp\epsilon/3$ in horizontal covector components (so the raised reaction vectors $\mp\frac{1}{3}e_h$ pull outward on both spans). `FunicularJoint` truncates tension continuously at $\phi'(s) = [T + U\delta]_+$ with $C^1$ slack energy $-T^2/(2U)$ when $T > 0, U \ne 0$.
   - **Out-of-plane width modes:** Since $(\ell_e)_w = (gR_e)_w = 0$, width motion decouples identically and $(g^{ww}/m)(T g_{ww}) = +T/m > 0$ cancels signature on **both** $(x,y)$ and $(u,y)$ spans, giving $\omega_q^2 = (T/m)\cdot 4\sin^2(q\pi/20) \in [0.081572, 3.251761]$ ($q=1,\dots,9$).
   - **In-plane $(h,y)$ tangent ($K_R = Tg + U\ell\ell^T$, raised single-bond eigenvalues $T$ along $n_e$ and $T + 2s_e U$ along $R_e$):**
     - On $(x,y)$ ($s_e \in [0.080288, 0.103328] > 0$, $M_2 = mI_{18} \succ 0$), $U = +40$ gives $K \succ 0$, 18 real positive in-plane $\omega^2 \in [0.156082, 29.668810]$, and bounded taut 3D nonlinear motion over $t = 48$ ($\max|\delta X| = 0.006058 < 0.008$, $\min T_e = 0.714161 > 0.7$).
     - On shallow $(u,y)$ ($|\Delta y_e/d| \le 0.54 < 1$, $s_e \in [-0.079712, -0.056672] < 0$, $M_2$ inertia $(9,9)$):
       - $U = +40$ makes $T + 2s_e U \in [-5.544, -3.700] < 0$, so $2s_e(T+2s_e U) > 0$ and $-2s_e T > 0$: $K \succ 0$ is Euclidean positive definite and fails to flip the negative $u$-mass sign; by Sylvester's law of inertia on $K^{1/2}M_2^{-1}K^{1/2}$, $M_2^{-1}K$ has 9 negative real modes down to $-20.905255$ (and 9 positive up to $3.265841$) and collapses into slackness within $t = 1$ ($\max|\delta X| = 0.088323 > 0.08$, $\min T_e = 0$).
       - Small nonnegative $U \in \{0, 0.1\}$ keeps $T + 2s_e U > 0$ (negative covector $(K_R)_{uu} = -T + Ud^2 < 0$, hence positive raised $u$-stiffness!). Because $\Delta y_e$ is odd across midspan while $(v_{e+1}^{(q)} - v_e^{(q)})^2$ is even, first-order degenerate perturbation of each $U=0$ $(y,u)$ pair is strictly diagonal and real, keeping **all 27 modes real and strictly positive** ($\min\omega^2 = 0.081572$ at $U=0$ and $0.080009 > 0.079$ at $U=0.1$), with bounded taut 3D gravity evolution over $t = 48$ at $U = 0.1$ ($\max|\delta X| = 0.007612 < 0.008$, $\min T_e = 0.833041 > 0.7$).
       - $U = -40$ drives negative-Krein $u$-branches across opposite-parity positive-Krein $y$-branches in non-Hermitian $M_2^{-1}K$, producing complex Krein flutter ($\max|\operatorname{Im}\omega^2| = 0.172772 > 0.17$, $\min\operatorname{Re}\omega^2 = -9.03\times 10^{-5} < -8\times 10^{-5}$).

2. **`RingBending`, `critical_ring_bending`, and `masonry_arch(..., bending=...)`:**
   - Because $\sum_{k=1}^{N-1}\tau_k = (X_N - X_{N-1}) - (X_1 - X_0)$ telescopes, the dead end couple $M_0 = \kappa_{\text{bend}}\Delta^2 y\,e_y$ identically zeroes equilibrium moments $\kappa_{\text{bend}}g\tau_k^{(0)} - M_0 = 0$ at all interior triples (preserving exact static balance at $k=1, N-1$) and leaves zero incremental pin moment. On free nodes, $\tau_{:, F} = -\Delta_{\text{Dir}}$, so $M^{-1}K_{\text{bend}} = (\kappa_{\text{bend}}/m)(\Delta_{\text{Dir}}^2 \otimes I_3)$ cancels $g^{-1}g = I_3$ in all three polarizations.
   - Exact pinned spectrum (all width modes at any $U$, and all 27 modes at $U = 0$): $\omega_q^2 = \frac{\lambda_q}{m}(-|T| + \kappa_{\text{bend}}\lambda_q)$, $\lambda_q = 4\sin^2(q\pi/(2N))$, giving $\kappa_{\text{crit}} = \frac{|T|}{4\sin^2(\pi/(2N))} = \frac{H}{(L/N)\,4\sin^2(\pi/(2N))} \approx 8.51322046$.
   - Mortared arch (`height = +0.6`): $(x,y)$ at $U = +40, 1.01\kappa_{\text{crit}}$ has all 27 modes real and positive ($[0.000816, 153.309431]$); $(u,y)$ at $U = -40, 1.01\kappa_{\text{crit}}$ fails in-plane ($\min\operatorname{Re}\omega^2 = -0.087542, \max|\operatorname{Im}\omega^2| = 4.632$), whereas $10\kappa_{\text{crit}}$ separates the $\kappa_{\text{bend}}\lambda_q^2$ levels past the axial coupling scale and stabilizes all 27 modes ($[0.622393, 1317.856524]$, $\operatorname{Im}\omega^2 = 0$).
   - 3D two-course dry-joint `masonry_arch` (`t = 5, dt = 0.025, 200 steps`): fundamental width mode $q = 1$ flips cleanly from hyperbolic buckling at $0.5\kappa_{\text{crit}}$ ($\omega_1^2 = -0.040786$, $\cosh = 1.554648$) to harmonic oscillation at $1.5\kappa_{\text{crit}}$ ($\omega_1^2 = +0.040786$, $\cos = 0.532047$) on both $(x,y)$ and $(u,y)$ spans, matching nonlinear 3D Verlet to $< 2\times 10^{-9}$.

### Verification & Hygiene
- `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -m unittest tests/test_crystal_and_arch.py -v`: **19/19 passed in 0.29s**.
- **Forbidden-string scan:** Verified 0 matches across `dichronauts/crystal_and_arch.py`, `tests/test_crystal_and_arch.py`, `notes/dichronauts-crystal-and-arch.md`, and the commit message.

## Expedition D, pass 2 (fixed-mass Dirac-Proca, rotated clocks)

Expedition D Pass 2 is complete, independently verified, and committed locally in `(session scratch path)` (not pushed).

### Commit
- **SHA:** `dda071287b0319e80745a16a5666bf2b8bb722f3` (`dda0712` on the d-torus-arrow worktree branch)
- **Touched files (only):**
  - `notes/orthogonal-resonant-torus.md` (`+100/-4`)
  - `orthogonal/resonant_torus.py` (`+144/-9`)
  - `tests/test_resonant_torus.py` (`+139`)
- **Tests:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -m unittest tests/test_resonant_torus.py -v` — **15/15 passed in 0.835s**.
- **Forbidden-string hygiene scan:** reported clean across all touched files and the commit message.

### Independent Mathematical Verification & Note Synthesis Summary
1. **Nonvanishing free-shell current & $M > 2m$ fixed-mass isolation (§3, `test_chirality_currents_and_shell_transfers`):**
   - Verified both proofs that no nonzero $u \in \ker(i\gamma^\mu\partial_\mu - m)$ in 2D or 4D can satisfy $j^\mu(u) \equiv 0$:
     1. *Pointwise chirality / Euclidean Fierz identity:* With Hermitian chirality $\Gamma = \sigma_y$ (2D) and $\Gamma = \gamma^x\gamma^y\gamma^z\gamma^t = \sigma_y \otimes I_2$ (4D), $\sum_\mu (u^\dagger\gamma^\mu u)^2 = 4|u_L|^2|u_R|^2$ holds identically (in 4D Weyl coordinates $u = \frac{1}{\sqrt{2}}\binom{1}{i}\otimes\psi_L + \frac{1}{\sqrt{2}}\binom{1}{-i}\otimes\psi_R$ with $\sigma^\mu = (i\sigma_x, i\sigma_y, i\sigma_z, I_2)$, $j^\mu = 2\operatorname{Re}(\psi_R^\dagger\sigma^\mu\psi_L)$ and $\psi_R = (k\cdot\sigma/m)\psi_L$ on single modes). If $j^\mu \equiv 0$ and $u_L(X_0) \neq 0$, then $u_R \equiv 0$ on an open ball $U \ni X_0$, contradicting $m u_L = i\gamma^\mu\partial_\mu u_R = 0$ on $U$; in 2D, $u(t) = (e^{-imt}, i e^{imt})^T$ has $j^t \equiv 0$ while $|u_L|^2 = 2\cos^2 mt$, $|u_R|^2 = 2\sin^2 mt$ have disjoint discrete zeros and $j^x = -2\sin 2mt \not\equiv 0$.
     2. *Extremal convex-hull shell transfers:* For $\operatorname{diam}(S) > 0$, any pair $(k_-, k_+) \in S \times S$ maximizing $|k_+ - k_-|$ on $|k| = m$ is the **unique** ordered pair in $S \times S$ with transfer $q_* = k_+ - k_-$ (any second pair with midpoint $v' \perp q_*$ gives $|k'_+ - k_-|^2 = |v' - v|^2 + |q_*|^2 \le |q_*|^2 \implies v' = v$), and $SU(2)$ Fierz bounds give $|\hat j(q_*)|^2 = |c_{k_-}|^2|c_{k_+}|^2 > 0$ in 2D and $\ge \frac{|q_*|^2}{4m^2}|c_{k_-}|^2|c_{k_+}|^2 > 0$ in 4D.
   - *Sign-convention note documented explicitly in §3:* Because $W_4(u) = -\frac{e^2}{2}\sum_q \hat j(q)^* P_A^{-1}(q)\hat j(q)$ in both existing §3 (line 70) and `dirac_interaction`, for $M > 2m$ the Proca pairing is strictly negative ($\langle j(u), P_A^{-1} j(u)\rangle \le -\|j(u)\|_{L^2}^2 / M^2 < 0$), which makes $W_4(u) \ge \frac{e^2}{2M^2}\|j(u)\|_{L^2}^2 > 0$ strictly positive on $u \neq 0$ (and $\langle u, e\gamma\cdot A(u)u\rangle = -2W_4(u) < 0$), isolating $\psi = 0$ among small source-free solutions.

2. **Exact planar 4-mode quartic, zero cone, and sextic obstruction at $M^2 = 10/3$ (§3, `dirac_shell_jet`, `test_fixed_mass_square_zero_cone_and_sextic_obstruction`):**
   - Verified analytically on $T^2$ at $R = m = e = 1$ with $(p, q, r, h) = (|a|^2, |b|^2, |c|^2, |d|^2)$ that the $|q|^2 = 2$ diagonal currents $|\hat j(1,1)|^2 = |a^* d - b c^*|^2$ and $|\hat j(-1,1)|^2 = |a^* c + b d^*|^2$ cancel their four-phase interference terms $\mp 2\operatorname{Re}(a^* b^* c d)$ upon summation, giving
     $$W_4 = \frac{(p-q)^2+(r-h)^2}{2M^2} - \frac{pq+rh}{4-M^2} - \frac{(p+q)(r+h)}{2-M^2}.$$
   - Verified the $M^2 = 2.5$ temporal slice $W_4(1, b, 0, 0) = (3|b|^4 - 16|b|^2 + 3)/15$ ($+103/768$ at $b = 1/4$, $-2/3$ at $b = 1$, and $0$ on the zero cone $|b| = \sqrt{(8 - \sqrt{55})/3}$ where $\partial_q W_4 = -2\sqrt{55}/15 \neq 0$).
   - Proved that across all off-resonance photon masses $M^2 \notin \{0, 1, 2, 4\}$, $\nabla_{\bar u} W_4(u) = 0$ has a nonzero root on $\ker(D - 1)$ **if and only if $M^2 = 10/3$** and $p = q = r = h > 0$. On $p = q = r = h = 1$ (`u = shell(1, e^{i\phi}, 1, 1)`), verified analytically why $W_4 = 0$, $P_+ f(u) = 0$, and $W_6(u) = -\operatorname{Re}\langle f(u), (D-1)_Q^{-1} Q f(u)\rangle = -18 + \frac{9}{4} = -\frac{63}{4} \neq 0$ for every $\phi$ ($-9/2 - 27/2 = -18$ from the eight $|k|^2 = 5$ knight modes, $+9/4$ from the four $|k|^2 = 9$ axial third harmonics in the $-3$ eigenspace of $D$, while `dirac_shell_jet` also retains $-1/(2m)$ on $\ker(D + m)$ at $|k|^2 = m^2$).
   - Documented both finite-amplitude fixed-mass benchmarks: the sub-shell plane wave at $m = 2, k = 1$ (`plane = shell(sqrt(M^2), 0, 0, 0)`, $A_t = -1$) and the 4D circularly polarized wave (`rotating_dirac_wave`, $r^2 = (k-m)(4k^2 - M^2)/(2e^2) > 0$, $\partial_t A \neq 0$).

3. **Rotated-clock vacuum disagreement on $T^4(90)$ and $S^3_{\sqrt{90}}$ (§6, `detector_spectrum`, `gaussian_detector_response`, `shell_frequency_density`, `continuum_detector_response`):**
   - Verified the $K_4(90)$ split ($1,872 = 120_{k_t=0} + 876_{k_t>0} + 876_{k_t<0}$), the Gaussian switching prefactor $2\pi T^2$ and effective duration $\sqrt{\pi}\,T$, the Diophantine slope threshold `clock = [1, 0, 0, 9]` ($\min_{k \in K_+} \omega_k = 0$ on $(-9, \pm 2, \pm 2, 1)$ since $k_t \ge 1 \implies |k_x| \le 9$), and at $\theta = \pi/4$ (`clock = [1, 0, 0, 1]`) the **189** flipped modes across 8 discrete lines $\omega_m = -m/\sqrt{2}$ with multiplicities `(4, 20, 9, 24, 28, 40, 12, 52)` plus **32** zero modes (secular $T^2$ growth $R/(2\pi T^2) \to 40/876$ at $\Omega = 3/\sqrt{2}$ vs. super-exponential off-line decay).
   - Derived `shell_frequency_density` directly via Archimedes' hat-box theorem on $S^2_{\sqrt{R^2-\omega^2}}$ slices of $S^3_R$, verified negative-frequency lune mass $\theta/\pi$, finite-$T$ responses ($1.12147894$ on $S^3_+$ vs. $1.30365787$ `"hemisphere"` and $1.63930656$ `"point-vacuum"` on $T^4(90)$ at $\Omega = 3/\sqrt{2}, T = 2$), continuum Fermi Golden Rule rate $2\pi\rho_{S^3_+}(-\Omega; \theta)$, and exact $R(\Omega, T) = R(-\Omega, T)$ symmetry of the 1,872-mode microcanonical ensemble for all clock directions.

## Expedition F, pass 2 (Lean)

Pass-2 Lean convergence, verification on `the second build host`, hygiene audit, and local commit on the f-lean worktree branch are complete!

---

## 1. Local Commit Summary (the f-lean worktree branch)

- **Commit SHA**: `b4f006ea8441193feb39bcc557b7e9af74cef5e4` (local commit only; not pushed)
- **Worktree**: `(session scratch path)` (`nothing to commit, working tree clean`)
- **Files committed (`4 files changed, 570 insertions(+)`)**:
  - `lean/Orthogonal.lean` (`+1`)
  - `lean/Orthogonal/AxiomAudit.lean` (`+57`, now 32 compile-time `#guard_msgs (whitespace := lax) in #print axioms` checks)
  - `lean/Orthogonal/DichronautsContinuum.lean` (`+212`)
  - `lean/Orthogonal/DiracQuantum.lean` (`+300`, new module)
- **Forbidden-string & `sorry`/`admit` scan**: Clean (`0` matches across `lean/`).

---

## 2. Build & Containment Summary (`the second build host`)

- Immediately stopped the initial `the first build host` run via `(build-host PID file)` upon your steer and moved all builds to `the second build host:(build-host directory)` (`107G` free on `/`) under `SWARM_MEM_MAX=20G swarm-build taskset -c 0-4` with `LEAN_NUM_THREADS=4` and `(build-host directory)`.
- `lake exe cache get` unpacked 9,030 precompiled Mathlib `.ltar` artifacts locally on `the second build host` (`0` network downloads).
- With `warningAsError = true` in `lean/lakefile.toml` (`leanprover/lean4:v4.35.0`, Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`), all 3,553 build jobs finished with **0 errors, 0 warnings, and 0 `sorry`**:
  ```text
  ✔ [3545/3553] Built Orthogonal.Dichronauts (13s)
  ✔ [3546/3553] Built Orthogonal.Classical (13s)
  ✔ [3547/3553] Built Orthogonal.DichronautsContinuum (13s)
  ✔ [3548/3553] Built Orthogonal.Dirac (17s)
  ✔ [3549/3553] Built Orthogonal.DiracBlowup (4.1s)
  ✔ [3550/3553] Built Orthogonal.DiracQuantum (5.1s)
  ✔ [3551/3553] Built Orthogonal.AxiomAudit (1.7s)
  ✔ [3552/3553] Built Orthogonal (1.4s)
  Build completed successfully (3553 jobs).
  ```
- **Convergence fixes applied in `lean/Orthogonal/DiracQuantum.lean`**:
  1. `displaced_oscillator_completion`: bridged `RCLike.re` / `Complex.re` via `inner_conj_symm` + `Complex.conj_re` and `inner_self_eq_norm_sq_to_K` so `ring` closes the displaced-boson square identity cleanly.
  2. `wavePhase_mul`, `circular_spinor_currents`, and `exact_periodic_dirac_proca`: prevented `@[simp] Complex.ofReal_cos` / `Complex.ofReal_sin` and `Complex.ofReal_pow` from rewriting real trig expressions into `Complex.cos`/`Complex.sin` and unexpanded `((↑a : ℂ)^2).re`, supplied the explicit `HasDerivAt` spinor derivative witness in `circular_dirac`, used `set d` / `set a` in `exact_periodic_dirac_proca`, and eliminated all `unusedSimpArgs` / `unusedTactic` warnings under `warningAsError = true`.

---

## 3. Pass-2 Theorems Proved & Audited (`[propext, Classical.choice, Quot.sound]` Only)

### `Orthogonal/DichronautsContinuum.lean` (`namespace Orthogonal.Dichronauts`)
1. `acousticBWithPrestress_shift`: `acousticBWithPrestress M S x y = prestressForm S x y • 1 + acousticB M x y`.
2. `nonpos_prestress_plane_no_go`: Any symmetric `3 × 3` modulus `M` paired with any globally nonpositive prestress quadratic form `prestressForm S x y ≤ 0` still fails strict hyperbolicity (`B.trace ≤ 0 ∨ B.det ≤ 0 ∨ B.trace^2 - 4 * B.det < 0`) at some nonzero real covector `(x, y)`.
3. `compressive_ring_prestress`: Compressive tangent thrust `(-H) • vecMulVec r r` (`H ≥ 0`) has `prestressForm ≤ 0` everywhere, hence falls under `nonpos_prestress_plane_no_go`.
4. `compressive_arch_transverse_buckling`: For `T < 0`, `m > 0`, `2 ≤ N`, and `1 ≤ q ≤ N - 1`, discrete transverse arch modes satisfy `(4 * T / m) * sin(q π / (2 N))^2 < 0`.
5. `labDiscriminant_eq`: `labDiscriminant θ cx cy cu kx ky ku = 4 * (cu^2 * ku^2 + labA θ cu * transverseEnergy cx cy kx ky)`.
6. `compact_rotation_subcritical`: Whenever `cu * |sin θ| < cos θ` (`cx, cy, cu > 0`), `labA θ cu > 0` and every nonzero `(kx, ky, ku)` has `labDiscriminant > 0` and two distinct real frequencies `ω₁ < ω₂`.
7. `compact_rotation_characteristic`: At `cos^2 θ = cu^2 * sin^2 θ`, `labA θ cu = 0` and `labDispersionQuad` degenerates to a linear polynomial in `ω`.
8. `compact_rotation_supercritical_axial`: For `labA θ cu < 0`, `cu > 0`, and `ku ≠ 0`, purely axial modes `(0, 0, ku)` retain `labDiscriminant = 4 * cu^2 * ku^2 > 0` and two distinct real roots.
9. `compact_rotation_supercritical_wedge`: For `labA θ cu < 0` and `cu^2 * ku^2 / (-labA θ cu) < transverseEnergy cx cy kx ky`, `labDiscriminant < 0`, no real root exists, and there exists a complex root `z` with `0 < z.im` that scales homogeneously (`s * z` solves `(s * kx, s * ky, s * ku)`) with `((s : ℂ) * z).im → +∞` as `s → +∞`.
10. `pure_transverse_in_wedge`: Every nonzero pure transverse wavevector `(kx, ky, 0)` (`cx, cy > 0`) lies strictly inside the supercritical unstable wedge whenever `labA θ cu < 0`.
11. `quarter_turn_disjoint_clocks`: For `1 < cu`, no angle `φ` satisfies both strict clock conditions `cu^2 * sin^2 φ < cos^2 φ` and `cu^2 * cos^2 φ < sin^2 φ` separated by `π / 2`.

### `Orthogonal/DiracQuantum.lean` (`namespace Orthogonal.Dirac`)
12. `displaced_oscillator_completion`: For `M > 0`, adjoint pair `(c, cStar)`, symmetric `X`, and `[c, X] = 0`, `Re ⟪u, H u⟫ = M ‖(c + (h/M) X) u‖^2 + Re ⟪u, matter u⟫ - (h^2 / M) ‖X u‖^2`.
13. `fermion_proca_lower_bound`: Under `[c, X] = 0`, `matter ≥ B_low`, and Pauli norm bound `‖X u‖ ≤ C_X ‖u‖`, the coupled quantum Hamiltonian is bounded below by `(B_low - h^2 * C_X^2 / M) * ‖u‖^2`.
14. `noncommuting_quantum_counterexample`: Explicit operators `(c, cStar, X)` and unit state `u` on `EuclideanSpace ℂ (Fin 2)` with `M = h = C_X = 1`, `matter = 0`, `‖X v‖ = ‖v‖`, and `Re ⟪u, H u⟫ = -2 < -1`, proving `[c, X] = 0` is essential.
15. `circular_spinor_currents`: Evaluates all four bilinear currents `ψᴴ γ^μ ψ` of `circularSpinor a k t` in the `4 × 4` Weyl gamma basis (`j^t = j^z = 0`, `j^x = 4 a^2 cos(2 k t)`, `j^y = 4 a^2 sin(2 k t)`).
16. `exact_periodic_dirac_proca`: For any `k > 0`, `e ≠ 0`, and `(k - m)(4 k^2 - M^2) > 0`, proves `(ψ, Ax, Ay)` solves the full nonlinear coupled `SourceFreeCEM` Dirac–Proca equations, is periodic with strictly positive period `P = 2π / k`, and has strictly positive electric field strength `(deriv Ax t)^2 + (deriv Ay t)^2 > 0` for all `t`.

