# Interacting Riemannian Field Evolution vs. Global Elliptic Boundary-Value Formulation (1+1D)

This note analyses the mathematical-physics question posed in `README.md` and `START.md`:

> *In `03/Waves.html` the Riemannian scalar wave equation is elliptic (all second derivatives the same sign, plus a mass term), so plane waves have real frequency only for wavenumber $|\mathbf{k}| \le \omega_m$ and the initial-value problem is ill-posed above it. In `07/QMExtra.html` Egan quantises the free field on that band-limited ball and sets nonlinear evolution aside. When two in-band modes interact through a bilinear current, their sum can leave the ball. Does the interacting theory have a well-posed band-projected evolution, or does it exist only as a four-dimensional boundary-value problem? Start in 1+1 dimensions.*

All computational solvers and refutation tests referenced below live in `orthogonal/riemannian_1d.py` and `tests/test_riemannian_1d.py`; see also GPT-6.2 Astra's independent Wave-1 analysis in `reviews/wave1-astra-orthogonal.md`.

---

## 1. Summary Verdict

Three distinct phenomena—**Hadamard ill-posedness without a UV cutoff**, **local ODE/Paley–Wiener Cauchy well-posedness with a barrier separating trapped small data from large-data finite-time blowup**, and **the global compact Euclidean boundary-value problem**—must be kept cleanly separated:

1. **Unprojected Cauchy evolution on $S^1_{L_x} \times \mathbb{R}_t$ or $\mathbb{R}_x \times \mathbb{R}_t$ is Hadamard ill-posed.** Nonlinear products of strictly in-band initial modes ($|k| < \omega_m$) immediately populate super-band modes ($|k| > \omega_m$), whose growth rate $\gamma(k) = \sqrt{k^2 - \omega_m^2} \sim |k|$ is unbounded in frequency, destroying continuous dependence on Sobolev initial data.
2. **At any fixed spatial band cutoff $P_{\le \Lambda}$ ($\Lambda < \min(m, m_{\text{ph}})$), the projected equations are locally Cauchy well-posed (by Picard/Bernstein), and global existence depends on coercivity vs. barrier crossing:**
   - *Defocusing bosonic scalars ($\lambda \ge 0, \Lambda < m$):* Globally well-posed on $PW_\Lambda \times PW_\Lambda$ (`Theorem 2.1`), at the physical cost of erasing the off-shell UV modes $|\mathbf{k}| \gg m_{\text{ph}}$ that build Egan's short-range $1/r$ Coulomb pit $\varphi(r) = -\frac{q}{4\pi r}\cos(m_{\text{ph}} r)$ (`04/EMExtra.html#GF`, `07/QM.html#ATOMS`). (Focusing scalars $\lambda < 0$ blow up in finite time above a threshold, just like focusing NLS.)
   - *Classical commuting $\mathbb{C}^2$ spinors in coupled Riemannian Dirac–Proca (`07/QMExtra.html#CEM`):* Locally Cauchy well-posed at any fixed cutoff $\Lambda < \min(m, m_{\text{ph}})$, with **small data globally trapped** inside a coercive energy ball (`Theorem 3.1(1)`, GPT-6.2 Astra), while **large data beyond the saddle barrier $E_{\text{crit}} = \frac{m^2 m_{\text{ph}}^2}{2e^2}$ blow up in finite time** as $A_x \sim \frac{2}{e(t_* - t)}$, $|\psi|^2 \sim \frac{6}{m e^2(t_* - t)^4}$ even in the $k = 0$ spatially homogeneous sector (`Theorem 3.1(3)–(4)`, proved analytically via GPT-6.2 Astra's Volterra comparison inequality). Separately, sharp projection breaks pointwise current conservation at $q \neq 0$ (exciting $\partial_\mu A^\mu \neq 0$), the free Proca canonical momentum degenerates at $|k| = m_{\text{ph}}$, and inside the open band $\alpha^x = \gamma^t\gamma^x$ drives $SU(1,1)$ Floquet pair amplification. *(Note: this $(t_* - t)^{-4}$ blowup uses commuting classical spinors; in Egan's own thermodynamics (`00/PM.html`, `05/Thermodynamics.html`), sub-barrier trapping vs. runaway energy exchange between matter and radiation corresponds physically to stable rock vs. spontaneous luminous flaring, and quantised anticommuting fermions cap spinor occupation—a separate Fock-space problem.)*
3. **In Egan's universe (`04/EMExtra.html#BC`–`#OCURR`), the global Euclidean boundary-value problem on a compact spacetime torus ($T^4$ or $S^4$, tested here in 2D on $T^2 = S^1_{L_x} \times S^1_{L_t}$) is the physics itself, not a fallback:**
   - Kept in global Euclidean form on $L^2(T^2)$ rather than multiplied by $\gamma^t$ for Cauchy evolution, $D_A = i\gamma^\mu D_\mu - m - e\gamma^\mu A_\mu$ is **formally self-adjoint** and **first-order elliptic**.
   - Away from Diophantine resonance shells $K_2 = \{k : |k|^2 = m_{\text{ph}}^2 \text{ or } m^2\}$, smooth solutions exist locally via the Implicit Function Theorem on $H^s(T^2)$ (computed in `orthogonal/riemannian_1d.py` via `float64` GMRES on $24\times 24$ and $32\times 32$ grids), retaining off-shell near-fields alongside time-symmetric forward/backward tails. On resonant tori ($K_2 \neq \emptyset$), the nonlinear BVP becomes a Lyapunov–Schmidt bifurcation problem over $K_2$.

---

## 2. Bosonic Benchmark: 1+1D Complex Riemannian Klein–Gordon Field

From Egan's `07/QMExtra.html#CQS` with quartic interaction, consider on $S^1_{L_x}$ (or $\mathbb{R}_x$)
$$\mathcal{L}_{\text{RS}} = |\partial_t\varphi|^2 + |\partial_x\varphi|^2 - m^2|\varphi|^2 - \tfrac{\lambda}{2}|\varphi|^4,$$
giving conjugate momentum $\Pi = \partial\mathcal{L}_{\text{RS}}/\partial(\partial_t\varphi^*) = \partial_t\varphi$, Euler–Lagrange equation
$$(\partial_t^2 + \partial_x^2 + m^2)\varphi + \lambda|\varphi|^2\varphi = 0,$$
and conserved Hamiltonian and $U(1)$ charge
$$H_{\text{RS}}(\varphi, \Pi) = \int \Big(|\Pi|^2 - |\partial_x\varphi|^2 + m^2|\varphi|^2 + \tfrac{\lambda}{2}|\varphi|^4\Big)\,dx, \qquad Q = i\int (\varphi^*\Pi - \Pi^*\varphi)\,dx.$$

### 2.1 Unprojected UV Cascade vs. Finite-Lattice Saturation

In Fourier space, $H_{\text{RS}}^0 = \sum_k \big(|\hat\Pi_k|^2 + (m^2 - k^2)|\hat\varphi_k|^2\big)$. Suppose initial data $(\varphi_0, \Pi_0)$ are supported strictly inside $|k| < m$ (e.g. $m = 2.5$ on $L_x = 2\pi$, seeding $k \in \{1, 2\}$). At $t = 0^+$, $|\varphi_0|^2\varphi_0$ populates $k \in \{3, 4, 5\} > m$. Driven modes $|k| > m$ obey $\ddot{\hat\varphi}_k - (k^2 - m^2)\hat\varphi_k = -\lambda\widehat{(|\varphi|^2\varphi)}_k$ and grow exponentially at rate $\gamma_k = \sqrt{k^2 - m^2}$, cascading iteratively to all higher harmonics.

Notice an instructive subtlety distinguishing $\lambda > 0$ from $\lambda < 0$:
- For $\lambda < 0$, both $-|\partial_x\varphi|^2$ and $\frac{\lambda}{2}|\varphi|^4$ have negative sign in $H_{\text{RS}}$, producing finite-time blowup $\|\varphi(t)\|_{L^\infty} \to \infty$ even on a coarse grid or inside $|k| \le \Lambda$.
- For $\lambda > 0$ on a **finite** collocation grid $N_x$, each mode $k$ sees an inverted-double-well potential $-\frac{1}{2}(k^2 - m^2)|\hat\varphi_k|^2 + \frac{\lambda}{4}|\varphi|^4$, so exponential growth saturates into violent Nyquist-scale lattice turbulence at amplitude $|\varphi| \sim k_{\text{Nyquist}}/\sqrt{\lambda}$—diverging in $H^1$ and $L^\infty$ as $N_x \to \infty$ (verified in `test_scalar_unprojected_blowup_vs_projected_coercivity`: doubling $N_x = 64 \to 128$ amplifies peak super-band $L^2$ energy by $>1.5\times$ from machine zero).

### 2.2 Global Well-Posedness of Defocusing Band-Projected Bosons ($\Lambda < m$, $\lambda \ge 0$)

Let $P_{\le\Lambda}$ be the orthogonal Fourier projector onto $|k| \le \Lambda < m$, and restrict $\mathcal{L}_{\text{RS}}$ to $PW_\Lambda$:
$$\partial_t^2 \varphi + \partial_x^2 \varphi + m^2 \varphi + \lambda P_{\le\Lambda}\big(|\varphi|^2\varphi\big) = 0, \qquad \varphi(t) \in PW_\Lambda.$$

**Theorem 2.1 (Global Paley–Wiener Bosonic Flow).** *For any $0 < \Lambda < m$ and $\lambda \ge 0$, on either $S^1_{L_x}$ or $\mathbb{R}$, the projected Cauchy problem is globally well-posed in $PW_\Lambda \times PW_\Lambda$.*

*Proof.* On $PW_\Lambda$, Plancherel gives $\int (m^2|\varphi|^2 - |\partial_x\varphi|^2)\,dx = \int_{-\Lambda}^\Lambda (m^2 - k^2)|\hat\varphi(k)|^2\,\frac{dk}{2\pi} \ge (m^2 - \Lambda^2)\|\varphi\|_{L^2}^2$. By Bernstein's inequality on $\mathbb{R}$ (or Cauchy–Schwarz on $S^1_{L_x}$), $\|\varphi\|_{L^\infty} \le C_\Lambda \|\varphi\|_{L^2}$, so $F(\varphi) = P_{\le\Lambda}(|\varphi|^2\varphi)$ is locally Lipschitz on $PW_\Lambda$, giving local Picard existence and uniqueness. Along smooth solutions, $\frac{d}{dt}H_{\text{RS}}(\varphi, \Pi) = 0$ and $\lambda \ge 0$ enforce
$$\|\Pi(t)\|_{L^2}^2 + (m^2 - \Lambda^2)\|\varphi(t)\|_{L^2}^2 \le H_{\text{RS}}(\varphi_0, \Pi_0) < \infty,$$
precluding finite-time blowup and extending the solution to all $t \in (-\infty, \infty)$. $\square$

---

## 3. Coupled 1+1D Riemannian Dirac–Proca (`07/QMExtra.html#CEM`)

In 1+1D $(t, x)$ with metric $\delta_{\mu\nu} = \operatorname{diag}(1, 1)$, Egan's Hermitian Clifford generators reduce to
$$\gamma^t = \sigma_z = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \qquad \gamma^x = \sigma_x = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad \alpha^x := \gamma^t\gamma^x = i\sigma_y = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} = -(\alpha^x)^\dagger.$$
With $\psi = P_{\le\Lambda_\psi}\psi$ and $A_\mu = P_{\le\Lambda_A} A_\mu$, Egan's RQED Lagrangian (`07/QMExtra.html#CEM`) is
$$\mathcal{L}_{\text{RQED}} = \psi^\dagger(i\gamma^t\partial_t\psi + i\gamma^x\partial_x\psi - m\psi) + \tfrac{1}{2}(\partial_t A_x - \partial_x A_t)^2 - \tfrac{1}{2}m_{\text{ph}}^2(A_t^2 + A_x^2) - A_t P_{\le\Lambda_A} j^t - A_x P_{\le\Lambda_A} j^x,$$
where $j^t = e\psi^\dagger\sigma_z\psi$ and $j^x = e\psi^\dagger\sigma_x\psi$.

### 3.1 Canonical Phase Space and the Band-Edge Proca Singularity

Because $\partial_t A_t$ does not appear in $\mathcal{L}_{\text{RQED}}$, define the canonical electric momentum $E_x := \partial\mathcal{L}_{\text{RQED}}/\partial(\partial_t A_x) = \partial_t A_x - \partial_x A_t$. Varying $A_t$ yields the algebraic Gauss–Proca constraint
$$A_t = \frac{\partial_x E_x - P_{\le\Lambda_A} j^t}{m_{\text{ph}}^2},$$
and canonical evolution
$$\partial_t A_x = E_x + \partial_x A_t, \qquad \partial_t E_x = -m_{\text{ph}}^2 A_x - P_{\le\Lambda_A} j^x,$$
$$i\partial_t\psi = (-i\alpha^x\partial_x + m\gamma^t)\psi + e\gamma^t P_{\le\Lambda_\psi}\big((A_t\gamma^t + A_x\gamma^x)\psi\big).$$

Performing the Legendre transform $\int (i\psi^\dagger\gamma^t\dot\psi + E_x\dot A_x - \mathcal{L}_{\text{RQED}})\,dx$ yields the **exact conserved Noether energy** (conserved both with and without sharp band cutoffs, verified to $10^{-10}$ in `test_dirac_proca_band_projection_continuity_anomaly_and_conservation`):
$$E_{\text{tot}} = \int \psi^\dagger(-i\gamma^x\partial_x + m I_2)\psi\,dx + \int \left[\frac{1}{2}E_x^2 - \frac{(\partial_x E_x - P_{\le\Lambda_A} j^t)^2}{2m_{\text{ph}}^2} + \frac{1}{2}m_{\text{ph}}^2 A_x^2 + A_x P_{\le\Lambda_A} j^x\right]dx.$$

Notice the minus sign on $-\frac{(\partial_x E_x - P_{\le\Lambda_A} j^t)^2}{2m_{\text{ph}}^2}$! For sourceless photons ($j^\mu = 0$),
$$H_{\text{RP}}^{\text{free}} = \frac{1}{2}\sum_k \left[\left(1 - \frac{k^2}{m_{\text{ph}}^2}\right)|\hat E_{x,k}|^2 + m_{\text{ph}}^2|\hat A_{x,k}|^2\right], \qquad \dot{\hat A}_{x,k} = \left(1 - \frac{k^2}{m_{\text{ph}}^2}\right)\hat E_{x,k}.$$
At $|k| = m_{\text{ph}}$, the Legendre map $(A_x, E_x) \mapsto (A_x, \dot A_x)$ becomes singular; for $|k| > m_{\text{ph}}$, the electric kinetic energy is negative definite.

### 3.2 Failure Mode I: Exact Fourier Commutator Anomaly for Local Current Conservation

Writing $M(x) := A_t(x)\gamma^t + A_x(x)\gamma^x = M(x)^\dagger$, differentiating $j^t = e\psi^\dagger\gamma^t\psi$ along the projected Dirac equation gives the pointwise identity
$$\partial_t j^t + \partial_x j^x = 2 e^2 \operatorname{Im}\!\Big(\psi^\dagger P_{\le\Lambda_\psi}(M\psi)\Big) = -i e^2\Big(\psi^\dagger P_{\le\Lambda_\psi}(M\psi) - \big(P_{\le\Lambda_\psi}(M\psi)\big)^\dagger \psi\Big).$$
Expanding in spatial Fourier modes for $\psi \in PW_{\Lambda_\psi}$ yields the exact anomaly spectrum:
$$\widehat{(\partial_\mu j^\mu)}_q = -i e^2 \sum_{|k|\le\Lambda_\psi,\,|k'|\le\Lambda_\psi} \Big(\mathbf{1}_{|k+q|\le\Lambda_\psi} - \mathbf{1}_{|k'-q|\le\Lambda_\psi}\Big)\hat\psi_k^\dagger \hat M_{k+q-k'}\hat\psi_{k'}.$$

- At $q = 0$, $\mathbf{1}_{|k|\le\Lambda_\psi} - \mathbf{1}_{|k'|\le\Lambda_\psi} = 1 - 1 = 0$, so total Krein charge $Q = \int \psi^\dagger\gamma^t\psi\,dx$ is conserved.
- For **every nonzero wavenumber $q \neq 0$** (including in-band photon wavenumbers $|q| \le \Lambda_A$), whenever an in-band photon mode $k_A = k + q - k'$ scatters an in-band fermion across the cutoff boundary $|k + q| > \Lambda_\psi$ while $|k' - q| \le \Lambda_\psi$, $\widehat{(\partial_\mu j^\mu)}_q \neq 0$.
- Taking $\partial_\nu$ of the projected Proca equation gives
  $$\partial_t A_t + \partial_x A_x = -\frac{1}{m_{\text{ph}}^2}P_{\le\Lambda_A}(\partial_t j^t + \partial_x j^x) \neq 0,$$
  proving that $\partial_\mu A^\mu = 0$ cannot be maintained under sharp spatial band projection and separating the Euler–Lagrange Proca equation from Egan's Helmholtz equation in `07/QMExtra.html#CEM`.

### 3.3 Failure Mode II: Sub-Threshold $SU(1,1)$ Parametric Pair-Instability

For a single spatial mode $|k| < m$ in a spatially homogeneous oscillating gauge potential $A_x(t) = A_0\cos(\Omega t)$ ($A_t = 0$), the Dirac generator
$$H_k(t) = -(k + e A_0\cos(\Omega t))\alpha^x + m\gamma^t$$
satisfies $\sigma_z H_k(t)^\dagger \sigma_z = H_k(t)$ and $\operatorname{tr} H_k(t) = 0$, so $-i H_k(t) \in \mathfrak{su}(1,1)$ and the propagator $U(t) \in SU(1,1)$ preserves $\psi_k^\dagger\sigma_z\psi_k$ rather than $\|\psi_k\|^2$. Choosing $k \in (0, m)$ close enough to $m$ so that
$$\Omega_{\text{res}} = 2\sqrt{m^2 - k^2} < m_{\text{ph}},$$
**both** the fermion mode ($|k| < m$) and the photon mode ($\Omega_{\text{res}} < m_{\text{ph}}$) lie strictly inside their open propagating bands, yet the one-period monodromy $U(T) \in SU(1,1)$ is hyperbolic ($|\operatorname{tr} U(T)| > 2$), driving exponential $L^2$ spinor growth $\|\psi_k(nT)\| \sim e^{n\mu T}$ ($\mu = \frac{1}{T}\operatorname{arccosh}(\tfrac{1}{2}|\operatorname{tr} U(T)|) > 0$).

### 3.4 Failure Mode III: Universal $(t_* - t)^{-4}$ Finite-Time Blowup at $k = 0$

Consider spatially uniform states ($k = 0$), which lie inside $PW_\Lambda$ for **every** cutoff $\Lambda \ge 0$ and satisfy $\partial_x \equiv 0$. In the neutral Krein-charge sector $Q = |\psi_1|^2 - |\psi_2|^2 = 0$ with $A_t = 0$ (so $\partial_\mu A^\mu \equiv 0$ identically), define the real $SU(1,1)$ Stokes variables
$$N = |\psi_1|^2 + |\psi_2|^2 \ge 0, \qquad J = \psi^\dagger\sigma_x\psi = 2\operatorname{Re}(\psi_1^*\psi_2), \qquad K = \psi^\dagger\sigma_y\psi = 2\operatorname{Im}(\psi_1^*\psi_2).$$
They satisfy the Casimir identity $N^2 - J^2 - K^2 = Q^2 = 0$ and the exact closed 4-ODE system
$$\dot N = 2 e A_x K, \qquad \dot J = -2 m K, \qquad \dot K = 2 m J + 2 e A_x N, \qquad \ddot A_x = -m_{\text{ph}}^2 A_x - e J,$$
with conserved energy
$$E_{\text{tot}} = \tfrac{1}{2}\dot A_x^2 + \tfrac{1}{2}m_{\text{ph}}^2 A_x^2 + m N + e A_x J = E_0.$$

**Theorem 3.1 (Small-Data Saddle Well, Unboundedness Below, and Finite-Time Blowup for Classical Commuting Spinors; small-data trapping and Volterra blowup comparison due to GPT-6.2 Astra, `reviews/wave1-astra-orthogonal.md`).**
1. *Local Cauchy well-posedness and small-data coercive trapping ($\Lambda < \min(m, m_{\text{ph}})$, GPT-6.2 Astra):* On $PW_{\Lambda_\psi} \times PW_{\Lambda_A}$ with $\Lambda_\psi < m$ and $\Lambda_A < m_{\text{ph}}$, the projected system is locally Lipschitz on $L^2$ (hence locally well-posed by Picard), and the quadratic part of $E_{\text{tot}}$ satisfies
   $$E_{\text{tot}}^{(2)} \ge (m - \Lambda_\psi)\|\psi\|_{L^2}^2 + \tfrac{1}{2}\big(1 - \Lambda_A^2/m_{\text{ph}}^2\big)\|E_x\|_{L^2}^2 + \tfrac{1}{2}m_{\text{ph}}^2\|A_x\|_{L^2}^2,$$
   while the cubic/quartic interaction terms are $O(\|(\psi, A_x, E_x)\|_{L^2}^3 + \|\psi\|_{L^2}^4)$ by Bernstein's inequality, trapping sufficiently small-norm initial data globally in time. At $k = 0$, completing the square in $A_x$ gives the exact lower envelope $E_{\text{tot}} \ge m N - \frac{e^2}{2 m_{\text{ph}}^2} N^2$, with saddle barrier $E_{\text{crit}} = \frac{m^2 m_{\text{ph}}^2}{2 e^2}$ at $N_{\text{crit}} = \frac{m m_{\text{ph}}^2}{e^2}$: every trajectory with $N(0) < N_{\text{crit}}$ and $E_0 < E_{\text{crit}}$ satisfies $N(t) < N_{\text{crit}}$ for all $t \in \mathbb{R}$ (`diracProcaK0_small_data_trapped` in `lean/Orthogonal/Dirac.lean`).
2. *Unboundedness below for large data:* For any $m > 0, m_{\text{ph}} > 0, e \neq 0$, $E_{\text{tot}}$ is unbounded below on the neutral manifold $\{Q = 0\}$: setting $\psi_1 = r$, $\psi_2 = \pm r$ ($Q = 0, N = 2r^2, J = \pm 2r^2$), $\dot A_x = 0$, and $A_x = -e J / m_{\text{ph}}^2$ gives
   $$E_{\text{tot}} = 2 m r^2 - \frac{2 e^2}{m_{\text{ph}}^2} r^4 \to -\infty \quad (r \to \infty).$$
3. *Rigorous finite-time blowup via Volterra comparison (GPT-6.2 Astra, `reviews/wave1-astra-orthogonal.md`):* More generally, for $\psi(x, t) = e^{-i k x} w(t)$ ($|k| \le \Lambda$) with spatially homogeneous $a(t) := A_x(t)$ and $Z := w^\dagger\sigma_z w = 0$ ($b = A_t = 0$), differentiating $\ddot a + m_{\text{ph}}^2 a = -e J$ along $\dot J = -2m K$ yields the third-order equation
   $$a''' + m_{\text{ph}}^2 a' = 2 e m K, \qquad \dot K = 2 m J + 2(e a - k)N.$$
   Take $e, m, m_{\text{ph}} > 0$. Whenever $K > 0$ and $e a \ge 2(|k| + m)$, $|J| \le N$ and $K \le N$ imply $\dot K \ge 2(e a - |k| - m)N \ge e a K$. Fix $0 < T < \frac{\pi}{2 m_{\text{ph}}}$ and constants $C, D > 0$ satisfying
   $$e C > 4, \qquad \frac{e C}{T} > 2(|k| + m), \qquad 2 e m D > C(6 + m_{\text{ph}}^2 T^2)$$
   (e.g. $e = m = m_{\text{ph}} = 1, T = \tfrac{1}{2}, C = 5, D = 20$, giving $a(0) = 10, \dot a(0) = 20, \ddot a(0) = 80, J(0) = -90, K(0) = 320$, valid for both $k = 0$ and $k = \tfrac{1}{2}$), and set $a_*(t) = C/(T - t)$, $k_*(t) = D/(T - t)^4$ on $[0, T)$ with matching initial data $a^{(j)}(0) = a_*^{(j)}(0)$ ($j = 0, 1, 2$, fixed legitimately via $J(0) = -(\ddot a(0) + m_{\text{ph}}^2 a(0))/e$) and $K(0) = k_*(0)$. Because the causal Green kernel of $\frac{d^3}{dt^3} + m_{\text{ph}}^2\frac{d}{dt}$ with zero initial data is
   $$G(s) = \frac{1 - \cos(m_{\text{ph}} s)}{m_{\text{ph}}^2} \ge 0 \qquad (s \ge 0)$$
   and strictly positive on $(0, T]$, while $a_*''' + m_{\text{ph}}^2 a_*' = \frac{C(6 + m_{\text{ph}}^2(T - t)^2)}{(T - t)^4} < 2 e m k_*$ and $\dot k_* = \frac{4 D}{(T - t)^5} < \frac{e C}{T - t} k_* = e a_* k_*$, the strict comparison inequalities $a(t) > a_*(t)$ and $K(t) > k_*(t)$ cannot have a first crossing on $(0, \min(T, t_*))$. By ODE continuation, maximal existence time satisfies $t_* \le T < \infty$. (The same comparison extends to a projected two-mode standing wave $\psi = e^{-ikx}w_+ + e^{ikx}w_-$ with $\Lambda/2 < k \le \Lambda$ and genuinely spatially varying current $j^x(x, 0) = e J(0)(1 + \cos 2kx)$; see `reviews/wave1-astra-orthogonal.md`.)
4. *Leading $(t_* - t)^{-4}$ blowup asymptotics:* As $\tau := t_* - t \to 0^+$, the blowup profile balances at leading order (independent of $m_{\text{ph}}$) as
   $$A_x(t) = \frac{2}{e\tau} + O(\tau), \quad N(t) = \frac{6}{m e^2 \tau^4} + O(\tau^{-2}), \quad K(t) = \frac{6}{m e^2 \tau^4} + O(\tau^{-2}), \quad J(t) = -\frac{4}{e^2 \tau^3} + O(\tau^{-1}).$$

*Verification of leading and subleading balances:*
- $\dot N \sim \frac{24}{m e^2 \tau^5} = 2 e \left(\frac{2}{e\tau}\right)\left(\frac{6}{m e^2 \tau^4}\right) = 2 e A_x K$.
- $\dot J \sim -\frac{12}{e^2\tau^4} = -2 m \left(\frac{6}{m e^2\tau^4}\right) = -2 m K$.
- $\ddot A_x \sim \frac{4}{e\tau^3} = -e\left(-\frac{4}{e^2\tau^3}\right) = -e J$ (with $-m_{\text{ph}}^2 A_x = O(\tau^{-1})$ subleading).
- Casimir & difference balance: $N - K = \frac{J^2}{N + K} \sim \frac{16/e^4 \cdot \tau^{-6}}{12/(m e^2)\cdot\tau^{-4}} = \frac{4m}{3e^2}\tau^{-2}$, giving $\frac{d}{dt}(N - K) + 2e A_x(N - K) \sim (2 + 4)\frac{4m}{3e^2}\tau^{-3} = \frac{8m}{e^2}\tau^{-3} = -2m J$.
- Leading $\tau^{-4}$ energy pole cancels identically:
  $$\tfrac{1}{2}\dot A_x^2 + m N + e A_x J \sim \left(+\frac{2}{e^2} + \frac{6}{e^2} - \frac{8}{e^2}\right)\tau^{-4} = 0.$$

Numerically (`evolve_dirac_proca_k0`, `DOP853` with `rtol=1e-12`), starting from smooth neutral initial data $\psi(0) = (1, -0.8 - 0.6i)$, $A_x(0) = 1.5$, $\dot A_x(0) = 0.5$ ($Q = 0$, $E_0 = +0.85$, $m = m_{\text{ph}} = e = 1$), $A_x(t)$ reaches $150$ at $t = 2.89923$ (extrapolated $t_* \approx 2.9126$) with $N \approx 3.16 \times 10^8$, matching the leading asymptotic ratios $N / N_{\text{asymp}} = 1.0012$ and $J / J_{\text{asymp}} = 1.0008$ while conserving $E_{\text{tot}}$ and $Q$ to $10^{-12}$ relative precision.

**Distinction between local well-posedness and global continuation:** *At fixed cutoff on $S^1_{L_x}$, projected classical Dirac–Proca is locally Cauchy well-posed (unlike the unprojected PDE, which is Hadamard ill-posed); what fails above $E_{\text{crit}}$ is **global-in-time** continuation for commuting $\mathbb{C}^2$ spinors, even in the $k = 0$ sector.*

---

## 4. Global Euclidean Boundary-Value Formulation on $T^2$

In Egan's *Orthogonal* (`04/EMExtra.html#BC`–`#OCURR`), compactifying spacetime to a boundaryless Riemannian torus ($T^4$ in the novels, studied here first in 2D on $T^2 = (\mathbb{R}/L_x\mathbb{Z}) \times (\mathbb{R}/L_t\mathbb{Z})$) is the fundamental physical setting rather than an ad-hoc regularisation:

1. **Self-adjointness and ellipticity of $D_A$ on $L^2(T^2; \mathbb{C}^2)$:** Under periodic ($\eta_t = 0$) or thermal/Matsubara antiperiodic ($\eta_t = \frac{1}{2}$, $\psi(x, t + L_t) = -\psi(x, t)$) boundary conditions, $i\partial_t$ and $i\partial_x$ are self-adjoint on $L^2(T^2)$ and $\gamma^t, \gamma^x$ are Hermitian, so
   $$D_A = i\gamma^t D_t + i\gamma^x \partial_x - m I_2 - e(A_t\gamma^t + A_x\gamma^x)$$
   satisfies $D_A^\dagger = D_A$ for *every* real vector field $A_\mu(x, t)$ and has invertible principal symbol $\sigma_1(D_A)(k)^2 = (k_x^2 + k_t^2)I_2$ for all $(k_x, k_t) \neq (0, 0)$.
2. **Invertibility of 2D Proca symbol away from $K_2$:** In 2D Fourier space $(k_x, k_t)$, the Proca operator $\mathcal{P}(A)^\nu = \partial_\mu F^{\nu\mu} - m_{\text{ph}}^2 A^\nu$ has $2\times 2$ symbol
   $$\widehat{\mathcal{P}}(k_x, k_t) = \begin{pmatrix} k_x^2 - m_{\text{ph}}^2 & -k_x k_t \\ -k_x k_t & k_t^2 - m_{\text{ph}}^2 \end{pmatrix}, \qquad \det \widehat{\mathcal{P}}(k_x, k_t) = -m_{\text{ph}}^2(k_x^2 + k_t^2 - m_{\text{ph}}^2).$$
   Notice that $\det\widehat{\mathcal{P}} \neq 0$ for every lattice mode iff $(k_x, k_t) \notin K_{2,A} := \{k : k_x^2 + k_t^2 = m_{\text{ph}}^2\}$ (assuming $m_{\text{ph}} > 0$). Although longitudinal modes carry zeroth-order multiplier $-m_{\text{ph}}^2$ (losing two derivatives for non-conserved sources), for sourceless Dirac solutions $D_A\psi = 0$ exact $U(1)$ symmetry gives $\partial_\nu(\psi^\dagger\gamma^\nu\psi) = 0$ pointwise on $T^2$, automatically enforcing $\partial_\mu A^\mu = 0$ and full second-order elliptic regularity $A_\mu \in C^\infty(T^2)$.
3. **Non-resonant existence vs. resonant Fredholm bifurcation:**
   - *Generic non-resonant $T^2$ ($K_{2,A} = K_{2,\psi} = \emptyset$):* Both free operators are boundedly invertible; preconditioned Jacobian-Free Newton–Krylov (`solve_nonlinear_scalar_t2`, `solve_coupled_dirac_proca_t2` on $24\times 24$ and $32\times 32$ `float64` grids) converges in 4–6 Newton steps to $\|R\|_{L^\infty} < 10^{-12}$. Localised sources at $(x_0, t_0)$ generate smooth evanescent near-fields with time-symmetric forward/backward decay $|\varphi(x_0, t_0 - \Delta t)| = |\varphi(x_0, t_0 + \Delta t)| \propto e^{-m|\Delta t|}$.
   - *Diophantine resonant $T^2$ ($K_2 \neq \emptyset$, corresponding to Egan's `04/EMExtra.html#FTOR` where free propagating waves exist):* Linearised operators are Fredholm of index $0$ with finite-dimensional kernel $\ker L \cong \mathbb{C}^{|K_2|}$. External sources violating $\hat S|_{K_2} = 0$ have no solution at $\lambda = 0$, while nonlinear self-interactions induce a finite-dimensional Lyapunov–Schmidt bifurcation problem on $K_2$—whose solution manifold, multiplicity, and capacity to host regions with a local thermodynamic arrow of time are open global questions.
