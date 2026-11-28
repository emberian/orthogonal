# Interacting Riemannian Field Evolution vs. Global Elliptic Boundary-Value Formulation (1+1D and 3+1D)

This note resolves the central mathematical-physics question posed in `README.md` and `START.md`:

> *In `03/Waves.html` the Riemannian scalar wave equation is elliptic (all second derivatives the same sign, plus a mass term), so plane waves have real frequency only for wavenumber $|\mathbf{k}| \le \omega_m$ and the initial-value problem is ill-posed above it. In `07/QMExtra.html` Egan quantises the free field on that band-limited ball and sets nonlinear evolution aside. When two in-band modes interact through a bilinear current, their sum can leave the ball. Does the interacting theory have a well-posed band-projected evolution, or does it exist only as a four-dimensional boundary-value problem? Start in 1+1 dimensions.*

All computational solvers and refutation tests referenced below live in `orthogonal/riemannian_1d.py` and `tests/test_riemannian_1d.py`.

---

## 1. Summary Verdict

The answer splits sharply between **defocusing bosonic self-interactions** and **Egan's coupled Riemannian QED / Dirac–Proca theory** (`07/QMExtra.html#CEM`):

1. **Unprojected Cauchy evolution on $S^1_{L_x} \times \mathbb{R}_t$ or $\mathbb{R}_x \times \mathbb{R}_t$ is Hadamard ill-posed for both.** Nonlinear products of strictly in-band initial modes ($|k| < \omega_m$) immediately populate super-band modes ($|k| > \omega_m$), which grow exponentially at rate $\gamma(k) = \sqrt{k^2 - \omega_m^2} \sim |k|$.
2. **Sharp spatial band-projection $P_{\le \Lambda}$ ($\Lambda < m$) rescues global Cauchy evolution *only* for a defocusing bosonic scalar field—and only by sacrificing Egan's short-range $1/r$ atomic potential.** On the Paley–Wiener subspace $PW_\Lambda = \{\varphi \in L^2 : \operatorname{supp}\hat\varphi \subset [-\Lambda, \Lambda]\}$ with $\Lambda < m$, the free Riemannian Klein–Gordon Hamiltonian $H_{\text{RS}}^0 = \sum_{|k|\le\Lambda}\big(|\hat\Pi_k|^2 + (m^2 - k^2)|\hat\varphi_k|^2\big)$ is strictly coercive; adding $+\frac{\lambda}{2}\int |P_{\le\Lambda}\varphi|^4\,dx$ ($\lambda \ge 0$) yields a globally well-posed Hamiltonian flow on $PW_\Lambda \times PW_\Lambda$. However, projecting the electromagnetic potential onto $|\mathbf{k}| \le \Lambda_A < m_{\text{ph}}$ removes the off-shell UV modes responsible for the short-range Coulomb singularity $\varphi(r) = -\frac{q}{4\pi r}\cos(m_{\text{ph}} r)$ (`04/EMExtra.html#GF`, `07/QM.html#ATOMS`), smoothing electrostatic wells at scale $\lambda_{\min} = 2\pi/\Lambda_A$.
3. **Coupled Riemannian Dirac–Proca (`07/QMExtra.html#CEM`) has *no* globally well-posed Cauchy evolution—even under an arbitrary spatial band cutoff $P_{\le\Lambda}$—for four independent structural reasons:**
   - **Local continuity anomaly and longitudinal Proca excitation ($q \neq 0$):** Sharp projection $P_{\le\Lambda_\psi}$ breaks local $U(1)$ gauge covariance, producing a nonzero local current divergence $\partial_t j^t + \partial_x j^x \neq 0$ at nonzero wavenumbers and driving $\partial_\mu A^\mu = -\frac{1}{m_{\text{ph}}^2}P_{\le\Lambda_A}(\partial_\mu j^\mu) \neq 0$, so Egan's printed Helmholtz-vector equation in `07/QMExtra.html#CEM` diverges from the Euler–Lagrange equation of his own Lagrangian.
   - **Degeneracy and sign-flip of the canonical Proca constraint at $|k| = m_{\text{ph}}$:** Eliminating the non-dynamical temporal component $A_t$ gives free canonical photon Hamiltonian $\frac{1}{2}\sum_k \big[(1 - k^2/m_{\text{ph}}^2)|\hat E_{x,k}|^2 + m_{\text{ph}}^2|\hat A_{x,k}|^2\big]$, whose kinetic coefficient vanishes at $|k| = m_{\text{ph}}$ and turns negative above it.
   - **Sub-threshold $SU(1,1)$ Floquet pair-instability inside the open band:** Because $\alpha^x = \gamma^t\gamma^x$ is skew-Hermitian, an in-band fermion mode $|k| < m$ coupled to an in-band oscillating photon frequency $\Omega = 2\sqrt{m^2 - k^2} < m_{\text{ph}}$ has monodromy $U(T) \in SU(1,1)$ with $|\operatorname{tr} U(T)| > 2$, amplifying $\|\psi_k\|_{L^2}$ exponentially while preserving the indefinite Krein charge $\psi_k^\dagger\gamma^t\psi_k$.
   - **Zero-wavenumber ($k = 0$) universal finite-time blowup:** Even for spatially uniform fields ($k = 0$, fixed by *every* spatial band projector $P_{\le\Lambda}$ for every $\Lambda \ge 0$, with $A_t = 0$ and $\partial_\mu A^\mu = 0$ identically), the conserved Dirac–Proca energy is unbounded below in the neutral sector $Q = 0$, and smooth initial data blow up in finite time $t_* < \infty$ with exact universal asymptotics
     $$A_x(t) \sim \frac{2}{e(t_* - t)}, \qquad |\psi(t)|^2 \sim \frac{6}{m e^2(t_* - t)^4}, \qquad j^x(t) \sim -\frac{4}{e(t_* - t)^3}.$$
4. **As a global Euclidean boundary-value problem on the compact torus $T^2 = S^1_{L_x} \times S^1_{L_t}$ (or $T^4$ / $S^4$, matching Egan's `04/EMExtra.html#BC`–`#OCURR`), the coupled theory *is* elliptic and locally well-posed away from resonances:**
   - Multiplying by $\gamma^t$ to form a Cauchy generator $H$ broke Hermiticity; kept in global 2D/4D form on $L^2(T^d)$, the Riemannian Dirac operator $D_A = i\gamma^\mu D_\mu - m - e\gamma^\mu A_\mu$ is **formally self-adjoint** ($D_A^\dagger = D_A$) and **first-order elliptic** ($\sigma_1(D_A)(k)^2 = |k|^2 I$).
   - Away from the finite Diophantine resonance shells $K_d = \{k : |k|^2 = m_{\text{ph}}^2 \text{ or } m^2\}$, the coupled Dirac–Proca and nonlinear scalar BVPs admit locally unique smooth solutions via the Implicit Function Theorem on $H^s(T^d)$ ($s > d/2$), retaining off-shell evanescent near-fields ($|k| > m_{\text{ph}}$) at the price of **symmetric acausal temporal precursors** forward and backward in $t$. On resonant tori ($K_d \neq \emptyset$), solvability reduces to a finite-dimensional Lyapunov–Schmidt / Fredholm orthogonality condition on $K_d$.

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

**Theorem 3.1 (Small-Data Saddle Well, Unboundedness Below, and Universal $k = 0$ Blowup).**
1. *Small-data coercive trapping ($\Lambda < \min(m, m_{\text{ph}})$):* On $PW_{\Lambda_\psi} \times PW_{\Lambda_A}$ with $\Lambda_\psi < m$ and $\Lambda_A < m_{\text{ph}}$, the quadratic part of $E_{\text{tot}}$ satisfies
   $$E_{\text{tot}}^{(2)} \ge (m - \Lambda_\psi)\|\psi\|_{L^2}^2 + \tfrac{1}{2}\big(1 - \Lambda_A^2/m_{\text{ph}}^2\big)\|E_x\|_{L^2}^2 + \tfrac{1}{2}m_{\text{ph}}^2\|A_x\|_{L^2}^2,$$
   while the cubic/quartic interaction terms are $O(\|(\psi, A_x, E_x)\|_{L^2}^3 + \|\psi\|_{L^2}^4)$ by Bernstein's inequality, trapping sufficiently small-norm initial data globally in time. At $k = 0$, completing the square in $A_x$ gives the exact lower envelope $E_{\text{tot}} \ge m N - \frac{e^2}{2 m_{\text{ph}}^2} N^2$, with saddle barrier $E_{\text{crit}} = \frac{m^2 m_{\text{ph}}^2}{2 e^2}$ at $N_{\text{crit}} = \frac{m m_{\text{ph}}^2}{e^2}$: every trajectory with $N(0) < N_{\text{crit}}$ and $E_0 < E_{\text{crit}}$ satisfies $N(t) < N_{\text{crit}}$ for all $t \in \mathbb{R}$ (`diracProcaK0_small_data_trapped` in `lean/Orthogonal/Dirac.lean`).
2. *Unboundedness below for large data:* For any $m > 0, m_{\text{ph}} > 0, e \neq 0$, $E_{\text{tot}}$ is unbounded below on the neutral manifold $\{Q = 0\}$: setting $\psi_1 = r$, $\psi_2 = \pm r$ ($Q = 0, N = 2r^2, J = \pm 2r^2$), $\dot A_x = 0$, and $A_x = -e J / m_{\text{ph}}^2$ gives
   $$E_{\text{tot}} = 2 m r^2 - \frac{2 e^2}{m_{\text{ph}}^2} r^4 \to -\infty \quad (r \to \infty).$$
3. *Universal $(t_* - t)^{-4}$ blowup beyond the saddle:* Whenever $m > 0$ and $e \neq 0$, trajectories escaping over the saddle (including states with positive energy $0 < E_0 < E_{\text{crit}}$ initialised on the outer slope $N(0) > N_{\text{crit}}$) blow up in finite time as $\tau := t_* - t \to 0^+$ with universal leading-order asymptotics (independent of $m_{\text{ph}}$):
   $$A_x(t) = \frac{2}{e\tau} + O(\tau), \quad N(t) = \frac{6}{m e^2 \tau^4} + O(\tau^{-2}), \quad K(t) = \frac{6}{m e^2 \tau^4} + O(\tau^{-2}), \quad J(t) = -\frac{4}{e^2 \tau^3} + O(\tau^{-1}).$$

*Verification of leading and subleading balances:*
- $\dot N \sim \frac{24}{m e^2 \tau^5} = 2 e \left(\frac{2}{e\tau}\right)\left(\frac{6}{m e^2 \tau^4}\right) = 2 e A_x K$.
- $\dot J \sim -\frac{12}{e^2\tau^4} = -2 m \left(\frac{6}{m e^2\tau^4}\right) = -2 m K$.
- $\ddot A_x \sim \frac{4}{e\tau^3} = -e\left(-\frac{4}{e^2\tau^3}\right) = -e J$ (with $-m_{\text{ph}}^2 A_x = O(\tau^{-1})$ subleading).
- Casimir & difference balance: $N - K = \frac{J^2}{N + K} \sim \frac{16/e^4 \cdot \tau^{-6}}{12/(m e^2)\cdot\tau^{-4}} = \frac{4m}{3e^2}\tau^{-2}$, giving $\frac{d}{dt}(N - K) + 2e A_x(N - K) \sim (2 + 4)\frac{4m}{3e^2}\tau^{-3} = \frac{8m}{e^2}\tau^{-3} = -2m J$.
- Leading $\tau^{-4}$ energy pole cancels identically:
  $$\tfrac{1}{2}\dot A_x^2 + m N + e A_x J \sim \left(+\frac{2}{e^2} + \frac{6}{e^2} - \frac{8}{e^2}\right)\tau^{-4} = 0.$$

Numerically (`evolve_dirac_proca_k0`, `DOP853` with `rtol=1e-12`), starting from smooth neutral initial data $\psi(0) = (1, -0.8 - 0.6i)$, $A_x(0) = 1.5$, $\dot A_x(0) = 0.5$ ($Q = 0$, $E_0 = +0.85$, $m = m_{\text{ph}} = e = 1$), $A_x(t)$ reaches $150$ at $t = 2.89923$ (extrapolated $t_* \approx 2.9126$) with $N \approx 3.16 \times 10^8$, matching the universal ratios $N / N_{\text{asymp}} = 1.0012$ and $J / J_{\text{asymp}} = 1.0008$ while conserving $E_{\text{tot}}$ and $Q$ to $10^{-12}$ relative precision.

**Consequence:** *No spatial UV cutoff, lattice regularisation, or higher-derivative spatial smoothing can render coupled Riemannian Dirac–Proca Cauchy-well-posed, because the blowup occurs in the exact $k = 0$ spatially homogeneous sector.*

---

## 4. Global Euclidean Boundary-Value Formulation on $T^2$ (and $T^4$)

Replacing Cauchy evolution on $S^1_{L_x} \times \mathbb{R}_t$ by Egan's compact spacetime torus $T^2 = (\mathbb{R}/L_x\mathbb{Z}) \times (\mathbb{R}/L_t\mathbb{Z})$ (`04/EMExtra.html#BC`–`#OCURR`) transforms every structural pathology above:

1. **Self-adjointness and ellipticity of $D_A$ on $L^2(T^2; \mathbb{C}^2)$:** Under periodic ($\eta_t = 0$) or thermal/Matsubara antiperiodic ($\eta_t = \frac{1}{2}$, $\psi(x, t + L_t) = -\psi(x, t)$) boundary conditions, $i\partial_t$ and $i\partial_x$ are self-adjoint on $L^2(T^2)$ and $\gamma^t, \gamma^x$ are Hermitian, so
   $$D_A = i\gamma^t D_t + i\gamma^x \partial_x - m I_2 - e(A_t\gamma^t + A_x\gamma^x)$$
   satisfies $D_A^\dagger = D_A$ for *every* real vector field $A_\mu(x, t)$ and has invertible principal symbol $\sigma_1(D_A)(k)^2 = (k_x^2 + k_t^2)I_2$ for all $(k_x, k_t) \neq (0, 0)$.
2. **Invertibility of 2D Proca symbol away from $K_2$:** In 2D Fourier space $(k_x, k_t)$, the Proca operator $\mathcal{P}(A)^\nu = \partial_\mu F^{\nu\mu} - m_{\text{ph}}^2 A^\nu$ has $2\times 2$ symbol
   $$\widehat{\mathcal{P}}(k_x, k_t) = \begin{pmatrix} k_x^2 - m_{\text{ph}}^2 & -k_x k_t \\ -k_x k_t & k_t^2 - m_{\text{ph}}^2 \end{pmatrix}, \qquad \det \widehat{\mathcal{P}}(k_x, k_t) = -m_{\text{ph}}^2(k_x^2 + k_t^2 - m_{\text{ph}}^2).$$
   Notice that $\det\widehat{\mathcal{P}} \neq 0$ for every lattice mode iff $(k_x, k_t) \notin K_{2,A} := \{k : k_x^2 + k_t^2 = m_{\text{ph}}^2\}$ (assuming $m_{\text{ph}} > 0$). Although longitudinal modes carry zeroth-order multiplier $-m_{\text{ph}}^2$ (losing two derivatives for non-conserved sources), for sourceless Dirac solutions $D_A\psi = 0$ exact $U(1)$ symmetry gives $\partial_\nu(\psi^\dagger\gamma^\nu\psi) = 0$ pointwise on $T^2$, automatically enforcing $\partial_\mu A^\mu = 0$ and full second-order elliptic regularity $A_\mu \in C^\infty(T^2)$.
3. **Non-resonant existence vs. resonant Fredholm bifurcation:**
   - *Generic non-resonant $T^2$ ($K_{2,A} = K_{2,\psi} = \emptyset$):* Both free operators are boundedly invertible; preconditioned Jacobian-Free Newton–Krylov (`solve_nonlinear_scalar_t2`, `solve_coupled_dirac_proca_t2`) converges in 4–6 Newton steps to $\|R\|_{L^\infty} < 10^{-12}$. Localised sources at $(x_0, t_0)$ generate smooth evanescent near-fields and symmetric **acausal temporal precursors** $|\varphi(x_0, t_0 - \Delta t)| = |\varphi(x_0, t_0 + \Delta t)| \propto e^{-m|\Delta t|}$ before $t_0$.
   - *Diophantine resonant $T^2$ ($K_2 \neq \emptyset$, required by Egan in `04/EMExtra.html#FTOR` for free propagating waves to exist):* Linearised operators are Fredholm of index $0$ with finite-dimensional kernel $\ker L \cong \mathbb{C}^{|K_2|}$. External sources violating $\hat S|_{K_2} = 0$ have no solution at $\lambda = 0$, while nonlinear self-interactions induce a finite-dimensional Lyapunov–Schmidt mass/frequency shift on $K_2$ while keeping all off-shell bilinear sum/difference modes $k_1 \pm k_2 \notin K_2$ bounded via $(|k_1 \pm k_2|^2 - m_{\text{ph}}^2)^{-1}$.

---

## 5. Concrete Data Structures, Computational Costs, and Failure Modes

| Component (`orthogonal/riemannian_1d.py`) | Primary State Arrays | Memory Footprint | Cost per Step / Iteration | Failure Modes & Guards |
| :--- | :--- | :--- | :--- | :--- |
| `SpectralGrid1D` + `ScalarFieldState` | `phi, pi: complex128[N_x]`, `k: float64[N_x]`, `mask: bool[N_x]` | $49 N_x$ bytes | RK4 step: $8$ 1D FFTs ($O(N_x\log N_x)$) | Aliasing if $N_x \le 3\Lambda L_x/\pi$; unprojected Nyquist pile-up for $\lambda > 0$ or finite-time overflow for $\lambda < 0$ (caught by `blowup_threshold`). |
| `DiracProcaState1D` | `psi: complex128[2, N_x]`, `A_x, E_x: float64[N_x]` | $48 N_x$ bytes | RK4 step: $24$ 1D FFTs ($O(N_x\log N_x)$) | Local gauge anomaly $\partial_\mu j^\mu \neq 0$ under sharp cutoff; $SU(1,1)$ Floquet amplification; finite-time $(t_* - t)^{-4}$ blowup. |
| `evolve_dirac_proca_k0` | `y: float64[6]` (`Re/Im psi`, `A_x`, `dA_x`) | $48$ bytes | Adaptive `DOP853` ($O(1)$ per RHS, ~3,000 RHS evals to $A_x = 150$) | Step-size collapse $dt \to 0$ at physical pole $t_*$; guarded by terminal root event `A_threshold - abs(A_x)` + catastrophic-cancellation-aware relative error check. |
| `TorusGrid2D` + `solve_coupled_dirac_proca_t2` | Packed `v: float64[6 N_x N_t]` + `k` arrays | $80 N_x N_t$ bytes | GMRES matvec: $6$ 2D FFT pairs ($O(N_x N_t\log(N_x N_t))$) | Singular symbol on Diophantine shell $|k|^2 = m_{\text{ph}}^2$ or $|k|^2 = m^2$ (checked explicitly at setup); fold bifurcations at large coupling $e$. |
