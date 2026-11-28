# Primary-Source Audit of Egan's *Orthogonal* and *Dichronauts* Notes

This document records the complete primary-source verification required in `START.md`: checking the two reader-sourced claims in `README.md`, `START.md`, and `sources/` word-for-word and equation-for-equation against Greg Egan's published derivations on `gregegan.net`.

---

## 1. Primary Sources Read in Full

Every page listed below (together with the stylesheets `SiteStyle.css`, `EquationStyle.css`, `OrthogonalStyle.css`, and `DichronautsStyle.css`, which encode the `[Riemannian]` / `[Lorentzian]` / `[Common]` row classes `<tr class="r">`, `<tr class="l">`, `<tr class="s">` in comparison tables) was fetched from `https://www.gregegan.net/` and read in full on 2026-11-27:

### *Orthogonal* (`https://www.gregegan.net/ORTHOGONAL/`)

| Path | Title | Date on page | Raw HTML |
| :--- | :--- | :--- | ---: |
| `ORTHOGONAL.html` | *Orthogonal* (contents & overview) | 2010–2013 | 38,710 B |
| `00/PM.html` | *Plus, Minus: A Gentle Introduction to the Physics of Orthogonal* | 15 Sep 2010 | 29,271 B |
| `01/DualPythagorean.html` | *The Dual Pythagorean Theorem* | 6 Apr 2011 | 15,790 B |
| `01/DualPythagoreanExtra.html` | *The Dual Pythagorean Theorem [Extra]* (`#DV`) | 6 Apr 2011 | 18,564 B |
| `02/Motion.html` | *Geometry and Motion* (`#LR`, `#DP`, `#ACC`, `#EM`, `#CL`, `#COLL`) | 6 Apr 2011 | 41,845 B |
| `02/MotionExtra.html` | *Geometry and Motion [Extra]* (`#EC`, `#SYMM`, `#HL`) | 6 Apr 2011 | 40,148 B |
| `03/Waves.html` | *Geometry and Waves* (`#PW`, `#SW`, `#VW`) | 6 Apr 2011 | 34,545 B |
| `03/WavesExtra.html` | *Geometry and Waves [Extra]* ($SU(2)\times SU(2)$, $E(4)$ bundles, $so(4)$) | 6 Apr 2011 | 245,866 B |
| `04/EM.html` | *Riemannian Electromagnetism* (`#RL`, `#DS`, `#REM`, `#ES`, `#UE`) | 6 Apr 2011 | 47,451 B |
| `04/EMExtra.html` | *Riemannian Proca, Green's Functions, Curved Space, $T^4$ & $S^4$ BCs* | 6 Apr 2011 | 277,794 B |
| `05/Thermodynamics.html` | *Riemannian Thermodynamics* (`#TMP`) | 6 Apr 2011 | 26,024 B |
| `05/ThermodynamicsExtra.html` | *Riemannian Thermodynamics [Extra]* (`#BB`, `#PF`, `#IG`, `#IGFM`) | 6 Apr 2011 | 67,085 B |
| `06/GR.html` | *Riemannian General Relativity* (`#RS`, `#GW`, `#BB`) | 6 Apr 2011 | 14,603 B |
| `06/GRExtra.html` | *Riemannian General Relativity [Extra]* (`#RS`, `#COS`, `#GW`) | 6 Apr 2011 | 56,664 B |
| `07/QM.html` | *Riemannian Quantum Mechanics* (`#SOLIDS`, `#HO`, `#QSOLIDS`, `#ATOMS`, `#MM`) | 6 Apr 2011 | 52,522 B |
| `07/QMExtra.html` | *Riemannian Quantum Mechanics [Extra]* (`#DIRAC`, `#QSPIN`, `#CQS`, `#CQD`) | 6 Apr 2011 (rev. 2 Aug 2012) | 319,491 B |

### *Dichronauts* (`https://www.gregegan.net/DICHRONAUTS/`)

| Path | Title | Date on page | Raw HTML / JS |
| :--- | :--- | :--- | ---: |
| `DICHRONAUTS.html` | *Dichronauts* (contents & overview) | 2016–2017 | 13,325 B |
| `00/DPDM.html` | *Double Plus, Double Minus* (`#WST`, `#GEO`, `#LDC`, `#FUP`, `#SLP`) | 11 Dec 2016 | 30,633 B |
| `01/World.html` | *The World of Dichronauts* (`#GRAVITY`, `#SUN`, `#MIG`) | 11 Dec 2016 | 29,031 B |
| `01/WorldExtra.html` | *The World of Dichronauts [Extra]* (`#GRAVITY`, `#MIG`) | 11 Dec 2016 | 19,838 B |
| `02/Interactive.html` | *Interactive Dichronauts Space* (`#DETAILS`) | 11 Dec 2016 | 10,000 B |
| `../scripts/DichronautsInteractive.js` | WebGL / $SO^+(2,1)$ polyhedral rigid-contact physics engine (4,133 lines) | 2016 | 114,230 B |
| `03/Toppling.html` | *The Perils of Toppling* (`#PIVOTING`, `#SLIDING`, `#DISINTEGRATING`) | 11 Sep 2017 | 12,862 B |
| `03/TopplingExtra.html` | *The Perils of Toppling [Extra]* (`#PIVOTING`, `#SLIDING`, `#DISINTEGRATING`) | 11 Sep 2017 | 20,970 B |

---

## 2. Verification of Claim 1 (*Orthogonal*: Elliptic Waves, Quantisation, and Interacting Evolution)

### The Claim Under Audit

From `README.md`, `START.md`, `sources/03-carbon-sf.md`, and `sources/04-claude-sf-and-untouched.md`:

1. In `03/Waves.html`, Egan's Riemannian scalar wave equation is $(\partial_x^2 + \partial_y^2 + \partial_z^2 + \partial_t^2 + \omega_m^2)A = 0$, an elliptic 4D Helmholtz PDE.
2. Plane waves have real frequency $\omega = \pm\sqrt{\omega_m^2 - |\mathbf{k}|^2}$ only inside the wavenumber ball $|\mathbf{k}| \le \omega_m$ (with group velocity $v_g = |\mathbf{k}|/\sqrt{\omega_m^2 - |\mathbf{k}|^2} \to \infty$ as $|\mathbf{k}| \to \omega_m^-$), and imaginary frequency $\pm i\sqrt{|\mathbf{k}|^2 - \omega_m^2}$ for $|\mathbf{k}| > \omega_m$, making the initial-value Cauchy problem exponentially Hadamard ill-posed above $\omega_m$.
3. In `02/MotionExtra.html` (`#HL`), the free-particle Hamiltonian requires conjugate momentum $p_H = -p$ with $H = \sqrt{m^2 - p_H^2}$.
4. In `07/QMExtra.html`, Egan canonically quantises the free field on that band-limited ball/sphere, constructs $SO(4)$ spinor intertwiners (`T_8`, `T_10`, etc.) for single QED vertices, and sets nonlinear time evolution aside—leaving open what happens when bilinear Dirac currents $\bar\psi\gamma^\mu\psi$ carry two in-band modes out of the ball.
5. Also in `sources/04-claude-sf-and-untouched.md`: *"thermodynamics (where temperature can be negative and energy is unbounded below)"*.

### What Is Confirmed Against Egan's Text

- **Elliptic Helmholtz wave equation (`03/Waves.html#SW`, `04/EMExtra.html#TCD`):** Confirmed verbatim. Egan writes the **Riemannian Scalar Wave (RSW)** equation as
  $$\partial_x^2 A + \partial_y^2 A + \partial_z^2 A + \partial_t^2 A + \omega_m^2 A = 0$$
  (`03/Waves.html#SW`, naming it the 4D Helmholtz equation) and the **Riemannian Vector Wave (RVW)** equations by supplementing componentwise RSW with the **transverse condition** $\partial_x A^x + \partial_y A^y + \partial_z A^z + \partial_t A^t = 0$ (`03/Waves.html#VW`, isolating the 3-polarisation spin-1 bundle over $S^3_{\omega_m}$ in `03/WavesExtra.html#S1BUN`).
- **Band-limited real dispersion, unbounded group velocity, and Hadamard blowup (`03/Waves.html#PW`, `#SW`, `04/EMExtra.html#TCD`):** Confirmed. With spatial frequency $\kappa = |\mathbf{k}_{(3)}|/(2\pi)$, time frequency $\nu = \omega/(2\pi)$, and $\nu_{\max} = \omega_m/(2\pi)$, Egan derives $\kappa^2 + \nu^2 = \nu_{\max}^2$, group velocity $v_{\text{group}} = -d\nu/d\kappa = \kappa/\sqrt{\nu_{\max}^2 - \kappa^2} \to \infty$ as $\kappa \to \nu_{\max}^-$, the explicit super-band blowup solution
  $$A(x,t) = \sin\!\left(\tfrac{5}{4}\omega_m x\right)\exp\!\left(\tfrac{3}{4}\omega_m t\right)$$
  (`03/Waves.html#SW`), and the Laplace-equation iron-cube sensitivity argument demonstrating ill-posedness of Cauchy predictions on $\mathbb{R}^4$ (`04/EMExtra.html#TCD`).
- **Classical Hamiltonian sign flip (`02/MotionExtra.html#HL`, eqs. 6–20):** Confirmed verbatim. Setting $H(x,p) = \sqrt{m^2 - p^2}$ gives $dx/dt = \partial H/\partial p = -v$ (`[Wrong!]` in eq. 7), forcing Hamiltonian conjugate momentum $p_H = -p = -mv/\sqrt{1+v^2}$, $H(x,p_H) = \sqrt{m^2 - p_H^2}$, and action $S = -m\int \sqrt{1+v^2}\,dt = -m\int ds$.
- **Intertwiners without dynamics and free-only canonical quantisation (`07/QMExtra.html#CEM`, `#QSPIN`, `#CQS`, `#CQD`):** Confirmed. Egan writes the coupled classical RQED Lagrangian (`07/QMExtra.html#CEM`), constructs quaternionic $SU(2)\times SU(2)$ spin intertwiners $T_1,\dots,T_{12}$ and $T_{\text{vert}}$ explicitly for spin kinematics alone (`"we're only looking at spin; conserving energy and momentum is a separate issue"`), and canonically quantises only the sourceless complex scalar field (`#CQS`) and sourceless Dirac field (`#CQD`), remarking (`#CQS`): *"That's very unrealistic, of course, because the electromagnetic and Dirac-type fields we ultimately want to deal with are coupled to each other. But treating a sourceless field is a useful warm-up exercise before tackling harder problems."* He does not treat interacting evolution anywhere in `00`–`07`.

### Corrections and Essential Missing Context Found in Egan's Text

1. **Correction — How Egan actually eliminates $|\mathbf{k}| > \omega_m$ modes (`04/EMExtra.html#BC`–`#FSPH`, `06/GRExtra.html#GW`, `07/QMExtra.html#CQS`):**
   `START.md` and `sources/03-carbon-sf.md` describe Egan as quantising on a continuous 3D band-limited ball $|\mathbf{k}| \le \omega_m$. In fact, Egan does **not** impose an ad-hoc spatial Paley–Wiener cutoff on $\mathbb{R}^3 \times \mathbb{R}$. Instead, the plot-crucial resolution withheld in `03/Waves.html#SW` and derived explicitly in `04/EMExtra.html#BC`, `06/GRExtra.html#GW`, and `07/QMExtra.html#CQS` is **global four-dimensional compactification** to a compact, boundaryless Riemannian 4-manifold—either the flat **4-torus $T^4$** with periods $(L_x, L_y, L_z, L_t)$ (including **periodic time** $L_t$) or the **4-sphere $S^4$** of radius $R$:
   - On $T^4$, sourceless RSW waves exist if and only if $\nu_{\max}^2$ satisfies the Diophantine condition
     $$\left(\frac{n_x}{L_x}\right)^2 + \left(\frac{n_y}{L_y}\right)^2 + \left(\frac{n_z}{L_z}\right)^2 + \left(\frac{n_t}{L_t}\right)^2 = \nu_{\max}^2, \qquad (n_x, n_y, n_z, n_t) \in \mathbb{Z}^4$$
     (Egan gives the explicit example $L_i = 1, \nu_{\max} = \sqrt{90}$ with 1,872 modes in $K_4 \subset S^3_{\omega_m}$; on $S^4$, sourceless modes exist iff $\omega_m^2 R^2 = l(l+3)$ with multiplicity $(l+1)(l+2)(2l+3)/6$).
   - Consequently, in `07/QMExtra.html#CQS`, Egan's spatial mode set $K_3$ is **not** all lattice vectors in the 3-ball $|\mathbf{k}| \le \omega_m$, but the finite projection of $K_4$ (those $\mathbf{k}$ for which $\sqrt{\omega_m^2 - |\mathbf{k}|^2}/(2\pi)$ is *also* an integer multiple of $1/L_t$). Egan explicitly proves in `07/QMExtra.html#LSO` that this breaks the canonical equal-time Poisson bracket:
     $$\{\varphi(\mathbf{x}), \Pi(\mathbf{y})\}_{\text{PB}} \approx \frac{N_{\text{modes}}}{V}\frac{J_1(m|\mathbf{x}-\mathbf{y}|)}{m|\mathbf{x}-\mathbf{y}|} \neq \delta^3(\mathbf{x}-\mathbf{y}).$$
   - Furthermore, for **sourced** fields on $T^4$ (`04/EMExtra.html#FTORSP`–`#OCURR`), Egan **keeps all off-shell modes** outside $K_4$ via the global elliptic resolvent
     $$a_{i,j,k,l} = \frac{h_{i,j,k,l}}{4\pi^2\big((i/L_x)^2 + (j/L_y)^2 + (k/L_z)^2 + (l/L_t)^2 - \nu_{\max}^2\big)},$$
     showing that a super-band AC current ($l_{\text{AC}}/L_t > \nu_{\max}$) produces spatially decaying $\cosh/\sinh$ near-fields rather than blowup (`04/EMExtra.html#OCURR`), **provided** the source satisfies the **Fredholm orthogonality condition** $h_{i,j,k,l} = 0$ on every resonant free mode in $K_4$ (`04/EMExtra.html#FTORSP`). Critically, the short-range $1/r$ Coulomb pit $\varphi(r) = -\frac{q}{4\pi r}\cos(\omega_m r)$ at $r < \lambda_{\min}/4$—on which all of Egan's solid-state and atomic binding in `07/QM.html` rests—comes entirely from **off-band** spatial wavenumbers $|\mathbf{k}| \gg \omega_m$: spatially band-projecting $\mathbf{A}$ onto $|\mathbf{k}| \le \omega_m$ smooths $\varphi(r)$ on scale $\lambda_{\min}$ and erases the $r \to 0$ Coulomb pit.

2. **Correction — Phase and Dirac conjugate conventions (`03/Waves.html#PW`, `07/QMExtra.html#LAGRANGE`, `#CEM`):**
   - `sources/03-carbon-sf.md` writes plane waves as $\exp(i\mathbf{k}\cdot\mathbf{x} - i\omega t)$ and Dirac currents as $\bar\psi\gamma^\mu\psi$. Egan's Riemannian dot product has a **plus** sign on time ($\mathbf{k}\cdot\mathbf{x} = \mathbf{k}_{(3)}\cdot\mathbf{x}_{(3)} + k^t t$), positive-frequency waves are $\exp(-i(\mathbf{k}\cdot\mathbf{x} + E_{\mathbf{k}} t))$ (`07/QMExtra.html#CQD`), phase fronts move *opposite* to $\mathbf{k}$, and the Riemannian Dirac Lagrangian and current omit $\gamma^t$ in the conjugate:
     $$\mathcal{L}_{RD} = \psi^\dagger(i\gamma^\mu \partial_\mu \psi - m\psi), \qquad j^\mu = e\psi^\dagger \gamma^\mu \psi$$
     because $SO(4)$ acts unitarily on $\mathbb{C}^4$ via $\operatorname{Spin}(4) \cong SU(2)\times SU(2)$ (`07/QMExtra.html#LAGRANGE`, `#CC`).

3. **Correction — Free energy bounds in Riemannian thermodynamics (`02/Motion.html#EM`, `05/Thermodynamics.html`):**
   - `sources/04-claude-sf-and-untouched.md` claims *"energy is unbounded below"* in Egan's thermodynamics. In Egan's `02/Motion.html#EM` and `05/Thermodynamics.html`, free relativistic total energy $E = m/\sqrt{1+v^2}$ is **strictly bounded on both sides**, $0 < E \le m$. Negative temperatures arise precisely because the single-particle density of states $\Omega(E) = 4\pi V E\sqrt{m^2 - E^2}\,\delta E$ is supported on $[0, m]$ and decreases for $E \in (m/\sqrt{2}, m]$, not because free energy is unbounded below.

4. **Three Unstated Hypotheses / Mathematical Defects Uncovered in Egan's `07/QMExtra.html`:**
   - **Missing transverse constraint in the coupled RQED PDE (`07/QMExtra.html#CEM`):** Egan's RQED Lagrangian
     $$\mathcal{L}_{\text{RQED}} = \psi^\dagger(i\gamma^\mu\partial_\mu\psi - m\psi) + \tfrac{1}{4}F_{\mu\nu}F^{\mu\nu} - \tfrac{1}{2}m_{\text{ph}}^2 A_\mu A^\mu - e A_\mu \psi^\dagger\gamma^\mu\psi$$
     has Euler–Lagrange equation $\partial_\mu F^{\nu\mu} - m_{\text{ph}}^2 A^\nu - e\psi^\dagger\gamma^\nu\psi = 0$ (the Riemannian Proca equation of `04/EMExtra.html#RP`), **not** $\partial_\mu\partial^\mu A^\nu + m_{\text{ph}}^2 A^\nu + e\psi^\dagger\gamma^\nu\psi = 0$ as printed in `07/QMExtra.html#CEM` unless $\partial_\mu A^\mu = 0$ holds. For the unprojected PDE with real $A_\mu$ and $m_{\text{ph}} \neq 0$, exact U(1) current conservation $\partial_\nu(\psi^\dagger\gamma^\nu\psi) = 0$ forces $\partial_\nu A^\nu = 0$ via $\partial_\nu$ of the Proca equation; under a sharp spatial band-projection $P_{\le \Lambda_\psi}$, however, local gauge invariance is broken, $\partial_\nu P_{\le \Lambda_A}(\psi^\dagger\gamma^\nu\psi) \neq 0$ for nonzero wavenumbers, and the Proca and Helmholtz-vector equations cease to agree.
   - **Non-Hermiticity and $SU(1,1)$ Krein structure of the Riemannian Dirac Hamiltonian (`07/QMExtra.html#SPIN`):** In Egan's Hamiltonian form $i\partial_t \psi = H\psi$ with $H = -i\alpha^j \partial_j + m\gamma^t + e A_\mu \gamma^t\gamma^\mu$, all four $\gamma^\mu$ are Hermitian and anticommute, so $\alpha^j = \gamma^t\gamma^j$ is **skew-Hermitian** ($(\alpha^j)^\dagger = -\alpha^j$). Consequently, $-i\alpha^j\partial_j$ is skew-Hermitian on $L^2$, $H(\mathbf{k}) = -\alpha^j k_j + m\gamma^t$ is **not Hermitian** for any $\mathbf{k} \neq 0$ (having non-diagonalisable Jordan blocks $H(\mathbf{k})^2 = 0, H(\mathbf{k}) \neq 0$ at $|\mathbf{k}| = m$), and time evolution preserves only the **indefinite** charge $\int \psi^\dagger\gamma^t\psi\,d^3x$ rather than the $L^2$ norm $\int \psi^\dagger\psi\,d^3x$. Even at **zero spatial wavenumber ($k = 0$)**—inside every band projection—the coupled 1+1D Riemannian Dirac–Proca ODE has conserved energy
     $$E_{\text{tot}} = \tfrac{1}{2}\dot A_x^2 + \tfrac{1}{2}m_{\text{ph}}^2 A_x^2 + m(|\psi_1|^2 + |\psi_2|^2) + e A_x (\psi_1^*\psi_2 + \psi_2^*\psi_1)$$
     which is **unbounded below** ($\sim -\frac{e^2}{2m_{\text{ph}}^2} J^2$ for $A_x = -\frac{e}{m_{\text{ph}}^2} J$) and exhibits **finite-time blowup** (for $m = m_{\text{ph}} = e = 1$ and spatially uniform initial state $\psi(0) = (1, -0.8 - 0.6i)$, $A_x(0) = 1.5$, $\dot A_x(0) = 0.5$ with $Q = 0$ and $E_{\text{tot}} = +0.85$, $|\psi|^2$ grows from $2$ to $1.46\times 10^5$ by $t = 2.8797$ and diverges at $t_* \approx 2.91$).
   - **Sign error in free Dirac canonical quantisation and a Riemannian Spin-Statistics Trilemma (`07/QMExtra.html#CQD`):** Because $\gamma^t$ sits in the kinetic term $i\psi^\dagger\gamma^t\partial_t\psi$ rather than the mass term $-m\psi^\dagger\psi$, Egan's negative-frequency spinors satisfy $v^\dagger\gamma^t v = -E_{\mathbf{k}}/m < 0$, yielding exact operator integrals (keeping $\hat\psi^\dagger$ to the left of $\hat\psi$)
     $$\hat Q = \sum_{\mathbf{k},s}\frac{E_{\mathbf{k}}}{m}\big(\hat A_{\mathbf{k},s}^\dagger \hat A_{\mathbf{k},s} - \hat B_{\mathbf{k},s}^\dagger \hat B_{\mathbf{k},s}\big), \qquad \hat H_{RD} = \sum_{\mathbf{k},s}\frac{E_{\mathbf{k}}^2}{m}\big(\hat A_{\mathbf{k},s}^\dagger \hat A_{\mathbf{k},s} + \hat B_{\mathbf{k},s}^\dagger \hat B_{\mathbf{k},s}\big),$$
     with canonical momentum $\Pi_{B,\mathbf{k},s} = -i(E_{\mathbf{k}}/m) B_{\mathbf{k},s}^*$. Substituting Egan's $\hat B_{\mathbf{k},s} = \sqrt{m/E_{\mathbf{k}}}\,b_{\mathbf{k},s}^\dagger$ and $\hat\Pi_{B,\mathbf{k},s} = -i\sqrt{E_{\mathbf{k}}/m}\,b_{\mathbf{k},s}$ gives $\hat\Pi_B \hat B = -i b b^\dagger$, whose fermionic antisymmetrisation under $\{b, b^\dagger\} = +1$ is
     $$-\tfrac{i}{2}(b b^\dagger - b^\dagger b) = +i(b^\dagger b - \tfrac{1}{2}),$$
     **opposite in sign** to Egan's `[-i/2](b† b - b b†) = -i(b† b - 1/2)` in `#CQD` (independently verified by **GPT-6.2 Astra** in `reviews/wave1-astra-orthogonal.md` and **Grok** in `reviews/wave1-grok-partial.md`). Applying uniform graded antisymmetrisation $\Pi q \mapsto \frac{1}{2}(\hat\Pi\hat q - \hat q\hat\Pi)$ to *both* sectors (`\Pi_A A \mapsto +i(N_a - \frac{1}{2})` and `\Pi_B B \mapsto +i(N_b - \frac{1}{2})`) cancels the $-\frac{1}{2}E_{\mathbf{k}}$ and $+\frac{1}{2}E_{\mathbf{k}}$ zero-point constants identically, yielding
     $$\hat H_{RD}^{\text{antisym}} = \sum_{\mathbf{k},s} E_{\mathbf{k}}\big(a_{\mathbf{k},s}^\dagger a_{\mathbf{k},s} - b_{\mathbf{k},s}^\dagger b_{\mathbf{k},s}\big)$$
     (zero vacuum constant, negative antiparticle energy $-E_{\mathbf{k}}$, and reversed Heisenberg evolution $\partial_t\hat B = -i E_{\mathbf{k}}\hat B$; unsymmetrised left-momentum substitution $\hat\Pi_A\hat A - \hat\Pi_B\hat B = i(a^\dagger a + b b^\dagger)$ shifts this by $+\sum E_{\mathbf{k}}$ to $\sum E_{\mathbf{k}}(a^\dagger a - b^\dagger b + 1)$ without changing the negative $-b^\dagger b$ coefficient), alongside $\hat Q^{\text{antisym}} = \sum (a^\dagger a + b^\dagger b - 1)$ and $\{\hat B, \hat\Pi_B\} = -i$. Conversely, bosonic commutators $[b, b^\dagger] = +1$ restore positive energy, opposite charge, $[\hat B, \hat\Pi_B] = +i$, and exact Dirac evolution at the cost of Pauli exclusion, while $\{b, b^\dagger\} = -1$ restores Fermi statistics at the cost of negative-norm ghost states (`riemannian_spin_statistics_trilemma` in `lean/Orthogonal/Dirac.lean`).

5. **Additional Chapter-by-Chapter Primary Errata Verified Directly in `03`–`07` (`*Extra.html`, with cross-family verification by GPT-6.2 Astra and Grok):**
   - **`03/WavesExtra.html` (`#RBUN` / `#S0BUN`, GPT-6.2 Astra):** Treats solutions of $(\Delta + \omega_m^2)f = 0$ on flat $\mathbb{R}^4$ as decomposing into nonzero point-eigensubspaces $E(\mathbf{k})$ of $L^2(\mathbb{R}^4, d^4x)$. Because the 3-sphere $|\mathbf{k}| = \omega_m$ has 4D Lebesgue measure zero, Plancherel forces every $L^2(\mathbb{R}^4)$ Helmholtz solution to vanish identically; the unitary representation actually lives on the direct-integral shell space $L^2(S^3_{\omega_m}, d\sigma)$.
   - **`04/EMExtra.html` (`#EPW`, GPT-6.2 Astra):** The first displayed plane-wave stress-energy formula prints `+ L_{field} g_{ab}` (`T_{ab} = L_{field} g_{ab} + F_{ac} F_b^c - \omega_m^2 A_a A_b`) instead of `- L_{field} g_{ab}`; the subsequent component expansion and cycle average `<T> = (1/2) A_0^2 k \otimes k` silently use the correct minus sign.
   - **`04/EMExtra.html` (`#FSPH` & `#GFFS`, GPT-6.2 Astra):** Divides the 4-sphere harmonics $Y_{j,k,l}^m$ by $R^4$ while stating that $\int_{S^4_R} |Y|^2 \sqrt{|g|}\,d^4\Omega = 1$; since $\sqrt{|g|} \propto R^4$, unit $L^2(S^4_R)$ normalisation requires dividing by **$R^2$** (even $Y_{0,0,0}^0 = \sqrt{3/(8\pi^2)}/R^2$), and the geometric point-source Green's function $A(\xi)$ and antipodal value $A(\pi)$ scale as **$R^{-2}$** rather than the printed $R^2$.
   - **`05/ThermodynamicsExtra.html` (`#IGFM`, GPT-6.2 Astra):** Writes the unconstrained fermion pair-gas grand partition function as $\sum_{N=0}^{N_{\max}} Z_G(N) e^{\alpha N}$. Because independent occupations $n_{P,r}, n_{A,r} \in \{0, 1\}$ allow negative net excess $N = N_P - N_A < 0$, the exact unconstrained product equals $\sum_{N=-N_{\max}}^{N_{\max}} Z_G(N) e^{\alpha N}$ (at $N_{\max} = 1, \beta = 0, \alpha = 0$, the product is $4$ whereas $\sum_{N=0}^1 Z_G(N) = 3$).
   - **`06/GRExtra.html` (`#CE` & `#GW`, GPT-6.2 Astra):** In `#CE`, the bracketed note states *"for a 4-dimensional Lorentzian space, $g_e^e = 2$, using the $(-+++)$ signature convention. So the equation above and those that follow do not apply in a Lorentzian universe"*—confusing the coordinate-matrix diagonal sum $-1 + 1 + 1 + 1 = 2$ with the true tensor trace $g^{ab}g_{ab} = \delta^a_a = 4$ (so $R_{ab} = 8\pi(T_{ab} - \frac{1}{2}T_e^e g_{ab}) + \Lambda g_{ab}$ holds identically in both signatures). In `#GW`, linearising $\operatorname{Ric} = \Lambda g$ around a curved $\Lambda \neq 0$ background leaves a Riemann-curvature coupling $\nabla^2 h_{ab} + 2 R_{acbd} h^{cd} = 0$ on transverse-traceless modes rather than cancelling all curvature terms.
   - **`07/QMExtra.html` (`#DIRAC` / `#QDE`, `#IINV`, `#LSO`, Grok & GPT-6.2 Astra):**
     - At the end of `#QDE` (caught by Grok and GPT-6.2 Astra), Egan writes that applying `rev_S(q) = q H_y` to both spinors in $(q_L, q_R)$ reverses all four associated quaternions `s_L, s_R, Q_V, s_LR`; in fact $Q_V(q_L H_y, q_R H_y) = m (q_L H_y)(q_R H_y)^{-1} = m q_L q_R^{-1} = +Q_V$ is preserved (as physically required for spin reversal at fixed 4-momentum).
     - In `#IINV` (GPT-6.2 Astra), the evaluation of $T_3$ flips a relative minus sign to a plus sign between its definition and inner-product display.
     - In `#LSO` (GPT-6.2 Astra), Egan assumes the existence of $d = |K_3|$ spatial points $\boldsymbol{\chi}$ making the translated wavepackets $g_{\boldsymbol{\chi}}(\mathbf{x}) = \sum_{\mathbf{k}\in K_3} \sqrt{E_{\mathbf{k}}/E_0}\,e^{i\mathbf{k}\cdot\boldsymbol{\chi}} f_{\mathbf{k}}(\mathbf{x})$ mutually orthonormal. For a square $d\times d$ matrix $U_{\boldsymbol{\chi},\mathbf{k}} = \sqrt{E_{\mathbf{k}}/E_0}\,e^{i\mathbf{k}\cdot\boldsymbol{\chi}}$, $U U^\dagger = I_d \implies U^\dagger U = I_d \implies d E_{\mathbf{k}}/E_0 = 1$ for every $\mathbf{k}\in K_3$, which is **impossible** whenever $K_3$ contains modes of unequal energy $E_{\mathbf{k}}$ (leaving only his Gram–Schmidt fallback, which no longer consists of pure translates).

---

## 3. Verification of Claim 2 (*Dichronauts*: Toppling Rod, Simulator, and Deformable Matter)

### The Claim Under Audit

From `README.md`, `sources/02-carbon-ltu-hn.md`, and `sources/12-astra-hn.md`:

1. In *Dichronauts* ($(+,+,-,-)$ spacetime, giving $(+,+,-)$ spatial metric $dx^2 + dy^2 - du^2$ perpendicular to an observer's $t$-axis in `00/DPDM.html`), when a pivoted rod tilts toward the $45^\circ$ null cone (`03/Toppling.html`), its centre of mass rises along a hyperbola (gaining gravitational potential energy), which conservation of energy offsets via unbounded negative kinetic energy in the negative-signature horizontal direction—so the rod accelerates uphill and ground reaction forces diverge to infinity at $45^\circ$.
2. *"Egan's applet stayed playable only by assuming indestructible rigid bodies"* / *"once you remove the infinite-rigidity cheat from Greg Egan's toy simulator"* (`sources/02-carbon-ltu-hn.md`).
3. Deformable matter in $(2,2)$ signature faces an ultrahyperbolic elastic wave equation $\partial_t^2 u = c^2(\partial_x^2 + \partial_y^2 - \partial_z^2)u$ and indefinite velocity metric for dissipation (`teraflop`, HN 13155417, and `sources/02-carbon-ltu-hn.md`).

### What Is Confirmed Against Egan's Text

- **$(+,+,-)$ spatial geometry and uphill acceleration (`00/DPDM.html`, `01/WorldExtra.html`):** Confirmed verbatim. Choosing time coordinate $t$ leaves spatial coordinates $(x, y, u)$ with dot product $\mathbf{v}\cdot\mathbf{w} = v_x w_x + v_y w_y - v_u w_u$, hyperboloidal worlds solving $(\partial_x^2 + \partial_y^2 - \partial_u^2)\varphi = 4\pi G\rho$ (`01/WorldExtra.html#GRAVITY`), acceleration $\mathbf{a} = -(\partial_x\varphi, \partial_y\varphi, -\partial_u\varphi)$, and frictionless blocks sliding *up* ramps shallower than $45^\circ$ because negative horizontal kinetic energy $-\frac{1}{2}m\dot u^2$ offsets positive gravitational potential energy $mgy$ (`00/DPDM.html#FUP`).
- **Pivoting rod runaway (`03/Toppling.html#PIVOTING`, `03/TopplingExtra.html#PIVOTING`):** Confirmed verbatim, with an explicit non-relativistic caveat. For a thin rod of mass $m$ and length $L$ pivoted at $(0,0)$ in the $(y,u)$ plane with hyperbolic tilt $\lambda(t)$ (`R(s,t) = s(\sinh\lambda\,\mathbf{e}_u + \cosh\lambda\,\mathbf{e}_y)`), Egan derives
  $$U(t) = \tfrac{1}{2}Lmg\cosh\lambda, \qquad K(t) = -\tfrac{1}{6}L^2 m(\lambda')^2, \qquad \lambda''(t) = \tfrac{3g}{2L}\sinh\lambda,$$
  closed-form time $t(\lambda) = (-2i/\lambda'(0))F(i\lambda/2 \,\|\, 6g/[L\lambda'(0)^2])$, and ground reaction force
  $$\mathbf{F}_{\text{ground}} = \frac{m}{4}\Big[\sinh\lambda\big(g(9\cosh\lambda - 6) + 2L\lambda'(0)^2\big)\mathbf{e}_u + \big(g(1 - 3\cosh\lambda)^2 + 2L\cosh\lambda\,\lambda'(0)^2\big)\mathbf{e}_y\Big],$$
  which diverges as $O(mg\cosh^2\lambda)$ as $\lambda \to \infty$ (the $45^\circ$ null cone)—reached in **finite** non-relativistic time $t_\infty = \int_0^\infty [\lambda'(0)^2 + \frac{3g}{L}(\cosh\lambda - 1)]^{-1/2}d\lambda < \infty$ (e.g. $t_\infty \approx 3.74466\sqrt{L/g}$ for $\lambda'(0) = 0.1\sqrt{g/L}$). Egan explicitly notes in `03/TopplingExtra.html` that $K = \frac{1}{2}m\mathbf{v}\cdot\mathbf{v}$ is non-relativistic and that real materials fail long before relativistic speeds are reached.

### Corrections and Essential Missing Context Found in Egan's Text and Code

1. **Correction — What Egan's interactive simulator actually assumes (`02/Interactive.html`, `DichronautsInteractive.js`):**
   - `sources/02-carbon-ltu-hn.md` states that Egan's applet assumed *"indestructible rigid bodies"*. In reality, `02/Interactive.html` (`#DETAILS`) and `DichronautsInteractive.js` implement **two** non-rigid/failure mechanisms while keeping *interior* polyhedral kinematics rigid under $SO^+(2,1)$ (`Mat3.prototype.setToRotation`):
     1. **Compliant penalty-overlap contacts with damping and cone-split kinetic friction** (`DichronautsInteractive.js`, lines 1615–2028): overlapping polyhedra experience normal spring-damper forces (`Contact.K = 5e3`, `Contact.DAMP = 2*sqrt(K)`, `DFAC` ramping from `0.5` toward `1.0`) and kinetic friction (`Contact.FRICTION = 0.5`) computed by dissecting each contact triangle along both null lines $v_+ = 0, v_- = 0$ of relative tangential velocity and normalising by $\sqrt{|\mathbf{v}_{\text{rel}}\cdot\mathbf{v}_{\text{rel}}|}$.
     2. **Explicit disintegration cutoff** (`02/Interactive.html`, `DichronautsInteractive.js` lines 527–536, 661–670): whenever any rotated vertex coordinate or centre-of-mass coordinate exceeds $10^6$ (`vi.isBig(1e6)`), `declareBroken()` marks the block `"disintegrated"` and removes it from the simulation.
   - What is genuinely absent from `DichronautsInteractive.js` is **internal continuum deformation** (strain waves, bending, and local constitutive stress-strain evolution inside a block).

2. **Correction — Omission of the frictionless sliding rod blowup *before* $45^\circ$ (`03/Toppling.html#SLIDING`, `03/TopplingExtra.html#SLIDING`):**
   - Both `README.md` and `sources/02-carbon-ltu-hn.md` describe the runaway only at the $45^\circ$ null cone ($\lambda \to \infty$). In `#SLIDING`, Egan proves that when the base of the rod slides freely on **frictionless** ground (so horizontal COM stays at $u = 0$), elements near the middle move more vertically (spacelike, positive $K$) than horizontally (timelike, negative $K$), giving total kinetic energy
     $$K(t) = -\tfrac{1}{24}L^2 m (\lambda')^2 \big(4 - 3\cosh^2\lambda\big).$$
     At the **finite critical hyperbolic angle**
     $$\lambda_c = \operatorname{arccosh}\!\left(\frac{2}{\sqrt{3}}\right) \approx 0.54930614 \qquad \left(\text{Euclidean tilt } \arctan(\tanh\lambda_c) = \arctan(\tfrac{1}{2}) \approx 26.565^\circ \text{ from vertical}\right),$$
     well *before* the $45^\circ$ null cone, the effective rotational inertia vanishes, $\lambda'(t) \propto (4 - 3\cosh^2\lambda)^{-1/2} \to \infty$, and the vertical ground force diverges as $(4 - 3\cosh^2\lambda)^{-2} \to \infty$ in finite time ($t_c \approx 1.22585\sqrt{L/g}$ for $\lambda'(0) = 0.1\sqrt{g/L}$).

3. **Correction — Omission of Egan's segmented disintegrating prism and aspect-ratio threshold (`03/Toppling.html#DISINTEGRATING`, `03/TopplingExtra.html#DISINTEGRATING`):**
   - Egan himself analysed shear fracture of a pivoting rectangular prism of height $L$ and timelike width $w$ ($\alpha = w/L$), deriving total energy
     $$E(t) = \tfrac{1}{2}mg(L\cosh\lambda + w\sinh\lambda) - \tfrac{1}{6}(L^2 - w^2)m(\lambda')^2.$$
     Notice two consequences directly in Egan's formula:
     - For tall prisms ($L > w$, $\alpha < 1$), rotational kinetic energy is negative, internal shear across horizontal cross-sections $y_0 = \mu L$ is quadratic in $\mu$ with maximum at $\mu_{\max} \to (2 - 5\alpha)/3$ as $\lambda \to \infty$, and the prism fractures repeatedly (and scrapes thin basal layers once $\alpha \ge 2/5$) until fragments satisfy $L \le w$.
     - For wide prisms ($w > L$, $\alpha > 1$), the rotational inertia coefficient $-\frac{1}{6}(L^2 - w^2)m = +\frac{1}{6}(w^2 - L^2)m > 0$ **flips sign to positive**, preventing pivoting runaway!
     - However, Egan computes internal shear assuming **rigid-body kinematics up to the instant of fracture** (`"while it remains intact"`), leaving true deformable continuum mechanics open.

4. **Verification of the Continuum Ultrahyperbolic / Constitutive Question (`sources/02-carbon-ltu-hn.md`, HN `13155417`):**
   - Checking the continuum elastic PDE from Egan's $(+,+,-)$ particle Lagrangian $\mathcal{L} = \frac{1}{2}\rho g_{ij}\dot\xi^i\dot\xi^j - W(\varepsilon)$ confirms and sharpens the reader's ultrahyperbolic claim:
     - For **any $SO(2,1)$-invariant isotropic Hookean solid**, $W(\varepsilon) = \frac{1}{2}\lambda_L (g^{ij}\varepsilon_{ij})^2 + \mu_L g^{ik}g^{jl}\varepsilon_{ij}\varepsilon_{kl}$ with $\varepsilon_{ij} = \frac{1}{2}(g_{ik}\partial_j\xi^k + g_{jk}\partial_i\xi^k)$, the $g_{ik}$ metric factors in kinetic and strain terms cancel in Euler–Lagrange, yielding
       $$\rho\ddot\xi^m = \mu_L(\partial_x^2 + \partial_y^2 - \partial_u^2)\xi^m + (\lambda_L + \mu_L)g^{mi}\partial_i(\nabla\cdot\boldsymbol{\xi}).$$
       Both shear waves ($\rho\omega^2 = \mu_L(k_x^2 + k_y^2 - k_u^2)$) and compressional waves ($\rho\omega^2 = (\lambda_L + 2\mu_L)(k_x^2 + k_y^2 - k_u^2)$) are **ultrahyperbolic**: for *any* choice of $(\lambda_L, \mu_L) \neq (0,0)$, either every dark-cone mode ($k_u^2 > k_x^2 + k_y^2$) or every light-cone mode ($k_x^2 + k_y^2 > k_u^2$) grows exponentially at arbitrarily high wavenumber.
     - Consequently, **no $SO(2,1)$-isotropic local hyperelastic continuum can have a well-posed Cauchy problem in Dichronauts space**; any viable local solid matter *must* break $SO(2,1)$ rotational invariance in its constitutive law (aligning with Egan's geological "grain of the land" in `01/World.html#MIG`), and even then faces indefinite kinetic energy $\frac{1}{2}\rho(\dot\xi_x^2 + \dot\xi_y^2 - \dot\xi_u^2)$ under coupling, dissipation, and finite tilt $\lambda$.
