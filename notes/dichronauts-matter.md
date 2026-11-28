# Deformable Solid Matter and Toppling Mechanics in *Dichronauts* (`(+,+,-)` Space + Global Time $t$)

This note resolves the second core mathematical-physics question in `README.md`, `START.md`, and `sources/02-carbon-ltu-hn.md`:

> *In Dichronauts ($(+,+,-,-)$ spacetime, giving spatial metric $g = \operatorname{diag}(1, 1, -1)$ perpendicular to an observer's $t$-axis), a tilting rod gains unbounded negative kinetic energy near the null cone, isotropic elastic waves obey an ultrahyperbolic PDE, and the velocity norm is indefinite. Can deformable solid matter have a well-posed Cauchy problem, dissipate vibrations without runaway self-heating, and stand stably under gravity?*

All continuum symbol tests, rigid benchmarks, and 2D deformable lattice/fracture simulations referenced below are implemented in `dichronauts/deformable_matter.py` and verified in `tests/test_dichronauts_matter.py`, with exact rigid and isotropic-elasticity theorems machine-checked in Lean 4 (`lean/Orthogonal/Dichronauts.lean`).

---

## 1. Summary Verdict

Deformable solid matter **can** exist with a strictly hyperbolic Cauchy problem and Lyapunov-stable supported equilibria in *Dichronauts*—**but only under four sharp structural constraints that look nothing like Euclidean continuum mechanics**:

1. **Positive strain energy and $SO(2,1)$-isotropy are both Hadamard ill-posed (Theorem 3.1).** Because the mass matrix $M = \rho g = \rho\operatorname{diag}(1, 1, -1)$ has inertia $(2, 1, 0)$, any symmetric acoustic tensor $Q(n)$ with positive-definite strain energy ($Q(n) \succ 0$) makes $M^{-1}Q(n)$ have two positive and **one strictly negative** eigenvalue $\omega_3^2(n) < 0$ in *every* wave direction $n \in S^2$, causing arbitrarily fast short-wavelength blowup $e^{|k| c t}$. Likewise, every nonzero $SO(2,1)$-isotropic Lamé pair $(\lambda_L, \mu_L) \neq (0, 0)$ is ultrahyperbolic (`ultrahyperbolic_uv_instability` in `Dichronauts.lean`).
2. **Every *stress-free* ($S^{AB} = 0$) $SO^+(2,1)$-objective single-field hyperelastic solid is topologically obstructed from hyperbolicity in both 2D and 3D (Theorem 3.2).** Using a spectral homotopy to $g$, Borsuk–Ulam, and Stiefel–Whitney classes in $H^*(\mathbb{RP}^2; \mathbb{Z}_2)$, we prove that hyperbolicity of $g^{-1}Q(n)$ at zero prestress requires the symmetric strain moduli matrix $C$ to have at least $2 + 2 = 4 > 3 = \dim\operatorname{Sym}_2(\mathbb{R})$ nonzero eigenvalues in 2D and at least $4 + 3 = 7 > 6 = \dim\operatorname{Sym}_3(\mathbb{R})$ nonzero eigenvalues in 3D. **Consequently, no unconfined, zero-stress Cauchy hyperelastic block can be hyperbolic at a completely traction-free point.**
3. **Prestress ($S^{AB} \succ 0$) or multi-sublattice / Cosserat grain ($9 \ge 7$) restores strict hyperbolicity and static stability (Theorem 3.3).** In an $SO^+(2,1)$-frame-indifferent finite-strain solid $\widehat{W}(G)$ ($G_{AB} = \frac{1}{2}(F^T g F - g)_{AB}$), reference tension $S^{AB} = \partial\widehat{W}/\partial G_{AB}\big|_{F_0} \succ 0$ supplies the geometric stiffness $g_{ij} S^{AB} n_A n_B$ across full gradient space ($\dim\mathbb{R}^{3\times 3} = 9 \ge 7$). This yields strictly separated real wave speeds $\omega_1(n) > \omega_2(n) > \omega_3(n) > 0$ for *all* $n \in S^2$ (spacelike, timelike, and null) and Lyapunov-stable equilibria under vertical gravity when confined by supports or internal self-equilibrating sublattice/ionic bonds.
4. **Rigid spatial tilting preserves bulk hyperbolicity for all $\lambda \in \mathbb{R}$, while passive viscosity faces a Krein–Chetaev trilemma (Theorems 3.4 & 4.1):**
   - Under a pure spatial boost $\Lambda \in SO^+(2,1)$ at fixed global time $t' = t$, $M^{-1} Q_\Lambda(n) = \Lambda[M^{-1}Q(\Lambda^T n)]\Lambda^{-1}$ is a similarity transform after bijectively relabelling $n \mapsto \Lambda^T n$, so $\lambda_{\text{crit}}^{\text{rigid}} = +\infty$. Instabilities during real toppling come from **unilateral contact / inertia singularities** ($\lambda_c = \frac{1}{2}\ln 3 \approx 26.565^\circ$ for frictionless sliding; $\lambda \to \infty$ for tall pinned rods $L > w$), **stress unloading across the $S = 0$ Stiefel–Whitney boundary**, or **shear fracture**.
   - Because the hyperbolic $u$-polarized wave carries **negative mechanical energy**, strictly passive Kelvin–Voigt viscosity $H(n) \succ 0$ ($\dot E \le 0$) **amplifies** it exponentially at UV rate $\operatorname{Re} s \sim \eta |k|^2 \to +\infty$. Passive viscosity keeps modes bounded iff it annihilates the negative-norm polarization ($H(n) v_-(n) = 0$), whereas damping *all* displacements to rest requires signature-matched kinematic damping ($H(n) \propto g$), which increases mechanical energy ($\dot E > 0$) on timelike motion—exactly as Egan's penalty-friction engine in `DichronautsInteractive.js` quietly does.

---

## 2. Primary-Source Benchmarks (`02/Interactive.html`, `03/TopplingExtra.html`)

Let $g_2 = \operatorname{diag}(1, -1)$ on $(y, u)$ with vertical gravity $-\gamma\mathbf{e}_y$ ($\gamma > 0$), $c = \cosh\lambda$, $s = \sinh\lambda$, and $\omega = \dot\lambda$:

| Benchmark | Governing Relation (`03/TopplingExtra.html`) | Critical Threshold & Asymptotics |
| :--- | :--- | :--- |
| **Pinned thin rod (`#PIVOTING`)** | $E = \frac{1}{2}Lm\gamma c - \frac{1}{6}L^2 m\omega^2$, $\ddot\lambda = \frac{3\gamma}{2L}s$ | Reaches $\lambda \to \infty$ ($45^\circ$ null cone) in finite time $t_\infty = \int_0^\infty [\omega_0^2 + \frac{3\gamma}{L}(c-1)]^{-1/2}d\lambda$ ($3.74466\sqrt{L/\gamma}$ at $\omega_0 = 0.1\sqrt{\gamma/L}$); pivot reactions $R_y, R_u = O(m\gamma e^{2\lambda}) \to \infty$. |
| **Frictionless sliding rod (`#SLIDING`)** | $u_{\text{cm}} = 0$, $K = -\frac{1}{24}L^2 m\omega^2(4 - 3c^2)$ | Rotational inertia vanishes at **finite** rapidity $\lambda_c = \frac{1}{2}\ln 3 = \operatorname{arccosh}(2/\sqrt{3}) \approx 0.549306$ ($\theta_c = \arctan(\tfrac{1}{2}) \approx 26.565^\circ < 45^\circ$!) in time $t_c \approx 1.22585\sqrt{L/\gamma}$ ($\omega \propto (\lambda_c - \lambda)^{-1/2}$, $R_y \propto (\lambda_c - \lambda)^{-2}$). |
| **Segmented prism (`#DISINTEGRATING`)** | Height $L$, timelike width $w = \alpha L$: $I_{\text{pivot}} = \frac{1}{3}m(w^2 - L^2)$, $U = \frac{1}{2}m\gamma(Lc + ws)$ | **Tall ($L > w$):** negative inertia, runaway; signed shear $S(\mu)$ across $a = \mu L$ has parabola vertex $v \to (2 - 5\alpha)/3$ as $\lambda \to \infty$, while on $[0, 1]$ base $|S(0)|$ exceeds $|S(v)|$ whenever $v > 2 - \sqrt{2} \approx 0.5858$ ($\alpha < 3\sqrt{2} - 4 \approx 0.2426$). **Square ($L = w$):** $I_{\text{pivot}} \equiv 0$ (singular edge-pivot DAE). **Wide ($w > L$):** positive inertia; on impenetrable ground $y \ge 0$ ($U_{\text{ground}} = \frac{1}{2}m\gamma(Lc + w|s|)$), $\lambda = 0$ is a strict global minimum trapping $(\lambda, \omega)$ in a compact set (`wide_prism_ground_supported_compact_bounds`). |
| **`DichronautsInteractive.js` engine** | Rigid $SO^+(2,1)$ interior + overlap penalty (`K = 5000`), adaptive damping (`EDAMP`, `FREV`), friction `0.5` | Dissects contact triangles along relative-slip null lines $v_\pm = 0$; friction opposes coordinate slip $\bar{\mathbf{r}}/\sqrt{|g(\bar{\mathbf{r}}, \bar{\mathbf{r}})|}$, so mechanical power $g(\mathbf{F}_{\text{fr}}, \bar{\mathbf{r}})$ is **positive** for timelike slip! Calls `declareBroken()` when any world coordinate exceeds $10^6$. |

---

## 3. Continuum Elastodynamics and the Stiefel–Whitney Zero-Stress Obstruction

Let $\chi^i(\mathbf{X}, t) = X^i + \xi^i(\mathbf{X}, t)$ map material coordinates $\mathbf{X} \in \Omega \subset \mathbb{R}^d$ ($d = 2$ for $(y, u)$ or $d = 3$ for $(x, y, u)$) into ambient space with metric $g = \operatorname{diag}(+1, \dots, +1, -1)$ and kinetic density $\mathcal{T} = \frac{1}{2}\rho g_{ij}\dot\chi^i\dot\chi^j$ ($\rho > 0$). An $SO^+(d-1, 1)$-frame-indifferent hyperelastic stored energy is $\widehat{W}(\mathbf{X}, G)$ with Green–St. Venant strain
$$G_{AB} = \tfrac{1}{2}(F^i{}_A g_{ij} F^j{}_B - g_{AB}), \qquad F^i{}_A = \partial_A \chi^i.$$
Linearising $\rho g_{ij}\ddot\chi^j = \partial_A P_i{}^A - \rho\gamma\delta_i^y$ ($P_i{}^A = g_{ij} F^j{}_B S^{BA}$, $S = \partial\widehat{W}/\partial G$) around an equilibrium deformation $F_0$ with second Piola–Kirchhoff prestress $S^{AB}$ and tangent moduli $C^{ABCD} = \partial^2\widehat{W}/\partial G_{AB}\partial G_{CD}$ yields the incremental acoustic tensor for material wave covector $n \in \mathbb{R}^d \setminus \{0\}$:
$$Q(n)_{ij} = \Big(g_{ij} S^{AB} + (g F_0)_{iK} C^{KALB} (g F_0)_{jL}\Big) n_A n_B = Q(n)_{ji}.$$
Plane waves $\boldsymbol{\xi} = \mathbf{a} e^{i r(n\cdot\mathbf{X} - c t)}$ propagate with real speeds iff $B(n) := M^{-1} Q(n) = (\rho g)^{-1} Q(n)$ has strictly positive real eigenvalues $\omega_a^2(n) = c_a^2(n) > 0$.

### Theorem 3.1 (Sylvester Inertia Necessity & Positive-Energy Failure)
*The second-order elastodynamic system is strongly hyperbolic at covector $n \neq 0$ ($B(n)$ $\mathbb{R}$-diagonalizable with strictly positive eigenvalues $\lambda_1, \dots, \lambda_d > 0$) **if and only if** $Q(n)$ has inertia $(d-1, 1, 0)$ and admits a $g$-orthonormal real eigenbasis $\{\mathbf{u}_1, \dots, \mathbf{u}_d\}$ ($\mathbf{u}_a^T g \mathbf{u}_b = \epsilon_a \delta_{ab}$, $\epsilon = (+1, \dots, +1, -1)$) in which $Q(n) = V^{-T}\operatorname{diag}(\lambda_1, \dots, \lambda_{d-1}, -\lambda_d)V^{-1}$. In particular, if $Q(n) \succ 0$ is positive definite, $Q(n)^{1/2} M^{-1} Q(n)^{1/2}$ is congruent to $g$, so $B(n)$ has exactly one negative eigenvalue $\lambda_d < 0$ (exponential Hadamard blowup).*

### Theorem 3.2 (Topological No-Go Theorem for Stress-Free Objective Hyperelasticity)
*At zero prestress ($S^{AB} = 0$, $F_0 = I_d$), **no** symmetric modulus tensor $C^{ABCD}$ on $\operatorname{Sym}_d(\mathbb{R})$ makes the elastodynamic system strongly hyperbolic over all wave directions $n \in S^{d-1}$ in either $d = 2$ or $d = 3$.*

*Proof.* Assume for contradiction that for every $n \in S^{d-1}$, $B(n) = g^{-1}Q(n)$ ($\rho = 1$) is $\mathbb{R}$-diagonalizable with positive spectrum $\subset (0, \infty)$.
1. **Spectral homotopy to $g$:** For $s \in [0, 1]$, define $B_s(n) := (1 - s)B(n) + s I_d$ and $Q_s(n) := g B_s(n) = (1 - s)Q(n) + s g$. Since $Q(n)$ is symmetric and $B(n)$ is $g$-self-adjoint with positive eigenvalues $\lambda_a(n) > 0$, $Q_s(n)$ is symmetric, even in $n$ ($Q_s(-n) = Q_s(n)$), and has eigenvalues $(1-s)\lambda_a(n) + s > 0$ relative to $g$—hence by Theorem 3.1, $Q_s(n)$ has **constant Euclidean inertia $(d-1, 1, 0)$ for all $(s, n) \in [0, 1] \times S^{d-1}$**.
2. **Triviality over $\mathbb{RP}^{d-1}$:** Because the positive and negative Euclidean eigenvalues of $Q_s(n)$ never touch $0$, its Euclidean positive eigenbundle $W_+^s \to \mathbb{RP}^{d-1}$ (rank $d-1$) and negative eigenbundle $W_-^s \to \mathbb{RP}^{d-1}$ (rank $1$) vary continuously with $s \in [0, 1]$. At $s = 1$, $Q_1(n) = g = \operatorname{diag}(+1, \dots, +1, -1)$ is independent of $n$, so by homotopy invariance over $\mathbb{RP}^{d-1}$,
   $$W_+^0 \cong \underline{\mathbb{R}}^{d-1}, \qquad W_-^0 \cong \underline{\mathbb{R}}^1.$$
3. **Odd strain monomorphisms:** At $S^{AB} = 0$, $v^T Q(n) v = \mathbf{e}(n, v)^T C \mathbf{e}(n, v)$ where $\mathbf{e}(n, v)_{AB} = \frac{1}{2}((gv)_A n_B + (gv)_B n_A) \in \operatorname{Sym}_d(\mathbb{R})$. For each $n \in S^{d-1}$, $v \mapsto \mathbf{e}(n, v)$ is injective and **odd** in $n$ ($\mathbf{e}(-n, v) = -\mathbf{e}(n, v)$), so on $\mathbb{RP}^{d-1}$ it twists both bundles by the tautological line bundle $\gamma_1 \to \mathbb{RP}^{d-1}$. Let $\mathbb{R}^{d(d+1)/2} = V_+ \oplus V_- \oplus V_0$ be the Euclidean spectral decomposition of $C$ with $\dim V_\pm = n_\pm(C)$ and orthogonal projections $\pi_\pm$. For every nonzero $v \in W_+^0([n])$, $\mathbf{e}(n, v)^T C \mathbf{e}(n, v) = v^T Q(n) v > 0 \implies \pi_+(\mathbf{e}(n, v)) \neq 0$; likewise $\pi_-(\mathbf{e}(n, v)) \neq 0$ for $0 \neq v \in W_-^0([n])$. This produces two vector-bundle monomorphisms over $\mathbb{RP}^{d-1}$:
   $$\gamma_1^{\oplus (d-1)} \cong \gamma_1 \otimes W_+^0 \hookrightarrow \underline{\mathbb{R}}^{n_+(C)}, \qquad \gamma_1 \cong \gamma_1 \otimes W_-^0 \hookrightarrow \underline{\mathbb{R}}^{n_-(C)}.$$
4. **Characteristic-class contradiction in $H^*(\mathbb{RP}^{d-1}; \mathbb{Z}_2) = \mathbb{Z}_2[w]/(w^d)$:**
   - If $\gamma_1 \oplus Q_- \cong \underline{\mathbb{R}}^{n_-(C)}$, then $w(Q_-) = (1 + w)^{-1} = 1 + w + \dots + w^{d-1}$ has $w_{d-1}(Q_-) = w^{d-1} \neq 0$, forcing $\operatorname{rank} Q_- \ge d - 1 \implies n_-(C) \ge d$.
   - For $d = 2$ ($\mathbb{RP}^1$): $n_+(C) \ge 2$ and $n_-(C) \ge 2 \implies n_+(C) + n_-(C) \ge 4 > 3 = \dim\operatorname{Sym}_2(\mathbb{R})$.
   - For $d = 3$ ($\mathbb{RP}^2$): if $\gamma_1^{\oplus 2} \oplus Q_+ \cong \underline{\mathbb{R}}^{n_+(C)}$, then $w(Q_+) = (1 + w)^{-2} = (1 + w^2)^{-1} = 1 + w^2 \in \mathbb{Z}_2[w]/(w^3)$ has $w_2(Q_+) = w^2 \neq 0$, forcing $\operatorname{rank} Q_+ \ge 2 \implies n_+(C) = 2 + \operatorname{rank} Q_+ \ge 4$. Together with $n_-(C) \ge 3$, this requires
     $$n_+(C) + n_-(C) \ge 4 + 3 = 7 > 6 = \dim\operatorname{Sym}_3(\mathbb{R}),$$
     a contradiction. $\square$

*(Numerical verification: BFGS optimisation over the unit sphere $\|C\| = 1$ in $\mathbb{R}^{21}$ yields $\max_{\|C\|=1}\min_{n\in S^2}\min_a\operatorname{Re}\lambda_a(n) \approx -0.2689 < 0$ in 3D and $\le 10^{-6}$ collapsing to a zero-speed boundary in 2D; see `test_positive_definite_strain_energy_and_zero_stress_obstructions`.)*

### Theorem 3.3 (Prestressed Objective Solids and Loaded Blocks Under Gravity)
*Adding positive material-frame reference tension $S^{AB} \succ 0$ lifts $\mathcal{A}_{iAjB}$ from $\operatorname{Sym}_3(\mathbb{R})$ ($\dim 6$) into full gradient space $\mathbb{R}^{3\times 3}$ ($\dim 9 \ge 7$) and yields strictly hyperbolic, $SO^+(2,1)$-objective solids:*
- Setting $\widehat{W}(G) = 3\operatorname{tr}(G) + \frac{1}{2}C[G, G]$ at $\rho = 1, F_0 = I_3$ with $C^{iiii} = b_{ii}$, $C^{ijij} = -C^{iijj} = b_{ij}$ ($i \neq j$) for
  $$b = \begin{pmatrix} 4 & 3 & 2 \\ 3 & 2 & 1 \\ 2 & 1 & 1 \end{pmatrix}$$
  gives diagonal acoustic tensor $Q(n) = 3|n|^2 g + \operatorname{diag}(d_1(n), d_2(n), d_3(n))$ ($d_i = \sum_j b_{ij} n_j^2$) and strictly separated positive squared speeds $\omega_1^2 = 3 + d_1 > \omega_2^2 = 3 + d_2 > \omega_3^2 = 3 - d_3 \ge 1$ for every $|n| = 1$ (`prestressed_grained_solid_3d`).
- In a supported block $0 \le Y \le H_0$ under downward gravity $-\gamma\mathbf{e}_y$ with $h(Y) = 3 + \rho\gamma Y$ and Dirichlet support on $\partial\Omega$, $P_0 = h(Y)g$ balances gravity at $F_0 = I_3$, and perturbations conserve the positive-definite Euclidean Lyapunov norm $\frac{1}{2}\int \sum_i \big[\rho|\dot v^i|^2 + \sum_A (h(Y) + \epsilon_i b_{iA})|\partial_A v^i|^2\big]\,d^3X$ ($\epsilon = (+1, +1, -1)$), proving dynamic Lyapunov stability in $H^1 \times L^2$.
- **Physical realisation without external box walls:** In an unconfined crystal with traction-free exterior faces, macroscopic $P_0 N = 0$ vanishes on the boundary, but a **multi-sublattice (optical + acoustic) or ionic/tensegrity crystal** has internal sublattice bond tensions $T_e > 0$ whose net nodal force $\sum_e T_e l_e = 0$ self-equilibrates at zero external traction while retaining $\sum_e T_e g \succ 0$ in the acoustic stiffness!

### Theorem 3.4 ($SO^+(2,1)$ Spatial-Boost Covariance of Bulk Wave Speeds)
*Under a rigid spatial boost $\Lambda \in SO^+(2,1)$ ($\Lambda^T g \Lambda = g$) at fixed observer time $t' = t$, incremental displacements transform as $v_\Lambda(\mathbf{x}, t) = \Lambda v(\Lambda^{-1}\mathbf{x}, t)$, giving*
$$Q_\Lambda(n) = \Lambda^{-T} Q(\Lambda^T n)\Lambda^{-1}, \qquad M^{-1} Q_\Lambda(n) = \Lambda\big[M^{-1} Q(\Lambda^T n)\big]\Lambda^{-1}.$$
*Because $n \mapsto \Lambda^T n$ is a linear bijection of $\mathbb{R}^3 \setminus \{0\}$ for every finite rapidity $\lambda \in \mathbb{R}$, rigid tilting never destroys bulk hyperbolicity ($\lambda_{\text{crit}}^{\text{rigid}} = +\infty$).* Loss of hyperbolicity in a tilting body occurs only when changing gravity/contact loads deform $(F_\lambda, S_\lambda)$ into the zero-prestress forbidden zone of Theorem 3.2 or exceed bond fracture strength.

---

## 4. The Kelvin–Voigt Dissipation & Thermodynamic Trilemma

Including symmetric strain-rate viscosity $D^{ABCD}$ adds $H(n)_{ij} = (g F_0)_{iK} D^{KALB} (g F_0)_{jL} n_A n_B$ to the dispersion pencil $(M s^2 + r^2 H(n) s + r^2 Q(n))a = 0$, with mechanical energy identity $\dot E = P_{\text{support}} - \int \dot G : D : \dot G\,d^3X$.

**Theorem 4.1 (Dissipation-Induced UV Blowup vs. Kinematic Decay).** *Assume $Q(n)$ satisfies strict hyperbolicity (Theorem 3.1) with negative-$M$-norm eigenvector $v_-(n)$.*
1. **Strictly passive viscosity blows up in the UV:** If $H(n) \succ 0$ ($\dot E < 0$ on all strain rates), $M^{-1} H(n)$ has one strictly negative eigenvalue $-\mu_- < 0$; as wavenumber $r \to \infty$, $(M s^2 + r^2 H(n) s + r^2 Q(n))a = 0$ has an unstable timelike root $s(r) \sim \mu_- r^2 \to +\infty$, amplifying oscillations by making their negative mechanical energy ever more negative.
2. **Bounded passive criterion:** Among passive viscosities $H(n) \succeq 0$, all modal trajectories at covector $n$ remain bounded as $t \to +\infty$ **if and only if** $H(n) v_-(n) = 0$ (e.g. $D^{xxxx} = D^{yyyy} = \eta > 0$, all other entries $0$, which damps the two spacelike modes while leaving the timelike mode conservative).
3. **Full asymptotic decay requires signature-matched non-passive damping:** Damping *all three* polarizations to rest ($\operatorname{Re} s < 0$) requires $H(n)$ to have inertia $(2, 1, 0)$ aligned with $g$ (e.g. $H(n) = \eta |n|^2 g$, so $-M^{-1} H(n) = -\frac{\eta}{\rho}|n|^2 I_3$), which *increases* mechanical energy ($\dot E > 0$) during timelike relaxation. Furthermore, unrestricted classical kinetic energy admits no normalisable Gibbs velocity distribution $\int_{\mathbb{R}^3} e^{-\beta\rho(v_x^2 + v_y^2 - v_u^2)/2}\,d^3v = \infty$ for any $\beta \in \mathbb{R}$.

---

## 5. Concrete Data Structures, Costs, and Failure Modes (`dichronauts/deformable_matter.py`)

| Component | Primary State Arrays | Memory Footprint | Cost per Step / Call | Failure Modes & Guards |
| :--- | :--- | :--- | :--- | :--- |
| `simulate_pivoting_rod` / `simulate_sliding_rod` | `y: float64[2]` (`lam`, `omega`) | $16$ bytes | Adaptive `DOP853` ($O(1)$ per RHS; exact `scipy.integrate.quad` reference) | Finite-time singularity at $\lambda \to \infty$ (pivoting) or $\lambda_c = \frac{1}{2}\ln 3$ (sliding); stopped cleanly by terminal root event before division by $4 - 3\cosh^2\lambda_c = 0$. |
| `acoustic_pencil_3d` + `kelvin_voigt_eigenvalues_3d` | `C: float64[3,3,3,3]`, `S: float64[3,3]`, `L_mat: float64[6,6]` | $1,008$ bytes | $O(1)$ per covector $n$ ($3\times 3$ / $6\times 6$ eigensolve) | Detects imaginary wave speeds ($\operatorname{Im}\omega > 0$) when prestress $S$ drops toward $0$ (Theorem 3.2) or UV parabolic blowup $s \sim \eta r^2$ when $H v_- \neq 0$. |
| `DeformableLattice2D` + `simulate_deformable_lattice_2d` | `pos, vel: float64[N_V, 2]`, `bonds: int32[N_E, 2]`, `s_ref, k_bond, tension_ref: float64[N_E]`, `alive: bool[N_E]` | $\approx 160 N_V$ bytes ($N_E \approx 4 N_V$) | RK4 step: $4$ vectorised `np.add.at` edge sweeps ($O(N_V)$) | Short-wave $(+,-)$ lattice blowup if `tension_prestress <= 0` or `axial_k_u > 0`; CFL violation during runaway tilt if unfractured (guarded by `fracture_strain_limit` and `blowup_limit`). |
