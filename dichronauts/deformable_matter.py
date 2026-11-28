r"""Toppling rods, continuum hyperbolicity, dissipation, and deformable lattices in Dichronauts.

Implements the exact rigid-body benchmarks from Greg Egan's `03/TopplingExtra.html`
and the deformable continuum and discrete lattice mechanics analysed in
`notes/dichronauts-matter.md` on spatial metric $g = \\operatorname{diag}(1, 1, -1)$
(or $g_2 = \\operatorname{diag}(1, -1)$ in the $(y, u)$ plane) with global time $t$:

1. **Exact Rigid & Segment-Shear Benchmarks (`03/TopplingExtra.html`)**:
   - `simulate_pivoting_rod`: $\\ddot\\lambda = \\frac{3g}{2L}\\sinh\\lambda$, finite-time
     runaway to $\\lambda \\to \\infty$ ($45^\\circ$ null cone), exact elliptic-integral
     blowup time $t_\\infty$, and ground reaction $(R_y, R_u)$.
   - `simulate_sliding_rod`: frictionless horizontal support ($u_{\\text{cm}} = 0$),
     finite-angle rotational-inertia zero at $\\lambda_c = \\tfrac{1}{2}\\ln 3 = \\operatorname{arccosh}(2/\\sqrt{3})$
     ($\\approx 26.565^\\circ$).
   - `prism_shear_profile`: internal shear $S(\\mu)$ across $y_0 = \\mu L$ of a
     pivoting rectangular prism ($L \\times w$), tracking both the parabola vertex
     $\\mu_{\\max}$ and the endpoint-vs-vertex $|S(\\mu)|$ crossover at $v = 2 - \\sqrt{2}$.

2. **3D Continuum Acoustic Pencil, Stiefel-Whitney Zero-Stress Obstruction, and
   Prestressed Objective Solids**:
   - `acoustic_pencil_3d`: computes $Q(n)_{ij} = g_{ij} S^{AB} n_A n_B + g_{iK} C^{KALB} g_{jL} n_A n_B$
     and $B(n) = (\\rho g)^{-1} Q(n)$ for an $SO^+(2,1)$-objective finite-strain
     energy $\\widehat{W}(G)$, $G_{AB} = \\frac{1}{2}(F^T g F - g)_{AB}$.
   - `prestressed_grained_solid_3d`: explicit $SO^+(2,1)$-objective material with
     isotropic reference tension $S = s_0 I_3$ ($s_0 = 3$) and orthotropic $C$
     giving three strictly separated positive squared wave speeds in *every*
     direction $n \\in S^2$, plus exact $SO^+(2,1)$ boost similarity verification.
   - `zero_stress_2d_min_margin`: verifies on $S^1$ the topological obstruction
     ($n_+(C) + n_-(C) \\ge 4 > 3$ in 2D; $4 + 3 = 7 > 6$ in 3D via Stiefel-Whitney
     classes on $\\mathbb{RP}^2$) preventing any zero-prestress ($S^{AB} = 0$)
     objective hyperelastic continuum from achieving strict hyperbolicity.

3. **Kelvin-Voigt / Rayleigh Dissipation Dichotomy**:
   - `kelvin_voigt_eigenvalues_3d`: solves $\\det(s^2 M + r^2 s H(n) + r^2 Q(n)) = 0$,
     contrasting (a) UV self-amplification $\\operatorname{Re} s \\sim \\eta r^2 \\to +\\infty$
     for strictly passive $H(n) \\succ 0$ ($\dot E \\le 0$), (b) bounded motion iff
     $H(n) v_-(n) = 0$, and (c) full decay $\\boldsymbol{\\xi} \\to 0$ for signature-matched
     kinematic damping $H(n) \\propto g$ (where $\\dot E > 0$ on timelike modes).

4. **2D $(y, u)$ Objective Deformable Lattice & Fracture Simulator**:
   - `DeformableLattice2D`, `simulate_deformable_lattice_2d`: explicit velocity-Verlet
     / RK4 integrator for an $N_y \\times N_u$ mass-spring block with $SO^+(1,1)$-invariant
     signed bond intervals $s_e = \\frac{1}{2}(\\Delta y^2 - \\Delta u^2)$, boundary
     support / prestress, unilateral compliant ground at $y = 0$, and brittle bond
     fracture above strain threshold $s_{\\text{fail}}$.

Concrete Data Structures, Costs, and Failure Modes
--------------------------------------------------
- `acoustic_pencil_3d` over `N_dir` sphere points:
  * Memory: `C` (`float64[3,3,3,3]`, `648` B), `S` (`72` B), `ks` (`24 * N_dir` B),
    `B` (`72 * N_dir` B).
  * Cost: $O(N_{\\text{dir}})$ $3\\times 3$ eigensolves (~$10^3 N_{\\text{dir}}$ FLOPs).
- `DeformableLattice2D` ($N_V = N_y N_u$ nodes, $N_E \\approx 4 N_V$ axial+diagonal bonds):
  * Memory: `pos`, `vel` (`16 * N_V` B each), `bonds` (`int32[N_E, 2]`, `8 * N_E` B),
    `s0`, `stiff`, `prestress` (`8 * N_E` B each), `alive` (`1 * N_E` B) $\\approx 160 N_V$ bytes.
  * Cost per RK4 step: $4 \\times O(N_E)$ vectorised edge gather-scatter operations.
  * Failure modes:
    (a) Zero-prestress unbraced or positive-stiffness bonds trigger short-wavelength
        exponential $(+, -)$ lattice modes (matching Continuum Theorem A).
    (b) Toppling tall blocks ($L > w$) without bond fracture accelerate toward the
        $45^\\circ$ null cone until CFL $\\Delta t < \\Delta X / c_{\\max}$ fails; bond
        fracture `|s_e - s_{e,0}| > s_fail` cleaves overloaded shear planes cleanly.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import quad, solve_ivp


G2_METRIC: NDArray[np.float64] = np.diag([1.0, -1.0])
G3_METRIC: NDArray[np.float64] = np.diag([1.0, 1.0, -1.0])

# Critical rapidity of Egan's frictionless sliding rod (`03/TopplingExtra.html#SLIDING`):
SLIDING_CRITICAL_LAMBDA: float = 0.5 * float(np.log(3.0))  # arccosh(2 / sqrt(3))
SLIDING_CRITICAL_DEG: float = float(np.degrees(np.arctan(0.5)))  # ~26.565051177 deg


# ---------------------------------------------------------------------------
# 1. Exact Rigid-Body & Segment-Shear Benchmarks (`03/TopplingExtra.html`)
# ---------------------------------------------------------------------------


@dataclass
class RodTrajectoryResult:
    times: NDArray[np.float64]
    lam: NDArray[np.float64]
    omega: NDArray[np.float64]
    energies: NDArray[np.float64]
    reaction_y: NDArray[np.float64]
    reaction_u: NDArray[np.float64]
    reached_singularity: bool
    t_singularity_est: float | None


def exact_pivoting_blowup_time(L: float, g_grav: float, omega0: float) -> float:
    """Exact finite time $t_\\infty = \\int_0^\\infty [\\omega_0^2 + \\frac{3g}{L}(\\cosh\\lambda - 1)]^{-1/2}d\\lambda$.

    Substitutes $z = e^{-\\lambda/2} \\in (0, 1]$ ($d\\lambda = -2\\,dz/z$,
    $\\cosh\\lambda - 1 = (1 - z^2)^2 / (2 z^2)$) to integrate smoothly on $[0, 1]$
    without floating-point overflow in $\\cosh\\lambda$.
    """
    if omega0 <= 0.0:
        raise ValueError("omega0 must be positive for outward pivoting blowup")
    val, _ = quad(
        lambda z: 2.0
        / np.sqrt((omega0**2) * (z**2) + (1.5 * g_grav / L) * ((1.0 - z**2) ** 2)),
        0.0,
        1.0,
        epsabs=1e-12,
        epsrel=1e-12,
    )
    return float(val)


def exact_sliding_blowup_time(L: float, g_grav: float, omega0: float) -> float:
    """Exact finite time $t_c = \\int_0^{\\lambda_c} \\sqrt{\\frac{4 - 3\\cosh^2\\lambda}{\\omega_0^2 + \\frac{12g}{L}(\\cosh\\lambda - 1)}}\\,d\\lambda$."""
    if omega0 <= 0.0:
        raise ValueError("omega0 must be positive for outward sliding blowup")
    lam_c = SLIDING_CRITICAL_LAMBDA
    val, _ = quad(
        lambda lam: np.sqrt(
            (4.0 - 3.0 * (np.cosh(lam) ** 2))
            / (omega0**2 + (12.0 * g_grav / L) * (np.cosh(lam) - 1.0))
        ),
        0.0,
        lam_c,
        epsabs=1e-12,
        epsrel=1e-12,
        points=[lam_c],
    )
    return float(val)


def simulate_pivoting_rod(
    L: float = 1.0,
    m: float = 1.0,
    g_grav: float = 9.8,
    omega0: float = 0.1,
    lam_cutoff: float = 8.0,
    t_max: float = 20.0,
) -> RodTrajectoryResult:
    """Integrate $\\ddot\\lambda = \\frac{3g}{2L}\\sinh\\lambda$ (`03/TopplingExtra.html#PIVOTING`)."""

    def rhs(_t: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        lam, om = y
        return np.array([om, (1.5 * g_grav / L) * np.sinh(lam)], dtype=np.float64)

    def stop_ev(_t: float, y: NDArray[np.float64]) -> float:
        return lam_cutoff - float(y[0])

    stop_ev.terminal = True  # type: ignore[attr-defined]
    stop_ev.direction = -1.0  # type: ignore[attr-defined]

    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        np.array([0.0, omega0], dtype=np.float64),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        events=stop_ev,
    )
    lam = sol.y[0]
    om = sol.y[1]
    c = np.cosh(lam)
    s = np.sinh(lam)
    energies = 0.5 * L * m * g_grav * c - (1.0 / 6.0) * (L**2) * m * (om**2)
    # Exact reaction components from Egan's 03/TopplingExtra.html#PIVOTING:
    R_u = 0.25 * m * s * (g_grav * (9.0 * c - 6.0) + 2.0 * L * (omega0**2))
    R_y = 0.25 * m * (g_grav * ((1.0 - 3.0 * c) ** 2) + 2.0 * L * c * (omega0**2))

    hit = len(sol.t_events[0]) > 0
    t_est = exact_pivoting_blowup_time(L, g_grav, omega0) if omega0 > 0 else None
    return RodTrajectoryResult(
        times=sol.t,
        lam=lam,
        omega=om,
        energies=energies,
        reaction_y=R_y,
        reaction_u=R_u,
        reached_singularity=hit,
        t_singularity_est=t_est,
    )


def simulate_sliding_rod(
    L: float = 1.0,
    m: float = 1.0,
    g_grav: float = 9.8,
    omega0: float = 0.1,
    delta_cutoff: float = 1e-4,
    t_max: float = 20.0,
) -> RodTrajectoryResult:
    """Integrate the frictionless sliding rod up to $\\lambda_c - \\delta$ (`#SLIDING`)."""
    lam_target = SLIDING_CRITICAL_LAMBDA - delta_cutoff

    def rhs(_t: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        lam, om = y
        c = np.cosh(lam)
        s = np.sinh(lam)
        denom = 4.0 - 3.0 * (c**2)
        # Differentiating -(L^2 m / 24)(4 - 3 c^2) om^2 + (1/2) L m g c = const:
        # -(L^2 / 12)(4 - 3 c^2) om_dot + (L^2 / 4) c s om^2 + (1/2) L g s = 0
        om_dot = s * (6.0 * g_grav / L + 3.0 * c * (om**2)) / denom
        return np.array([om, om_dot], dtype=np.float64)

    def stop_ev(_t: float, y: NDArray[np.float64]) -> float:
        return lam_target - float(y[0])

    stop_ev.terminal = True  # type: ignore[attr-defined]
    stop_ev.direction = -1.0  # type: ignore[attr-defined]

    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        np.array([0.0, omega0], dtype=np.float64),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        events=stop_ev,
    )
    lam = sol.y[0]
    om = sol.y[1]
    c = np.cosh(lam)
    denom = 4.0 - 3.0 * (c**2)
    energies = 0.5 * L * m * g_grav * c - (1.0 / 24.0) * (L**2) * m * (om**2) * denom
    R_y = (
        m
        * (2.0 * g_grav * (4.0 + 3.0 * c * (c - 2.0)) + L * c * (omega0**2))
        / (2.0 * (denom**2))
    )
    R_u = np.zeros_like(R_y)

    hit = len(sol.t_events[0]) > 0
    t_est = exact_sliding_blowup_time(L, g_grav, omega0) if omega0 > 0 else None
    return RodTrajectoryResult(
        times=sol.t,
        lam=lam,
        omega=om,
        energies=energies,
        reaction_y=R_y,
        reaction_u=R_u,
        reached_singularity=hit,
        t_singularity_est=t_est,
    )


def prism_shear_profile(
    mu: NDArray[np.float64],
    L: float,
    w: float,
    m: float,
    g_grav: float,
    lam: float,
    omega0: float,
) -> tuple[NDArray[np.float64], float, float]:
    """Signed shear force $S(\\mu)$ across cut $a = \\mu L$ of a tall prism ($w < L$, `#DISINTEGRATING`).

    Returns `(S_mu, vertex_mu_unclamped, argmax_abs_mu_in_0_1)`.
    """
    if w >= L:
        raise ValueError("Tall-prism outward shear formula requires w < L")
    c = float(np.cosh(lam))
    s = float(np.sinh(lam))
    delta = L**2 - w**2
    om2 = omega0**2 + (3.0 * g_grav / delta) * (L * (c - 1.0) + w * s)
    lam_ddot = 1.5 * g_grav * (L * s + w * c) / delta

    a_bar = 0.5 * L * (1.0 + mu)
    b_bar = 0.5 * w
    S_mu = m * (1.0 - mu) * (b_bar * om2 + a_bar * lam_ddot - g_grav * s)

    v_vertex = float((g_grav * s - 0.5 * w * om2) / (L * lam_ddot))
    # Exact maximiser of |S(mu)| on [0, 1]: compare mu = 0 against vertex if v in (0, 1)
    if 0.0 < v_vertex < 1.0 and ((1.0 - v_vertex) ** 2) > abs(1.0 - 2.0 * v_vertex):
        best_mu = v_vertex
    else:
        best_mu = 0.0
    return S_mu, v_vertex, best_mu


# ---------------------------------------------------------------------------
# 2. 3D Continuum Acoustic Pencil, Stiefel-Whitney Zero-Stress Obstruction,
#    and Prestressed Objective Grained Solids
# ---------------------------------------------------------------------------


def build_sym_elasticity_tensor_from_b(
    b: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Construct a rank-4 tensor $C^{ABCD}$ on $\\mathbb{R}^3$ with minor & major symmetries

    such that for $i \\ne j$, $C^{ijij} = b_{ij}$ and $C^{iijj} = -b_{ij}$ cancel all
    off-diagonal entries of $C^{KALB} n_A n_B$, yielding diagonal $C$-contribution
    $\\operatorname{diag}(\\sum_B b_{1B} n_B^2, \\sum_B b_{2B} n_B^2, \\sum_B b_{3B} n_B^2)$.
    """
    C = np.zeros((3, 3, 3, 3), dtype=np.float64)
    for i in range(3):
        C[i, i, i, i] = b[i, i]
        for j in range(3):
            if i != j:
                val = b[i, j]
                # Minor + major symmetries for pair (i,i)-(j,j):
                C[i, i, j, j] = -val
                # Minor + major symmetries for shear pair (i,j)-(i,j):
                C[i, j, i, j] = val
                C[j, i, i, j] = val
                C[i, j, j, i] = val
                C[j, i, j, i] = val
    return C


def prestressed_grained_solid_3d(
    s0: float = 3.0,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return `(C_tensor, S_prestress)` for an $SO^+(2,1)$-objective strictly hyperbolic solid.

    Uses finite-strain energy $\\widehat{W}(G) = s_0 \\operatorname{tr}(G) + \\frac{1}{2} C[G, G]$
    at $F_0 = I_3$. For unit covector $n$ ($|n|^2 = 1$) and $s_0 = 3$, the three exact
    squared wave speeds at $\\rho = 1$ are:
    $$\\omega_1^2(n) = 3 + d_1(n) > \\omega_2^2(n) = 3 + d_2(n) > \\omega_3^2(n) = 3 - d_3(n) \\ge 1.$$
    """
    b = np.array(
        [
            [4.0, 3.0, 2.0],
            [3.0, 2.0, 1.0],
            [2.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    )
    C = build_sym_elasticity_tensor_from_b(b)
    S = s0 * np.eye(3, dtype=np.float64)
    return C, S


def acoustic_pencil_3d(
    C: NDArray[np.float64],
    S: NDArray[np.float64],
    n: NDArray[np.float64],
    F0: NDArray[np.float64] | None = None,
    rho: float = 1.0,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Compute `(Q(n), B(n) = (rho g)^{-1} Q(n))` for covector `n` in $(x, y, u)$ space.

    Formula:
    $$\\mathcal{A}_{iA jB} = g_{ij} S^{AB} + (g F_0)_{iK} C^{KALB} (g F_0)_{jL}, \\qquad
      Q(n)_{ij} = \\mathcal{A}_{iA jB} n_A n_B.$$
    """
    F = np.eye(3, dtype=np.float64) if F0 is None else F0
    gF = G3_METRIC @ F
    geom = float(n @ S @ n) * G3_METRIC
    mat_core = np.einsum("kalb,a,b->kl", C, n, n)
    Q = geom + gF @ mat_core @ gF.T
    B = (1.0 / rho) * (G3_METRIC @ Q)  # since g^{-1} == g
    return Q, B


def so21_boost_yu(lam: float) -> NDArray[np.float64]:
    """Active spatial $SO^+(2,1)$ boost in the $(y, u)$ plane preserving $g = \\operatorname{diag}(1,1,-1)$."""
    c = float(np.cosh(lam))
    s = float(np.sinh(lam))
    return np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, c, s],
            [0.0, s, c],
        ],
        dtype=np.float64,
    )


def zero_stress_2d_min_margin(c_voigt_2d: NDArray[np.float64], n_angles: int = 720) -> float:
    """Evaluate $\\min_{\\theta \\in [0, \\pi)} \\min(\\operatorname{tr} B, \\det B, \\Delta(B))$ at $S^{AB} = 0$.

    By our topological obstruction theorem ($n_+(C) + n_-(C) \\ge 2 + 2 = 4 > 3 = \\dim\\operatorname{Sym}_2(\\mathbb{R})$),
    this margin is $\\le 0$ for **every** symmetric $3\\times 3$ matrix `c_voigt_2d = [c11, c22, c33, c12, c13, c23]`.
    """
    c11, c22, c33, c12, c13, c23 = c_voigt_2d
    th = np.linspace(0.0, np.pi, n_angles, endpoint=False)
    ct, st = np.cos(th), np.sin(th)
    A11 = c11 * ct**2 + 2.0 * c13 * ct * st + c33 * st**2
    A22 = c33 * ct**2 + 2.0 * c23 * ct * st + c22 * st**2
    A12 = -c13 * ct**2 - (c12 + c33) * ct * st - c23 * st**2
    trB = A11 - A22
    detB = -A11 * A22 + A12**2
    discB = (A11 + A22) ** 2 - 4.0 * (A12**2)
    return float(np.min(np.minimum(np.minimum(trB, detB), discB)))


# ---------------------------------------------------------------------------
# 3. Kelvin-Voigt / Rayleigh Dissipation Eigenvalue Analysis
# ---------------------------------------------------------------------------


def kelvin_voigt_eigenvalues_3d(
    Q_n: NDArray[np.float64],
    H_n: NDArray[np.float64],
    r_wavenumber: float,
    rho: float = 1.0,
) -> NDArray[np.complex128]:
    """Return the 6 temporal exponents $s \\in \\mathbb{C}$ of $(M s^2 + r^2 H(n) s + r^2 Q(n))a = 0$.

    Reduces to the $6\\times 6$ companion generator
    $$L = \\begin{pmatrix} 0 & I_3 \\\\ -r^2 M^{-1} Q(n) & -r^2 M^{-1} H(n) \\end{pmatrix}.$$
    """
    Minv = (1.0 / rho) * G3_METRIC
    Z = np.zeros((3, 3), dtype=np.float64)
    I3 = np.eye(3, dtype=np.float64)
    L_mat = np.block(
        [
            [Z, I3],
            [-(r_wavenumber**2) * (Minv @ Q_n), -(r_wavenumber**2) * (Minv @ H_n)],
        ]
    )
    return np.linalg.eigvals(L_mat)


# ---------------------------------------------------------------------------
# 4. 2D (y, u) Objective Deformable Mass-Spring Lattice & Toppling/Fracture Solver
# ---------------------------------------------------------------------------


@dataclass
class DeformableLattice2D:
    """2D $(y, u)$ lattice of point masses with $SO^+(1,1)$-objective central bonds."""

    N_y: int
    N_u: int
    dy: float
    du: float
    node_mass: float
    pos0: NDArray[np.float64]  # (N_nodes, 2) in (y, u) order
    bonds: NDArray[np.int32]  # (N_bonds, 2)
    s_ref: NDArray[np.float64]  # reference signed interval 0.5*(dy^2 - du^2)
    k_bond: NDArray[np.float64]  # U''(s_ref) quadratic stiffness
    tension_ref: NDArray[np.float64]  # U'(s_ref) prestress coefficient
    pinned_mask: NDArray[np.bool_]  # (N_nodes,)


@dataclass
class LatticeSimulationResult:
    times: NDArray[np.float64]
    energies: NDArray[np.float64]
    com_y: NDArray[np.float64]
    com_u: NDArray[np.float64]
    broken_bond_counts: NDArray[np.int32]
    final_pos: NDArray[np.float64]
    final_vel: NDArray[np.float64]
    final_alive_bonds: NDArray[np.bool_]
    blew_up: bool


def build_grained_block_lattice_2d(
    N_y: int,
    N_u: int,
    height_L: float,
    width_w: float,
    total_mass: float = 1.0,
    tension_prestress: float = 15.0,
    axial_k_y: float = 40.0,
    axial_k_u: float = -15.0,
    diag_k: float = 10.0,
    pin_bottom: bool = True,
    pin_all_boundary: bool = False,
) -> DeformableLattice2D:
    """Construct an $N_y \\times N_u$ grained block in $(y, u)$ with $SO^+(1,1)$-invariant bonds.

    Each bond $e = (i \\to j)$ uses signed interval $s_e = \\frac{1}{2}(\\Delta y^2 - \\Delta u^2)$
    and potential $\\phi_e(s_e) = T_e (s_e - s_{e,0}) + \\frac{1}{2} k_e (s_e - s_{e,0})^2$,
    so the exact tangent bond Hessian at $r_{e,0}$ is $K_e = T_e g_2 + k_e (g_2 r_{e,0})(g_2 r_{e,0})^T$.
    When $T_e > 0$ (held by pinned boundary or cohesive prestress) and $k_{\\text{axial},u} < 0 < k_{\\text{axial},y}$,
    $M^{-1} K_{\\text{assembled}}$ has strictly positive real squared frequencies!
    """
    dy = height_L / (N_y - 1)
    du = width_w / (N_u - 1)
    ys = np.linspace(0.0, height_L, N_y)
    us = np.linspace(0.0, width_w, N_u)
    YY, UU = np.meshgrid(ys, us, indexing="ij")
    pos0 = np.stack([YY.ravel(), UU.ravel()], axis=1)
    n_nodes = N_y * N_u
    node_mass = total_mass / n_nodes

    def nid(iy: int, iu: int) -> int:
        return iy * N_u + iu

    edge_list: list[tuple[int, int]] = []
    k_list: list[float] = []
    t_list: list[float] = []

    for iy in range(N_y):
        for iu in range(N_u):
            # Vertical bond (spacelike):
            if iy + 1 < N_y:
                edge_list.append((nid(iy, iu), nid(iy + 1, iu)))
                k_list.append(axial_k_y)
                t_list.append(tension_prestress)
            # Horizontal bond (timelike):
            if iu + 1 < N_u:
                edge_list.append((nid(iy, iu), nid(iy, iu + 1)))
                k_list.append(axial_k_u)
                t_list.append(tension_prestress)
            # Diagonals (shear):
            if iy + 1 < N_y and iu + 1 < N_u:
                edge_list.append((nid(iy, iu), nid(iy + 1, iu + 1)))
                k_list.append(diag_k)
                t_list.append(0.5 * tension_prestress)
                edge_list.append((nid(iy + 1, iu), nid(iy, iu + 1)))
                k_list.append(diag_k)
                t_list.append(0.5 * tension_prestress)

    bonds = np.asarray(edge_list, dtype=np.int32)
    dr0 = pos0[bonds[:, 1]] - pos0[bonds[:, 0]]
    s_ref = 0.5 * (dr0[:, 0] ** 2 - dr0[:, 1] ** 2)

    pinned = np.zeros(n_nodes, dtype=np.bool_)
    for iy in range(N_y):
        for iu in range(N_u):
            if pin_all_boundary and (
                iy == 0 or iy == N_y - 1 or iu == 0 or iu == N_u - 1
            ):
                pinned[nid(iy, iu)] = True
            elif pin_bottom and iy == 0:
                pinned[nid(iy, iu)] = True

    return DeformableLattice2D(
        N_y=N_y,
        N_u=N_u,
        dy=dy,
        du=du,
        node_mass=node_mass,
        pos0=pos0,
        bonds=bonds,
        s_ref=s_ref,
        k_bond=np.asarray(k_list, dtype=np.float64),
        tension_ref=np.asarray(t_list, dtype=np.float64),
        pinned_mask=pinned,
    )


def lattice_tangent_spectrum_2d(lat: DeformableLattice2D) -> NDArray[np.complex128]:
    """Compute exact linearised squared frequencies $\\omega^2$ of all free lattice DOFs at `pos0`."""
    n_nodes = lat.pos0.shape[0]
    free_nodes = np.where(~lat.pinned_mask)[0]
    n_free = len(free_nodes)
    node_to_free = {int(nd): k for k, nd in enumerate(free_nodes)}

    K_full = np.zeros((2 * n_free, 2 * n_free), dtype=np.float64)
    for e_idx in range(lat.bonds.shape[0]):
        i_nd, j_nd = int(lat.bonds[e_idx, 0]), int(lat.bonds[e_idx, 1])
        r0 = lat.pos0[j_nd] - lat.pos0[i_nd]
        l0 = G2_METRIC @ r0  # covector (dy, -du)
        Ke = lat.tension_ref[e_idx] * G2_METRIC + lat.k_bond[e_idx] * np.outer(l0, l0)
        for a_nd, sgn_a in [(i_nd, -1.0), (j_nd, 1.0)]:
            if a_nd not in node_to_free:
                continue
            ia = 2 * node_to_free[a_nd]
            for b_nd, sgn_b in [(i_nd, -1.0), (j_nd, 1.0)]:
                if b_nd not in node_to_free:
                    continue
                ib = 2 * node_to_free[b_nd]
                K_full[ia : ia + 2, ib : ib + 2] += (sgn_a * sgn_b) * Ke

    # Multiply by M^{-1} = (1 / node_mass) * block_diag(G2_METRIC):
    Minv_diag = np.tile(np.array([1.0, -1.0], dtype=np.float64), n_free) / lat.node_mass
    B_dyn = Minv_diag[:, None] * K_full
    return np.linalg.eigvals(B_dyn)


def simulate_deformable_lattice_2d(
    lat: DeformableLattice2D,
    pos_init: NDArray[np.float64],
    vel_init: NDArray[np.float64],
    dt: float,
    n_steps: int,
    *,
    g_grav: float = 0.0,
    ground_k: float = 0.0,
    damping_y: float = 0.0,
    damping_u_kinematic: float = 0.0,
    fracture_strain_limit: float | None = None,
    compensate_prestress_forces: bool = True,
    record_every: int = 10,
    blowup_limit: float = 1e5,
) -> LatticeSimulationResult:
    """RK4 integrator for 2D $(y, u)$ deformable lattice with optional fracture & ground.

    If `compensate_prestress_forces=True`, adds static dead-load traction $-f_{\\text{pre}}(pos_0)$
    on unpinned boundary nodes so `pos0` is an exact stress-balanced reference state before
    applying gravity or an angular velocity kick!
    """
    pos = pos_init.copy()
    vel = vel_init.copy()
    vel[lat.pinned_mask] = 0.0
    alive = np.ones(lat.bonds.shape[0], dtype=np.bool_)

    def bond_forces_and_energy(
        p: NDArray[np.float64], alive_mask: NDArray[np.bool_]
    ) -> tuple[NDArray[np.float64], float]:
        dr = p[lat.bonds[:, 1]] - p[lat.bonds[:, 0]]
        s_cur = 0.5 * (dr[:, 0] ** 2 - dr[:, 1] ** 2)
        ds = s_cur - lat.s_ref
        w_active = alive_mask.astype(np.float64)
        # dphi/ds = T_e + k_e * ds; covector l = (dy, -du)
        dphi_ds = w_active * (lat.tension_ref + lat.k_bond * ds)
        f_cov_y = dphi_ds * dr[:, 0]
        f_cov_u = dphi_ds * (-dr[:, 1])

        f_nodes = np.zeros_like(p)
        np.add.at(f_nodes[:, 0], lat.bonds[:, 0], f_cov_y)
        np.add.at(f_nodes[:, 1], lat.bonds[:, 0], f_cov_u)
        np.add.at(f_nodes[:, 0], lat.bonds[:, 1], -f_cov_y)
        np.add.at(f_nodes[:, 1], lat.bonds[:, 1], -f_cov_u)

        pot = float(
            np.sum(w_active * (lat.tension_ref * ds + 0.5 * lat.k_bond * (ds**2)))
        )
        return f_nodes, pot

    f_dead = np.zeros_like(pos)
    if compensate_prestress_forces:
        f0, _ = bond_forces_and_energy(lat.pos0, alive)
        f_dead = -f0

    def accel(
        p: NDArray[np.float64], v: NDArray[np.float64], alive_mask: NDArray[np.bool_]
    ) -> NDArray[np.float64]:
        f_cov, _ = bond_forces_and_energy(p, alive_mask)
        f_cov = f_cov + f_dead
        # Gravity covector: -d/dy(m g y) = -m g e_y
        f_cov[:, 0] -= lat.node_mass * g_grav
        # Unilateral ground spring at y < 0:
        if ground_k > 0.0:
            pen = np.minimum(0.0, p[:, 0])
            f_cov[:, 0] -= ground_k * pen
        # Covariant damping on y vs kinematic damping on u:
        # Note M a = f_cov => a_y = f_cov_y / m, a_u = -f_cov_u / m!
        a = np.empty_like(p)
        a[:, 0] = f_cov[:, 0] / lat.node_mass - damping_y * v[:, 0]
        a[:, 1] = -f_cov[:, 1] / lat.node_mass - damping_u_kinematic * v[:, 1]
        a[lat.pinned_mask] = 0.0
        return a

    def total_energy(
        p: NDArray[np.float64], v: NDArray[np.float64], alive_mask: NDArray[np.bool_]
    ) -> float:
        _, pot = bond_forces_and_energy(p, alive_mask)
        work_dead = -float(np.sum(f_dead * (p - lat.pos0)))
        grav = float(np.sum(lat.node_mass * g_grav * p[:, 0]))
        gnd = (
            float(0.5 * ground_k * np.sum(np.minimum(0.0, p[:, 0]) ** 2))
            if ground_k > 0.0
            else 0.0
        )
        kin = float(0.5 * lat.node_mass * np.sum(v[:, 0] ** 2 - v[:, 1] ** 2))
        return kin + pot + work_dead + grav + gnd

    times = [0.0]
    energies = [total_energy(pos, vel, alive)]
    com_y = [float(np.mean(pos[:, 0]))]
    com_u = [float(np.mean(pos[:, 1]))]
    broken_counts = [0]
    blew_up = False

    for step in range(1, n_steps + 1):
        k1_x = vel
        k1_v = accel(pos, vel, alive)

        p2 = pos + 0.5 * dt * k1_x
        v2 = vel + 0.5 * dt * k1_v
        k2_x = v2
        k2_v = accel(p2, v2, alive)

        p3 = pos + 0.5 * dt * k2_x
        v3 = vel + 0.5 * dt * k2_v
        k3_x = v3
        k3_v = accel(p3, v3, alive)

        p4 = pos + dt * k3_x
        v4 = vel + dt * k3_v
        k4_x = v4
        k4_v = accel(p4, v4, alive)

        pos = pos + (dt / 6.0) * (k1_x + 2.0 * k2_x + 2.0 * k3_x + k4_x)
        vel = vel + (dt / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)
        pos[lat.pinned_mask] = pos_init[lat.pinned_mask]
        vel[lat.pinned_mask] = 0.0

        if fracture_strain_limit is not None:
            dr = pos[lat.bonds[:, 1]] - pos[lat.bonds[:, 0]]
            s_cur = 0.5 * (dr[:, 0] ** 2 - dr[:, 1] ** 2)
            over = np.abs(s_cur - lat.s_ref) > fracture_strain_limit
            alive = alive & (~over)

        t_now = step * dt
        max_coord = float(np.max(np.abs(pos)))
        if (not np.isfinite(max_coord)) or max_coord > blowup_limit:
            blew_up = True
            times.append(t_now)
            energies.append(total_energy(pos, vel, alive))
            com_y.append(float(np.mean(pos[:, 0])))
            com_u.append(float(np.mean(pos[:, 1])))
            broken_counts.append(int(np.sum(~alive)))
            break

        if (step % record_every) == 0 or step == n_steps:
            times.append(t_now)
            energies.append(total_energy(pos, vel, alive))
            com_y.append(float(np.mean(pos[:, 0])))
            com_u.append(float(np.mean(pos[:, 1])))
            broken_counts.append(int(np.sum(~alive)))

    return LatticeSimulationResult(
        times=np.asarray(times, dtype=np.float64),
        energies=np.asarray(energies, dtype=np.float64),
        com_y=np.asarray(com_y, dtype=np.float64),
        com_u=np.asarray(com_u, dtype=np.float64),
        broken_bond_counts=np.asarray(broken_counts, dtype=np.int32),
        final_pos=pos,
        final_vel=vel,
        final_alive_bonds=alive,
        blew_up=blew_up,
    )
