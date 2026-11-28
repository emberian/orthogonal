"""1+1D interacting Riemannian field evolution and 2D T^2 boundary-value solvers.

Implements the mathematical objects analysed in `notes/primary-audit.md` and
`notes/interacting-1d.md` for Greg Egan's *Orthogonal* (`(+,+,+,+)` metric
signature, reduced to 1+1 dimensions `(x, t)`):

1. **Riemannian complex Klein-Gordon field** (`ScalarFieldState`,
   `evolve_riemannian_scalar`):
   $$(\\partial_t^2 + \\partial_x^2 + m^2)\\varphi \\mp \\lambda |\\varphi|^2 \\varphi = 0$$
   both unprojected on $S^1_{L_x}$ and sharp-band-projected onto $|k| \\le \\Lambda$.

2. **Coupled 1+1D Riemannian Dirac-Proca / RQED** (`DiracProcaState1D`,
   `evolve_dirac_proca_1d`, `evolve_dirac_proca_k0`, `floquet_su11_dirac`):
   Follows Egan's conventions (`07/QMExtra.html#DIRAC`, `#CEM`) with Hermitian
   $\\gamma^t = \\sigma_z$, $\\gamma^x = \\sigma_x$, skew-Hermitian
   $\\alpha^x = \\gamma^t\\gamma^x = i\\sigma_y$, Dirac conjugate $\\psi^\\dagger$
   (no $\\gamma^t$), current $j^\\mu = e\\psi^\\dagger\\gamma^\\mu\\psi$, and exact
   canonical Proca phase-space $(A_x, E_x)$ with algebraic temporal potential
   $A_t = (\\partial_x E_x - P_{\\le\\Lambda_A} j^t) / m_{\\text{ph}}^2$.

3. **Global 2D Euclidean Boundary-Value Solver on $T^2 = S^1_{L_x} \\times S^1_{L_t}$**
   (`TorusGrid2D`, `solve_nonlinear_scalar_t2`, `solve_coupled_dirac_proca_t2`):
   Preconditioned Jacobian-Free Newton-Krylov (`gmres` with exact analytical
   Frechet-derivative matvecs via 2D FFTs) for nonlinear scalar and coupled
   Dirac-Proca equations on the compact 2-torus, including Fredholm resonance
   detection on $K_2$ and Matsubara antiperiodic spin structures.

Concrete Data Structures, Costs, and Failure Modes
--------------------------------------------------
- `SpectralGrid1D(L_x, N_x, cutoff)`:
  * Memory: `x` (`8*N_x` B) + `k` (`8*N_x` B) + `mask` (`1*N_x` B) = `17*N_x` bytes.
  * Cost per projection / derivative: 1 forward + 1 inverse 1D FFT = $O(N_x \\log N_x)$
    complex64/complex128 ops (~$10 N_x \\log_2 N_x$ FLOPs).
  * Failure modes: spatial aliasing if `N_x` cannot resolve $3\\Lambda$ (cubic
    scalar) or $2\\Lambda_\\psi + \\Lambda_A$ (Dirac-Proca); mitigated by choosing
    $N_x > 2 (2\\Lambda_\\psi + \\Lambda_A) L_x / (2\\pi)$.
- `DiracProcaState1D`:
  * Memory: `psi` (`complex128[2, N_x]`, `32*N_x` B) + `A_x` (`float64[N_x]`,
    `8*N_x` B) + `E_x` (`float64[N_x]`, `8*N_x` B) = `48*N_x` bytes.
  * Cost per RK4 step: 4 RHS evaluations, each doing 6 1D FFTs of length `N_x`
    ($O(N_x \\log N_x)$).
  * Physical/numerical failure modes:
    (a) Unprojected super-band Hadamard growth $\\exp(\\sqrt{k^2 - m^2}\\,t)$
        overflowing IEEE-754 `float64` (`~1.8e308`); caught cleanly by terminal
        `blowup_threshold`.
    (b) Genuine finite-time ODE blowup $(t_* - t)^{-4}$ even at $k = 0$ where
        fixed-step RK4 loses accuracy near $t_*$; `evolve_dirac_proca_k0` uses
        adaptive 8th-order Dormand-Prince (`DOP853`) with an exact terminal root
        event.
- `TorusGrid2D(L_x, L_t, N_x, N_t)`:
  * Memory: `kx`, `kt_boson`, `kt_fermion`, `k2_boson`, `k2_fermion`
    (`~32 * N_x * N_t` bytes); Newton-Krylov vector in `solve_coupled_dirac_proca_t2`
    packs `(Re psi, Im psi, A_t, A_x)` into `float64[6 * N_x * N_t]` (`48*N_x*N_t` B).
  * Cost per GMRES matvec: 6 2D FFT pairs = $O(N_x N_t \\log(N_x N_t))$ FLOPs,
    avoiding the $O((6 N_x N_t)^3)$ dense Jacobian factorization.
  * Failure modes: non-invertible linearisation when `(L_x, L_t, m, m_ph)` hits a
    Diophantine Helmholtz resonance $k_x^2 + k_t^2 = m_{\\text{ph}}^2$ ($K_2 \\neq \\emptyset$)
    without Fredholm source orthogonality, or near a nonlinear turning-point
    bifurcation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.sparse.linalg import LinearOperator, gmres


# ---------------------------------------------------------------------------
# 1+1D Spectral Grid and Projector
# ---------------------------------------------------------------------------


_UNSET: object = object()


@dataclass(frozen=True)
class SpectralGrid1D:
    """Periodic 1D spatial Fourier grid on $[0, L_x)$ with optional sharp band cutoff."""

    L_x: float
    N_x: int
    cutoff: float | None = None

    def __post_init__(self) -> None:
        if self.L_x <= 0.0:
            raise ValueError(f"L_x must be positive, got {self.L_x}")
        if self.N_x < 4 or (self.N_x % 2) != 0:
            raise ValueError(f"N_x must be an even integer >= 4, got {self.N_x}")

    @property
    def dx(self) -> float:
        return self.L_x / self.N_x

    @property
    def x(self) -> NDArray[np.float64]:
        return np.linspace(0.0, self.L_x, self.N_x, endpoint=False, dtype=np.float64)

    @property
    def k(self) -> NDArray[np.float64]:
        return 2.0 * np.pi * np.fft.fftfreq(self.N_x, d=self.dx)

    @property
    def mask(self) -> NDArray[np.bool_]:
        if self.cutoff is None:
            return np.ones(self.N_x, dtype=np.bool_)
        return np.abs(self.k) <= (self.cutoff + 1e-12)

    def mask_for(self, cutoff: float | None) -> NDArray[np.bool_]:
        if cutoff is None:
            return np.ones(self.N_x, dtype=np.bool_)
        return np.abs(self.k) <= (cutoff + 1e-12)

    def project_complex(
        self, u: NDArray[np.complex128], cutoff: float | None | object = _UNSET
    ) -> NDArray[np.complex128]:
        c = self.cutoff if cutoff is _UNSET else cutoff
        if c is None:
            return u
        assert isinstance(c, (int, float))
        m = self.mask_for(float(c))
        return np.fft.ifft(np.fft.fft(u, axis=-1) * m, axis=-1)

    def project_real(
        self, u: NDArray[np.float64], cutoff: float | None | object = _UNSET
    ) -> NDArray[np.float64]:
        c = self.cutoff if cutoff is _UNSET else cutoff
        if c is None:
            return u
        assert isinstance(c, (int, float))
        m = self.mask_for(float(c))
        return np.fft.ifft(np.fft.fft(u, axis=-1) * m, axis=-1).real

    def dx_complex(self, u: NDArray[np.complex128]) -> NDArray[np.complex128]:
        return np.fft.ifft(1j * self.k * np.fft.fft(u, axis=-1), axis=-1)

    def dx_real(self, u: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.fft.ifft(1j * self.k * np.fft.fft(u, axis=-1), axis=-1).real

    def dxx_complex(self, u: NDArray[np.complex128]) -> NDArray[np.complex128]:
        return np.fft.ifft(-(self.k**2) * np.fft.fft(u, axis=-1), axis=-1)

    def out_of_band_l2(self, u: NDArray[np.Any], cutoff: float) -> float:
        u_hat = np.fft.fft(u, axis=-1)
        outside = ~self.mask_for(cutoff)
        # Parseval on [0, L_x): integral |u|^2 dx = (L_x / N_x^2) sum |u_hat|^2
        power = np.sum(np.abs(u_hat[..., outside]) ** 2)
        return float(np.sqrt((self.L_x / (self.N_x**2)) * power))


# ---------------------------------------------------------------------------
# Model 1: 1+1D Interacting Riemannian Complex Klein-Gordon Field
# ---------------------------------------------------------------------------


@dataclass
class ScalarFieldState:
    """Canonical phase-space state $(\\varphi, \\Pi = \\dot\\varphi)$ of a complex scalar field."""

    phi: NDArray[np.complex128]
    pi: NDArray[np.complex128]


@dataclass
class ScalarEvolutionResult:
    times: NDArray[np.float64]
    energies: NDArray[np.float64]
    charges: NDArray[np.float64]
    l2_norms: NDArray[np.float64]
    out_of_band_norms: NDArray[np.float64]
    final_state: ScalarFieldState
    blew_up: bool
    blowup_time: float | None


def scalar_hamiltonian(
    grid: SpectralGrid1D,
    state: ScalarFieldState,
    mass: float,
    coupling: float,
) -> float:
    """Exact Riemannian scalar Hamiltonian (`07/QMExtra.html#CQS` + quartic self-interaction).

    $$H_{RS} = \\int_0^{L_x} \\Big(|\\Pi|^2 - |\\partial_x \\varphi|^2 + m^2 |\\varphi|^2
               + \\tfrac{\\lambda}{2} |\\varphi|^4\\Big)\\,dx.$$

    For $\\lambda \\ge 0$ ("defocusing" relative to $H_{RS}$) and $\\varphi \\in PW_\\Lambda$
    with $\\Lambda < m$, $(m^2 - k^2) \\ge m^2 - \\Lambda^2 > 0$ makes $H_{RS}$ strictly
    coercive on $PW_\\Lambda \\times PW_\\Lambda$.
    """
    dphi = grid.dx_complex(state.phi)
    density = (
        np.abs(state.pi) ** 2
        - np.abs(dphi) ** 2
        + (mass**2) * (np.abs(state.phi) ** 2)
        + 0.5 * coupling * (np.abs(state.phi) ** 4)
    )
    return float(np.sum(density) * grid.dx)


def scalar_charge(grid: SpectralGrid1D, state: ScalarFieldState) -> float:
    """Conserved U(1) Noether charge $Q = i \\int (\\varphi^* \\Pi - \\Pi^* \\varphi)\\,dx$."""
    density = -2.0 * np.imag(np.conj(state.phi) * state.pi)
    return float(np.sum(density) * grid.dx)


def evolve_riemannian_scalar(
    grid: SpectralGrid1D,
    state0: ScalarFieldState,
    mass: float,
    coupling: float,
    dt: float,
    n_steps: int,
    *,
    projected: bool = True,
    band_reference: float | None = None,
    record_every: int = 1,
    blowup_threshold: float = 1e6,
) -> ScalarEvolutionResult:
    """Integrate $(\\partial_t^2 + \\partial_x^2 + m^2)\\varphi + \\lambda |\\varphi|^2\\varphi = 0$.

    Note on sign: since $\\ddot\\varphi = -\\partial_x^2\\varphi - m^2\\varphi - \\lambda|\\varphi|^2\\varphi$,
    $\\lambda > 0$ corresponds to $+\\frac{\\lambda}{2}|\\varphi|^4$ in $H_{RS}$ (coercive inside
    $|k| \\le \\Lambda < m$), whereas $\\lambda < 0$ is focusing and can blow up inside the band.
    """
    cutoff = grid.cutoff if projected else None
    ref_cutoff = band_reference if band_reference is not None else (grid.cutoff or mass)

    phi = grid.project_complex(state0.phi.copy(), cutoff)
    pi = grid.project_complex(state0.pi.copy(), cutoff)

    def rhs(
        p_phi: NDArray[np.complex128], p_pi: NDArray[np.complex128]
    ) -> tuple[NDArray[np.complex128], NDArray[np.complex128]]:
        dphi_dt = p_pi
        nonlin = coupling * (np.abs(p_phi) ** 2) * p_phi
        if cutoff is not None:
            nonlin = grid.project_complex(nonlin, cutoff)
        dpi_dt = -grid.dxx_complex(p_phi) - (mass**2) * p_phi - nonlin
        if cutoff is not None:
            dpi_dt = grid.project_complex(dpi_dt, cutoff)
        return dphi_dt, dpi_dt

    times = [0.0]
    cur0 = ScalarFieldState(phi=phi.copy(), pi=pi.copy())
    energies = [scalar_hamiltonian(grid, cur0, mass, coupling)]
    charges = [scalar_charge(grid, cur0)]
    l2_norms = [float(np.sqrt(np.sum(np.abs(phi) ** 2) * grid.dx))]
    oob_norms = [grid.out_of_band_l2(phi, ref_cutoff)]

    blew_up = False
    blowup_time: float | None = None

    for step in range(1, n_steps + 1):
        k1_phi, k1_pi = rhs(phi, pi)
        k2_phi, k2_pi = rhs(phi + 0.5 * dt * k1_phi, pi + 0.5 * dt * k1_pi)
        k3_phi, k3_pi = rhs(phi + 0.5 * dt * k2_phi, pi + 0.5 * dt * k2_pi)
        k4_phi, k4_pi = rhs(phi + dt * k3_phi, pi + dt * k3_pi)

        phi = phi + (dt / 6.0) * (k1_phi + 2.0 * k2_phi + 2.0 * k3_phi + k4_phi)
        pi = pi + (dt / 6.0) * (k1_pi + 2.0 * k2_pi + 2.0 * k3_pi + k4_pi)
        if cutoff is not None:
            phi = grid.project_complex(phi, cutoff)
            pi = grid.project_complex(pi, cutoff)

        t_now = step * dt
        max_amp = float(np.max(np.abs(phi)))
        if (not np.isfinite(max_amp)) or max_amp > blowup_threshold:
            blew_up = True
            blowup_time = t_now
            cur = ScalarFieldState(phi=phi.copy(), pi=pi.copy())
            times.append(t_now)
            energies.append(scalar_hamiltonian(grid, cur, mass, coupling))
            charges.append(scalar_charge(grid, cur))
            l2_norms.append(float(np.sqrt(np.sum(np.abs(phi) ** 2) * grid.dx)))
            oob_norms.append(grid.out_of_band_l2(phi, ref_cutoff))
            break

        if (step % record_every) == 0 or step == n_steps:
            cur = ScalarFieldState(phi=phi.copy(), pi=pi.copy())
            times.append(t_now)
            energies.append(scalar_hamiltonian(grid, cur, mass, coupling))
            charges.append(scalar_charge(grid, cur))
            l2_norms.append(float(np.sqrt(np.sum(np.abs(phi) ** 2) * grid.dx)))
            oob_norms.append(grid.out_of_band_l2(phi, ref_cutoff))

    return ScalarEvolutionResult(
        times=np.asarray(times, dtype=np.float64),
        energies=np.asarray(energies, dtype=np.float64),
        charges=np.asarray(charges, dtype=np.float64),
        l2_norms=np.asarray(l2_norms, dtype=np.float64),
        out_of_band_norms=np.asarray(oob_norms, dtype=np.float64),
        final_state=ScalarFieldState(phi=phi, pi=pi),
        blew_up=blew_up,
        blowup_time=blowup_time,
    )


# ---------------------------------------------------------------------------
# Model 2: Coupled 1+1D Riemannian Dirac-Proca (Egan RQED in 1+1D)
# ---------------------------------------------------------------------------

GAMMA_T_2D: NDArray[np.complex128] = np.array(
    [[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128
)
GAMMA_X_2D: NDArray[np.complex128] = np.array(
    [[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128
)
# Skew-Hermitian velocity operator alpha^x = gamma^t gamma^x = i sigma_y:
ALPHA_X_2D: NDArray[np.complex128] = GAMMA_T_2D @ GAMMA_X_2D


@dataclass(frozen=True)
class DiracProcaParams1D:
    """Parameters for 1+1D Riemannian Dirac-Proca (`07/QMExtra.html#CEM`)."""

    m: float
    m_ph: float
    e: float
    cutoff_psi: float | None = None
    cutoff_A: float | None = None


@dataclass
class DiracProcaState1D:
    """Canonical state $(\\psi, A_x, E_x)$ on `SpectralGrid1D` (`48 * N_x` bytes)."""

    psi: NDArray[np.complex128]  # shape (2, N_x)
    A_x: NDArray[np.float64]  # shape (N_x,)
    E_x: NDArray[np.float64]  # shape (N_x,), canonical conjugate E_x = d_t A_x - d_x A_t


@dataclass
class DiracProcaEvolutionResult:
    times: NDArray[np.float64]
    energies: NDArray[np.float64]
    krein_charges: NDArray[np.float64]
    psi_l2_norms: NDArray[np.float64]
    div_A_l2_norms: NDArray[np.float64]
    oob_A_norms: NDArray[np.float64]
    final_state: DiracProcaState1D
    blew_up: bool
    blowup_time: float | None


def dirac_currents_1d(
    state: DiracProcaState1D, e: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return $(j^t, j^x) = (e \\psi^\\dagger \\sigma_z \\psi, e \\psi^\\dagger \\sigma_x \\psi)$."""
    psi0, psi1 = state.psi[0], state.psi[1]
    j_t = e * (np.abs(psi0) ** 2 - np.abs(psi1) ** 2)
    j_x = 2.0 * e * np.real(np.conj(psi0) * psi1)
    return j_t.astype(np.float64), j_x.astype(np.float64)


def compute_proca_A_t(
    grid: SpectralGrid1D,
    E_x: NDArray[np.float64],
    j_t_proj: NDArray[np.float64],
    m_ph: float,
) -> NDArray[np.float64]:
    """Algebraic Gauss/Proca constraint $A_t = (\\partial_x E_x - P_{\\le\\Lambda_A} j^t) / m_{\\text{ph}}^2$."""
    return (grid.dx_real(E_x) - j_t_proj) / (m_ph**2)


def dirac_proca_krein_charge(grid: SpectralGrid1D, state: DiracProcaState1D) -> float:
    """Conserved indefinite Krein charge $Q = \\int (|\\psi_1|^2 - |\\psi_2|^2)\\,dx$."""
    density = np.abs(state.psi[0]) ** 2 - np.abs(state.psi[1]) ** 2
    return float(np.sum(density) * grid.dx)


def dirac_proca_l2_norm_sq(grid: SpectralGrid1D, state: DiracProcaState1D) -> float:
    """Positive $L^2$ spinor norm squared $N = \\int (|\\psi_1|^2 + |\\psi_2|^2)\\,dx$ (NOT conserved!)."""
    density = np.abs(state.psi[0]) ** 2 + np.abs(state.psi[1]) ** 2
    return float(np.sum(density) * grid.dx)


def dirac_proca_energy_1d(
    grid: SpectralGrid1D, state: DiracProcaState1D, params: DiracProcaParams1D
) -> float:
    """Exact conserved Noether energy of 1+1D Riemannian Dirac-Proca.

    $$E_{\\text{tot}} = \\int \\psi^\\dagger(-i\\gamma^x\\partial_x + m I_2)\\psi\\,dx
        + \\int \\left[\\frac{1}{2}E_x^2 - \\frac{(\\partial_x E_x - P_{\\le\\Lambda_A} j^t)^2}{2 m_{\\text{ph}}^2}
        + \\frac{1}{2}m_{\\text{ph}}^2 A_x^2 + A_x P_{\\le\\Lambda_A} j^x\\right]dx.$$
    """
    psi = grid.project_complex(state.psi, params.cutoff_psi)
    A_x = grid.project_real(state.A_x, params.cutoff_A)
    E_x = grid.project_real(state.E_x, params.cutoff_A)

    dpsi = grid.dx_complex(psi)
    # psi^dagger (-i sigma_x d_x + m I) psi:
    kin_dirac = np.real(
        np.conj(psi[0]) * (-1j * dpsi[1]) + np.conj(psi[1]) * (-1j * dpsi[0])
    )
    mass_dirac = params.m * (np.abs(psi[0]) ** 2 + np.abs(psi[1]) ** 2)

    j_t, j_x = dirac_currents_1d(DiracProcaState1D(psi=psi, A_x=A_x, E_x=E_x), params.e)
    j_t_p = grid.project_real(j_t, params.cutoff_A)
    j_x_p = grid.project_real(j_x, params.cutoff_A)

    dx_E = grid.dx_real(E_x)
    field_density = (
        0.5 * (E_x**2)
        - 0.5 * ((dx_E - j_t_p) ** 2) / (params.m_ph**2)
        + 0.5 * (params.m_ph**2) * (A_x**2)
        + A_x * j_x_p
    )
    return float(np.sum(kin_dirac + mass_dirac + field_density) * grid.dx)


def continuity_anomaly_1d(
    grid: SpectralGrid1D, state: DiracProcaState1D, params: DiracProcaParams1D
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Compute exact local current non-conservation under sharp band projection.

    Returns `(div_j_pde, div_j_commutator, div_A)` on the spatial grid:
    - `div_j_pde`: $\\partial_t j^t + \\partial_x j^x$ evaluated directly from $\\dot\\psi$.
    - `div_j_commutator`: exact closed-form commutator identity
      $$-i e^2 \\Big(\\psi^\\dagger P_{\\le\\Lambda_\\psi}(A_\\mu\\gamma^\\mu\\psi)
        - \\big(P_{\\le\\Lambda_\\psi}(A_\\mu\\gamma^\\mu\\psi)\\big)^\\dagger \\psi\\Big).$$
    - `div_A`: resulting longitudinal Proca field $\\partial_t A_t + \\partial_x A_x
      = -P_{\\le\\Lambda_A}(\\partial_\\mu j^\\mu) / m_{\\text{ph}}^2$ which separates the true
      Euler-Lagrange Proca equation from Egan's `07/QMExtra.html#CEM` Helmholtz form.
    """
    psi = grid.project_complex(state.psi, params.cutoff_psi)
    A_x = grid.project_real(state.A_x, params.cutoff_A)
    E_x = grid.project_real(state.E_x, params.cutoff_A)

    j_t, j_x = dirac_currents_1d(DiracProcaState1D(psi=psi, A_x=A_x, E_x=E_x), params.e)
    j_t_p = grid.project_real(j_t, params.cutoff_A)
    A_t = compute_proca_A_t(grid, E_x, j_t_p, params.m_ph)

    # M psi = (A_t gamma^t + A_x gamma^x) psi:
    M_psi = np.empty_like(psi)
    M_psi[0] = A_t * psi[0] + A_x * psi[1]
    M_psi[1] = A_x * psi[0] - A_t * psi[1]
    P_M_psi = grid.project_complex(M_psi, params.cutoff_psi)

    # i d_t psi = (-i alpha^x d_x + m gamma^t) psi + e gamma^t P_M_psi
    # Since alpha^x = [[0, 1], [-1, 0]]:
    dpsi_dx = grid.dx_complex(psi)
    H0_psi = np.empty_like(psi)
    H0_psi[0] = -1j * dpsi_dx[1] + params.m * psi[0]
    H0_psi[1] = 1j * dpsi_dx[0] - params.m * psi[1]

    gt_PM = np.empty_like(psi)
    gt_PM[0] = P_M_psi[0]
    gt_PM[1] = -P_M_psi[1]
    dpsi_dt = -1j * (H0_psi + params.e * gt_PM)

    dj_t_dt = 2.0 * params.e * np.real(
        np.conj(psi[0]) * dpsi_dt[0] - np.conj(psi[1]) * dpsi_dt[1]
    )
    dj_x_dx = grid.dx_real(j_x)
    div_j_pde = dj_t_dt + dj_x_dx

    # Closed-form commutator: 2 e^2 Im(psi^dagger P_M_psi)
    inner = np.conj(psi[0]) * P_M_psi[0] + np.conj(psi[1]) * P_M_psi[1]
    div_j_comm = 2.0 * (params.e**2) * np.imag(inner)

    div_A = -grid.project_real(div_j_pde, params.cutoff_A) / (params.m_ph**2)
    return div_j_pde, div_j_comm, div_A


def evolve_dirac_proca_1d(
    grid: SpectralGrid1D,
    state0: DiracProcaState1D,
    params: DiracProcaParams1D,
    dt: float,
    n_steps: int,
    *,
    band_reference_A: float | None = None,
    record_every: int = 1,
    blowup_threshold: float = 1e6,
) -> DiracProcaEvolutionResult:
    """RK4 pseudospectral integrator for 1+1D Riemannian Dirac-Proca."""
    psi = grid.project_complex(state0.psi.copy(), params.cutoff_psi)
    A_x = grid.project_real(state0.A_x.copy(), params.cutoff_A)
    E_x = grid.project_real(state0.E_x.copy(), params.cutoff_A)
    ref_A = band_reference_A if band_reference_A is not None else (params.cutoff_A or params.m_ph)

    def rhs(
        p_psi: NDArray[np.complex128],
        p_Ax: NDArray[np.float64],
        p_Ex: NDArray[np.float64],
    ) -> tuple[NDArray[np.complex128], NDArray[np.float64], NDArray[np.float64]]:
        st = DiracProcaState1D(psi=p_psi, A_x=p_Ax, E_x=p_Ex)
        j_t, j_x = dirac_currents_1d(st, params.e)
        j_t_p = grid.project_real(j_t, params.cutoff_A)
        j_x_p = grid.project_real(j_x, params.cutoff_A)
        A_t = compute_proca_A_t(grid, p_Ex, j_t_p, params.m_ph)

        dAx_dt = p_Ex + grid.dx_real(A_t)
        dEx_dt = -(params.m_ph**2) * p_Ax - j_x_p
        if params.cutoff_A is not None:
            dAx_dt = grid.project_real(dAx_dt, params.cutoff_A)
            dEx_dt = grid.project_real(dEx_dt, params.cutoff_A)

        M_psi = np.empty_like(p_psi)
        M_psi[0] = A_t * p_psi[0] + p_Ax * p_psi[1]
        M_psi[1] = p_Ax * p_psi[0] - A_t * p_psi[1]
        P_M_psi = grid.project_complex(M_psi, params.cutoff_psi)

        dpsi_dx = grid.dx_complex(p_psi)
        dpsi_dt = np.empty_like(p_psi)
        dpsi_dt[0] = -1j * (-1j * dpsi_dx[1] + params.m * p_psi[0] + params.e * P_M_psi[0])
        dpsi_dt[1] = -1j * (1j * dpsi_dx[0] - params.m * p_psi[1] - params.e * P_M_psi[1])
        if params.cutoff_psi is not None:
            dpsi_dt = grid.project_complex(dpsi_dt, params.cutoff_psi)

        return dpsi_dt, dAx_dt, dEx_dt

    def record_snapshot(
        t_val: float,
        p_psi: NDArray[np.complex128],
        p_Ax: NDArray[np.float64],
        p_Ex: NDArray[np.float64],
    ) -> tuple[float, float, float, float, float]:
        cur = DiracProcaState1D(psi=p_psi, A_x=p_Ax, E_x=p_Ex)
        en = dirac_proca_energy_1d(grid, cur, params)
        qc = dirac_proca_krein_charge(grid, cur)
        n_l2 = float(np.sqrt(dirac_proca_l2_norm_sq(grid, cur)))
        _, _, div_A = continuity_anomaly_1d(grid, cur, params)
        div_norm = float(np.sqrt(np.sum(div_A**2) * grid.dx))
        oob = grid.out_of_band_l2(p_Ax, ref_A)
        return en, qc, n_l2, div_norm, oob

    e0, q0, n0, d0, o0 = record_snapshot(0.0, psi, A_x, E_x)
    times = [0.0]
    energies = [e0]
    krein_charges = [q0]
    psi_l2_norms = [n0]
    div_A_norms = [d0]
    oob_A_norms = [o0]

    blew_up = False
    blowup_time: float | None = None

    for step in range(1, n_steps + 1):
        k1_p, k1_a, k1_e = rhs(psi, A_x, E_x)
        k2_p, k2_a, k2_e = rhs(
            psi + 0.5 * dt * k1_p, A_x + 0.5 * dt * k1_a, E_x + 0.5 * dt * k1_e
        )
        k3_p, k3_a, k3_e = rhs(
            psi + 0.5 * dt * k2_p, A_x + 0.5 * dt * k2_a, E_x + 0.5 * dt * k2_e
        )
        k4_p, k4_a, k4_e = rhs(psi + dt * k3_p, A_x + dt * k3_a, E_x + dt * k3_e)

        psi = psi + (dt / 6.0) * (k1_p + 2.0 * k2_p + 2.0 * k3_p + k4_p)
        A_x = A_x + (dt / 6.0) * (k1_a + 2.0 * k2_a + 2.0 * k3_a + k4_a)
        E_x = E_x + (dt / 6.0) * (k1_e + 2.0 * k2_e + 2.0 * k3_e + k4_e)

        t_now = step * dt
        amp = max(float(np.max(np.abs(psi))), float(np.max(np.abs(A_x))))
        if (not np.isfinite(amp)) or amp > blowup_threshold:
            blew_up = True
            blowup_time = t_now
            en, qc, n_l2, div_norm, oob = record_snapshot(t_now, psi, A_x, E_x)
            times.append(t_now)
            energies.append(en)
            krein_charges.append(qc)
            psi_l2_norms.append(n_l2)
            div_A_norms.append(div_norm)
            oob_A_norms.append(oob)
            break

        if (step % record_every) == 0 or step == n_steps:
            en, qc, n_l2, div_norm, oob = record_snapshot(t_now, psi, A_x, E_x)
            times.append(t_now)
            energies.append(en)
            krein_charges.append(qc)
            psi_l2_norms.append(n_l2)
            div_A_norms.append(div_norm)
            oob_A_norms.append(oob)

    return DiracProcaEvolutionResult(
        times=np.asarray(times, dtype=np.float64),
        energies=np.asarray(energies, dtype=np.float64),
        krein_charges=np.asarray(krein_charges, dtype=np.float64),
        psi_l2_norms=np.asarray(psi_l2_norms, dtype=np.float64),
        div_A_l2_norms=np.asarray(div_A_norms, dtype=np.float64),
        oob_A_norms=np.asarray(oob_A_norms, dtype=np.float64),
        final_state=DiracProcaState1D(psi=psi, A_x=A_x, E_x=E_x),
        blew_up=blew_up,
        blowup_time=blowup_time,
    )


# ---------------------------------------------------------------------------
# Zero-Wavenumber (k = 0) Universal Blowup Solver and SU(1,1) Floquet Analysis
# ---------------------------------------------------------------------------


@dataclass
class K0BlowupResult:
    times: NDArray[np.float64]
    A_x: NDArray[np.float64]
    dA_x: NDArray[np.float64]
    N: NDArray[np.float64]
    J: NDArray[np.float64]
    K: NDArray[np.float64]
    Q: NDArray[np.float64]
    energies: NDArray[np.float64]
    reached_threshold: bool
    t_threshold: float | None
    estimated_t_star: float | None


def k0_blowup_asymptotics(
    tau: NDArray[np.float64] | float, m: float, e: float
) -> tuple[NDArray[np.float64] | float, NDArray[np.float64] | float, NDArray[np.float64] | float]:
    """Universal leading-order blowup asymptotics as $\\tau = t_* - t \\to 0^+$:

    $$A_x(\\tau) \\sim \\frac{2}{e \\tau}, \\qquad
      N(\\tau) \\sim \\frac{6}{m e^2 \\tau^4}, \\qquad
      J(\\tau) \\sim -\\frac{4}{e^2 \\tau^3}.$$
    """
    A_asymp = 2.0 / (e * tau)
    N_asymp = 6.0 / (m * (e**2) * (tau**4))
    J_asymp = -4.0 / ((e**2) * (tau**3))
    return A_asymp, N_asymp, J_asymp


def evolve_dirac_proca_k0(
    psi0: tuple[complex, complex],
    A_x0: float,
    dA_x0: float,
    m: float = 1.0,
    m_ph: float = 1.0,
    e: float = 1.0,
    t_max: float = 10.0,
    A_threshold: float = 50.0,
) -> K0BlowupResult:
    """High-accuracy adaptive `DOP853` solver for the exact $k=0$ Dirac-Proca ODE.

    At $k = 0$ with $Q = |\\psi_1|^2 - |\\psi_2|^2 = 0$, $A_t = 0$ and $\\partial_\\mu A^\\mu = 0$
    hold identically, and every spatial band projector $P_{\\le\\Lambda}$ acts as the
    identity—proving that finite-time blowup cannot be removed by any UV cutoff.
    """
    y0 = np.array(
        [
            np.real(psi0[0]),
            np.imag(psi0[0]),
            np.real(psi0[1]),
            np.imag(psi0[1]),
            A_x0,
            dA_x0,
        ],
        dtype=np.float64,
    )

    Q0 = abs(psi0[0]) ** 2 - abs(psi0[1]) ** 2
    if abs(Q0) > 1e-13:
        raise ValueError(
            f"A_t = 0 homogeneous reduction requires neutral Krein charge Q = 0, got {Q0}"
        )

    def ode_rhs(_t: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        r1, i1, r2, i2, Ax, dAx = y
        p1 = r1 + 1j * i1
        p2 = r2 + 1j * i2
        # d_t psi = (-i m sigma_z + e A_x sigma_y) psi
        # sigma_y = [[0, -i], [i, 0]] => e A_x sigma_y [p1, p2] = [e A_x (-i p2), e A_x (i p1)]
        dp1 = -1j * m * p1 - 1j * e * Ax * p2
        dp2 = 1j * m * p2 + 1j * e * Ax * p1
        J_val = 2.0 * (r1 * r2 + i1 * i2)
        ddAx = -(m_ph**2) * Ax - e * J_val
        return np.array(
            [np.real(dp1), np.imag(dp1), np.real(dp2), np.imag(dp2), dAx, ddAx],
            dtype=np.float64,
        )

    def blowup_event(_t: float, y: NDArray[np.float64]) -> float:
        return A_threshold - abs(float(y[4]))

    blowup_event.terminal = True  # type: ignore[attr-defined]
    blowup_event.direction = -1.0  # type: ignore[attr-defined]

    sol = solve_ivp(
        ode_rhs,
        (0.0, t_max),
        y0,
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        events=blowup_event,
    )

    p1 = sol.y[0] + 1j * sol.y[1]
    p2 = sol.y[2] + 1j * sol.y[3]
    Ax = sol.y[4]
    dAx = sol.y[5]

    N = np.abs(p1) ** 2 + np.abs(p2) ** 2
    Q = np.abs(p1) ** 2 - np.abs(p2) ** 2
    J = 2.0 * np.real(np.conj(p1) * p2)
    K = 2.0 * np.imag(np.conj(p1) * p2)  # psi^dagger sigma_y psi = -i(p1^* p2 - p2^* p1)
    energies = 0.5 * (dAx**2) + 0.5 * (m_ph**2) * (Ax**2) + m * N + e * Ax * J

    reached = len(sol.t_events[0]) > 0
    t_thresh = float(sol.t_events[0][0]) if reached else None
    # Asymptotic relation dAx / Ax^2 -> e / 2, and t_* - t ~ Ax / dAx:
    est_t_star: float | None = None
    if reached and abs(dAx[-1]) > 0.0:
        est_t_star = float(sol.t[-1] + Ax[-1] / dAx[-1])

    return K0BlowupResult(
        times=sol.t,
        A_x=Ax,
        dA_x=dAx,
        N=N,
        J=J,
        K=K,
        Q=Q,
        energies=energies,
        reached_threshold=reached,
        t_threshold=t_thresh,
        estimated_t_star=est_t_star,
    )


def floquet_su11_dirac(
    k: float,
    m: float,
    e: float,
    A0: float,
    omega: float,
    n_substeps: int = 2000,
) -> tuple[NDArray[np.complex128], float, float]:
    """Compute the one-period $SU(1,1)$ monodromy matrix $U(T)$ for an in-band Dirac mode.

    Evolves $i\\partial_t \\psi_k = (-(k + e A_0 \\cos(\\omega t))\\alpha^x + m\\gamma^t)\\psi_k$
    over one period $T = 2\\pi/\\omega$ via midpoint exponential steps in $\\mathfrak{su}(1,1)$
    (preserving $U^\\dagger \\sigma_z U = \\sigma_z$ to machine precision).

    Returns `(U_T, abs_trace, growth_rate)` where `abs_trace > 2` certifies hyperbolic
    $SU(1,1)$ Floquet pair-instability with exponential rate $\\mu = \\operatorname{arccosh}(|\\operatorname{tr} U|/2)/T$.
    """
    period = 2.0 * np.pi / omega
    dt = period / n_substeps
    U = np.eye(2, dtype=np.complex128)
    for j in range(n_substeps):
        t_mid = (j + 0.5) * dt
        k_eff = k + e * A0 * np.cos(omega * t_mid)
        H_mid = -k_eff * ALPHA_X_2D + m * GAMMA_T_2D
        U = expm(-1j * dt * H_mid) @ U

    abs_tr = float(abs(np.trace(U)))
    if abs_tr > 2.0 + 1e-14:
        growth_rate = float(np.arccosh(0.5 * abs_tr) / period)
    else:
        growth_rate = 0.0
    return U, abs_tr, growth_rate


# ---------------------------------------------------------------------------
# Model 3: Global 2D Elliptic Boundary-Value Solver on T^2 = S^1_{L_x} x S^1_{L_t}
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TorusGrid2D:
    """2D Euclidean torus $T^2 = (\\mathbb{R}/L_x\\mathbb{Z}) \\times (\\mathbb{R}/L_t\\mathbb{Z})$."""

    L_x: float
    L_t: float
    N_x: int
    N_t: int
    antiperiodic_t: bool = True

    @property
    def dx(self) -> float:
        return self.L_x / self.N_x

    @property
    def dt(self) -> float:
        return self.L_t / self.N_t

    @property
    def x(self) -> NDArray[np.float64]:
        return np.linspace(0.0, self.L_x, self.N_x, endpoint=False, dtype=np.float64)

    @property
    def t(self) -> NDArray[np.float64]:
        return np.linspace(0.0, self.L_t, self.N_t, endpoint=False, dtype=np.float64)

    @property
    def kx(self) -> NDArray[np.float64]:
        return (2.0 * np.pi * np.fft.fftfreq(self.N_x, d=self.dx))[:, None]

    @property
    def kt_boson(self) -> NDArray[np.float64]:
        return (2.0 * np.pi * np.fft.fftfreq(self.N_t, d=self.dt))[None, :]

    @property
    def kt_fermion(self) -> NDArray[np.float64]:
        shift = (np.pi / self.L_t) if self.antiperiodic_t else 0.0
        return self.kt_boson + shift

    @property
    def k2_boson(self) -> NDArray[np.float64]:
        return self.kx**2 + self.kt_boson**2

    @property
    def k2_fermion(self) -> NDArray[np.float64]:
        return self.kx**2 + self.kt_fermion**2

    def resonant_boson_mask(self, mass: float, tol: float = 1e-10) -> NDArray[np.bool_]:
        """Diophantine resonant free-wave set $K_2 = \\{(k_x, k_t) : k_x^2 + k_t^2 = m^2\\}$."""
        return np.abs(self.k2_boson - mass**2) <= tol


@dataclass
class TorusScalarBVPResult:
    phi: NDArray[np.complex128]
    residual_linf: float
    newton_steps: int
    resonant_mode_count: int
    source_resonance_projection: float
    converged: bool


def solve_nonlinear_scalar_t2(
    grid: TorusGrid2D,
    mass: float,
    coupling: float,
    source: NDArray[np.complex128],
    *,
    max_newton: int = 25,
    tol: float = 1e-12,
) -> TorusScalarBVPResult:
    """Solve Egan's sourced nonlinear Helmholtz BVP on $T^2$ (`04/EMExtra.html#FTORSP`):

    $$(\\partial_x^2 + \\partial_t^2 + m^2)\\varphi - \\lambda |\\varphi|^2 \\varphi = S(x, t).$$

    In Fourier space, the linear symbol is $(m^2 - |k|^2)\\hat\\varphi_k$.
    - If $K_2 = \\{k : |k|^2 = m^2\\}$ is empty (generic non-resonant $T^2$), the free
      resolvent $(m^2 - |k|^2)^{-1}$ is bounded on all of $\\mathbb{Z}^2$ and smooth
      off-shell near-fields + acausal temporal precursors exist uniquely for small $\\lambda$.
    - If $K_2 \\neq \\emptyset$ and $\\hat S|_{K_2} \\neq 0$ at $\\lambda = 0$, the Fredholm
      alternative obstructs existence; we project onto $K_2^\\perp$ only when
      $|\\hat S|_{K_2}| \\le 10^{-12}$, raising `converged=False` otherwise.
    """
    res_mask = grid.resonant_boson_mask(mass)
    n_res = int(np.sum(res_mask))
    s_hat = np.fft.fft2(source)
    res_proj = float(
        np.sqrt(np.sum(np.abs(s_hat[res_mask]) ** 2)) / (grid.N_x * grid.N_t)
        if n_res > 0
        else 0.0
    )

    symbol = (mass**2) - grid.k2_boson
    if n_res > 0 and res_proj > 1e-11 and abs(coupling) < 1e-15:
        return TorusScalarBVPResult(
            phi=np.zeros_like(source, dtype=np.complex128),
            residual_linf=float("inf"),
            newton_steps=0,
            resonant_mode_count=n_res,
            source_resonance_projection=res_proj,
            converged=False,
        )

    inv_symbol = np.where(res_mask, 0.0, 1.0 / np.where(res_mask, 1.0, symbol))
    phi = np.fft.ifft2(s_hat * inv_symbol)

    def unpack(v: NDArray[np.float64]) -> NDArray[np.complex128]:
        half = grid.N_x * grid.N_t
        re = v[:half].reshape(grid.N_x, grid.N_t)
        im = v[half:].reshape(grid.N_x, grid.N_t)
        return re + 1j * im

    def pack(z: NDArray[np.complex128]) -> NDArray[np.float64]:
        return np.concatenate([z.real.ravel(), z.imag.ravel()])

    def eval_F(p: NDArray[np.complex128]) -> NDArray[np.complex128]:
        lin = np.fft.ifft2(symbol * np.fft.fft2(p))
        return lin - coupling * (np.abs(p) ** 2) * p - source

    # Regularised preconditioner (exact inverse at lambda = 0 on non-resonant modes):
    pre_inv = np.where(res_mask, 1.0, 1.0 / np.where(res_mask, 1.0, symbol))

    converged = False
    steps_used = 0
    res_inf = float(np.max(np.abs(eval_F(phi))))
    if res_inf <= tol:
        return TorusScalarBVPResult(
            phi=phi,
            residual_linf=res_inf,
            newton_steps=0,
            resonant_mode_count=n_res,
            source_resonance_projection=res_proj,
            converged=True,
        )

    n_dof = 2 * grid.N_x * grid.N_t

    for step in range(1, max_newton + 1):
        F_val = eval_F(phi)
        res_inf = float(np.max(np.abs(F_val)))
        if res_inf <= tol:
            converged = True
            break
        steps_used = step

        abs_phi2 = np.abs(phi) ** 2
        phi_sq = phi**2

        def matvec(dv: NDArray[np.float64]) -> NDArray[np.float64]:
            dp = unpack(dv)
            d_lin = np.fft.ifft2(symbol * np.fft.fft2(dp))
            # d(|phi|^2 phi) = 2 |phi|^2 dp + phi^2 conj(dp)
            d_nl = coupling * (2.0 * abs_phi2 * dp + phi_sq * np.conj(dp))
            return pack(d_lin - d_nl)

        def precond_mv(rv: NDArray[np.float64]) -> NDArray[np.float64]:
            rz = unpack(rv)
            return pack(np.fft.ifft2(pre_inv * np.fft.fft2(rz)))

        J_op = LinearOperator((n_dof, n_dof), matvec=matvec, dtype=np.float64)
        M_op = LinearOperator((n_dof, n_dof), matvec=precond_mv, dtype=np.float64)
        delta_v, info = gmres(J_op, -pack(F_val), M=M_op, rtol=1e-11, atol=1e-14, maxiter=80)
        if info != 0:
            break
        phi = phi + unpack(delta_v)

    res_inf = float(np.max(np.abs(eval_F(phi))))
    if res_inf <= tol:
        converged = True

    return TorusScalarBVPResult(
        phi=phi,
        residual_linf=res_inf,
        newton_steps=steps_used,
        resonant_mode_count=n_res,
        source_resonance_projection=res_proj,
        converged=converged,
    )


@dataclass
class TorusDiracProcaBVPResult:
    psi: NDArray[np.complex128]  # shape (2, N_x, N_t)
    A_t: NDArray[np.float64]  # shape (N_x, N_t)
    A_x: NDArray[np.float64]  # shape (N_x, N_t)
    residual_linf: float
    div_j_linf: float
    div_A_linf: float
    newton_steps: int
    converged: bool


def solve_coupled_dirac_proca_t2(
    grid: TorusGrid2D,
    m: float,
    m_ph: float,
    e: float,
    eta_source: NDArray[np.complex128],
    J_ext_t: NDArray[np.float64] | None = None,
    J_ext_x: NDArray[np.float64] | None = None,
    *,
    max_newton: int = 25,
    tol: float = 1e-11,
) -> TorusDiracProcaBVPResult:
    """Solve the coupled global 2D Euclidean Dirac-Proca BVP on $T^2 = S^1_{L_x} \\times S^1_{L_t}$:

    $$(i\\gamma^t D_t + i\\gamma^x \\partial_x - m - e\\gamma^\\mu A_\\mu)\\psi = \\eta(x, t),$$
    $$-\\partial_\\mu F^{\\nu\\mu} + m_{\\text{ph}}^2 A^\\nu \\dots$$

    Using Egan's Lagrangian sign (`04/EMExtra.html#RP`, `07/QMExtra.html#CEM`):
    $$\\partial_\\mu F^{\\nu\\mu} - m_{\\text{ph}}^2 A^\\nu = e\\psi^\\dagger\\gamma^\\nu\\psi + J_{\\text{ext}}^\\nu.$$
    In 2D Fourier space $(k_x, k_t)$:
    - Transverse projection $(k^2 P^\\perp_{\\nu\\mu} - m_{\\text{ph}}^2 \\delta_{\\nu\\mu})$ has symbol
      $(|k|^2 - m_{\\text{ph}}^2)$ on transverse modes and $-m_{\\text{ph}}^2$ on longitudinal modes!
    - Crucially, on $L^2(T^2; \\mathbb{C}^2)$ with antiperiodic (Matsubara, $k_t \\in \\frac{2\\pi}{L_t}(\\mathbb{Z} + \\frac{1}{2})$)
      or periodic spin structure, $D_A = i\\gamma^t D_t + i\\gamma^x\\partial_x - m - e\\gamma^\\mu A_\\mu$
      is **formally self-adjoint** ($D_A^\\dagger = D_A$) and **first-order elliptic**!
    """
    Nx, Nt = grid.N_x, grid.N_t
    jt_ext = np.zeros((Nx, Nt), dtype=np.float64) if J_ext_t is None else J_ext_t
    jx_ext = np.zeros((Nx, Nt), dtype=np.float64) if J_ext_x is None else J_ext_x

    # Antiperiodic fermion twist factor exp(i pi t / L_t) reduces D_t to periodic FFT + shift:
    twist = (
        np.exp(1j * np.pi * grid.t / grid.L_t)[None, :]
        if grid.antiperiodic_t
        else np.ones((1, Nt), dtype=np.complex128)
    )
    twist_conj = np.conj(twist)

    kx = grid.kx
    kt_b = grid.kt_boson
    kt_f = grid.kt_fermion
    k2_b = grid.k2_boson
    k2_f = grid.k2_fermion

    if np.any(np.abs(k2_b - m_ph**2) < 1e-10):
        raise ValueError("Boson grid hits a resonant free-wave mode |k|^2 = m_ph^2")
    if np.any(np.abs(k2_f - m**2) < 1e-10):
        raise ValueError("Fermion grid hits a resonant Dirac mode |k|^2 = m^2")

    def apply_free_dirac(p: NDArray[np.complex128]) -> NDArray[np.complex128]:
        # p has twisted boundary condition: p = twist * p_per
        p0_hat = np.fft.fft2(p[0] * twist_conj)
        p1_hat = np.fft.fft2(p[1] * twist_conj)
        # (i gamma^t d_t + i gamma^x d_x - m) on exp(i(kx x + kt_f t)):
        # i d_t -> -kt_f, i d_x -> -kx
        # Matrix is [[-kt_f - m, -kx], [-kx, kt_f - m]]
        out0 = np.fft.ifft2((-kt_f - m) * p0_hat - kx * p1_hat) * twist
        out1 = np.fft.ifft2(-kx * p0_hat + (kt_f - m) * p1_hat) * twist
        return np.stack([out0, out1], axis=0)

    def invert_free_dirac(rhs_f: NDArray[np.complex128]) -> NDArray[np.complex128]:
        # Inverse of [[-kt_f - m, -kx], [-kx, kt_f - m]]:
        # det = -(kt_f^2 - m^2) - kx^2 = m^2 - k2_f
        # inv = (1 / (m^2 - k2_f)) * [[kt_f - m, kx], [kx, -kt_f - m]]
        r0_hat = np.fft.fft2(rhs_f[0] * twist_conj)
        r1_hat = np.fft.fft2(rhs_f[1] * twist_conj)
        denom = (m**2) - k2_f
        p0 = np.fft.ifft2(((kt_f - m) * r0_hat + kx * r1_hat) / denom) * twist
        p1 = np.fft.ifft2((kx * r0_hat + (-kt_f - m) * r1_hat) / denom) * twist
        return np.stack([p0, p1], axis=0)

    def apply_proca(
        At: NDArray[np.float64], Ax: NDArray[np.float64]
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        # d_mu F^{nu mu} - m_ph^2 A^nu:
        # For nu = t: d_x(F^{t x}) - m_ph^2 A_t = d_x(d_t A_x - d_x A_t) - m_ph^2 A_t
        #           = (-d_x^2 - m_ph^2) A_t + d_x d_t A_x -> (kx^2 - m_ph^2) At_hat - kx kt Ax_hat
        # Wait: check sign carefully!
        # d_x -> i kx, d_t -> i kt:
        # d_x(d_t Ax - d_x At) = (i kx)(i kt Ax - i kx At) = -kx kt Ax + kx^2 At!
        # For nu = x: d_t(F^{x t}) - m_ph^2 A_x = d_t(d_x A_t - d_t A_x) - m_ph^2 A_x
        #           = -kx kt At + kt^2 Ax - m_ph^2 Ax!
        # Check longitudinal mode (At, Ax) = (kt, kx):
        # nu = t: (kx^2 - m_ph^2) kt - kx kt kx = -m_ph^2 kt.
        # Check transverse mode (At, Ax) = (-kx, kt):
        # nu = t: (kx^2 - m_ph^2)(-kx) - kx kt^2 = -(kx^2 + kt^2 - m_ph^2)(-kx)? Wait:
        # (kx^2 - m_ph^2)(-kx) - kx kt^2 = -kx(kx^2 + kt^2 - m_ph^2) = +(k2_b - m_ph^2)(-kx)!
        At_hat = np.fft.fft2(At)
        Ax_hat = np.fft.fft2(Ax)
        Pt = np.fft.ifft2((kx**2 - m_ph**2) * At_hat - kx * kt_b * Ax_hat).real
        Px = np.fft.ifft2(-kx * kt_b * At_hat + (kt_b**2 - m_ph**2) * Ax_hat).real
        return Pt, Px

    def invert_proca(
        rt: NDArray[np.float64], rx: NDArray[np.float64]
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        # 2x2 symbol M = [[kx^2 - m_ph^2, -kx kt], [-kx kt, kt^2 - m_ph^2]]
        # Trace = k2_b - 2 m_ph^2
        # Det = (kx^2 - m_ph^2)(kt^2 - m_ph^2) - kx^2 kt^2 = -m_ph^2 (k2_b - m_ph^2) != 0!
        # Inverse = (1 / Det) * [[kt^2 - m_ph^2, kx kt], [kx kt, kx^2 - m_ph^2]]
        rt_hat = np.fft.fft2(rt)
        rx_hat = np.fft.fft2(rx)
        det = -(m_ph**2) * (k2_b - m_ph**2)
        At = np.fft.ifft2(((kt_b**2 - m_ph**2) * rt_hat + kx * kt_b * rx_hat) / det).real
        Ax = np.fft.ifft2((kx * kt_b * rt_hat + (kx**2 - m_ph**2) * rx_hat) / det).real
        return At, Ax

    # Initial guess from e = 0 decoupled linear system:
    psi = invert_free_dirac(eta_source)
    j_t0 = e * (np.abs(psi[0]) ** 2 - np.abs(psi[1]) ** 2)
    j_x0 = 2.0 * e * np.real(np.conj(psi[0]) * psi[1])
    A_t, A_x = invert_proca(j_t0 + jt_ext, j_x0 + jx_ext)

    n_cell = Nx * Nt
    n_dof = 6 * n_cell

    def pack(
        p: NDArray[np.complex128], At: NDArray[np.float64], Ax: NDArray[np.float64]
    ) -> NDArray[np.float64]:
        return np.concatenate(
            [
                p[0].real.ravel(),
                p[0].imag.ravel(),
                p[1].real.ravel(),
                p[1].imag.ravel(),
                At.ravel(),
                Ax.ravel(),
            ]
        )

    def unpack(
        v: NDArray[np.float64],
    ) -> tuple[NDArray[np.complex128], NDArray[np.float64], NDArray[np.float64]]:
        p0 = (v[0:n_cell] + 1j * v[n_cell : 2 * n_cell]).reshape(Nx, Nt)
        p1 = (v[2 * n_cell : 3 * n_cell] + 1j * v[3 * n_cell : 4 * n_cell]).reshape(Nx, Nt)
        At = v[4 * n_cell : 5 * n_cell].reshape(Nx, Nt)
        Ax = v[5 * n_cell : 6 * n_cell].reshape(Nx, Nt)
        return np.stack([p0, p1], axis=0), At, Ax

    def eval_residual(
        p: NDArray[np.complex128], At: NDArray[np.float64], Ax: NDArray[np.float64]
    ) -> tuple[NDArray[np.complex128], NDArray[np.float64], NDArray[np.float64]]:
        # Dirac residual: D_0 p - e (At sigma_z + Ax sigma_x) p - eta
        D0_p = apply_free_dirac(p)
        int_p = np.stack([At * p[0] + Ax * p[1], Ax * p[0] - At * p[1]], axis=0)
        R_psi = D0_p - e * int_p - eta_source

        # Proca residual: P(A)^nu - e psi^dagger gamma^nu psi - J_ext^nu
        Pt, Px = apply_proca(At, Ax)
        jt = e * (np.abs(p[0]) ** 2 - np.abs(p[1]) ** 2)
        jx = 2.0 * e * np.real(np.conj(p[0]) * p[1])
        R_At = Pt - jt - jt_ext
        R_Ax = Px - jx - jx_ext
        return R_psi, R_At, R_Ax

    converged = False
    steps_used = 0

    for step in range(1, max_newton + 1):
        R_psi, R_At, R_Ax = eval_residual(psi, A_t, A_x)
        res_vec = pack(R_psi, R_At, R_Ax)
        res_inf = float(np.max(np.abs(res_vec)))
        if res_inf <= tol:
            converged = True
            break
        steps_used = step

        def matvec(dv: NDArray[np.float64]) -> NDArray[np.float64]:
            dp, dAt, dAx = unpack(dv)
            d_D0 = apply_free_dirac(dp)
            d_int = np.stack(
                [
                    A_t * dp[0] + A_x * dp[1] + dAt * psi[0] + dAx * psi[1],
                    A_x * dp[0] - A_t * dp[1] + dAx * psi[0] - dAt * psi[1],
                ],
                axis=0,
            )
            dR_psi = d_D0 - e * d_int

            dPt, dPx = apply_proca(dAt, dAx)
            djt = 2.0 * e * np.real(
                np.conj(psi[0]) * dp[0] - np.conj(psi[1]) * dp[1]
            )
            djx = 2.0 * e * np.real(
                np.conj(psi[0]) * dp[1] + np.conj(dp[0]) * psi[1]
            )
            return pack(dR_psi, dPt - djt, dPx - djx)

        def precond_mv(rv: NDArray[np.float64]) -> NDArray[np.float64]:
            rp, rAt, rAx = unpack(rv)
            ip = invert_free_dirac(rp)
            iAt, iAx = invert_proca(rAt, rAx)
            return pack(ip, iAt, iAx)

        J_op = LinearOperator((n_dof, n_dof), matvec=matvec, dtype=np.float64)
        M_op = LinearOperator((n_dof, n_dof), matvec=precond_mv, dtype=np.float64)
        delta_v, info = gmres(J_op, -res_vec, M=M_op, rtol=1e-11, atol=1e-14, maxiter=100)
        if info != 0:
            break
        dp, dAt, dAx = unpack(delta_v)
        psi = psi + dp
        A_t = A_t + dAt
        A_x = A_x + dAx

    R_psi, R_At, R_Ax = eval_residual(psi, A_t, A_x)
    res_inf = float(np.max(np.abs(pack(R_psi, R_At, R_Ax))))
    if res_inf <= tol:
        converged = True

    # Diagnostics: 2D divergences d_t j^t + d_x j^x and d_t A_t + d_x A_x
    jt = e * (np.abs(psi[0]) ** 2 - np.abs(psi[1]) ** 2)
    jx = 2.0 * e * np.real(np.conj(psi[0]) * psi[1])
    div_j = np.fft.ifft2(1j * kt_b * np.fft.fft2(jt) + 1j * kx * np.fft.fft2(jx)).real
    div_A = np.fft.ifft2(1j * kt_b * np.fft.fft2(A_t) + 1j * kx * np.fft.fft2(A_x)).real

    return TorusDiracProcaBVPResult(
        psi=psi,
        A_t=A_t,
        A_x=A_x,
        residual_linf=res_inf,
        div_j_linf=float(np.max(np.abs(div_j))),
        div_A_linf=float(np.max(np.abs(div_A))),
        newton_steps=steps_used,
        converged=converged,
    )
