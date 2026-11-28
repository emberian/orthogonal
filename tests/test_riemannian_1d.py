"""Refutation-focused tests for 1+1D Riemannian evolution and 2D T^2 BVPs.

Each test exercises an exact mathematical claim or failure mode derived from
Greg Egan's *Orthogonal* equations (`03/Waves.html`, `04/EMExtra.html`,
`07/QMExtra.html`):
1. Unprojected bilinear/cubic mode leakage out of $|k| <= m$ causes exponential
   Hadamard blowup, whereas sharp band-projection onto $|k| <= Lambda < m$
   makes the defocusing complex scalar Hamiltonian strictly coercive.
2. Focusing band-projected scalar interaction ($lambda < 0$) still blows up
   inside the band.
3. Under sharp spatial band-projection $P_{<= Lambda_psi}$, coupled 1+1D
   Riemannian Dirac-Proca preserves global Krein charge $Q$ and canonical
   Noether energy $E_{tot}$, but violates local continuity $\\partial_\\mu j^\\mu != 0$
   at $q != 0$ by the exact Fourier commutator identity, exciting $\\partial_\\mu A^\\mu != 0$.
4. In-band fermion modes $|k| < m$ driven by in-band photon frequencies
   $\\Omega = 2\\sqrt{m^2 - k^2} < m_{\\text{ph}}$ undergo $SU(1,1)$ hyperbolic
   Floquet pair-amplification ($|\\operatorname{tr} U(T)| > 2$).
5. Even at zero spatial wavenumber ($k = 0$, inside every UV cutoff, with
   $\\partial_\\mu A^\\mu = 0$ identically), coupled Dirac-Proca blows up in
   finite time according to the universal asymptotic
   $A_x \\sim 2/(e\\tau)$, $N \\sim 6/(m e^2 \\tau^4)$, $J \\sim -4/(e^2 \\tau^3)$.
6. On the compact 2-torus $T^2 = S^1_{L_x} \\times S^1_{L_t}$, the global 2D
   Euclidean Dirac-Proca and nonlinear Helmholtz BVPs converge to machine
   precision away from Diophantine resonances $K_2$, exhibit symmetric acausal
   temporal precursors, and hit an exact Fredholm obstruction when a source
   projects onto $K_2$.
"""

from __future__ import annotations

import unittest

import numpy as np

from orthogonal.riemannian_1d import (
    ALPHA_X_2D,
    GAMMA_T_2D,
    GAMMA_X_2D,
    DiracProcaParams1D,
    DiracProcaState1D,
    ScalarFieldState,
    SpectralGrid1D,
    TorusGrid2D,
    continuity_anomaly_1d,
    evolve_dirac_proca_1d,
    evolve_dirac_proca_k0,
    evolve_riemannian_scalar,
    floquet_su11_dirac,
    k0_blowup_asymptotics,
    solve_coupled_dirac_proca_t2,
    solve_nonlinear_scalar_t2,
)


class TestRiemannian1D(unittest.TestCase):
    def test_gamma_and_krein_algebra_2d(self) -> None:
        eye2 = np.eye(2, dtype=np.complex128)
        np.testing.assert_allclose(GAMMA_T_2D @ GAMMA_T_2D, eye2, atol=1e-15)
        np.testing.assert_allclose(GAMMA_X_2D @ GAMMA_X_2D, eye2, atol=1e-15)
        np.testing.assert_allclose(
            GAMMA_T_2D @ GAMMA_X_2D + GAMMA_X_2D @ GAMMA_T_2D, 0.0, atol=1e-15
        )
        # alpha^x is skew-Hermitian, making H(k) non-Hermitian for k != 0:
        np.testing.assert_allclose(ALPHA_X_2D.conj().T, -ALPHA_X_2D, atol=1e-15)
        # Band-edge Jordan block at k = m = 1: H(m)^2 = 0, H(m) != 0
        H_edge = -1.0 * ALPHA_X_2D + 1.0 * GAMMA_T_2D
        self.assertGreater(np.linalg.norm(H_edge), 1.0)
        np.testing.assert_allclose(H_edge @ H_edge, 0.0, atol=1e-15)

    def test_scalar_unprojected_blowup_vs_projected_coercivity(self) -> None:
        # L_x = 2*pi => integer wavenumbers k in Z.
        # Choose m = 2.5 => propagating band is |k| <= 2.
        # Seed strictly in-band mode k = 1: cubic |phi|^2 phi excites k = 3 > 2.5!
        grid = SpectralGrid1D(L_x=2.0 * np.pi, N_x=64, cutoff=2.0)
        x = grid.x
        phi0 = 0.6 * np.exp(1j * x) + 0.4 * np.exp(2j * x)
        pi0 = -1j * 0.5 * np.exp(1j * x)
        state0 = ScalarFieldState(phi=phi0, pi=pi0)

        # Unprojected evolution leaks to |k| >= 3 > m = 2.5 and triggers an
        # exponential UV cascade (out-of-band norm grows by >10^2 from zero,
        # saturating only at the Nyquist lattice scale ~k_max/sqrt(lambda) while
        # the H^1 gradient norm explodes with N_x):
        unproj_64 = evolve_riemannian_scalar(
            grid,
            state0,
            mass=2.5,
            coupling=2.0,
            dt=0.001,
            n_steps=5000,
            projected=False,
            band_reference=2.5,
            record_every=250,
            blowup_threshold=1e6,
        )
        self.assertLess(unproj_64.out_of_band_norms[0], 1e-14)
        self.assertGreater(np.max(unproj_64.out_of_band_norms), 10.0)

        # Doubling spatial resolution N_x = 128 doubles k_Nyquist and drives even
        # larger UV out-of-band energy (confirming continuum Hadamard UV divergence):
        grid_128 = SpectralGrid1D(L_x=2.0 * np.pi, N_x=128, cutoff=2.0)
        x128 = grid_128.x
        state0_128 = ScalarFieldState(
            phi=0.6 * np.exp(1j * x128) + 0.4 * np.exp(2j * x128),
            pi=-1j * 0.5 * np.exp(1j * x128),
        )
        unproj_128 = evolve_riemannian_scalar(
            grid_128,
            state0_128,
            mass=2.5,
            coupling=2.0,
            dt=0.0005,
            n_steps=10000,
            projected=False,
            band_reference=2.5,
            record_every=500,
            blowup_threshold=1e6,
        )
        self.assertGreater(
            np.max(unproj_128.out_of_band_norms),
            1.5 * np.max(unproj_64.out_of_band_norms),
        )

        # Band-projected defocusing evolution (|k| <= 2.0 < m = 2.5, coupling = +2.0)
        # stays globally bounded and conserves H_RS and Q:
        proj = evolve_riemannian_scalar(
            grid,
            state0,
            mass=2.5,
            coupling=2.0,
            dt=0.002,
            n_steps=4000,
            projected=True,
            band_reference=2.0,
            record_every=200,
            blowup_threshold=1e4,
        )
        self.assertFalse(proj.blew_up)
        self.assertLess(np.max(proj.out_of_band_norms), 1e-14)
        self.assertLess(np.max(np.abs(proj.energies - proj.energies[0])), 1e-9)
        self.assertLess(np.max(np.abs(proj.charges - proj.charges[0])), 1e-10)

        # Focusing interaction (coupling < 0) blows up even inside the projected band:
        focus = evolve_riemannian_scalar(
            grid,
             ScalarFieldState(phi=1.5 * np.exp(1j * x), pi=np.zeros_like(x, dtype=np.complex128)),
            mass=2.5,
            coupling=-3.0,
            dt=0.001,
            n_steps=4000,
            projected=True,
            blowup_threshold=1e4,
        )
        self.assertTrue(focus.blew_up)

    def test_dirac_proca_band_projection_continuity_anomaly_and_conservation(self) -> None:
        # L_x = 2*pi, N_x = 64, cutoff_psi = 2.0, cutoff_A = 2.0, m = 3.0, m_ph = 3.0.
        # Fermion at k = +2 coupled to photon at k_A = +1 produces M*psi at k = +3 > 2,
        # which P_{<=2} truncates, breaking local continuity at q != 0!
        grid = SpectralGrid1D(L_x=2.0 * np.pi, N_x=64, cutoff=2.0)
        x = grid.x
        params = DiracProcaParams1D(m=3.0, m_ph=3.0, e=0.8, cutoff_psi=2.0, cutoff_A=2.0)

        psi0 = np.stack(
            [
                0.3 * np.exp(1j * x) + 0.25 * np.exp(2j * x),
                0.2 * np.exp(-1j * x) + 0.15j * np.exp(2j * x),
            ],
            axis=0,
        )
        A_x0 = 0.4 * np.cos(x) + 0.3 * np.sin(2.0 * x)
        E_x0 = -0.2 * np.sin(x)
        state0 = DiracProcaState1D(psi=psi0, A_x=A_x0, E_x=E_x0)

        div_j_pde, div_j_comm, div_A = continuity_anomaly_1d(grid, state0, params)
        # 1. PDE divergence and exact commutator identity match to machine precision:
        np.testing.assert_allclose(div_j_pde, div_j_comm, atol=1e-13)
        # 2. Zero spatial mean (global charge Q conserved):
        self.assertAlmostEqual(float(np.mean(div_j_pde)), 0.0, places=13)
        # 3. Nonzero local continuity violation & longitudinal d_mu A^mu != 0:
        self.assertGreater(float(np.max(np.abs(div_j_pde))), 1e-2)
        self.assertGreater(float(np.max(np.abs(div_A))), 1e-3)

        # Compare against unprojected evaluation on the same smooth initial state:
        params_unproj = DiracProcaParams1D(
            m=3.0, m_ph=3.0, e=0.8, cutoff_psi=None, cutoff_A=None
        )
        div_j_unproj, _, div_A_unproj = continuity_anomaly_1d(grid, state0, params_unproj)
        np.testing.assert_allclose(div_j_unproj, 0.0, atol=1e-13)
        np.testing.assert_allclose(div_A_unproj, 0.0, atol=1e-13)

        # Short projected evolution conserves exact canonical Noether energy and Krein Q:
        res = evolve_dirac_proca_1d(
            grid, state0, params, dt=0.001, n_steps=400, record_every=100
        )
        self.assertFalse(res.blew_up)
        self.assertLess(np.max(np.abs(res.energies - res.energies[0])), 1e-9)
        self.assertLess(np.max(np.abs(res.krein_charges - res.krein_charges[0])), 1e-11)
        self.assertGreater(np.max(res.div_A_l2_norms), 1e-3)

    def test_su11_subthreshold_floquet_instability(self) -> None:
        # Take m = 1.0, m_ph = 1.0, in-band fermion k = 0.9 < m => E_k = sqrt(1 - 0.81) ~ 0.43589.
        # Parametric resonance frequency omega = 2 E_k ~ 0.87178 < m_ph = 1.0 (strictly in-band photon!).
        k = 0.9
        m = 1.0
        omega_res = 2.0 * np.sqrt(m**2 - k**2)
        self.assertLess(omega_res, 1.0)

        U, abs_tr, growth = floquet_su11_dirac(
            k=k, m=m, e=1.0, A0=0.15, omega=omega_res, n_substeps=1500
        )
        # Verify U in SU(1,1): U^dagger sigma_z U = sigma_z
        np.testing.assert_allclose(
            U.conj().T @ GAMMA_T_2D @ U, GAMMA_T_2D, atol=1e-11
        )
        self.assertGreater(abs_tr, 2.05)
        self.assertGreater(growth, 0.03)

    def test_k0_universal_finite_time_blowup_asymptotics(self) -> None:
        # Spatially uniform k = 0 mode with Q = |1|^2 - |-0.8 - 0.6i|^2 = 0:
        res = evolve_dirac_proca_k0(
            psi0=(1.0 + 0.0j, -0.8 - 0.6j),
            A_x0=1.5,
            dA_x0=0.5,
            m=1.0,
            m_ph=1.0,
            e=1.0,
            t_max=5.0,
            A_threshold=150.0,
        )
        self.assertTrue(res.reached_threshold)
        self.assertIsNotNone(res.t_threshold)
        assert res.t_threshold is not None
        self.assertLess(res.t_threshold, 3.0)

        # Energy and Krein charge conserved to ~10^-12 relative to cancelling
        # kinetic/potential scales (~1.5e7 at A_x = 80):
        scale = 1.0 + res.N
        self.assertLess(np.max(np.abs(res.energies - res.energies[0]) / scale), 1e-11)
        self.assertLess(np.max(np.abs(res.Q) / scale), 1e-12)
        # Casimir N^2 - J^2 - K^2 = Q^2 = 0 (relative to N^2 ~ 2.4e14):
        casimir = res.N**2 - res.J**2 - res.K**2
        self.assertLess(np.max(np.abs(casimir) / (1.0 + res.N**2)), 1e-11)

        # Verify universal asymptotic ratios at the terminal point A_x = 80:
        # tau_eff := 2 / (e * A_x) => N / N_asymp(tau_eff) -> 1 and J / J_asymp(tau_eff) -> 1!
        tau_eff = 2.0 / res.A_x[-1]
        _, N_asymp, J_asymp = k0_blowup_asymptotics(tau_eff, m=1.0, e=1.0)
        self.assertAlmostEqual(res.N[-1] / float(N_asymp), 1.0, delta=2e-3)
        self.assertAlmostEqual(res.J[-1] / float(J_asymp), 1.0, delta=2e-3)
        self.assertAlmostEqual(res.dA_x[-1] / (0.5 * res.A_x[-1] ** 2), 1.0, delta=2e-3)

        # Contrast with the exact small-data saddle barrier E_crit = m^2 m_ph^2 / (2 e^2) = 0.5
        # at N_crit = m m_ph^2 / e^2 = 1.0:
        # Sub-saddle state (N(0) = 0.32 < 1.0, E_0 < 0.5) stays globally trapped:
        sub = evolve_dirac_proca_k0(
            psi0=(0.4 + 0.0j, 0.4j),
            A_x0=0.2,
            dA_x0=0.1,
            m=1.0,
            m_ph=1.0,
            e=1.0,
            t_max=30.0,
            A_threshold=50.0,
        )
        self.assertFalse(sub.reached_threshold)
        self.assertLess(sub.energies[0], 0.5)
        self.assertLess(float(np.max(sub.N)), 1.0)

    def test_torus_2d_bvp_acausal_precursors_and_fredholm_obstruction(self) -> None:
        # 1. Non-resonant T^2: L_x = 2*pi, L_t = 2*pi, m = 1.35 (1.35^2 = 1.8225 not in Z^2).
        grid = TorusGrid2D(L_x=2.0 * np.pi, L_t=2.0 * np.pi, N_x=32, N_t=32)
        X, T = np.meshgrid(grid.x, grid.t, indexing="ij")
        # Localised Gaussian source centred at (pi, pi):
        source = 0.5 * np.exp(-4.0 * ((X - np.pi) ** 2 + (T - np.pi) ** 2)).astype(
            np.complex128
        )
        bvp = solve_nonlinear_scalar_t2(grid, mass=1.35, coupling=0.4, source=source)
        self.assertTrue(bvp.converged)
        self.assertEqual(bvp.resonant_mode_count, 0)
        self.assertLess(bvp.residual_linf, 1e-12)

        # Symmetric acausal temporal response around t0 = pi:
        mid_x = grid.N_x // 2
        profile_t = np.abs(bvp.phi[mid_x, :])
        # Compare t = pi - delta vs t = pi + delta:
        np.testing.assert_allclose(profile_t[16 - 5], profile_t[16 + 5], rtol=1e-10)
        self.assertGreater(profile_t[16 - 5], 1e-4)

        # 2. Resonant T^2: m = 1.0 on [0, 2*pi)^2 has K_2 = {(+-1, 0), (0, +-1)} (4 modes).
        # Source cos(x) projects onto K_2 => Fredholm obstruction for linear Helmholtz!
        res_source = np.cos(X).astype(np.complex128)
        bvp_obst = solve_nonlinear_scalar_t2(
            grid, mass=1.0, coupling=0.0, source=res_source
        )
        self.assertFalse(bvp_obst.converged)
        self.assertEqual(bvp_obst.resonant_mode_count, 4)
        self.assertGreater(bvp_obst.source_resonance_projection, 0.4)

    def test_torus_2d_coupled_dirac_proca_bvp(self) -> None:
        # Antiperiodic Matsubara fermions on T^2 = [0, 2*pi)^2 with non-resonant masses:
        grid = TorusGrid2D(
            L_x=2.0 * np.pi, L_t=2.0 * np.pi, N_x=24, N_t=24, antiperiodic_t=True
        )
        X, T = np.meshgrid(grid.x, grid.t, indexing="ij")
        twist = np.exp(1j * 0.5 * T)
        eta = np.stack(
            [
                0.25 * np.cos(X) * twist,
                0.20 * np.sin(X) * np.cos(T) * twist,
            ],
            axis=0,
        )
        # Add an external conserved current J_ext = (d_x chi, -d_t chi) with chi = 0.2 sin(X) sin(T):
        J_ext_t = 0.2 * np.cos(X) * np.sin(T)
        J_ext_x = -0.2 * np.sin(X) * np.cos(T)

        sol = solve_coupled_dirac_proca_t2(
            grid,
            m=1.4,
            m_ph=1.3,
            e=0.6,
            eta_source=eta,
            J_ext_t=J_ext_t,
            J_ext_x=J_ext_x,
        )
        self.assertTrue(sol.converged)
        self.assertLess(sol.residual_linf, 1e-11)
        # Also test sourceless fermion (eta = 0) driven by external Proca source,
        # or check self-adjointness of D_A on twisted L^2(T^2):
        # Verify <u, D_A v> == <D_A u, v> for random twisted spinors on the converged A_mu!
        rng = np.random.default_rng(42)
        u_per = rng.normal(size=(2, 24, 24)) + 1j * rng.normal(size=(2, 24, 24))
        v_per = rng.normal(size=(2, 24, 24)) + 1j * rng.normal(size=(2, 24, 24))
        u = u_per * twist[None, :, :]
        v = v_per * twist[None, :, :]

        kx = grid.kx
        kt_f = grid.kt_fermion

        def apply_DA(p: np.ndarray) -> np.ndarray:
            p0_h = np.fft.fft2(p[0] * np.conj(twist))
            p1_h = np.fft.fft2(p[1] * np.conj(twist))
            d0 = np.fft.ifft2((-kt_f - 1.4) * p0_h - kx * p1_h) * twist
            d1 = np.fft.ifft2(-kx * p0_h + (kt_f - 1.4) * p1_h) * twist
            return np.stack(
                [
                    d0 - 0.6 * (sol.A_t * p[0] + sol.A_x * p[1]),
                    d1 - 0.6 * (sol.A_x * p[0] - sol.A_t * p[1]),
                ],
                axis=0,
            )

        DA_v = apply_DA(v)
        DA_u = apply_DA(u)
        inner_1 = np.sum(np.conj(u) * DA_v)
        inner_2 = np.sum(np.conj(DA_u) * v)
        self.assertAlmostEqual(complex(inner_1), complex(inner_2), places=10)


if __name__ == "__main__":
    unittest.main()
