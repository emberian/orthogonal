"""Refutation-focused tests for Dichronauts toppling, continuum symbols, and lattices."""

from __future__ import annotations

import unittest

import numpy as np

from dichronauts.deformable_matter import (
    G3_METRIC,
    SLIDING_CRITICAL_DEG,
    SLIDING_CRITICAL_LAMBDA,
    acoustic_pencil_3d,
    build_grained_block_lattice_2d,
    exact_pivoting_blowup_time,
    exact_sliding_blowup_time,
    kelvin_voigt_eigenvalues_3d,
    lattice_tangent_spectrum_2d,
    prestressed_grained_solid_3d,
    prism_shear_profile,
    simulate_deformable_lattice_2d,
    simulate_pivoting_rod,
    simulate_sliding_rod,
    so21_boost_yu,
    zero_stress_2d_min_margin,
)


class TestDichronautsMatter(unittest.TestCase):
    def test_pivoting_and_sliding_rods_and_prism_shear(self) -> None:
        # 1. Pivoting rod (`#PIVOTING`): L = 1, g = 1, omega0 = 0.1 => t_inf ~ 3.74466
        t_piv = exact_pivoting_blowup_time(L=1.0, g_grav=1.0, omega0=0.1)
        self.assertAlmostEqual(t_piv, 3.74466, places=4)
        piv = simulate_pivoting_rod(L=1.0, m=1.0, g_grav=1.0, omega0=0.1, lam_cutoff=8.0)
        self.assertTrue(piv.reached_singularity)
        self.assertLess(abs(piv.times[-1] - t_piv), 0.05)
        self.assertLess(np.max(np.abs(piv.energies - piv.energies[0])), 1e-9)

        # 2. Frictionless sliding rod (`#SLIDING`): blows up at arccosh(2/sqrt(3)) ~ 26.565 deg!
        self.assertAlmostEqual(np.cosh(SLIDING_CRITICAL_LAMBDA), 2.0 / np.sqrt(3.0), places=14)
        self.assertAlmostEqual(SLIDING_CRITICAL_DEG, 26.565051177, places=6)
        t_sld = exact_sliding_blowup_time(L=1.0, g_grav=1.0, omega0=0.1)
        self.assertAlmostEqual(t_sld, 1.22585, places=4)
        sld = simulate_sliding_rod(
            L=1.0, m=1.0, g_grav=1.0, omega0=0.1, delta_cutoff=1e-5
        )
        self.assertTrue(sld.reached_singularity)
        self.assertLess(abs(sld.times[-1] - t_sld), 1e-4)
        self.assertLess(np.max(np.abs(sld.energies - sld.energies[0])), 1e-8)
        self.assertGreater(sld.reaction_y[-1], 1e8)

        # 3. Disintegrating prism (`#DISINTEGRATING`): vertex -> (2 - 5 alpha)/3 at large lambda,
        # and base |S(0)| beats vertex |S(v)| when v > 2 - sqrt(2) ~ 0.585786!
        mu = np.linspace(0.0, 1.0, 2001)
        _, v_02, best_02 = prism_shear_profile(
            mu, L=1.0, w=0.2, m=1.0, g_grav=9.8, lam=10.0, omega0=0.1
        )
        self.assertAlmostEqual(v_02, 1.0 / 3.0, delta=1e-4)
        self.assertAlmostEqual(best_02, v_02, delta=1e-4)

        _, v_thin, best_thin = prism_shear_profile(
            mu, L=1.0, w=0.01, m=1.0, g_grav=9.8, lam=10.0, omega0=0.1
        )
        self.assertAlmostEqual(v_thin, (2.0 - 0.05) / 3.0, delta=1e-4)
        self.assertEqual(best_thin, 0.0)  # base shear magnitude wins over interior vertex!

    def test_prestressed_grained_hyperbolicity_and_boost_invariance(self) -> None:
        C, S = prestressed_grained_solid_3d(s0=3.0)
        # Test 200 directions on S^2 including timelike, spacelike, and null covectors:
        rng = np.random.default_rng(11)
        dirs = rng.normal(size=(200, 3))
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)

        for n in dirs:
            Q, B = acoustic_pencil_3d(C, S, n, rho=1.0)
            # Q(n) must have Sylvester inertia (2, 1, 0):
            q_eigs = np.linalg.eigvalsh(Q)
            self.assertLess(q_eigs[0], -0.5)
            self.assertGreater(q_eigs[1], 0.5)
            self.assertGreater(q_eigs[2], 0.5)

            # B(n) = g^{-1} Q(n) must have 3 distinct strictly positive real eigenvalues >= 1:
            b_eigs = np.sort(np.linalg.eigvals(B).real)
            self.assertLess(np.max(np.abs(np.linalg.eigvals(B).imag)), 1e-13)
            self.assertGreaterEqual(b_eigs[0], 1.0 - 1e-12)
            self.assertGreaterEqual(b_eigs[1] - b_eigs[0], 1.0 - 1e-12)
            self.assertGreaterEqual(b_eigs[2] - b_eigs[1], 1.0 - 1e-12)

        # Verify SO^+(2,1) rigid spatial boost covariance:
        # M^{-1} Q_Lambda(n) == Lambda [M^{-1} Q(Lambda^T n)] Lambda^{-1} for arbitrary finite tilt!
        lam = 1.35
        Lam = so21_boost_yu(lam)
        Lam_inv = so21_boost_yu(-lam)
        n_lab = np.array([0.3, 0.6, 0.8], dtype=np.float64)
        # Tilted placement F0 = Lam has Q_Lam(n) = Lam^{-T} Q(Lam^T n) Lam^{-1}:
        _, B_pulled = acoustic_pencil_3d(C, S, Lam.T @ n_lab, rho=1.0)
        Q_orig, _ = acoustic_pencil_3d(C, S, Lam.T @ n_lab, rho=1.0)
        Q_tilted = Lam_inv.T @ Q_orig @ Lam_inv
        B_tilted = G3_METRIC @ Q_tilted
        np.testing.assert_allclose(B_tilted, Lam @ B_pulled @ Lam_inv, atol=1e-12)

    def test_positive_definite_strain_energy_and_zero_stress_obstructions(self) -> None:
        # 1. Positive-definite Q(n) > 0 ALWAYS produces exactly 1 imaginary wave speed!
        rng = np.random.default_rng(99)
        for _ in range(50):
            L = rng.normal(size=(3, 3))
            Q_pos = L @ L.T + 0.5 * np.eye(3)
            eigs = np.linalg.eigvals(G3_METRIC @ Q_pos)
            self.assertLess(np.max(np.abs(eigs.imag)), 1e-12)
            re = np.sort(eigs.real)
            self.assertLess(re[0], -1e-3)
            self.assertGreater(re[1], 1e-3)
            self.assertGreater(re[2], 1e-3)

        # 2. Zero-stress 2D covariant strain obstruction (4 > 3 topological bound):
        for _ in range(200):
            c_vec = rng.normal(size=6)
            self.assertLessEqual(zero_stress_2d_min_margin(c_vec), 1e-6)

    def test_kelvin_voigt_dissipation_dichotomy(self) -> None:
        C, S = prestressed_grained_solid_3d(s0=3.0)
        n = np.array([0.6, 0.8, 0.0], dtype=np.float64)
        Q_n, _ = acoustic_pencil_3d(C, S, n, rho=1.0)

        # (a) Strictly positive passive viscosity H = eta I_3 (dE/dt <= 0 everywhere)
        # triggers exponential instability on the negative-energy u-mode growing as ~eta r^2!
        H_passive_full = 0.5 * np.eye(3)
        s_r1 = kelvin_voigt_eigenvalues_3d(Q_n, H_passive_full, r_wavenumber=2.0)
        s_r10 = kelvin_voigt_eigenvalues_3d(Q_n, H_passive_full, r_wavenumber=10.0)
        self.assertGreater(np.max(s_r1.real), 0.5)
        self.assertGreater(np.max(s_r10.real), 20.0 * np.max(s_r1.real))

        # (b) Spacelike-selective passive viscosity H = diag(eta, eta, 0) (H v_- = 0)
        # keeps Re(s) <= 0 for all 6 roots!
        H_spacelike = np.diag([0.5, 0.5, 0.0])
        s_safe = kelvin_voigt_eigenvalues_3d(Q_n, H_spacelike, r_wavenumber=5.0)
        self.assertLessEqual(np.max(s_safe.real), 1e-12)

        # (c) Signature-matched kinematic viscosity H = eta * g damps ALL 6 roots (Re(s) < 0)!
        H_kin = 0.2 * G3_METRIC
        s_kin = kelvin_voigt_eigenvalues_3d(Q_n, H_kin, r_wavenumber=3.0)
        self.assertLess(np.max(s_kin.real), -0.5)

    def test_deformable_2d_lattice_stability_and_toppling_fracture(self) -> None:
        # 1. Boundary-supported prestressed block has strictly positive real omega^2
        # and conserves energy under small vibrations + gravity:
        lat_box = build_grained_block_lattice_2d(
            N_y=5,
            N_u=5,
            height_L=1.0,
            width_w=1.0,
            total_mass=1.0,
            tension_prestress=25.0,
            axial_k_y=30.0,
            axial_k_u=-10.0,
            diag_k=5.0,
            pin_all_boundary=True,
        )
        eigs = lattice_tangent_spectrum_2d(lat_box)
        self.assertLess(np.max(np.abs(eigs.imag)), 1e-11)
        self.assertGreater(np.min(eigs.real), 1.0)

        vel0 = np.zeros_like(lat_box.pos0)
        # Perturb interior node slightly:
        interior = np.where(~lat_box.pinned_mask)[0][0]
        vel0[interior] = np.array([0.05, 0.04])
        sim_stable = simulate_deformable_lattice_2d(
            lat_box,
            lat_box.pos0,
            vel0,
            dt=0.002,
            n_steps=600,
            g_grav=1.0,
            record_every=100,
        )
        self.assertFalse(sim_stable.blew_up)
        self.assertLess(
            np.max(np.abs(sim_stable.energies - sim_stable.energies[0])), 1e-7
        )

        # 2. Corner-pivoted tall deformable column (L = 2.0 > w = 0.4, pinned at
        # pivot corner (0, 0) as in Egan's #DISINTEGRATING) given a hyperbolic
        # tilt kick fractures internal shear/axial bonds once strain exceeds limit:
        lat_tall = build_grained_block_lattice_2d(
            N_y=7,
            N_u=3,
            height_L=2.0,
            width_w=0.4,
            total_mass=1.0,
            tension_prestress=20.0,
            axial_k_y=30.0,
            axial_k_u=-10.0,
            diag_k=6.0,
            pin_bottom=False,
            pin_all_boundary=False,
        )
        lat_tall.pinned_mask[0] = True  # pin lower-left corner (y=0, u=0)
        omega0 = 0.8
        vel_kick = np.stack(
            [omega0 * lat_tall.pos0[:, 1], omega0 * lat_tall.pos0[:, 0]], axis=1
        )
        sim_frac = simulate_deformable_lattice_2d(
            lat_tall,
            lat_tall.pos0,
            vel_kick,
            dt=0.001,
            n_steps=1200,
            g_grav=5.0,
            fracture_strain_limit=0.02,
            record_every=100,
        )
        self.assertGreater(int(sim_frac.broken_bond_counts[-1]), 0)


if __name__ == "__main__":
    unittest.main()
