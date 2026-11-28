import unittest

import numpy as np
from scipy.linalg import expm

from dichronauts import greens_crystal as gc

g = gc.g


class PointParticles(unittest.TestCase):
    def test_earnshaw_trace_vanishes_for_the_static_field_only(self):
        rng = np.random.default_rng(5)
        X = rng.normal(size=(7, 3)) * 2
        q = rng.choice([-1.0, 1.0, 2.0], size=7)
        m = rng.uniform(0.5, 2, size=7)
        for alpha, beta in ((1, 0), (0, 1), (1, -1), (0.3, 2.0)):
            M = gc.cluster_dynamical_matrix(X, q, m, alpha, beta)
            self.assertLess(abs(np.trace(M)), 1e-9 * np.abs(M).max())
            # trace zero and not nilpotent: some eigenvalue is off the non-negative real axis
            ev = np.linalg.eigvals(M)
            self.assertTrue(ev.real.min() < -1e-6 or np.abs(ev.imag).max() > 1e-6)
        # tooth: any other power law has a nonzero trace
        M = gc.cluster_dynamical_matrix(X, q, m, 1.0, 1.0, power=1.0)
        self.assertGreater(abs(np.trace(M)), 1e-3 * np.abs(M).max())


class RationalLattices(unittest.TestCase):
    def test_integral_automorphs_force_isotropy(self):
        for c in (1, 3):
            gens = gc.integral_automorphs(c)
            self.assertEqual(gc.invariant_tensor_dimensions(gens), (1, 2))
            # tooth: one boost alone leaves anisotropic invariants
            self.assertEqual(gc.invariant_tensor_dimensions(gens[:1]), (2, 5))

    def test_the_c3_lattice_has_no_null_reciprocal_vector(self):
        r = np.arange(-40, 41)
        n = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
        n = n[np.any(n != 0, axis=1)]
        self.assertTrue(np.all(3 * (n[:, 0] ** 2 + n[:, 1] ** 2) != n[:, 2] ** 2))


class RadiatingClouds(unittest.TestCase):
    def test_pole_on_the_resonance_cone(self):
        h = 3.0 * np.diag([1, 1, np.sqrt(3)])
        A = 0.15 * np.eye(3)
        K1 = 2 * np.pi * np.linalg.inv(h).T @ np.array([1.0, 0, 0])
        kappa0 = np.array([0.5, 0.2, np.hypot(0.5, 0.2)]) * 1.3
        size, Qs = [], []
        for eps in (1e-3, 1e-4, 1e-5, 1e-6):
            for sgn in (1, -1):
                kappa = kappa0 + sgn * eps * np.array([0, 0, -1.0]) / (2 * kappa0[2])
                ev = np.linalg.eigvals(gc.monopole_dynamical_matrix(h, A, kappa - K1))
                if sgn > 0:      # spacelike side: a real negative omega^2
                    self.assertLess(ev.real.min(), -1.0)
                    self.assertLess(np.abs(ev.imag).max(), 1e-6 * np.abs(ev).max())
                else:            # timelike side: a complex pair
                    self.assertGreater(np.abs(ev.imag).max(), 1.0)
                size.append(max(-ev.real.min(), np.abs(ev.imag).max()))
                Qs.append(abs(gc.interval(kappa)))
        slope = np.polyfit(np.log(Qs), np.log(size), 1)[0]
        self.assertAlmostEqual(slope, -0.5, delta=0.01)

    def test_plasma_projector_at_long_wavelength(self):
        # away from every cone the K = 0 term is omega_p^2 times a projector: one eigenvalue near
        # 4 pi / V, two near zero
        h = 3.0 * np.diag([1, 1, np.sqrt(3)])
        A = 0.15 * np.eye(3)
        k = 1e-3 * np.array([1.0, 0.3, 0.2])
        ev = np.sort(np.linalg.eigvals(gc.monopole_dynamical_matrix(h, A, k)).real)
        wp2 = 4 * np.pi / abs(np.linalg.det(h))
        self.assertAlmostEqual(ev[-1] / wp2, 1.0, delta=1e-3)
        self.assertLess(abs(ev[0]) / wp2, 1e-3)


class NonRadiatingClouds(unittest.TestCase):
    def test_contact_energy_is_the_wave_operator_of_the_overlap(self):
        # U(R) = int gamma_a(x) (L gamma_b)(x - R) d^3x by quadrature, against the closed form
        Aa, Ab = np.diag([0.5, 0.7, 0.4]), np.diag([0.6, 0.3, 0.8])
        R = np.array([0.7, -0.4, 0.9])
        x = np.linspace(-7, 7, 141)
        X = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1)
        dx = x[1] - x[0]

        def gauss(P, A):
            return np.exp(-0.5 * np.einsum("...i,ij,...j->...", P, np.linalg.inv(A), P)) / np.sqrt((2 * np.pi) ** 3 * np.linalg.det(A))

        gb = gauss(X - R, Ab)
        lap = sum(s * (np.roll(gb, -1, ax) - 2 * gb + np.roll(gb, 1, ax)) / dx ** 2 for ax, s in enumerate((1, 1, -1)))
        quad = np.sum(gauss(X, Aa) * lap) * dx ** 3
        exact = gc.cloud_pair_energy(R, Aa + Ab)[0]
        self.assertAlmostEqual(quad, exact, delta=5e-3 * abs(exact))   # second-order stencil, dx = 0.1
        # tooth: the Euclidean Laplacian gives a different number
        lap_e = sum((np.roll(gb, -1, ax) - 2 * gb + np.roll(gb, 1, ax)) / dx ** 2 for ax in range(3))
        self.assertGreater(abs(np.sum(gauss(X, Aa) * lap_e) * dx ** 3 - exact), 0.1 * abs(exact))

    def test_direct_reciprocal_and_closed_form_energies_agree(self):
        A = np.diag([1.0, 0.8, 0.6])
        h = np.diag([2.6, 3.1, 2.9])
        E, _ = gc.energy_and_stress(h, A)
        self.assertAlmostEqual(E - gc.self_term(A), gc.energy_real(h, A), delta=1e-11)
        self.assertAlmostEqual(E, gc.orthorhombic_energy([2.6, 3.1, 2.9], [1.0, 0.8, 0.6]), delta=1e-12)

    def test_stress_is_the_strain_derivative(self):
        rng = np.random.default_rng(0)
        A = np.diag([1.0, 1.0, 0.6])
        h = np.diag([3.0, 3.2, 2.7]) + 0.3 * rng.normal(size=(3, 3))
        _, tau = gc.energy_and_stress(h, A)
        V = abs(np.linalg.det(h))
        for j in range(3):
            for i in range(3):
                e = np.zeros((3, 3)); e[j, i] = 1e-6
                num = (gc.energy_and_stress((np.eye(3) + e) @ h, A)[0] - gc.energy_and_stress((np.eye(3) - e) @ h, A)[0]) / 2e-6 / V
                self.assertAlmostEqual(num, tau[j, i], delta=1e-9)

    def test_tetragonal_lattices_are_never_stationary(self):
        # the one-variable lemma behind dE/dL < 0: p(z)^2 (1 - 2 psi(z)) increases, psi decreases
        z = np.geomspace(0.02, 80, 500)
        m = np.arange(-300, 301)
        p = np.array([np.sum(np.exp(-m * m * v)) for v in z])
        psi = np.array([gc.psi(v, 300) for v in z])
        self.assertLess(np.diff(psi).max(), 1e-12)
        self.assertGreater(np.diff(p * p * (1 - 2 * psi)).min(), -1e-12)
        self.assertTrue(psi[0] <= 0.5 + 1e-12 and psi[-1] > 0)
        # consequence, checked directly: S_xx < 0 and the null value S_xx + S_uu < 0 (c = +1)
        for b in (0.1, 0.6, 2.0):
            A = np.diag([1.0, 1.0, b])
            for L in (1.2, 2.0, 3.5, 6.0):
                for Lu in (max(0.7, np.sqrt(b)), 2.2, 4.0, 7.0):
                    _, tau = gc.energy_and_stress(np.diag([L, L, Lu]), A)
                    S = g @ tau
                    self.assertLess(np.abs(S - np.diag(np.diag(S))).max(), 1e-12)
                    self.assertLess(S[0, 0], 0, (b, L, Lu))
                    self.assertLess(S[0, 0] + S[2, 2], 0, (b, L, Lu))

    def test_rotating_cloud_blocks_match_finite_differences(self):
        rng = np.random.default_rng(1)
        A = np.diag([1.0, 1.3, 0.7])
        R0 = rng.normal(size=(1, 3)) * 2

        def energy(qv):
            Ea = expm(np.einsum("k,kij->ij", qv[3:6], gc.ROT))
            Eb = expm(np.einsum("k,kij->ij", qv[9:], gc.ROT))
            return gc.cloud_pair_energy(R0 + qv[6:9] - qv[:3], Ea @ A @ Ea.T + Eb @ A @ Eb.T)[0]

        hh = 1e-3
        num = np.zeros((12, 12))
        for i in range(12):
            for j in range(12):
                ei = np.zeros(12); ei[i] = hh
                ej = np.zeros(12); ej[j] = hh
                num[i, j] = (energy(ei + ej) - energy(ei - ej) - energy(-ei + ej) + energy(-ei - ej)) / (4 * hh * hh)
        VRR, M, T, W = (b[0] for b in gc.cosserat_blocks(R0, A))
        ana = np.block([[VRR, -M, -VRR, -M], [-M.T, W + T, M.T, T], [-VRR, M, VRR, M], [-M.T, T.T, M.T, W + T]])
        self.assertLess(np.abs(num - ana).max(), 1e-5 * np.abs(num).max())

    def test_held_lattices_are_unstable_for_both_signs_of_the_coupling(self):
        fr = np.random.default_rng(3).uniform(-0.5, 0.5, (40, 3))
        for b, L, Lu in ((0.5, 3.0, 2.5), (2.0, 4.0, 4.5)):
            A = np.diag([1.0, 1.0, b])
            frozen, full = gc.spectra(np.diag([L, L, Lu]), A, fr)
            for ev in (frozen, full):
                scale = np.abs(ev).max()
                self.assertLess(ev.real.min(), -1e-3 * scale)    # c = +1 has a growing mode
                self.assertGreater(ev.real.max(), 1e-3 * scale)  # and so does c = -1


if __name__ == "__main__":
    unittest.main()
