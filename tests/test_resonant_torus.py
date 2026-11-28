"""Counterexamples and branch checks for the resonant spacetime BVP."""

import unittest
from collections import Counter
from itertools import product
from math import comb

import numpy as np
from scipy.integrate import quad

from orthogonal import resonant_torus as rt


class ResonantTorusTests(unittest.TestCase):
    def test_egan_fibers_and_integer_orbit_polynomial(self):
        k = rt.mode_shell(4, 90)
        q = rt.QuartetAlgebra(k)
        self.assertEqual(q.pair_counts.sum(), 1872**2)
        self.assertEqual(np.count_nonzero(q.pair_counts), 299041)
        self.assertEqual(q.ordered_quartets, 80871696)
        pairs = q.pairs((1, 2, 2, 1))
        self.assertGreater(len(pairs), 2)
        self.assertTrue(np.all(k[pairs].sum(axis=1) == (1, 2, 2, 1)))
        c = q.tensor()
        np.testing.assert_array_equal(c.sizes, [48, 192, 192, 192, 384, 384, 192, 96, 192])
        self.assertEqual(len(rt.shell_orbits(k, True)[0]), 30)
        self.assertEqual(c.sizes @ c.counts.sum(axis=(1, 2, 3)), q.ordered_quartets)
        a = c.root(np.ones(9))
        self.assertLess(c.certify(a)[2], 0.001)
        p3, p5, w3 = rt.schur_feedback(c.coefficients(a), 90)
        np.testing.assert_allclose(p3[tuple(c.reps.T)], a, atol=1e-13)
        self.assertGreater(abs(p5).max(), 0.0001)
        self.assertGreater(abs(w3[20:]).max(), 1e-7)
        branch = rt.solve_even_branch(c.coefficients(a, cutoff=10), 90, 0.05)
        residual = (90 - 0.05**2 - rt.laplace_numbers(branch.shape)) * branch + rt.even_cube(branch)
        self.assertLess(abs(residual).max(), 1e-14)
        self.assertGreater(abs(branch[rt.laplace_numbers(branch.shape) != 90]).max(), 1e-7)
        det = rt.PatchDetector(c.coefficients(a), 0.15, 0.15, 3)
        self.assertTrue(min(det.epoch_bounds(0.025, 0.2, 1024)) > 0)
        self.assertGreater(rt.spectral_detector(c.coefficients(a), 0.12, 81, 0.02)[1], 0.5)

    def test_cubic_alias_and_full_quintic_feedback(self):
        # 3/2-padding the length-9 transform wraps k=12 into the kept box.
        b = 4
        u = np.zeros((2 * b + 1,) * 2)
        u[b - 4, b] = u[b + 4, b] = 0.5
        self.assertGreater(
            abs(rt._centered_modes(rt._centered_values(u, 14) ** 3, b)[b - 2, b]), 0.12
        )
        np.testing.assert_allclose(rt.torus_cube(u), 0.75 * u, atol=1e-14)
        v = np.zeros((9, 9))
        v[1, 0] = 0.5
        p3, p5, w = rt.schur_feedback(v, 1)
        self.assertAlmostEqual(p3[1, 0], 3 / 8)
        self.assertAlmostEqual(w[3, 0], 1 / 64)
        self.assertAlmostEqual(p5[1, 0], 3 / 256)
        a = 0.12
        off = rt.solve_range(a * v, 1.0, 1)
        feedback = rt.even_cube(a * v + off)[1, 0] - a**3 * p3[1, 0]
        self.assertAlmostEqual(feedback / a**5, p5[1, 0], delta=5e-5)
        h = 0.03 * v + np.eye(9)[2, :, None] * np.eye(9)[0, None, :] * 0.001
        off = rt.solve_range(a * v, 1.0, 1, source=h)
        residual = (1 - rt.laplace_numbers(v.shape)) * off + rt.even_cube(a * v + off) - h
        self.assertLess(abs(residual[rt.laplace_numbers(v.shape) != 1]).max(), 1e-12)
        self.assertGreater(abs(residual[1, 0]), 0.01)

    def test_circle_phase_locking_and_mixed_orbit(self):
        directions = np.array([(1, 2), (1, -2), (2, 1), (2, -1)])
        k = np.concatenate((directions, -directions))

        # The sextic energy changes along a family of cubic critical points.
        def sextic(theta):
            z = np.exp(1j * np.array([theta, 0.0, 0.0, 0.0]))
            coeff = np.r_[z, z.conj()]
            cubed = Counter()
            for i, j, h in product(range(8), repeat=3):
                cubed[tuple(k[i] + k[j] + k[h])] += coeff[i] * coeff[j] * coeff[h]
            return sum(
                abs(c) ** 2 / (5 - np.dot(q, q)) for q, c in cubed.items() if np.dot(q, q) != 5
            )

        self.assertAlmostEqual(sextic(0) - sextic(np.pi / 2), 108 / 5)
        for r, expected in [(1, 4), (5, 8), (25, 12)]:
            self.assertEqual(len(rt.mode_shell(2, r)), expected)
        v = rt.inversion_branch([(5, 0), (3, 4)], [1, -1], 15, 0.2)
        k = np.arange(-15, 16)
        residual = (25 - 0.04 - k[:, None] ** 2 - k**2) * v + rt.torus_cube(v)
        self.assertLess(abs(residual).max(), 1e-11)
        self.assertLess(v[20, 15] * v[18, 19], -0.003)
        self.assertGreater(abs(v[30, 15]), 5e-7)

    def test_global_roll_and_free_modal_energy(self):
        phase = 2 * np.pi * np.arange(128) / 128
        frequencies = np.fft.fftfreq(len(phase)) * len(phase)
        for coupling in [-1.0, 1.0]:
            mu, field = rt.nonlinear_roll(phase, 25, 0.7, coupling)
            d2 = np.fft.ifft(-(frequencies**2) * np.fft.fft(field)).real
            self.assertLess(max(abs(25 * d2 + mu * field + coupling * field**3)), 2e-9)
        rng = np.random.default_rng(42)
        l = np.arange(1, 10)
        forward, backward = np.exp(2j * np.pi * rng.random((2, len(l))))
        for t in [0.1, 1.2, 3.0]:
            f, b = forward * np.exp(1j * l * t), backward * np.exp(-1j * l * t)
            np.testing.assert_allclose(abs(l * (f - b)) ** 2 + l * l * abs(f + b) ** 2, 4 * l * l)

    def test_secondary_bifurcation_from_forced_axial_square(self):
        a = 0.08
        axial, crossing, _ = rt.secondary_square(a, 0.0)
        self.assertAlmostEqual(axial, 1.0, delta=0.002)
        self.assertAlmostEqual(crossing, -12.0, delta=0.02)
        for b in [-0.07, 0.07]:
            _, d, phi = rt.secondary_square(a, b)
            self.assertLess(d, crossing - 0.12)
            self.assertAlmostEqual(phi[3, 4], a * b)
            residual = (25 + a * a * d - rt.laplace_numbers(phi.shape)) * phi + rt.even_cube(phi)
            residual[0, 5] += 3 * a**3
            residual[5, 0] += 3 * a**3
            self.assertLess(abs(residual).max(), 2e-12)

    def test_dirac_quartics_continuation_and_external_current(self):
        for m2 in (2.5, 4.5):
            branch = rt.StandingDiracBranch(5, m2)
            tangent = branch.tangent_at_zero()
            u = branch.spinor(tangent) / np.sqrt(2)
            self.assertAlmostEqual(rt.dirac_interaction(u, m2)[2], -1 / (4 * (4 - m2)))
            plane = np.zeros_like(u)
            plane[0, 5, 4] = 1.0
            self.assertAlmostEqual(rt.dirac_interaction(plane, m2)[2], 1 / (2 * m2))
            p = np.zeros_like(tangent)
            p[-1] = 1.0
            q = branch.step(p, tangent, 0.05)
            shift = (q[-1] - 1) / np.sum(branch.spinor(q) ** 2)
            self.assertAlmostEqual(shift, -1 / (2 * (4 - m2)), delta=0.006)
            p2 = branch.step(q, q - p, 0.05)
            self.assertGreater(abs(p2[-1] - 1), abs(q[-1] - 1))
            j = np.zeros((2, 21, 21))
            j[1, 8, 10] = j[1, 12, 10] = 0.004
            driven = rt.StandingDiracBranch(5, m2, external_current=j)
            forced = driven.step(p2, p2 - q, 0.01)
            self.assertGreater(abs(driven.spinor(forced)[:, 7]).max(), 1e-5)
            self.assertLess(abs(driven.residual(forced)).max(), 1e-11)

    def test_chirality_currents_and_shell_transfers(self):
        rng = np.random.default_rng(304)
        sy = np.array([[0, -1j], [1j, 0]])
        for gamma, chirality in [
            (np.array([rt.GAMMA_X_2D, rt.GAMMA_T_2D]), sy),
            (rt.GAMMA_4D, np.kron(sy, np.eye(2))),
        ]:
            d = len(gamma)
            spin = rng.normal(size=d) + 1j * rng.normal(size=d)
            left, right = (spin + chirality @ spin) / 2, (spin - chirality @ spin) / 2
            current = spin.conj() @ gamma @ spin
            self.assertAlmostEqual(np.linalg.norm(current)**2,
                                   4 * np.linalg.norm(left)**2 * np.linalg.norm(right)**2)
            np.testing.assert_allclose(left.conj() @ gamma @ left, 0, atol=1e-14)
            k = rt.mode_shell(d, 1)
            h = np.einsum("ka,ast->kst", k, gamma)
            seeds = rng.normal(size=(len(k), d)) + 1j * rng.normal(size=(len(k), d))
            coeff = np.einsum("kst,kt->ks", (np.eye(d) + h) / 2, seeds)
            np.testing.assert_allclose(np.einsum("kst,kt->ks", h, coeff), coeff)
            pairs = np.einsum("is,ast,jt->ija", coeff.conj(), gamma, coeff)
            q = k[None, :] - k[:, None]
            np.testing.assert_allclose((pairs * q).sum(axis=-1), 0, atol=1e-14)
            transfers, ids = np.unique(q.reshape(-1, d), axis=0, return_inverse=True)
            currents = np.zeros(transfers.shape, dtype=complex)
            np.add.at(currents, ids.ravel(), pairs.reshape(-1, d))
            q2 = (transfers**2).sum(axis=1)
            self.assertEqual(q2.max(), 4)
            self.assertGreater(np.linalg.norm(currents[q2 == 4]), 1)
            power = (abs(currents)**2).sum(axis=1)
            pairing = (power / (q2 - 4.5)).sum()
            self.assertLess(pairing, -power.sum() / 4.5)

        # Both time harmonics solve the massive equation even though jt ≡ 0.
        t = np.arange(16) * np.pi / 8
        spin = np.stack((np.exp(-1j * t), 1j * np.exp(1j * t)), axis=-1)
        derivative = spin * [-1j, 1j]
        np.testing.assert_allclose(1j * derivative @ rt.GAMMA_T_2D, spin)
        currents = np.einsum("ns,ast,nt->na", spin.conj(),
                             [rt.GAMMA_T_2D, rt.GAMMA_X_2D], spin)
        np.testing.assert_allclose(currents[:, 0], 0, atol=1e-15)
        np.testing.assert_allclose(currents[:, 1], -2 * np.sin(2 * t), atol=1e-15)

    def test_fixed_mass_square_zero_cone_and_sextic_obstruction(self):
        def shell(a, b, c, d):
            u = np.zeros((2, 3, 3), complex)
            u[0, 1, 0], u[1, 1, 2] = a, b
            u[:, 0, 1] = c * np.array([1, 1]) / np.sqrt(2)
            u[:, 2, 1] = d * np.array([1, -1]) / np.sqrt(2)
            return u

        s = 2.5
        for b, expected in [(0.25, 103/768), (1, -2/3), (np.sqrt((8-np.sqrt(55))/3), 0)]:
            w4, projected, _ = rt.dirac_shell_jet(shell(1, b, 0, 0), 1, s)
            self.assertAlmostEqual(w4, expected)
            self.assertGreater(np.linalg.norm(projected), 0.1)
        amps = [0.6-0.3j, 1.2j, 1.4, 0.7+0.9j]
        p, q, r, h = abs(np.array(amps))**2
        predicted = ((p-q)**2 + (r-h)**2)/(2*s) - (p*q+r*h)/(4-s) - (p+q)*(r+h)/(2-s)
        self.assertAlmostEqual(rt.dirac_shell_jet(shell(*amps), 1, s)[0], predicted)

        for phase in [0, 0.61, np.pi/2]:
            u = shell(1, np.exp(1j*phase), 1, 1)
            w4, projected, w6 = rt.dirac_shell_jet(u, 1, 10/3)
            self.assertAlmostEqual(w4, 0)
            np.testing.assert_allclose(projected, 0, atol=2e-14)
            self.assertAlmostEqual(w6, -63/4)

        # A finite plane wave at fixed m=2, with the free |k|=2 shell still present.
        plane = shell(np.sqrt(s), 0, 0, 0)
        force, photon, _ = rt.dirac_interaction(plane, s)
        np.testing.assert_allclose(force, (1-2)*plane, atol=2e-15)
        self.assertAlmostEqual(photon[0, 2, 2], -1)

    def test_rotating_wave_full_dirac_and_proca_equations(self):
        t = np.arange(64) * (2*np.pi/64)
        freq = np.fft.fftfreq(len(t)) * len(t)
        def derivative(field, order):
            return np.fft.ifft((1j * freq[:, None])**order * np.fft.fft(field, axis=0), axis=0)

        for k, m, s, e in [(1, 0.75, 1, 1), (2, 1, 2.5, -1.5)]:
            psi, photon = rt.rotating_dirac_wave(t, k, m, s, e)
            force = np.einsum("na,ast,nt->ns", photon, rt.GAMMA_4D, psi)
            free = 1j * derivative(psi, 1) @ rt.GAMMA_4D[-1].T
            np.testing.assert_allclose(free - m*psi, e*force, atol=6e-14)
            current = np.einsum("ns,ast,nt->na", psi.conj(), rt.GAMMA_4D, psi)
            proca = -derivative(photon, 2) - s*photon
            proca[:, -1] += derivative(photon, 2)[:, -1]  # longitudinal tt term
            np.testing.assert_allclose(proca, e*current, atol=4e-13)
            self.assertGreater(abs(derivative(photon, 1)).max(), 0.4)
        with self.assertRaises(ValueError):
            rt.rotating_dirac_wave(t, 1, 1, 2.5)

    def test_rotated_clock_discrete_lines_and_gaussian_response(self):
        k = rt.mode_shell(4, 90)
        self.assertEqual(np.count_nonzero(k[:, -1] == 0), 120)
        axis, diagonal = [0, 0, 0, 1], [1, 0, 0, 1]
        a = rt.detector_spectrum(k, axis)
        b = rt.detector_spectrum(k, diagonal)
        self.assertEqual(len(b[0]), 876)
        self.assertEqual((sum(b[0] < 0), sum(b[0] == 0)), (189, 32))
        np.testing.assert_array_equal(
            np.unique(b[0][b[0] < 0], return_counts=True)[1], [4, 20, 9, 24, 28, 40, 12, 52]
        )
        self.assertGreaterEqual(min(rt.detector_spectrum(k, [1, 0, 0, 9])[0]), 0)
        response = rt.gaussian_detector_response
        gap = 3/np.sqrt(2)
        self.assertAlmostEqual(response(gap, 2, *a), 4.91357837e-17, delta=1e-24)
        self.assertAlmostEqual(response(gap, 2, *b), 1.30365787, places=7)
        self.assertAlmostEqual(response(gap, 20, *b) / (2*np.pi*20**2), 40/876)
        self.assertLess(response(gap + 0.3, 30, *b), 1e-25)
        point = rt.detector_spectrum(k, diagonal, "point-vacuum")
        self.assertAlmostEqual(response(gap, 2, *point), 1.63930656, places=7)
        for clock in [axis, diagonal, [1, -0.3, 2.4, 0.7]]:
            full = rt.detector_spectrum(k, clock, "microcanonical")
            self.assertEqual(len(full[0]), 1872)
            self.assertAlmostEqual(response(gap, 2, *full), response(-gap, 2, *full))

    def test_continuum_rotated_clock_density_and_duration(self):
        radius = np.sqrt(90)
        for angle in [0, 0.37, np.pi/4, np.pi/2]:
            def density(z):
                return rt.shell_frequency_density(z, radius, angle)
            edge = radius * np.sin(angle)
            self.assertAlmostEqual(quad(density, -radius, 0, points=[-edge])[0], angle/np.pi)
            self.assertAlmostEqual(quad(density, 0, radius, points=[edge])[0], 1-angle/np.pi)
            z = np.linspace(-radius, radius, 29)
            full = rt.shell_frequency_density(z, radius, angle, hemisphere=False)
            np.testing.assert_allclose((density(z) + density(-z))/2, full, atol=1e-15)
        theta, gap = np.pi/4, 3/np.sqrt(2)
        finite = rt.continuum_detector_response
        self.assertAlmostEqual(finite(gap, 2, radius, theta), 1.12147894, places=7)
        self.assertAlmostEqual(finite(gap, 2, radius, 0), 2.94913413e-9, delta=1e-15)
        self.assertAlmostEqual(finite(gap, 2, radius, theta, hemisphere=False),
                               finite(-gap, 2, radius, 0, hemisphere=False))
        rate = finite(gap, 60, radius, theta) / (np.sqrt(np.pi)*60)
        self.assertAlmostEqual(rate, 2*np.pi*rt.shell_frequency_density(-gap, radius, theta),
                               delta=1e-6)

    def test_reciprocal_bodies_entropy_and_work(self):
        b = 10
        k = np.arange(b + 1)
        seed = np.zeros((b + 1, b + 1))
        seed[0, 1] = seed[1, 0] = 1 / 3
        h = np.array(
            [
                i * i * (i * i - 1) * comb(16, 8 + i) / (12 * comb(16, 8)) if 2 <= i <= 8 else 0.0
                for i in k
            ]
        )
        profiles = np.stack((h, h * (-1.0) ** k))

        def bodies(phi):
            return rt.oscillator_pair(phi, 0.001, profiles, [-1.0, 1.0], 2.0)

        for coupled in (False, True):
            phi = rt.solve_even_branch(
                seed, 1, 0.2, source=(lambda v: bodies(v)[0]) if coupled else None
            )
            detector = rt.PatchDetector(phi, np.pi / 2)
            s, flux = detector.epoch_bounds(0.08, 1.5)
            self.assertGreater(min(s, flux), 0.0)
            self.assertGreater(detector.at(1.5)[0] - detector.at(0)[0], 0.42)
            self.assertAlmostEqual(detector.at(0.3)[1], -detector.at(2 * np.pi - 0.3)[1])
            if coupled:
                source, q = bodies(phi)
                np.testing.assert_array_equal(source[:2], 0.0)
                residual = (0.96 - rt.laplace_numbers(phi.shape)) * phi + rt.even_cube(phi) - source
                self.assertLess(abs(residual).max(), 1e-12)
                weight = np.where(k, 2.0, 1.0)
                rate = phi @ (-weight * k * np.sin(k))
                work = 0.001 * (q @ (weight * np.cos(k))) * ((profiles * weight) @ rate)
                self.assertGreater(work[0], 4e-7)
                self.assertLess(work[1], -4e-7)

    def test_exactly_resonant_compatible_source(self):
        modes = rt.mode_shell(2, 1)
        c = np.full(4, 0.5)
        x = np.arange(128) * 2 * np.pi / 128
        # Independent Laplacian and Fredholm projection (the product has degree 51).
        times = np.arange(8) * 2 * np.pi / 8
        snapshots = np.array([[rt.compatible_field(modes, c, (z, s), 8) for s in times] for z in x])
        ph, hh = (
            np.fft.fft2(snapshots[..., 0], norm="forward"),
            np.fft.fft2(snapshots[..., 1], norm="forward"),
        )
        self.assertLess(abs(hh[tuple(modes.T)]).max(), 1e-12)
        self.assertGreater(abs(ph[tuple(modes.T)]).min(), 0.1)
        lap = 1 - (np.fft.fftfreq(128) * 128)[:, None] ** 2 - (np.fft.fftfreq(8) * 8) ** 2
        np.testing.assert_allclose(
            lap * ph + np.fft.fft2(snapshots[..., 0] ** 3, norm="forward"), hh, atol=3e-12
        )

    def test_sourced_newton_at_a_pole_with_free_phases(self):
        b = 6
        k = np.arange(-b, b + 1)
        exact = np.zeros((2 * b + 1,) * 2, complex)
        exact[b, b] = 0.21
        exact[b + 1, b + 2] = 0.04 * np.exp(0.3j)
        exact[b - 1, b - 2] = exact[b + 1, b + 2].conj()
        exact[b + 1, b], exact[b - 1, b] = 0.025j, -0.025j
        symbol = 1 - k[:, None] ** 2 - k**2
        source = symbol * exact + rt.torus_cube(exact)
        result = rt.solve_scalar_t2(0.95 * exact, 1.0, source)
        np.testing.assert_allclose(result, exact, atol=2e-12)
        self.assertGreater(abs(source[symbol == 0]).max(), 0.002)
        u = np.where(symbol == 0, exact, 0.0)
        w = rt.solve_range(u, 1.0, 1, source=source, centered=True)
        np.testing.assert_allclose(u + w, exact, atol=2e-12)

    def test_two_sided_tail_and_nonlinear_mode_conversion(self):
        gamma = np.sqrt(15.0)
        ratio = rt.periodic_tail(gamma, np.pi) / rt.periodic_tail(gamma, 0.0)
        self.assertAlmostEqual(ratio * np.cosh(gamma * np.pi), 1.0)
        self.assertAlmostEqual(rt.periodic_tail(gamma, -1.0), rt.periodic_tail(gamma, 1.0))
        # An off-shell localized drive scatters into spatial k=0 via φ_background².
        b = 16
        base = np.zeros((b + 1, b + 1))
        base[2, 0] = 0.1
        k = np.arange(b + 1)
        mu = 1.75
        h = (mu - rt.laplace_numbers(base.shape)) * base + rt.even_cube(base)
        pulse = np.zeros_like(base)
        pulse[4] = 0.0001 * (-1.0) ** k * np.exp(-0.02 * k * k)
        phi = rt.solve_even_branch(base / 0.5, 2, 0.5, source=lambda _: h + pulse)
        change = (phi - base) @ np.where(k, 2.0, 1.0)
        self.assertGreater(abs(change[0]), 2e-7)
        self.assertGreater(abs(change[0]), 10 * abs(change[4]))


if __name__ == "__main__":
    unittest.main()
