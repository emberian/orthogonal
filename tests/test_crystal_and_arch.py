import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.interpolate import BPoly
from scipy.optimize import brentq, root
from scipy.special import j0

from dichronauts import crystal_and_arch as ca
from dichronauts.deformable_matter import (
    acoustic_pencil_3d,
    build_sym_elasticity_tensor_from_b,
    prestressed_grained_solid_3d,
)


class HermitePair:
    """An interval potential with specified tension and curvature at finitely many knots."""

    def __init__(self, intervals, derivatives):
        self.tension = BPoly.from_derivatives(intervals, derivatives)
        self.energy = self.tension.antiderivative()
        self.curvature = self.tension.derivative()

    def jet(self, s):
        return self.energy(s), self.tension(s), self.curvature(s)


class CrystalTests(unittest.TestCase):
    def test_all_pairs_integer_orbits_and_born_weights(self):
        metric = np.diag([1, 1, -1]).astype(object)
        for m in (0, 1, -5):
            for n in (-10**25, 0, 10**25):
                r = np.array([n, m, n], dtype=object)
                self.assertEqual(r @ metric @ r, m**2)
        # The diagonal-plane boost from 3² - 2*2² = 1 and its quarter turn.
        boost = np.array([[2, 1, 2], [1, 2, 2], [2, 2, 3]], dtype=object)
        rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=object)
        for B in (boost, rot @ boost @ rot.T):
            self.assertTrue(np.array_equal(B.T @ metric @ B, metric))
            # This sublattice is preserved by a power, not necessarily by B.
            lattice_boost = np.linalg.matrix_power(B, 4)
            for seed in ([0, 2, 1], [2, 0, 4], [2, 0, 2]):
                r = np.array(seed, dtype=object)
                shell = r @ metric @ r
                seen = set()
                for _ in range(16):
                    seen.add(tuple(r))
                    self.assertEqual(r @ metric @ r, shell)
                    self.assertEqual(r[0] % 2, 0)
                    r = lattice_boost @ r
                self.assertEqual(len(seen), 16)
        # A kernel value and its jet have independent divergence conditions.
        r = np.array([[1., 2., 1.], [8., 2., 8.], [32., 2., 32.]])
        norms = (r * r).sum(axis=1)
        for tension, curvature in ((1., 0.), (0., 1.)):
            law = ca.FunicularJoint(ca.interval(r), tension, curvature)
            k = ca.bond_hessians(r, law)
            weights = np.linalg.norm(k, ord=2, axis=(1, 2)) * norms
            assert_allclose(weights, norms if tension else norms**2)

    def test_shell_volume_spacelike_crossing_and_timelike(self):
        for a, b in ((1, 3), (0, 2), (-2, 1), (-8, -2)):
            for cutoff in (0.5, 2, 3, 6):
                def area(u):
                    return np.pi * (max(0, u*u + 2*b) - max(0, u*u + 2*a))

                roots = [np.sqrt(-2*c) for c in (a, b) if c < 0 and -2*c < cutoff**2]
                expected = 2 * quad(area, 0, cutoff, points=roots)[0]
                self.assertAlmostEqual(ca.shell_volume(a, b, cutoff), expected)
                if a >= 0:
                    self.assertAlmostEqual(expected, 4 * np.pi * cutoff * (b - a))
            self.assertAlmostEqual(
                ca.shell_volume(a, b, 17) - ca.shell_volume(a, b, 7),
                40 * np.pi * (b - a),
            )

    def test_distribution_normalization_and_spatial_fourier_jump(self):
        # On either cap set radius = |u| sin(theta), removing the endpoint singularity.
        k = 1.3

        def transform(u, branch):
            def integrand(th):
                r = abs(u) * np.sin(th)
                kernel = ca.cone_green([r, 0, u], branch)
                return 2 * np.pi * r * abs(u) * np.cos(th) * kernel * j0(k * r)

            return quad(integrand, 0, np.pi / 2)[0]

        for branch in ("retarded", "advanced", "symmetric"):
            w = {"retarded": 1, "advanced": 0, "symmetric": 0.5}[branch]
            self.assertAlmostEqual(
                transform(0.8, branch), -w * np.sin(0.8 * k) / k, places=10
            )
            self.assertAlmostEqual(
                (transform(1e-4, branch) + transform(-1e-4, branch)) / 1e-4,
                -1.0,
                places=7,
            )
        self.assertEqual(ca.cone_green([1.0, 1.0, 0.0]), 0.0)
        self.assertTrue(np.isnan(ca.cone_green([1.0, 0.0, 1.0])))

    def test_planetary_load_carries_weight_with_free_shell_tractions(self):
        density, newton_G = 2.0, 0.75
        for x in (
            np.array([5.0, 0, 3.0]),
            np.array([3.0, 0, 5.0]),
            np.array([3.0, 4.0, 5.0]),
        ):

            def stress(p):
                return ca.planetary_stress(p, density, newton_G)

            assert_allclose(stress(x) @ (ca.G @ x), 0.0, atol=5e-13)
            # The field is quadratic, so this finite difference is exact up to rounding.
            divergence = sum((stress(x + n) - stress(x - n)) @ n / 2 for n in np.eye(3))
            assert_allclose(
                divergence, (4 * np.pi / 3) * newton_G * density**2 * x, atol=1e-13
            )

    def test_central_force_jet_and_born_bloch_limit(self):
        law = ca.IntervalLaw()
        r = np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0], [0.3, 0.4, 0.8]])
        n = np.array([0.6, -0.7, 0.3])
        stress, C = ca.born_huang(r, law)
        Q, _ = acoustic_pencil_3d(C, stress, n)
        ends = np.zeros((len(r), 2), int)
        assert_allclose(C, C.swapaxes(1, 2))
        assert_allclose(
            ca.bloch_stiffness(1e-4 * n, r, ends, 1, law) / 1e-8, Q, atol=2e-9
        )
        delta = np.eye(3)[2] * 1e-6

        def gradient(p):
            return law.jet(ca.interval(p))[1][:, None] * p * ca.SIGN

        assert_allclose(
            (gradient(r + delta) - gradient(r - delta)) / 2e-6,
            ca.bond_hessians(r, law)[:, :, 2],
            atol=1e-9,
        )
        # Newtonian attraction is reversed for the symmetric point source in its dark cone.
        self.assertLess(ca.IntervalLaw(strength=0, smoothing=0.0001).jet(-1.0)[1], 0.0)

    def test_optical_schur_complement_at_noncentrosymmetric_basis(self):
        d = np.array([0.3, 0.2, 0.1])
        r = np.vstack((d, d + np.eye(3), np.eye(3)))
        ends = np.array([[0, 1]] * 4 + [[1, 1]] * 3)
        law = ca.IntervalLaw()
        n = np.array([0.4, 0.8, -0.3])
        Q = ca.relaxed_acoustic(n, r, ends, 2, law)
        self.assertGreater(
            np.linalg.norm(Q - ca.relaxed_acoustic(n, r, ends * 0, 1, law)), 0.01
        )
        # Two equal masses. Center-of-mass and relative motions have mass 2g and g/2.
        basis = np.kron([[1, -0.5], [1, 0.5]], np.eye(3))
        delta = 0.0002
        K = basis.T @ ca.bloch_stiffness(delta * n, r, ends, 2, law) @ basis
        condensed = K[:3, :3] - K[:3, 3:] @ np.linalg.solve(K[3:, 3:], K[3:, :3])
        assert_allclose(condensed / delta**2, Q, atol=2e-5)
        w2 = np.linalg.eigvals(
            np.kron(np.eye(2), ca.G) @ ca.bloch_stiffness(delta * n, r, ends, 2, law)
        )
        small = w2[np.argsort(abs(w2))[:3]] / delta**2
        assert_allclose(
            np.sort(small.real),
            np.sort(np.linalg.eigvals(ca.G @ Q / 2).real),
            atol=2e-5,
        )

    def test_gapless_counterexample_and_hydrostatic_null_lagrangian(self):
        offsets = np.vstack((np.eye(3), [[1, 1, 0], [2, 0, 1], [0, 2, 1]]))
        law = HermitePair(
            [-0.5, 0.5, 1, 1.5],
            [[17 / 6, -100], [41 / 12, 100], [-0.75, 0], [-5 / 12, 0]],
        )
        S, C = ca.born_huang(offsets, law)
        assert_allclose(
            S, [[1, -0.75, -5 / 6], [-0.75, 1, -5 / 6], [-5 / 6, -5 / 6, 2]]
        )
        expected = np.zeros_like(C)
        for i in range(3):
            expected[i, i, i, i] = 100 * ca.SIGN[i]
        assert_allclose(C, expected, atol=1e-13)
        boost = np.array([[2, 1, 2], [1, 2, 2], [2, 2, 3]])
        rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        assert_allclose(boost.T @ ca.G @ boost, ca.G)
        transformed_offsets = []
        for i in range(4):
            transform = np.linalg.matrix_power(rotation, i) @ boost
            transformed_offsets.append(offsets @ transform.T)
        all_bonds = np.concatenate(transformed_offsets)
        labels = np.repeat(np.arange(4), len(offsets))
        ends = np.column_stack((labels, labels))
        assert_allclose(ca.born_huang(all_bonds, law)[0], 0.0, atol=1e-12)
        assert_allclose(ca.bloch_stiffness(np.zeros(3), all_bonds, ends, 4, law), 0.0)
        k = 1e-3 * np.array([0.4, 0.2, -0.7])
        K = ca.bloch_stiffness(k, all_bonds, ends, 4, law)
        speeds = np.linalg.eigvals(np.kron(np.eye(4), ca.G) @ K) / (k @ k)
        self.assertTrue(np.all(speeds.real > 0))
        assert_allclose(speeds.imag, 0.0, atol=1e-9)
        for e in np.eye(3):
            self.assertGreater(np.linalg.eigvalsh(S + 100 * np.outer(e, e))[0], 0)
        g = ca.G
        C = (
            np.einsum("ab,cd->abcd", g, g)
            - np.einsum("ac,bd->abcd", g, g)
            - np.einsum("ad,bc->abcd", g, g)
        )
        Q, _ = acoustic_pencil_3d(C, g, np.array([0.2, -0.7, 0.8]))
        assert_allclose(Q, 0.0, atol=1e-15)

    def test_self_stressed_diatomic_zero_virial_with_optical_gap(self):
        r = np.array(
            [[1 / 3, 0, 0], [-2 / 3, 0, 0], [1.0, 0, 0], [0, 1.0, 1.0], [0, 1.0, -1.0]]
        )
        ends = np.array([[0, 1], [0, 1], [0, 0], [1, 1], [1, 1]])
        law = HermitePair(
            [0.0, 1 / 18, 2 / 9, 0.5], [[0, 2], [3, 2], [1.5, 2], [-1, 2]]
        )
        t = law.jet(ca.interval(r))[1]
        assert_allclose(t[:2] @ r[:2], 0.0, atol=1e-14)
        assert_allclose(ca.born_huang(r, law)[0], 0.0, atol=1e-14)
        K = ca.bloch_stiffness(np.zeros(3), r, ends, 2, law)
        optical_w2 = np.linalg.eigvals(2 * ca.G @ K[3:, 3:])
        self.assertTrue(np.all(optical_w2.real > 8.0))
        Q = ca.relaxed_acoustic(np.eye(3)[1], r, ends, 2, law)
        self.assertAlmostEqual((ca.G @ Q / 2)[2, 2], -2.0)


class SurfaceTests(unittest.TestCase):
    def test_free_face_with_growing_and_neutral_rayleigh_modes(self):
        g = ca.SIGN
        b = np.outer(g, g)
        stress = np.array([-0.5, 0.0, 2.0])
        for k, s in [
            (np.array([1.0, 0, 0.25]), np.sqrt(0.375)),
            (np.array([1.0, 0, 0.75]), 1j * np.sqrt(0.625)),
        ]:
            decay, matrix = ca.face_tractions(b, stress, 1, k, s)
            self.assertTrue((decay.real < 0).all())
            self.assertLess(abs(np.linalg.det(matrix)), 1e-12)
        C = build_sym_elasticity_tensor_from_b(b)
        for S in ([0, 0, 2], stress):
            for n in np.eye(3):
                _, B = acoustic_pencil_3d(C, np.diag(S), n)
                expected = n @ (np.diag(S) + ca.G) @ n
                self.assertGreater(expected, 0)
                assert_allclose(B, expected * np.eye(3))

    def test_astra_oblique_surface_instabilities_and_normal_pencil(self):
        b = np.array([[4, 3, 2], [3, 2, 1], [2, 1, 1]])
        C, S = prestressed_grained_solid_3d()
        tangent = ca.placement_tangent(C, S)

        def residual(x, j, k):
            d = np.linalg.det(ca.face_tractions(b, S.diagonal(), j, k, complex(*x))[1])
            return [d.real, d.imag]

        for j, expected in [(0, 0.05014410), (1, 0.02189894)]:
            k = np.full(3, np.sqrt(0.5))
            k[j] = 0
            sol = root(residual, [0.04, 2.1], args=(j, k), tol=1e-11)
            self.assertTrue(sol.success)
            s = complex(*sol.x)
            self.assertAlmostEqual(s.real, expected, places=7)
            decay, L = ca.stable_tractions(tangent, np.eye(3)[j], k, s)
            self.assertTrue((decay.real < 0).all())
            self.assertLess(np.linalg.svd(L, compute_uv=False)[-1], 1e-10)
        k = np.array([0.6, 0.8, 0])
        decay, L = ca.stable_tractions(tangent, np.eye(3)[2], k, 0.2 + 1.7j)
        self.assertTrue((decay.real < 0).all())
        self.assertGreater(abs(np.linalg.det(L)), 1e-3)
        squared_speeds = 3 + ca.SIGN[:, None] * b
        thresholds = squared_speeds @ (k * k)

        def radiation_condition(speed_sq):
            h = np.sqrt(squared_speeds[:, 2] * (speed_sq - thresholds))
            return h[2] - np.sum((b[:2, 2] * k[:2]) ** 2 / h[:2])

        speed_sq = brentq(radiation_condition, max(thresholds) + 1e-8, 20.0)
        for sign in (-1, 1):
            s = sign * 1j * np.sqrt(speed_sq)
            decay, radiation = ca.face_tractions(b, S.diagonal(), 2, k, s)
            assert_allclose(decay.real, 0)
            self.assertTrue((sign * decay.imag < 0).all())
            self.assertLess(abs(np.linalg.det(radiation)), 1e-9)

    def test_traction_free_slab_time_evolution(self):
        b = np.outer(ca.SIGN, ca.SIGN)
        stress = [-0.5, 0, 2]
        k = np.array([1.0, 0, 0.25])
        s = np.sqrt(0.375)
        decay, L = ca.face_tractions(b, stress, 1, k, s)
        polarization = ca.SIGN * np.linalg.svd(L)[2][-1].conj()
        tangent = ca.placement_tangent(
            build_sym_elasticity_tensor_from_b(b), np.diag(stress)
        )
        errors = []
        for h in [0.16, 0.08]:
            q = np.exp(decay[0] * np.arange(0, 16, h))[:, None] * polarization
            result, _ = ca.slab_evolve(
                tangent, np.eye(3)[1], k, h, q, s * q, 0.005, 200
            )
            errors.append(np.linalg.norm(result[0] - np.exp(s) * q[0]))
        self.assertLess(errors[1], 0.35 * errors[0])
        self.assertLess(errors[1], 0.003)


class StructuresTests(unittest.TestCase):
    def check_modal_motion(self, body, dt, steps):
        # Excite every free coordinate and compare the full vector at the end.
        matrix = body.dynamical_matrix()
        w, modes = np.linalg.eig(matrix)
        kick = np.zeros_like(body.position)
        kick[~body.fixed] = np.random.default_rng(37).uniform(-1, 1, len(w)) * 2e-7
        q = ca.evolve(body, 0.04, dt, steps, displacement=kick)
        coefficients = np.linalg.solve(modes, kick[~body.fixed])
        # Exact amplification for the linear Verlet recurrence, also for w < 0.
        phase = np.arccos(1 - 0.5 * dt**2 * w.astype(complex))
        expected = modes @ (np.cos(steps * phase) * coefficients)
        assert_allclose((q.position - body.position)[~body.fixed], expected.real,
                        atol=2e-10, rtol=0)
        assert_allclose(q.position[body.fixed], body.position[body.fixed], atol=0)

    def test_suspension_cable_reactions_and_all_three_polarizations(self):
        lam = 4 * np.sin(np.arange(1, 10) * np.pi / 20)**2
        for axis in (0, 2):
            body = ca.funicular_ring(axis)
            r = np.diff(body.position, axis=0)
            _, tension, _ = body.law.jet(ca.interval(r))
            assert_allclose(tension * r[:, axis], 1/3)
            slack = body.law.reference - 2 * tension / body.law.curvature
            assert_allclose(body.law.jet(slack)[1:], 0)
            force, _ = body.force_energy(body.position, 0.04)
            assert_allclose(force[~body.fixed], 0, atol=2e-14)
            assert_allclose(-force[[0, -1], axis], ca.SIGN[axis] * np.array([-1/3, 1/3]))
            assert_allclose(-force[[0, -1], 1], 0.22)
            mat = body.dynamical_matrix()
            width = np.arange(27) % 3 == 2 - axis
            assert_allclose(mat[np.ix_(width, ~width)], 0)
            assert_allclose(np.linalg.eigvalsh(mat[np.ix_(width, width)]), tension[0]*lam)
            w = np.linalg.eigvals(mat[np.ix_(~width, ~width)])
            assert_allclose(w.imag, 0, atol=1e-12)
            self.assertEqual(np.count_nonzero(w.real < 0), 0 if axis == 0 else 9)
            assert_allclose([w.real.min(), w.real.max()],
                            ([0.156082, 29.66881] if axis == 0 else [-20.905255, 3.26584]),
                            atol=5e-6)
            self.check_modal_motion(body, 0.01, 300 if axis == 0 else 60)

    def test_mixed_suspension_with_small_or_signed_incremental_modulus(self):
        for curvature in (0.0, 0.1, -40.0):
            body = ca.funicular_ring(2, curvature=curvature)
            w = np.linalg.eigvals(body.dynamical_matrix())
            if curvature < 0:
                self.assertGreater(abs(w.imag).max(), 0.17)
                self.assertLess(w.real.min(), -8e-5)
            else:
                self.assertGreater(w.real.min(), 0.079)
                assert_allclose(w.imag, 0, atol=1e-12)
            self.check_modal_motion(body, 0.04, 200 if curvature >= 0 else 45)

    def test_finite_amplitude_cables_under_gravity(self):
        for axis, curvature in ((0, 40.), (2, 0.1), (2, 40.)):
            body = ca.funicular_ring(axis, curvature=curvature)
            rng = np.random.default_rng(37)
            kick = rng.uniform(-0.005, 0.005, body.position.shape)
            velocity = rng.uniform(-0.003, 0.003, body.position.shape)
            unstable = axis == 2 and curvature == 40.
            chunks, steps, dt = (5, 10, 0.02) if unstable else (12, 100, 0.04)
            peak, min_tension = 0., np.inf
            for _ in range(chunks):
                result = ca.evolve(body, 0.04, dt, steps, kick, velocity)
                kick, velocity = result.position - body.position, result.velocity
                tension = body.law.jet(ca.interval(np.diff(result.position, axis=0)))[1]
                peak = max(peak, abs(kick).max())
                min_tension = min(min_tension, tension.min())
            if unstable:
                self.assertGreater(peak, 0.08)
                self.assertEqual(min_tension, 0)
            else:
                self.assertLess(peak, 0.008)
                self.assertGreater(min_tension, 0.7)

    def test_ring_bending_threshold_and_full_arch_spectrum(self):
        lam = 4 * np.sin(np.arange(1, 10) * np.pi / 20)**2
        critical = ca.critical_ring_bending(1/3, 4., 10)
        for axis in (0, 2):
            for factor in (0.5, 1., 1.5):
                body = ca.funicular_ring(axis, height=0.6, curvature=0., bending=factor*critical)
                force, _ = body.force_energy(body.position, 0.04)
                assert_allclose(force[~body.fixed], 0, atol=3e-14)
                w = np.linalg.eigvalsh(body.dynamical_matrix())
                expected = lam * (-5/6 + factor * critical * lam)
                assert_allclose(w, np.repeat(expected, 3), atol=2e-13)
                if factor != 1:
                    self.check_modal_motion(body, 0.03, 160)
        for axis, curvature, factor, stable in (
            (0, 40., 1.01, True), (2, -40., 1.01, False), (2, -40., 10., True),
        ):
            body = ca.funicular_ring(axis, height=0.6, curvature=curvature, bending=factor*critical)
            w = np.linalg.eigvals(body.dynamical_matrix())
            self.assertEqual(np.all(w.real > 0) and np.max(abs(w.imag)) < 1e-10, stable)
            self.check_modal_motion(body, 0.008, 180)

    def test_bonded_barrel_width_fundamental_crosses_zero(self):
        critical = ca.critical_ring_bending(1/3, 4., 10)
        lam = 4 * np.sin(np.pi / 20)**2
        for axis in (0, 2):
            for factor in (0.5, 1.5):
                body = ca.masonry_arch(axis, bending=factor * critical)
                p = body.position
                kick = np.zeros_like(p)
                kick[:, 2 - axis] = 1e-5 * np.sin(np.pi * (p[:, axis] + 2) / 4)
                q = ca.evolve(body, 0.04, 0.025, 200, displacement=kick)
                w = (factor - 1) * (5/6) * lam
                assert_allclose(q.position - p, np.cos(5*np.sqrt(complex(w))).real*kick,
                                atol=2e-9, rtol=0)

    def test_standing_block_releases_and_grips(self):
        for confined in (False, True):
            body = ca.standing_block(confined=confined)
            force, _ = body.force_energy(body.position, 0.01)
            assert_allclose(force[~body.fixed], 0, atol=1e-12)
            self.assertAlmostEqual(-force[:, 1].sum(), 0.01 * len(force))
            # Assemble the actual x-polarized tangent on its admissible coordinates.
            i, j = body.edges.T
            diff = np.eye(len(force))[j] - np.eye(len(force))[i]
            diff = diff[:, ~body.fixed[:, 0]]
            h = ca.bond_hessians(body.position[j] - body.position[i], body.law)[:, 0, 0]
            w, vec = np.linalg.eigh(diff.T @ (h[:, None] * diff))
            self.assertEqual(w[0] > 0, confined)
            kick = np.zeros_like(force)
            kick[~body.fixed[:, 0], 0] = vec[:, 0] * 1e-5
            q = ca.evolve(body, 0.01, 0.025, 160, displacement=kick)
            measured = np.sum((q.position - body.position) * kick) / np.sum(kick * kick)
            expected = np.cos(4 * np.sqrt(complex(w[0]))).real
            self.assertAlmostEqual(measured, expected, delta=0.00015)
            if confined:
                released = ca.Lattice(
                    body.position,
                    body.edges,
                    body.mass,
                    body.law,
                    ca.standing_block().fixed,
                )
                result = ca.evolve(released, 0.01, 0.01, 40)
                self.assertGreater(abs(result.position - body.position).max(), 0.005)

    def test_deformable_embankments_and_ramp_inertia(self):
        for j in (0, 2):
            wedge = ca.embankment(j, 0.25)
            q = ca.evolve(wedge, 0.01, 0.01, 50)
            assert_allclose(q.position[wedge.fixed], wedge.position[wedge.fixed])
            self.assertGreater(abs(q.position - wedge.position).max(), 0.001)
            self.assertLess(np.ptp(q.energy), 1e-5)
        for slope, expected in [(0.5, 1 / 3), (2.0, -4 / 3)]:
            self.assertAlmostEqual(ca.slide_acceleration(2, slope, 1.0)[1], expected)
        self.assertAlmostEqual(ca.slide_acceleration(0, 0.5, 1.0)[1], -0.2)
        for axis, slope in ((0, 0.5), (2, 0.5), (2, 2.0)):
            q = ca.sliding_slab(axis, slope, 0.1, 0.01, 30)
            a = ca.slide_acceleration(axis, slope, 0.1)
            assert_allclose(q.position[0], 0.5 * 0.3**2 * a, atol=1e-13)
            assert_allclose(q.velocity[0], 0.3 * a, atol=1e-13)
            self.assertGreater(np.ptp(q.velocity[:, 1]), 0.001)
        with self.assertRaises(ValueError):
            ca.slide_acceleration(2, 1.0, 1.0)

    def test_barrel_arch_joint_opening_thrust_reactions_and_buckling(self):
        for j in (0, 2):
            body = ca.masonry_arch(j)
            p = body.position
            i, m = body.edges.T
            r = p[m] - p[i]
            ring = r[:, j] != 0
            sign = np.sign(ca.interval(r))
            self.assertTrue(np.all(sign[ring] == ca.SIGN[j]))
            _, T, _ = body.law.jet(ca.interval(r))
            assert_allclose(T[ring] * r[ring, j], -1 / 3, atol=1e-14)
            _, opened, _ = body.law.jet(body.law.natural + 0.01 * sign)
            assert_allclose(opened, 0)
            force, _ = body.force_energy(p, 0.04)
            assert_allclose(force[~body.fixed], 0, atol=1e-13)
            left = p[:, j] == p[:, j].min()
            self.assertAlmostEqual(-force[left, j].sum(), 2.0 * ca.SIGN[j])
            self.assertAlmostEqual(-force[left, 1].sum(), 0.04 * len(p) / 2)
            mode = np.zeros_like(p)
            station = np.rint((p[:, j] + 2) / 0.4)
            mode[:, 2 - j] = np.sin(9 * np.pi * station / 10)
            kick = 1e-5 * mode
            q = ca.evolve(body, 0.04, 0.01, 100, displacement=kick)
            ratio = np.sum((q.position - p) * mode) / np.sum(kick * mode)
            rate = 2 * np.sqrt(-T[ring][0]) * np.sin(9 * np.pi / 20)
            self.assertAlmostEqual(ratio, np.cosh(rate), delta=0.0001)
            self.assertLess(np.ptp(q.energy), 1e-10)
            # Move just one midspan row toward its neighbor across the barrel.
            local = p.copy()
            source = (station == 5) & (p[:, 2 - j] == 0)
            local[source, 2 - j] += 0.001
            neighbor = (station == 5) & (p[:, 2 - j] > 0)
            push = body.force_energy(local, 0.04)[0] - force
            self.assertTrue(np.all(push[neighbor, 2 - j] * ca.SIGN[2 - j] > 0))
