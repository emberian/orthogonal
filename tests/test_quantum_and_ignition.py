"""Refutations of wrong current signs, unlimited fermion emission and local-cutoff pinning."""
import unittest

import numpy as np
from scipy.sparse.linalg import expm_multiply

from orthogonal.quantum_and_ignition import (
    Mode, Ring, bloch_energy, bloch_evolution, bloch_rhs, bloch_spark, boson_block,
    boson_range_distance, boson_vacuum, classical_energy, classical_evolution, classical_pole_spark,
    classical_rhs, classical_spark,
    collective_block, density_ratios, fermion_block, first_crossings, ia_quench,
    ladder_energy, ladder_evolution, ladder_potential, ladder_spark,
)
from orthogonal.riemannian_1d import DiracProcaParams1D, DiracProcaState1D, dirac_proca_energy_1d


class QuantumBlocks(unittest.TestCase):
    def test_graded_current_is_not_the_conserved_difference(self):
        lower = np.array([[0, 1], [0, 0]])
        a = np.kron(lower, np.eye(2))
        b = np.kron(np.diag([1, -1]), lower)
        upper = (a.T @ a - a @ a.T)/2
        lower_hole = (b @ b.T - b.T @ b)/2
        charge = upper - lower_hole
        pair = a.T @ b.T + b @ a
        np.testing.assert_array_equal(charge, np.diag([-1, 0, 0, 1]))
        np.testing.assert_array_equal(pair @ pair, charge @ charge)
        self.assertEqual(pair[0, 3], 1)
        self.assertEqual(np.linalg.norm(pair, 2), 1)
        self.assertFalse(np.allclose(pair @ charge, charge @ pair))
        diff = a.T @ a - b.T @ b
        np.testing.assert_array_equal(diff @ pair, pair @ diff)
        p = Mode(m=.7, M=1.2, e=.8, L=2.3)
        for branch in ("Ia", "Ib"):
            for d in (-1, 1):
                energy = p.M/2 + p.m*(d if branch == "Ia" else 1)
                self.assertAlmostEqual(fermion_block(p, branch, 0, d)[0, 0], energy)
            self.assertAlmostEqual(fermion_block(p, branch, 0)[0, 0], p.M/2-p.kappa)

    def test_displaced_spectra_and_both_quenches(self):
        p = Mode(m=.9, M=.85, e=1.1, L=1.7)
        k, t = 23, 2.13
        H = fermion_block(p, "Ia", k)
        np.testing.assert_allclose(np.linalg.eigvalsh(H.toarray())[:6],
                                   np.repeat(p.M*(np.arange(3)+.5)-2*p.kappa, 2),
                                   atol=3e-12)
        u, flip = ia_quench(p, t)
        for occupied in (0, 1):
            v = np.zeros((2, k+1))
            v[occupied, 0] = 1
            prob = abs(expm_multiply((-1j*t)*H, v.ravel()).reshape(v.shape))**2
            self.assertAlmostEqual(prob[1-occupied].sum(), flip, places=12)
            self.assertAlmostEqual((prob*np.arange(k+1)).sum(), abs(u)**2, places=12)
            self.assertAlmostEqual(prob[:, 0].sum(), np.exp(-abs(u)**2), places=12)
            self.assertLess(prob[occupied, 1::2].sum(), 1e-25)
        self.assertLess(abs(ia_quench(p, 2*np.pi/p.M)[0]), 1e-14)

    def test_ib_gap_and_collective_gauss_cross_term(self):
        p = Mode(m=.8, M=1.3, e=.015, L=1.9)
        H = fermion_block(p, "Ib", 7)
        ev = np.linalg.eigvalsh(H.toarray())
        shift = p.M/2 - p.kappa - ev[0]
        self.assertAlmostEqual(shift*(2*p.m+p.M)/p.h**2, 1, places=4)
        np.testing.assert_allclose(collective_block(p, "Ib", 7, 1, 1, 1).toarray(),
                                   H.toarray())
        p = Mode(L=2)
        for local, expected in [(False, [4, 0, 4]), (True, [4, 4, 4])]:
            diag = collective_block(p, "Ib", 0, 2, 2, 2, local_gauss=local).diagonal()
            np.testing.assert_allclose(diag, .5 + np.array([0, 2, 4])-p.kappa*np.array(expected))

    def test_krein_resonance_and_detuning(self):
        for detuning in (0., .05):
            p = Mode(m=(1+detuning)/2, e=.01*np.sqrt(2))
            for k in (6, 12):
                H = fermion_block(p, "III", k).toarray()
                eta = np.repeat([1, -1], k+1)
                np.testing.assert_array_equal(eta[:, None]*H, H.T*eta)
                spec = np.linalg.eigvals(H)
                pair = spec[abs(spec-1.5)<.1]
                self.assertEqual(len(pair), 2)
                if detuning:
                    self.assertLess(max(abs(pair.imag)), 1e-12)
                else:
                    np.testing.assert_allclose(np.sort(pair.imag), [-.01, .01], atol=2e-7)

    def test_boson_neutral_escape_and_cutoff_evolution(self):
        p = Mode(m=.5, e=1.4)
        H = boson_block(p, 12, 3, -2)
        # r=7 -> r=8, n=2 -> n=3. Test against the three ladder factors.
        self.assertAlmostEqual(H[7*4+2, 8*4+3], p.h*np.sqrt(8*10*3))
        self.assertAlmostEqual(H[0, 0], 3*p.m+p.M/2-4*p.kappa)
        # A strictly finite photon trial (|0>+|1>)/sqrt(2) already destabilizes
        # large neutral pairs when h is large enough. No coherent tail is needed.
        strong = Mode(m=.2, e=-2.)
        for r in (6, 30):
            v = np.zeros((r+2, 2))
            v[r:r+2] = .5
            v = v.ravel()
            expectation = v @ (boson_block(strong, r+1, 1) @ v)
            self.assertAlmostEqual(expectation, strong.M+(2*strong.m+strong.h)*(r+1))
        early = [abs(boson_vacuum(p, k, k, .5)[0, 0])**2 for k in (8, 16)]
        self.assertLess(abs(early[1]-early[0]), 1e-4)
        late = [boson_vacuum(p, k, k, 2) for k in (8, 16)]
        self.assertGreater(np.linalg.norm(late[0]-late[1][:9, :9]), .15)
        self.assertAlmostEqual(np.linalg.norm(late[1]), 1, places=12)

    def test_deficiency_trial_keeps_exterior_flux(self):
        p = Mode(m=.5, e=1.4)
        dist, smin0 = boson_range_distance(p, 0, return_smin=True)
        # One trial column with one outgoing |1,1,1> matrix element.
        self.assertAlmostEqual(dist, abs(p.h)/np.sqrt((p.M/2+p.m)**2+1+p.h**2))
        self.assertAlmostEqual(smin0, np.sqrt((p.M/2+p.m)**2+1+p.h**2))
        for q, cutoff, basis in [(0, 4, (0, 0)), (0, 5, (0, 1)), (-2, 4, (1, 2))]:
            d_lu, smin_lu = boson_range_distance(p, cutoff, q, basis, return_smin=True)
            stride = cutoff + 2
            full = boson_block(p, cutoff+1, cutoff+1, q).toarray() + 1j*np.eye(stride**2)
            idx = np.arange(stride**2).reshape(stride, stride)
            parity = np.indices(idx.shape).sum(axis=0) % 2 == sum(basis) % 2
            rows = idx[parity]
            cols = idx[:-1, :-1][parity[:-1, :-1]]
            sub = full[rows][:, cols]
            target = np.zeros(len(rows))
            target[rows.searchsorted(idx[basis])] = 1.
            coeff, *_ = np.linalg.lstsq(sub, target, rcond=None)
            self.assertAlmostEqual(d_lu, np.linalg.norm(target - sub @ coeff), places=13)
            self.assertAlmostEqual(smin_lu, np.linalg.svd(sub, compute_uv=False)[-1], places=10)
            self.assertGreater(smin_lu, 1.)
        distances = [boson_range_distance(p, k) for k in (0, 2, 5, 10)]
        self.assertTrue(all(a > b for a, b in zip(distances, distances[1:])))
        self.assertLess(boson_range_distance(Mode(e=0.), 4), 1e-15)

    def test_density_at_atomic_gap_and_fcc_window_onset(self):
        alpha, safety = 1/137, 4
        crystal, _ = density_ratios(alpha, 3**(-2/3)/safety)
        _, atom = density_ratios(alpha, 16*safety/(3*alpha**2), Z=2)
        self.assertAlmostEqual(crystal, .00236847403948, places=13)
        self.assertAlmostEqual(atom, 2*128*np.pi*safety**2/9)
        self.assertGreater(density_ratios(alpha, .0001)[0], 1)


class SpatialIgnition(unittest.TestCase):
    def test_variational_signs_and_no_aliasing(self):
        p = Mode(m=1.1, M=1.2, e=.7)
        for r in (Ring.spectral(32, 96, 6), Ring.staggered(24, 4)):
            st = classical_spark(r, width=5)
            tangent = classical_rhs(r, p, st)
            dt = 1e-5
            change = classical_energy(r, p, st+dt*tangent)-classical_energy(r, p, st-dt*tangent)
            self.assertLess(abs(change.sum())*r.grid.dx/(2*dt), 2e-7)
            if r.grid.cutoff is not None:
                params = DiracProcaParams1D(p.m, p.M, p.e, r.grid.cutoff, r.grid.cutoff)
                legacy = DiracProcaState1D(st[:2], st[2].real, st[3].real)
                self.assertAlmostEqual(classical_energy(r, p, st).sum()*r.grid.dx,
                                       dirac_proca_energy_1d(r.grid, legacy, params), places=10)
        with self.assertRaises(ValueError):
            Ring.spectral(24, 96, 8)
        with self.assertRaises(ValueError):
            Ring.staggered(24, 1).check(p)

    def test_local_and_galerkin_hotspots(self):
        for r in (Ring.staggered(32, 4), Ring.spectral(32, 128, 8)):
            st = classical_spark(r, width=6)
            sol = classical_evolution(r, Mode(), st, 2, 1e4, 1e-8)
            self.assertEqual(len(sol.t_events[0]), 1)
            final = sol.y[:, -1].reshape(st.shape)
            n = (abs(final[:2])**2).sum(axis=0)
            self.assertAlmostEqual(max(n), 1e4, places=5)
            if r.grid.cutoff is None:
                self.assertEqual(n.argmax(), 16)
                self.assertLess(abs(n[0]-.04), 1e-6)
                self.assertLess(np.sum(n>1), len(n)//3)
            else:
                self.assertGreater(n[0], 1)
                self.assertGreater(np.sum(n>1), len(n)//2)

    def test_local_pole_balance_and_cold_exterior(self):
        r = Ring.staggered(16, 200.)
        st = classical_pole_spark(r, 10.)
        self.assertGreater(classical_energy(r, Mode(), st)[8], .5)
        sol = classical_evolution(r, Mode(), st, .25, 1e8, rtol=2e-8)
        self.assertEqual(len(sol.t_events[0]), 1)
        u, v, a, F = sol.y[:, -1].reshape(st.shape)
        n = abs(u)**2 + abs(v)**2
        R = n[8]**.25
        equilibrium = (8/3)**.25
        np.testing.assert_allclose([a[8].real/R, F[8].real/R**2,
                                    2*(u[8].conj()*v[8]).real/R**3],
                                   [equilibrium, equilibrium**2/2, -equilibrium**3/2],
                                   rtol=.025)
        np.testing.assert_allclose(n[:4], .04, atol=1e-7)

    def test_projected_gauss_spin_variance_and_threshold(self):
        r = Ring.spectral(24, 96, 4)
        p = Mode(e=3.)
        st = bloch_spark(r)
        st[3] = .3*np.cos(2*np.pi*r.grid.x/96)
        st[4] = .1*np.sin(4*np.pi*r.grid.x/96)
        tangent = bloch_rhs(r, p, st)
        dt = 1e-6
        delta = bloch_energy(r, p, st+dt*tangent)-bloch_energy(r, p, st-dt*tangent)
        self.assertLess(abs(delta.sum())*r.grid.dx/(2*dt), 2e-8)
        # Uniform transverse perturbation sees all the other wells in P T, but
        # its own squared Pauli operator is identity. Both signs matter here.
        base = bloch_spark(r, angle=0)
        base[0] = 1e-6
        z0 = base[2, 0]
        hz = p.m - (1-9/24)*p.e**2*z0/(r.grid.dx*p.M**2)
        np.testing.assert_allclose(bloch_rhs(r, p, base)[1], 2*hz*base[0], atol=1e-15)
        self.assertGreater(hz*p.M**2 + p.e**2*z0/r.grid.dx, 0)
        self.assertLess(p.m*p.M**2 + p.e**2*z0/r.grid.dx, 0)

    def test_saturated_occupied_wells_and_front_passage(self):
        r = Ring.staggered(32, 4)
        for e, angle in [(1.5, .9*np.pi), (3., .8*np.pi)]:
            p = Mode(e=e)
            st = bloch_spark(r, angle=angle)
            self.assertLess((1+st[2, 0])/4, 1/e**2)
            self.assertGreater((1+st[2, 16])/4, 1/e**2)
            background = bloch_spark(r, angle=0)
            np.testing.assert_array_equal(bloch_rhs(r, p, background), np.zeros_like(background))
            sol = bloch_evolution(r, p, st, 15, rtol=3e-8)
            t = np.linspace(0, 15, 301)
            y = sol.sol(t).reshape(5, 32, -1)
            np.testing.assert_allclose(np.sum(y[:3]**2, axis=0), .9**2, atol=5e-7)
            self.assertLess(abs((bloch_energy(r,p,y[:, :, -1])-bloch_energy(r,p,st)).sum()), 5e-7)
            hits = first_crossings(t, (1+y[2].T)/4, 1/e**2)
            if e == 3.:
                np.testing.assert_allclose(hits[17:20], [5.25,9.4,13.18], atol=.12)
                self.assertLess(hits[13], 5.5)
            else:
                self.assertEqual(np.isfinite(hits).sum(), 1)

    def test_ladder_bistable_potential_and_linear_stability(self):
        p = Mode(m=2.1, M=1., e=2.1)
        dx = 2.1
        d, f = .66, 2.
        self.assertAlmostEqual(ladder_potential(0., dx, p), 0., places=15)
        eps = 1e-5
        curvature = (ladder_potential(eps, dx, p) + ladder_potential(-eps, dx, p)) / eps**2
        exact_curvature = p.M**2 - 2*p.e**2*d**2/(p.m*dx)
        self.assertGreater(exact_curvature, 0.)
        self.assertAlmostEqual(curvature, exact_curvature, places=7)
        # Rational parametrization lambda = -m*t of the adiabatic ground sheet.
        t = np.array([.004, .5, 2.0])
        a_param = (p.m/p.e)*np.sqrt(t*(1+t)*(2+t)/(2*d**2 + (d**2+f**2)*t))
        np.testing.assert_allclose(ladder_potential(a_param, dx, p),
                                   .5*(p.M*a_param)**2 - p.m*t/dx, atol=1e-14)
        np.testing.assert_allclose(ladder_potential(-a_param, dx, p),
                                   ladder_potential(a_param, dx, p), atol=1e-14)
        grid_a = np.linspace(0., 3., 601)
        pot = ladder_potential(grid_a, dx, p)
        barrier = pot[(grid_a > .05) & (grid_a < .5)].max()
        well_min = pot.min()
        self.assertGreater(barrier, 1.4e-3)
        self.assertLess(well_min, -.88)
        # Dynamic linear stability across every Bloch mode on the staggered ring:
        for k_hat_sq in (0., (2/dx)**2):
            beta = 1 - k_hat_sq/p.M**2
            # Coupled (x=Re v, y=Im v, a, F) Jacobian around (u,v,w,a,F)=(1,0,0,0,0).
            jac = np.array([[0., p.m, 0., 0.],
                            [-p.m, 0., -p.e*d, 0.],
                            [0., 0., 0., beta],
                            [-2*p.e*d/dx, 0., -p.M**2, 0.]])
            eigs = np.linalg.eigvals(jac)
            self.assertLess(np.max(abs(eigs.real)), 1e-14)
            omega_sq = np.unique(np.round(abs(eigs.imag)**2, 12))
            roots = np.roots([1., -(p.m**2 + beta*p.M**2), beta*p.m**2*exact_curvature])
            np.testing.assert_allclose(omega_sq, np.sort(roots), atol=1e-11)
            self.assertGreater(omega_sq[0], .01)
            jac_damped = jac.copy()
            jac_damped[3, 3] = -.16
            self.assertLess(np.max(np.linalg.eigvals(jac_damped).real), -1e-3)

    def test_ladder_strang_order_and_bistable_nucleation(self):
        p = Mode(m=2.1, M=1., e=2.1)
        dx = 2.1
        small = Ring.staggered(16, dx)
        spark = ladder_spark(small, .22)
        E_init = ladder_energy(small, p, spark)
        self.assertAlmostEqual(E_init, .5*dx*(1 - 2/(dx*p.M)**2)*.22**2, places=14)
        finals = []
        energy_errors = []
        for steps in (120, 240, 480):
            _, y = ladder_evolution(small, p, spark, 6./steps, steps, sample_every=steps)
            finals.append(y[-1])
            energy_errors.append(abs(ladder_energy(small, p, y[-1]) - E_init))
            np.testing.assert_allclose(np.sum(abs(y[:, :3])**2, axis=1), 1., atol=1e-13)
        self.assertAlmostEqual(np.linalg.norm(finals[0]-finals[1]) /
                               np.linalg.norm(finals[1]-finals[2]), 4., delta=.15)
        self.assertGreater(energy_errors[0]/energy_errors[1], 3.5)

        ring = Ring.staggered(48, dx)
        barrier_energy = dx * ladder_potential(np.linspace(.05, .4, 200), dx, p).max()
        self.assertLess(ladder_energy(ring, p, ladder_spark(ring, .035)), barrier_energy)
        self.assertGreater(ladder_energy(ring, p, ladder_spark(ring, .22)), 8*barrier_energy)
        for loss in (0., .16):
            t_sub, y_sub = ladder_evolution(ring, p, ladder_spark(ring, .035), .05, 2000,
                                            sample_every=5, loss=loss)
            np.testing.assert_allclose(np.sum(abs(y_sub[:, :3])**2, axis=1), 1., atol=1e-13)
            self.assertLess(np.max(abs(y_sub[:, 3])), .21)
            pop_sub = abs(y_sub[:, 1])**2 + abs(y_sub[:, 2])**2
            self.assertEqual(np.isfinite(first_crossings(t_sub, pop_sub, .3)).sum(), 0)
            self.assertEqual(np.isfinite(first_crossings(t_sub, y_sub[:, 3].real**2, 1.)).sum(), 0)

            t_sup, y_sup = ladder_evolution(ring, p, ladder_spark(ring, .22), .05, 2000,
                                            sample_every=5, loss=loss)
            np.testing.assert_allclose(np.sum(abs(y_sup[:, :3])**2, axis=1), 1., atol=1e-12)
            pop_sup = abs(y_sup[:, 1])**2 + abs(y_sup[:, 2])**2
            m_hits = first_crossings(t_sup, pop_sup, .3)
            l_hits = first_crossings(t_sup, y_sup[:, 3].real**2, 1.)
            self.assertEqual(np.isfinite(m_hits).sum(), 48)
            self.assertEqual(np.isfinite(l_hits).sum(), 48)
            np.testing.assert_allclose(m_hits[25:36], m_hits[23:12:-1], atol=1e-9)
            self.assertTrue(np.all(np.diff(m_hits[24:36]) > 0))
            if loss:
                self.assertLess(ladder_energy(ring, p, y_sup[-1]), -50.)


if __name__ == "__main__":
    unittest.main()
