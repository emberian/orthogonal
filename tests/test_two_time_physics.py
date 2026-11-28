"""Refutations and continuum checks for the two-time and ring equations."""

import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import eigvals
from scipy.optimize import brentq

from dichronauts.deformable_matter import (
    G3_METRIC, acoustic_pencil_3d, build_sym_elasticity_tensor_from_b,
    prestressed_grained_solid_3d,
)
from dichronauts.two_time_physics import (
    METRIC, accelerated_coordinates, accelerated_wave, acoustic_symbol, boundary_driven_slab,
    common_clock,
    evolve_hoop, grained_speeds_squared, hoop_cubic, hoop_generator,
    hoop_speeds_squared, lab_dispersion, material_density, nonlinear_travelling_wave,
    projected_kg, rest_frame, slab_shear_wave, sliding_contact_impedance, two_sided_orbit,
)


class RotatingSolid(unittest.TestCase):
    def test_hessian_of_action_at_deformed_moving_state(self):
        flow, labels = rest_frame(0.83)
        labels = np.array([[1.2, .1, 0], [0, .9, .2], [.1, 0, .8]]) @ labels
        reference = np.diag([2., 3., -4.])
        h = labels @ METRIC @ labels.T
        weights = np.array([[1., 2., .8], [2., -.5, 1.3], [.8, 1.3, .4]])
        k, a = np.array([.4, -.2, .8, -.6]), np.array([.3, -.7, .5])
        delta = np.outer(a, k)
        # epsilon(H) = 4 + (W:H)^2/2 evaluates every mixed Hessian term.
        def action(f):
            strain = f @ METRIC @ f.T
            return material_density(strain, reference)*(4+.5*np.sum(weights*strain)**2)

        d = np.sum(h*weights)
        symbol = acoustic_symbol(labels, flow, k, 4+.5*d*d, 2*d*weights,
                                 np.einsum("ac,bd->acbd", weights, weights), reference)
        step = .001
        fd = (-action(labels+2*step*delta) + 16*action(labels+step*delta)
              - 30*action(labels) + 16*action(labels-step*delta)
              - action(labels-2*step*delta))/(12*step**2)
        self.assertAlmostEqual(fd, a @ symbol @ a, places=6)
        self.assertAlmostEqual(material_density(h, reference), np.sqrt(np.linalg.det(h@reference)))

    def test_actual_inverse_strain_uplift(self):
        flow, f = rest_frame(.61)
        moduli, tension = prestressed_grained_solid_3d()
        rest = 19.
        speed2 = grained_speeds_squared(rest)
        k = np.array([.5, .8, -.7, 1.1])
        inertia = np.diag(rest*G3_METRIC-tension)
        diagonal = inertia*(speed2 @ ((f @ k)**2) - (flow @ k)**2)
        # Diagonal second variations of the original material action along
        # a generic polarization also detect spurious off-diagonal entries.
        a = np.array([.2, -.3, .8])
        def action(delta):
            labels = f+delta*np.outer(a, k)
            h = labels @ METRIC @ labels.T
            e = .5*(np.linalg.inv(h)-G3_METRIC)
            return material_density(h)*(rest + np.sum(tension*e)
                                        + .5*np.einsum("abcd,ab,cd", moduli, e, e))
        step = 0.0002
        self.assertAlmostEqual((action(step)-2*action(0)+action(-step))/step**2,
                               np.dot(a*a, diagonal), places=5)
        with self.assertRaises(ValueError):
            grained_speeds_squared(3.)

    def test_characteristic_slice_axial_escape_and_transverse_growth(self):
        for energy in (5., 23.):
            speeds = grained_speeds_squared(energy)[0]
            cu = np.sqrt(speeds[-1])
            critical = np.arctan(1/cu)
            self.assertEqual(len(lab_dispersion(critical, speeds, (0, 0, 1)).frequencies), 1)
            self.assertEqual(lab_dispersion(critical, speeds, (1, 0, 0)).frequencies, ())
            for theta in (critical-.1, critical+.1, np.pi/2):
                axial = lab_dispersion(theta, speeds, (0, 0, 1))
                self.assertAlmostEqual(axial.discriminant, 4*cu**2)
                assert_allclose(np.polyval(axial.coefficients, axial.frequencies), 0, atol=2e-13)
                transverse = lab_dispersion(theta, speeds, (1, 1, 0))
                self.assertEqual(transverse.discriminant < 0, theta > critical)
            near = lab_dispersion(critical-1e-7, speeds, (0, 0, 1))
            self.assertGreater(max(abs(np.array(near.frequencies))), 1e6)
            self.assertGreater(lab_dispersion(critical+.01, speeds, (.01, .01, 2)).discriminant, 0)

    def test_accelerated_pulse_through_the_wall(self):
        a = .9
        _, cx, cu = np.sqrt(grained_speeds_squared(3+5/.8**2)[0])
        end = 1.2
        times = np.linspace(0, end, 81)
        theta_c = np.arctan(1/cu)
        _, lab_t = accelerated_coordinates(a, times, cu*times)
        self.assertLess(abs(a*times[lab_t.argmax()]-theta_c), .02)
        self.assertLess(lab_t[-1], lab_t.max())

        def bump(z):
            return np.cos(np.pi*np.clip(z, -1, 1)/2)**6

        errors = []
        for count in (121, 241):
            z = np.linspace(-3, 3, count)
            w0 = bump(z)
            p0 = 3*np.pi*cu*np.cos(np.pi*z/2)**5*np.sin(np.pi*z/2)*(abs(z)<1)
            w0[[0, -1]] = 0
            w, _ = accelerated_wave(a, cu, cx, 0, z, times[[0, -1]], w0, p0)
            errors.append(np.max(abs(w[-1] - bump(z-cu*end))))
        self.assertLess(errors[1], .29*errors[0])
        w, p = accelerated_wave(a, cu, cx, 2, z, times[::10], w0, p0)
        energy = (p**2 + (2*cx*np.exp(-a*z)*w)**2).sum(axis=1)
        energy += cu**2*(np.diff(w, axis=1)**2).sum(axis=1)/(z[1]-z[0])**2
        assert_allclose(energy, energy[0], rtol=2e-9)
        self.assertGreater(np.max(abs(w[-1])), .3)


class BoundaryDrivenSlab(unittest.TestCase):
    def test_conserved_flux_free_face_and_fold(self):
        e, a = 12., .7
        limit = 1/(6*e*a)
        length = .85*limit
        z = np.linspace(0, length, 13)
        state = boundary_driven_slab(e, a, length, z)
        s = state.label_gradient
        def rho(s):
            return s*(e-(1-s**-2)**2/8)
        flux = state.lapse * rho(s+1e-20j).imag/1e-20
        assert_allclose(flux, e*(1-a*length), atol=2e-14)
        assert_allclose(state.normal_stress, rho(s)-s*flux/state.lapse, atol=4e-15)
        self.assertGreater(state.normal_stress[0], 0)
        self.assertEqual(state.normal_stress[-1], 0)
        assert_allclose(state.energy_density, rho(s))
        d = state.stiffness/state.inertia[..., None]
        self.assertTrue(np.all(d > 0) and np.all(np.diff(d, axis=1) < 0))
        almost = boundary_driven_slab(e, a, (1-1e-12)*limit, 0.)
        self.assertGreater(min(abs(almost.inertia)), 1.)
        self.assertLess(almost.stiffness[2, 2]/almost.inertia[2], 1e-7)
        for thickness in (1/(6*e), 1.01/(6*e)):
            with self.assertRaises(ValueError):
                boundary_driven_slab(e, 1., thickness, 0.)

    def test_strained_symbol_against_material_action(self):
        state = boundary_driven_slab(12., 1., .01, .002)
        s = state.label_gradient
        _, labels = rest_frame(0.)
        labels[2] *= s
        moduli, tension = prestressed_grained_solid_3d()
        moduli[2, 2, 2, 2], tension[2, 2] = -1., 0.
        k, w = np.array([.9, -.7, .8, .6]), np.array([.5, -.6, .4])
        delta = -np.outer(w*[1, 1, s], k)
        def density(t):
            f = labels+t*delta
            h = f @ METRIC @ f.T
            strain = (np.linalg.inv(h)-G3_METRIC)/2
            return np.sqrt(-np.linalg.det(h))*(12+np.sum(tension*strain)
                        + .5*np.einsum("ijkl,ij,kl", moduli, strain, strain))
        step = .001
        second = (-density(2*step)+16*density(step)-30*density(0)
                  +16*density(-step)-density(-2*step))/(12*step**2)
        expected = (w*w) @ (state.stiffness @ (k[:3]**2) - state.inertia*k[3]**2)
        self.assertAlmostEqual(second, expected, places=7)

    def test_reflecting_transverse_pulse_through_all_local_walls(self):
        e, a, length, ky = 12., 1., .8/72, 90.
        times = np.linspace(1.12, 1.24, 13)
        errors = []
        previous = None
        for cells in (48, 96, 192):
            z = np.linspace(0, length, cells+1)
            nodes = boundary_driven_slab(e, a, length, z)
            faces = boundary_driven_slab(e, a, length, (z[1:]+z[:-1])/2)
            cu = np.sqrt(nodes.stiffness[:, 0, 2]/nodes.inertia[:, 0])
            wall = np.arctan(1/cu)
            self.assertLess(a*times[0], min(wall))
            self.assertGreater(a*times[-1], max(wall))
            w0 = np.cos(np.pi/2*np.clip((z/length-.5)/.4, -1, 1))**8
            w, p = slab_shear_wave(e, a, length, ky, times, w0, 0*w0)
            width = np.full_like(z, z[1])
            width[[0, -1]] /= 2
            energy = p**2 @ (width*nodes.inertia[:, 0]/nodes.lapse)
            energy += w**2 @ (width*ky**2*nodes.lapse*nodes.stiffness[:, 0, 1])
            energy += np.diff(w, axis=1)**2 @ (faces.lapse*faces.stiffness[:, 0, 2]/z[1])
            assert_allclose(energy, energy[0], rtol=3e-11)
            self.assertGreater(max(abs(w[-1])), .3)
            if previous is not None:
                errors.append(np.max(abs(w[:, ::2]-previous)))
            previous = w
        self.assertLess(errors[1], .3*errors[0])


class CommonClocksAndContact(unittest.TestCase):
    def test_open_projective_arcs(self):
        for n in (2, 3, 17, 128):
            centers = .47 + np.pi*np.arange(n)/n
            threshold = np.tan(np.pi/(2*n))
            for speed in (threshold, threshold*1.001):
                self.assertIsNone(common_clock(centers, speed))
            speed = threshold*.999
            clock = common_clock(centers, speed)
            self.assertTrue(np.all(abs(np.cos(clock-centers)) > speed*abs(np.sin(clock-centers))))
        self.assertIsNone(common_clock([0, np.pi/2], 2.))
        self.assertIsNotNone(common_clock([0, np.pi/2], .99))
        centers = np.array([np.pi-.08, .02, np.pi+.05, -.08])
        speeds = np.array([8., 5., .3, 8.])
        clock = common_clock(centers, speeds)
        self.assertTrue(np.all(abs(np.cos(clock-centers)) > speeds*abs(np.sin(clock-centers))))
        self.assertIsNone(common_clock([0, np.pi/2], [2., 1.]))
        clock = common_clock([0, 1e-20], 1e20)
        self.assertTrue(0 < clock < 1e-20)

    def test_compressive_slip_root_and_moving_face_tractions(self):
        tension = np.diag([3., -1., 6.])
        b = np.array([[0., 2., -5.], [2., 3., -4.], [-5., -4., 1.]])
        moduli = build_sym_elasticity_tensor_from_b(b)
        m = np.diag(20*G3_METRIC-tension)
        q = np.column_stack([np.diag(acoustic_pencil_3d(moduli, tension, k)[0]) for k in np.eye(3)])
        angle = 2*np.arctan(8/15)
        self.assertLess(angle/2, np.arctan(1/np.sqrt(max(q[:, 2]/m))))
        def det(gamma):
            return sliding_contact_impedance(angle, 1j*gamma, 1, 1, m, q)
        self.assertLess(det(0).real, -9)
        self.assertGreater(det(.01).real, 3)
        growth = brentq(lambda g: det(g).real, 0, .01, xtol=1e-15)
        self.assertAlmostEqual(growth, .00319686510, places=10)
        assert_allclose(sliding_contact_impedance(angle, 7j*growth, 7, 7, m, q), 0, atol=2e-11)

        # Reconstruct the two decaying solutions and differentiate the full
        # spacetime traction T*n = P*g^{-1}n on the perturbed material face.
        _, labels = rest_frame(0.)
        def stress(f):
            h = f @ METRIC @ f.T
            d = np.linalg.inv(h)
            strain = (d-G3_METRIC)/2
            elastic = np.einsum("ijkl,kl->ij", moduli, strain)
            eps = 20+np.sum((tension+.5*elastic)*strain)
            raised = METRIC @ f.T
            return np.sqrt(-np.linalg.det(h))*(raised @ (eps*d-d @ (tension+elastic) @ d)
                                                @ raised.T - eps*METRIC)
        pressure = []
        for sign in (1, -1):
            flow, frame = rest_frame(-sign*angle/2)
            phase = np.array([1, 0, 1, -1j*growth])
            k, om = frame[2] @ phase, -flow @ phase
            decay = np.sqrt((q[:, 0]+q[:, 2]*k**2-m*om**2)/q[:, 1])
            self.assertTrue(np.all(decay.real > 0))
            amp = np.array([-1j/(sign*decay[0]), 1, 1j*k/(sign*decay[2])])
            grad = amp[:, None]*np.column_stack((1j*np.ones(3), sign*decay,
                                                 1j*k*np.ones(3), -1j*om*np.ones(3)))
            step = 2e-5
            dstress = (stress(labels-step*grad)-stress(labels+step*grad))/(2*step)
            dn = np.array([-1j, 0, -1j*k, 1j*om])
            traction = dstress[:, 1]+(stress(labels)-METRIC) @ dn  # base P=1
            assert_allclose(traction[[0, 2, 3]], 0, atol=3e-7)
            pressure.append(traction[1])
        assert_allclose(pressure[0], pressure[1], atol=3e-7)

    def test_original_tensile_contact_baseline_and_slip(self):
        mass = np.array([10., 10., -16.])
        q = mass[:, None]*grained_speeds_squared(13.)
        for theta, ku, expected in ((0., 0., .09573996), (1.2, 1., .03710475)):
            def determinant(g):
                return sliding_contact_impedance(theta, 1j*g, 1., ku, mass, q).real
            self.assertAlmostEqual(brentq(determinant, 1e-6, .2), expected, places=7)
        with self.assertRaises(ValueError):
            sliding_contact_impedance(2.8, 1j, 1., 1., mass, q)
        with self.assertRaises(ValueError):
            sliding_contact_impedance(2*np.arctan(np.sqrt(2)), 1j, 1., 1., mass, q)


class ConstrainedWaves(unittest.TestCase):
    def test_spill_and_protected_data(self):
        # Exact integer convolution, independently of any FFT window.
        from collections import Counter
        support = Counter({(4, 3): 1, (-4, 3): 1, (-4, -3): 1, (4, -3): 1})
        def multiply(a, b):
            product = Counter()
            for (k, e), c in a.items():
                for (j, h), d in b.items():
                    product[k+j, e+h] += c*d
            return product
        square = multiply(support, support)
        self.assertEqual(square[0, 6], 2)
        self.assertEqual(multiply(square, support)[4, 9], 3)
        single = Counter({(4, 2): 1, (-4, -2): 1})
        cube = multiply(multiply(single, single), single)
        self.assertTrue(all(e*e < k*k+1 for k, e in cube))

    def test_projected_energy_and_product_without_wraparound(self):
        size = 9
        x, y, u = np.meshgrid(*(3*[2*np.pi*np.arange(size)/size]), indexing="ij")
        field = .4*np.cos(4*x+2*u)+.3*np.cos(-4*x+2*u)
        zero = np.zeros_like(field)
        args = (field, zero, 1., .5, 1.)
        _, velocity, _ = projected_kg(*args, 1e-5, 1)
        # 4+4+4 wraps to 3 on a 9-grid. That alias lies outside the true product.
        self.assertLess(abs(np.fft.fftn(velocity, norm="forward")[3, 0, -3]), 1e-16)
        assert_allclose(velocity/1e-5,
                        -13*field - (.75*.4**3+1.5*.4*.3**2)*np.cos(4*x+2*u)
                        - (.75*.3**3+1.5*.3*.4**2)*np.cos(-4*x+2*u), atol=4e-8)
        errors = []
        for step in (.01, .005):
            result, _, energy = projected_kg(*args, step, round(.25/step))
            errors.append(max(abs(energy-energy[0])))
            self.assertLess(abs(np.fft.fftn(result, norm="forward")[0, 0, 4]), 1e-14)
        self.assertLess(errors[1], .26*errors[0])

    def test_two_sided_mixed_wave_fixed_point(self):
        # Two distinct center phases excite an exterior cubic harmonic.
        modes = np.array([(1, 0, 1), (-1, 0, 1), (1, 0, 3)])
        modes = np.concatenate((modes, -modes))
        m, amplitude = .75, .015
        f = amplitude*np.array([1., 1., 0., 1., 1., 0.])
        g = -1j*m*f*np.sign(modes[:, 2])
        errors = []
        gamma = np.sqrt(8-m*m)
        # Leading trace is the infinite-window Green response at frequency 3m.
        leading = 3*amplitude**3/(gamma**2+(3*m)**2)
        for intervals in (80, 160):
            times = np.linspace(-4, 4, intervals+1)
            q, p = two_sided_orbit(modes, f, g, m, 1., 3, times)
            mid = intervals//2
            assert_allclose(q[mid, :2], f[:2])
            assert_allclose(p[mid, :2], g[:2])
            assert_allclose(q[:, 3:], q[:, :3].conj(), atol=2e-15)
            assert_allclose(p[0, 2], gamma*q[0, 2], atol=2e-15)
            assert_allclose(p[-1, 2], -gamma*q[-1, 2], atol=2e-15)
            errors.append(abs(q[mid, 2]/leading-1))
            self.assertLess(abs(p[mid, 2]/(-3j*m*leading)-1), .025)
        self.assertLess(errors[1], .4*errors[0])
        self.assertLess(errors[1], .005)

    def test_unprojected_nonzero_two_sided_green_data(self):
        for power in (2, 3):
            harmonic = power
            corrections = []
            for amplitude in (.08, .04):
                m, coupling = 1.5, .7
                omega, field, velocity = nonlinear_travelling_wave(m, coupling, power, amplitude)
                q = np.fft.rfft(field, norm="forward")[harmonic]
                p = np.fft.rfft(velocity, norm="forward")[harmonic]
                forcing = coupling*np.fft.rfft(field**power, norm="forward")[harmonic]
                gamma = np.sqrt(harmonic**2-m*m)
                frequency = harmonic*omega
                # Direct quadrature of the bounded inverse on both half-lines.
                integral = quad(lambda t: np.exp(-gamma*t)*np.cos(frequency*t),
                                0, np.inf, epsabs=1e-12)[0]
                self.assertGreater(abs(q), 1e-8)
                assert_allclose(q, forcing*integral/gamma, atol=5e-14)
                assert_allclose(p, -1j*frequency*q, atol=5e-14)
                corrections.append(abs(q))
            self.assertAlmostEqual(corrections[0]/corrections[1], 2**power, delta=.09)


class RotatingHoop(unittest.TestCase):
    def test_egan_threshold_and_coupled_frequencies(self):
        k = .5
        critical = np.sqrt(1+k*k)/(np.sqrt(3)*k)
        def speeds(s):
            return hoop_speeds_squared(s, 1+k*k*(s-1)**2, 2*k*k*(s-1), 2*k*k)
        self.assertAlmostEqual(speeds(critical)[1], 1.)
        self.assertGreater(speeds(1.5)[1], 1.)
        for v, l in ((.5, .02), (.4, .6), (.7, .49)):
            for j in (0, 1, 2, 5):
                roots = 1j*eigvals(hoop_generator(v, l, j))
                coeff = hoop_cubic(v, l, j)
                assert_allclose(roots*np.polyval(coeff, roots), 0, atol=3e-11)
                assert_allclose(np.poly(roots).real, np.r_[coeff/coeff[0], 0], atol=3e-12)
        self.assertGreater(np.max(abs(np.roots(hoop_cubic(.5, .02, 2)).imag)), .01)

    def test_causal_law_pulse_with_refinement(self):
        # E(s) = [d*s+s^(-d)]/(1+d) gives constant longitudinal speed sqrt(d).
        d, s = .49, 1.2
        e = (d*s+s**(-d))/(1+d)
        tension = d*(1-s**(-1-d))/(1+d)
        v2, l = hoop_speeds_squared(s, e, tension, d*s**(-2-d))
        self.assertAlmostEqual(l, d)
        v = np.sqrt(v2)
        front = (v+np.sqrt(l))/(1+v*np.sqrt(l))
        self.assertLess(front, 1)
        errors = []
        for count in (63, 125):
            angle = np.linspace(-np.pi, np.pi, count, endpoint=False)
            pulse = np.cos(.5*np.pi*np.clip(angle/.55, -1, 1))**4
            initial = np.array([pulse, np.sqrt(l)*pulse, 0*pulse, 0*pulse])
            fields = evolve_hoop(v, l, initial, .65)
            outside = abs(angle) > .55+front*.65+.02
            errors.append(np.max(abs(fields[:, outside])))
            self.assertGreater(np.max(abs(fields[2])), .01)
        self.assertLess(errors[1], .25*errors[0])


if __name__ == "__main__":
    unittest.main()
