"""Bulk acoustics, constrained Klein–Gordon waves and a rotating elastic string.

Conventions and derivations are in notes/dichronauts-two-time-physics.md.
Lengths and times use light speed one. Fourier modes have phase k.x - omega*t.
"""

from dataclasses import dataclass
from itertools import product
from math import cos, sin

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.linalg import eigh_tridiagonal, expm

from .deformable_matter import G3_METRIC, acoustic_pencil_3d, prestressed_grained_solid_3d


METRIC = np.diag([1., 1., -1., -1.])


def rest_frame(theta):
    """Return the unit flow vector and three material label covectors."""
    s, c = sin(theta), cos(theta)
    flow = np.array([0., 0., s, c])
    labels = np.array([[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., c, -s]])
    return flow, labels


def material_density(strain, reference=G3_METRIC):
    """Positive number density for one particle per reference metric volume."""
    def signed_logdet(metric):
        if metric.shape != (3, 3) or not np.allclose(metric, metric.T):
            raise ValueError("expected a symmetric material metric")
        eigenvalues = np.linalg.eigvalsh(metric)
        if not (eigenvalues[0] < 0 < eigenvalues[1]):
            raise ValueError("material metric must have signature (+,+,-)")
        return np.linalg.slogdet(metric)[1]

    return np.exp(0.5 * (signed_logdet(np.asarray(strain)) +
                         signed_logdet(np.asarray(reference))))


def acoustic_symbol(labels, flow, covector, epsilon, tau, hessian, reference=G3_METRIC):
    """Hessian of n*epsilon along a rank-one variation a tensor k.

    tau = 2 d epsilon/dH, hessian = d^2 epsilon/dH^2 on symmetric matrices.
    labels and flow must describe the same unit timelike rest frame.
    """
    labels, flow, covector, tau = map(np.asarray, (labels, flow, covector, tau))
    if not np.allclose(labels @ flow, 0) or not np.isclose(flow @ METRIC @ flow, -1):
        raise ValueError("expected unit timelike flow annihilated by the labels")
    strain = labels @ METRIC @ labels.T
    inverse = np.linalg.inv(strain)
    density = material_density(strain, reference)
    p = labels @ METRIC @ covector
    r = inverse @ p
    t = tau @ p
    inertia = epsilon * inverse + tau
    elastic = (tau * (p @ r) + np.outer(t, r) + np.outer(r, t)
               + 4 * np.einsum("acbd,c,d->ab", hessian, p, p))
    return density * (elastic - inertia * (flow @ covector)**2)


def grained_speeds_squared(rest_energy):
    """Rows are polarizations, columns are the three axial directions."""
    stiffness, tension = prestressed_grained_solid_3d()
    inertia = rest_energy * G3_METRIC - G3_METRIC @ tension @ G3_METRIC
    if np.linalg.eigvalsh(inertia)[1] <= 0:
        raise ValueError("rest energy must exceed the reference tension")
    return np.column_stack([
        np.diag(acoustic_pencil_3d(stiffness, tension, axis)[0]) / np.diag(inertia)
        for axis in np.eye(3)
    ])


@dataclass(frozen=True)
class LabDispersion:
    coefficients: tuple
    discriminant: float
    frequencies: tuple  # finite roots only at a characteristic slice


def lab_dispersion(theta, speeds_squared, wavevector):
    """Rotated scalar acoustic sheet, with stable roots near the sonic angle.

    At a characteristic slice coefficients within roundoff of cancellation
    are treated as zero. An identically zero polynomial has no isolated roots.
    """
    cx2, cy2, cu2 = speeds_squared
    if min(cx2, cy2, cu2) <= 0:
        raise ValueError("each axial squared speed must be positive")
    kx, ky, ku = wavevector
    s, c = sin(theta), cos(theta)
    a = c*c - cu2*s*s
    b = -2*(1 + cu2)*s*c*ku
    transverse = cx2*kx*kx + cy2*ky*ky
    d = (s*s - cu2*c*c)*ku*ku - transverse
    if abs(a) <= 8*np.finfo(float).eps*(c*c + cu2*s*s):
        a = 0.
    disc = 4*(cu2*ku*ku + a*transverse)
    if a == 0:
        roots = (-d/b,) if b else ()
    elif disc < 0:
        root = complex(-b, np.sqrt(-disc)) / (2*a)
        roots = (root, root.conjugate())
    elif b == 0 and disc == 0:
        roots = (0., 0.)
    else:
        q = -0.5*(b + np.copysign(np.sqrt(disc), b))
        roots = (q/a, d/q)
    return LabDispersion((a, b, d), disc, roots)


def accelerated_coordinates(acceleration, tau, optical_position):
    """Lab (u,t) of a point of the uniformly turning Born-rigid tube."""
    if acceleration <= 0:
        raise ValueError("acceleration must be positive")
    lapse = np.exp(-acceleration * np.asarray(optical_position))
    angle = acceleration * np.asarray(tau)
    u = -np.expm1(-acceleration*np.asarray(optical_position)) + 2*lapse*np.sin(angle/2)**2
    return u/acceleration, lapse*np.sin(angle)/acceleration


def accelerated_wave(acceleration, cu, cx, kx, positions, times, displacement, velocity):
    """One transverse Fourier mode on a uniform optical grid, fixed ends.

    The two initial arrays include both zero endpoints. Return w and d_tau w
    with axes (time, position). kx=0 gives the one-dimensional wave.
    """
    positions, times, displacement, velocity = map(
        np.asarray, (positions, times, displacement, velocity))
    if positions.ndim != 1 or times.ndim != 1 or not times.size or np.any(np.diff(times) <= 0):
        raise ValueError("expected one-dimensional space and increasing sample times")
    spacing = np.diff(positions)
    if (len(spacing) < 2 or spacing[0] <= 0 or not np.allclose(spacing, spacing[0])
            or min(acceleration, cu, cx) <= 0):
        raise ValueError("expected positive scales and a uniform increasing grid")
    if any(y.shape != positions.shape or np.any(y[[0, -1]] != 0)
           for y in (displacement, velocity)):
        raise ValueError("initial arrays must satisfy the fixed end conditions")
    if len(times) == 1:
        return displacement[None].copy(), velocity[None].copy()
    potential = (cx*kx*np.exp(-acceleration*positions[1:-1]))**2

    def rhs(_, state):
        w, p = np.split(state, 2)
        laplacian = np.diff(np.pad(w, 1), n=2) / spacing[0]**2
        return np.r_[p, cu**2*laplacian - potential*w]

    sol = solve_ivp(rhs, (times[0], times[-1]), np.r_[displacement[1:-1], velocity[1:-1]],
                    t_eval=times, method="DOP853", rtol=2e-10, atol=2e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return tuple(np.pad(part.T, ((0, 0), (1, 1))) for part in np.split(sol.y, 2))


@dataclass(frozen=True)
class SlabState:
    lapse: np.ndarray
    label_gradient: np.ndarray  # dX^3/dz
    energy_density: np.ndarray
    normal_stress: np.ndarray   # T^zz
    inertia: np.ndarray         # physical displacement polarizations
    stiffness: np.ndarray       # final axes (polarization, propagation direction)


def boundary_driven_slab(rest_energy, acceleration, length, positions):
    """Exact source-free slab, driven at z=0 and traction-free at z=length.

    Uses §2's S=(3,3,0) grain with b33=-1. The strictly hyperbolic branch
    connected to the free face ends at acceleration*length = 1/(6*rest_energy).
    """
    z = np.asarray(positions, dtype=float)
    thickness = acceleration*length
    if not (rest_energy >= 8 and acceleration > 0 and 0 < thickness < 1/(6*rest_energy)):
        raise ValueError("expected e >= 8 and 0 < a*length < 1/(6e)")
    if not np.all((0 <= z) & (z <= length)):
        raise ValueError("position outside slab")
    lapse = 1 - acceleration*z
    # Evaluate the discriminant from its nonnegative value at the driven end.
    fold_margin = 1 - (6*rest_energy)*thickness
    discriminant = (fold_margin + (6*rest_energy-1)*(acceleration*z))/lapse
    # Rationalize (1-sqrt(discriminant))/3 for small strains at the free end.
    strain = (2*rest_energy)*(acceleration*(length-z))/(lapse*(1+np.sqrt(discriminant)))
    v = 1-2*strain
    eps = rest_energy - strain**2/2
    n = 1/np.sqrt(v)
    tension = np.stack((3-2*strain, 3-strain, -strain), axis=-1)
    one = np.ones_like(v)
    stretch2 = np.stack((one, one, v), axis=-1)
    signature = G3_METRIC.diagonal()
    inertia = n[..., None]*(eps[..., None]*signature - stretch2*tension)
    b = np.array([[4., 3., 2.], [3., 2., 1.], [2., 1., -1.]])
    stiffness = (signature[:, None]*tension[..., None, :] + stretch2[..., :, None]*b)
    stiffness *= n[..., None, None]*stretch2[..., None, :]
    return SlabState(lapse, n, n*eps, -n*v*tension[..., 2], inertia, stiffness)


def slab_shear_wave(rest_energy, acceleration, length, ky, times, displacement, velocity):
    """Fastest shear on a uniform physical z grid, with zero end shear traction.

    Propagate one transverse Fourier mode by exact-in-time evolution of the
    conservative flux difference operator. Times are central proper times.
    """
    times, w, p = map(np.asarray, (times, displacement, velocity))
    if (w.ndim != 1 or len(w) < 3 or p.shape != w.shape or times.ndim != 1
            or not times.size or np.any(np.diff(times) <= 0)):
        raise ValueError("expected two matching slab traces and increasing sample times")
    z = np.linspace(0, length, len(w))
    nodes = boundary_driven_slab(rest_energy, acceleration, length, z)
    faces = boundary_driven_slab(rest_energy, acceleration, length, (z[1:]+z[:-1])/2)
    dz = z[1]
    width = np.full_like(z, dz)
    width[[0, -1]] /= 2
    mass = width*nodes.inertia[:, 0]/nodes.lapse
    spring = faces.lapse*faces.stiffness[:, 0, 2]/dz
    potential = width*nodes.lapse*nodes.stiffness[:, 0, 1]*ky**2
    diagonal = (np.r_[spring, 0] + np.r_[0, spring] + potential)/mass
    values, modes = eigh_tridiagonal(diagonal, -spring/np.sqrt(mass[:-1]*mass[1:]))
    if ky == 0:
        values[0] = 0  # exact Neumann translation mode
    freq = np.sqrt(np.maximum(0, values))
    q0, v0 = (modes.T @ (np.sqrt(mass)*trace) for trace in (w, p))
    elapsed = (times-times[0])[:, None]
    phase = elapsed*freq
    q = np.cos(phase)*q0 + elapsed*np.sinc(phase/np.pi)*v0
    v = np.cos(phase)*v0 - freq*np.sin(phase)*q0
    return (q @ modes.T)/np.sqrt(mass), (v @ modes.T)/np.sqrt(mass)


def common_clock(angles, axial_speeds):
    """One admissible projective clock (radians), or None when bad arcs cover.

    Accepts a speed for every body or one common speed. Endpoint differences
    within roundoff on the narrowest good arc count as touching.
    """
    angles, speeds = np.broadcast_arrays(np.atleast_1d(angles), axial_speeds)
    if (angles.ndim != 1 or not angles.size or not np.all(np.isfinite(angles))
            or not np.all(np.isfinite(speeds) & (speeds > 0))):
        raise ValueError("expected body angles and finite positive sound speeds")
    # Work inside the narrowest good arc; atan2 resolves even very fast sound.
    radii = np.arctan2(1., speeds)
    index = np.argmin(radii)
    width = radii[index]
    origin = np.fmod(angles[index], np.pi)
    centers = np.fmod(np.fmod(angles, np.pi)-origin, np.pi)
    centers[centers > np.pi/2] -= np.pi
    centers[centers < -np.pi/2] += np.pi
    # Each bad interval runs from the end of a good lift to the next start.
    intervals = [(width, width)]
    for center, r in zip(centers, radii):
        for left, right in ((center-np.pi+r, center-r), (center+r, center+np.pi-r)):
            if right >= -width and left <= width:
                intervals.append((left, right))
    end = -width
    for left, right in sorted(intervals):
        if left-end > 8*np.finfo(float).eps*width:
            return origin + (end+left)/2
        end = max(end, right)
    return None


def sliding_contact_impedance(relative_angle, omega, kx, ku, inertia, stiffness):
    """Sum of the two normal impedances for identical diagonal grains (§2).

    In the midpoint frame use exp(i*(kx*x + ku*u - omega*t)), Im(omega)>0.
    Real frequencies are accepted in the fully evanescent region. stiffness
    holds signed acoustic coefficients Q_ij, inertia the three signed masses.
    Returned zeros on the decaying sheet are frictionless contact modes.
    """
    mass, q = np.asarray(inertia), np.asarray(stiffness)
    if mass.shape != (3,) or q.shape != (3, 3) or not np.all(mass != 0):
        raise ValueError("expected three inertias and a 3 by 3 stiffness array")
    speeds2 = q/mass[:, None]
    h = relative_angle/2
    c, s = cos(h), sin(h)
    axial_term = speeds2[:, 2].max()*s*s
    if not (np.all(speeds2 > 0) and c*c-axial_term > 8*np.finfo(float).eps*(c*c+axial_term)
            and omega.imag >= 0):
        raise ValueError("expected a common midpoint clock and Im(omega) >= 0")
    total = 0j
    for tilt in (-s, s):
        axial = c*ku + tilt*omega
        frequency = c*omega - tilt*ku
        decay2 = (speeds2[:, 0]*kx**2 + speeds2[:, 2]*axial**2 - frequency**2)/speeds2[:, 1]
        decay = np.sqrt(decay2 + 0j)
        if np.any(decay.real == 0):
            raise ValueError("real-frequency impedance requires strictly decaying modes")
        total += q[1, 1]*decay[1] - q[0, 1]*kx**2/decay[0] - q[2, 1]*axial**2/decay[2]
    return total


def projected_kg(initial_field, initial_velocity, mass, delta, coupling, step, steps):
    """Dealiased Fourier–Galerkin cubic NLKG on the 2*pi three-torus.

    Odd equal side lengths. Inputs are real nodal fields. The cone and the
    box cutoff act on both initial data and force. Return final nodal fields
    and the Hamiltonian per coordinate volume at each Verlet time step.
    """
    field, velocity = map(np.asarray, (initial_field, initial_velocity))
    if (field.ndim != 3 or len(set(field.shape)) != 1 or field.shape != velocity.shape
            or field.shape[0] % 2 != 1 or np.iscomplexobj(field) or np.iscomplexobj(velocity)):
        raise ValueError("expected two real cubic grids of the same odd size")
    if mass < 0 or not 0 < delta <= 1 or step <= 0 or steps < 0:
        raise ValueError("invalid cone or integration parameters")
    size = field.shape[0]
    radius = size//2
    # A product of three radius-K inputs reaches 3K. A period > 4K
    # prevents alias into the retained [-K,K], also integrating w^4 exactly.
    padded = 4*radius + 1
    band = (slice(radius, radius + size),)*3
    k = np.arange(-radius, radius+1)
    x, y, u = np.meshgrid(k, k, k, indexing="ij", sparse=True)
    spatial = x*x + y*y
    symbol = spatial + mass**2 - u*u
    keep = u*u <= (1-delta)*spatial + mass**2

    def transform(values):
        return np.fft.fftshift(np.fft.fftn(values, norm="forward"))

    def nodal(coefficients):
        return np.fft.ifftn(np.fft.ifftshift(coefficients), norm="forward").real

    def force(q):
        coefficients = np.zeros((padded,)*3, complex)
        coefficients[band] = q
        w = nodal(coefficients)
        return (-symbol*q - coupling*keep*transform(w**3)[band],
                0.25*coupling*np.mean(w**4))

    q, p = keep*transform(field), keep*transform(velocity)
    accel, quartic = force(q)
    energies = []
    for i in range(steps+1):
        energies.append(0.5*np.sum(abs(p)**2 + symbol*abs(q)**2) + quartic)
        if i < steps:
            p += 0.5*step*accel
            q += step*p
            accel, quartic = force(q)
            p += 0.5*step*accel
    return nodal(q), nodal(p), np.asarray(energies)


def two_sided_orbit(modes, center_field, center_velocity, mass, coupling, power, times,
                    tolerance=1e-12, max_iterations=80):
    """Solve the two-sided integral equation on a finite time window.

    modes is a small Galerkin set of integer (kx, ky, eta), closed under
    negation. Inputs and outputs are Fourier coefficients in that order.
    Center data are prescribed at zero. Outside the window the evanescent
    forcing is extended by zero, imposing decaying homogeneous tails.
    Products are exact finite convolutions, with projection only at the end.
    """
    modes = np.asarray(modes)
    times = np.asarray(times, dtype=float)
    f, g = np.asarray(center_field), np.asarray(center_velocity)
    if (modes.ndim != 2 or modes.shape[1] != 3 or not len(modes)
            or not np.issubdtype(modes.dtype, np.integer) or power not in (2, 3)
            or mass < 0 or f.shape != (len(modes),) or g.shape != f.shape):
        raise ValueError("expected integer triples and one datum per mode")
    if times.ndim != 1 or len(times) < 3 or np.any(np.diff(times) <= 0):
        raise ValueError("expected an increasing time grid")
    zeros = np.flatnonzero(times == 0)
    if len(zeros) != 1 or not 0 < zeros[0] < len(times)-1:
        raise ValueError("the time window must contain a sample at zero in its interior")
    origin = zeros[0]
    indices = {tuple(k): i for i, k in enumerate(modes)}
    opposite = [indices.get(tuple(-k), -1) for k in modes]
    if (len(indices) != len(modes) or min(opposite) < 0 or
            not all(np.allclose(y[opposite], y.conj()) for y in (f, g))):
        raise ValueError("modes and coefficients must represent a real field")
    a = modes[:, 0]**2 + modes[:, 1]**2 - modes[:, 2]**2 + mass**2
    center, exterior = a > 0, a < 0
    if np.any(a == 0) or np.any(f[exterior]) or np.any(g[exterior]):
        raise ValueError("supply center traces only and exclude threshold modes")

    terms = [[] for _ in modes]
    for factors in product(range(len(modes)), repeat=power):
        dest = indices.get(tuple(modes[list(factors)].sum(axis=0)))
        if dest is not None:
            terms[dest].append(factors)

    omega, gamma = np.sqrt(a[center]), np.sqrt(-a[exterior])
    phase = times[:, None]*omega
    c, s = np.cos(phase), np.sin(phase)
    free = c*f[center] + s*g[center]/omega
    free_velocity = c*g[center] - s*omega*f[center]
    dt = np.diff(times)[:, None]
    decay = np.exp(-dt*gamma)
    q = np.zeros((len(times), len(modes)), complex)
    q[:, center] = free

    def primitive(y):
        integral = cumulative_trapezoid(y, x=times, axis=0, initial=0)
        return integral - integral[origin]

    for _ in range(max_iterations):
        source = np.zeros_like(q)
        for j, factors in enumerate(terms):
            if factors:
                source[:, j] = coupling*q[:, factors].prod(axis=2).sum(axis=1)
        cos_int = primitive(c*source[:, center])
        sin_int = primitive(s*source[:, center])
        updated = np.empty_like(q)
        updated[:, center] = free - (s*cos_int-c*sin_int)/omega

        force = source[:, exterior]
        left, right = np.zeros_like(force), np.zeros_like(force)
        for j in range(len(dt)):
            left[j+1] = decay[j]*left[j] + .5*dt[j]*(decay[j]*force[j]+force[j+1])
        for j in reversed(range(len(dt))):
            right[j] = decay[j]*right[j+1] + .5*dt[j]*(force[j]+decay[j]*force[j+1])
        updated[:, exterior] = (left+right)/(2*gamma)
        if np.max(abs(updated-q)) <= tolerance:
            velocity = np.empty_like(q)
            velocity[:, center] = free_velocity - c*cos_int-s*sin_int
            velocity[:, exterior] = (right-left)/2
            return updated, velocity
        q = updated
    raise RuntimeError("two-sided Picard iteration did not converge")


def nonlinear_travelling_wave(mass, coupling, power, amplitude, points=256, winding=1):
    """Periodic solution F(winding*u - omega*t) of the unprojected equation.

    Shoot one cycle of the nonlinear oscillator from its positive turning
    point. The output gives lab frequency, F and its lab time derivative at
    t=0 sampled uniformly in phase. Evanescent harmonics are retained.
    """
    if (power not in (2, 3) or mass <= 0 or amplitude <= 0 or points < 4
            or int(winding) != winding or winding < 1):
        raise ValueError("expected a massive quadratic or cubic oscillator")

    def rhs(_, state):
        q, p = state
        return [p, -mass**2*q - coupling*q**power]

    def minimum(_, state):
        return state[1]

    minimum.direction = 1
    minimum.terminal = True
    sol = solve_ivp(rhs, (0, 4*np.pi/mass), [amplitude, 0.], events=minimum,
                    dense_output=True, method="DOP853", rtol=2e-13, atol=2e-15)
    if not sol.success or not sol.t_events[0].size or sol.t_events[0][0] <= 0:
        raise ValueError("no nearby periodic orbit found")
    half_period = sol.t_events[0][0]
    frequency = np.pi / half_period
    if frequency <= winding:
        raise ValueError("the orbit has no positive lab frequency")
    omega = np.sqrt(frequency**2 - winding**2)
    phase = np.arange(points)*2*np.pi/points
    first_half = phase <= np.pi
    q, p = sol.sol(np.where(first_half, phase, 2*np.pi-phase) / frequency)
    return omega, q, -(omega/frequency)*np.where(first_half, p, -p)


def hoop_speeds_squared(stretch, energy, tension, tangent):
    """Rest (transverse, longitudinal) speeds squared for E, E', E'' per reference length."""
    if stretch <= 0 or energy <= 0:
        raise ValueError("stretch and energy must be positive")
    enthalpy = energy - stretch*tension
    if enthalpy == 0:
        raise ValueError("longitudinal inertia vanishes")
    return stretch*tension/energy, stretch**2*tangent/enthalpy


def hoop_cubic(v, longitudinal_squared, mode):
    """Descending cubic in omega*R. The additional shape root is zero."""
    l = longitudinal_squared
    a = np.array([-1., mode*v])          # v*j - sigma
    b = np.array([-v, float(mode)])      # j - v*sigma
    principal = np.convolve([1+v*v, -2*v*mode], np.convolve(a, a) - l*np.convolve(b, b))
    principal[2:] += (v*v+l)*(a-v*b) + 2*v*(v*a-l*b)
    return principal


def hoop_generator(v, longitudinal_squared, mode):
    """Lab-time Fourier generator in units of R, state (density, rapidity, h, h_T)."""
    l = longitudinal_squared
    if abs(v) >= 1 or np.isclose(1-l*v*v, 0, rtol=0, atol=8*np.finfo(float).eps):
        raise ValueError("singular rim velocity or time slice")
    ij = 1j*mode
    mass = np.eye(4)
    mass[0, 1], mass[1, 0] = v, l*v
    rhs = np.array([[-v*ij, -ij, 0, -1], [-l*ij, -v*ij, 0, -v],
                    [0, 0, 0, 1], [v*v+l, 2*v, 0, -2*v*ij]], complex)
    mass[3, 3] = 1+v*v
    return np.linalg.solve(mass, rhs)


def evolve_hoop(v, longitudinal_squared, initial, time_over_radius):
    """Propagate real periodic rim data by the exact linear Fourier evolution."""
    initial = np.asarray(initial)
    if (initial.ndim != 2 or initial.shape[0] != 4 or initial.shape[1] % 2 != 1
            or np.iscomplexobj(initial)):
        raise ValueError("expected four rim fields on an odd grid")
    modes = np.fft.rfft(initial, axis=1)
    for j in range(modes.shape[1]):
        modes[:, j] = expm(time_over_radius*hoop_generator(v, longitudinal_squared, j)) @ modes[:, j]
    return np.fft.irfft(modes, n=initial.shape[1], axis=1)
