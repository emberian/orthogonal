"""Fourier–Galerkin bifurcations on the 2π torus. The time index comes last.

Even scalar fields store one Fourier coefficient per unsigned multi-index
(no cosine multiplicities absorbed). Spinors use centered complex Fourier
arrays. All inner products use Haar probability measure.
"""

from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import isqrt

import numpy as np
from scipy import fft, integrate, optimize
from scipy.special import ellipj, ellipk, xlogy

from orthogonal.riemannian_1d import GAMMA_T_2D, GAMMA_X_2D


# Dirac basis, components ordered (x,y,z,t) as in mode_shell.
_PAULI_Y = np.array([[0, -1j], [1j, 0]])
GAMMA_4D = np.array([
    *(np.kron(GAMMA_X_2D, s) for s in (GAMMA_X_2D, _PAULI_Y, GAMMA_T_2D)),
    np.kron(GAMMA_T_2D, np.eye(2)),
])


def mode_shell(dimension, radius_squared):
    """Enumerate all signed integer vectors, including zero when R=0."""
    if dimension < 1 or radius_squared < 0:
        raise ValueError("expected positive dimension and nonnegative squared radius")
    modes = []
    for key in combinations_with_replacement(range(isqrt(radius_squared) + 1), dimension):
        if sum(k * k for k in key) == radius_squared:
            for ordered in set(permutations(key)):
                modes.extend(product(*[(-k, k) if k else (0,) for k in ordered]))
    return np.array(sorted(modes), dtype=int).reshape(-1, dimension)


def nonlinear_roll(phase, radius_squared, elliptic_parameter, coupling=1.0):
    """Exact global roll branch, parameterized through arbitrarily large amplitude."""
    p = elliptic_parameter
    if not 0 <= p < 1 or radius_squared <= 0 or coupling == 0:
        raise ValueError("expected R²>0, 0≤p<1 and nonzero coupling")
    scale = 2 * ellipk(p) / np.pi
    freq2 = radius_squared * scale**2
    amplitude = np.sqrt(2 * p * freq2 / abs(coupling))
    if coupling > 0:
        _, cn, _, _ = ellipj(scale * phase, p)
        return freq2 * (1 - 2 * p), amplitude * cn
    sn, _, _, _ = ellipj(scale * phase + ellipk(p), p)
    return freq2 * (1 + p), amplitude * sn


def shell_orbits(modes, distinguish_time=False):
    keys = np.abs(modes)
    end = keys.shape[1] - int(distinguish_time)
    keys[:, :end].sort(axis=1)
    return np.unique(keys, axis=0, return_inverse=True, return_counts=True)


class QuartetAlgebra:
    """Ordered quartets as disjoint Cartesian squares of ordered pair fibers."""

    def __init__(self, modes):
        self.modes = np.asarray(modes, dtype=int)
        if self.modes.ndim != 2 or not len(self.modes):
            raise ValueError("expected a nonempty array of wavevectors")
        self.bound = int(np.max(np.abs(self.modes)))
        self.side = 4 * self.bound + 1
        self.strides = self.side ** np.arange(self.modes.shape[1] - 1, -1, -1)
        self.codes = self.modes @ self.strides
        self.shift = 2 * self.bound * sum(self.strides)
        self.sums = self.codes[:, None] + self.codes + self.shift
        counts = np.bincount(self.sums.ravel(), minlength=self.side ** self.modes.shape[1])
        self.pair_counts = counts.reshape((self.side,) * self.modes.shape[1])

    @property
    def ordered_quartets(self):
        counts = self.pair_counts.ravel()
        return int(counts @ counts)

    def pairs(self, total):
        """Rows index ordered pairs (i,j) with k_i+k_j=total."""
        total = np.asarray(total)
        if np.any(np.abs(total) > 2 * self.bound):
            return np.empty((0, 2), dtype=int)
        return np.argwhere(self.sums == total @ self.strides + self.shift)

    def tensor(self, distinguish_time=False):
        """Integer C[i,j,k,l] counts triples summing to ONE orbit-i representative."""
        reps, labels, sizes = shell_orbits(self.modes, distinguish_time)
        n = len(reps)
        pair_labels = n * (n * labels[:, None] + labels)
        counts = np.empty((n, n, n, n), dtype=np.int64)
        lookup = np.full(self.pair_counts.size, -1, dtype=int)
        for i, target in enumerate(reps):
            indices = target @ self.strides - self.codes + self.shift
            lookup[indices] = labels
            last = lookup[self.sums]
            keep = last >= 0
            bins = pair_labels[keep] + last[keep]
            counts[i] = np.bincount(bins, minlength=n**3).reshape((n,) * 3)
            lookup[indices] = -1
        return OrbitCubic(self.modes, reps, labels, sizes, counts)


class OrbitCubic:
    def __init__(self, modes, representatives, labels, sizes, counts):
        self.modes = modes
        self.reps, self.labels, self.sizes = representatives, labels, sizes
        self.counts = counts
        self.matrix = counts.reshape(len(sizes), -1).astype(float)

    def cubic(self, a):
        return self.matrix @ np.einsum("i,j,k->ijk", a, a, a).ravel()

    def jacobian(self, a):
        n = len(a)
        return 3 * (self.matrix.reshape(n * n, -1) @ np.outer(a, a).ravel()).reshape(n, n)

    def root(self, direction):
        """Solve P(v³)=v from a direction with the radial equation imposed first."""
        a = np.asarray(direction, dtype=float)
        if not np.any(a):
            raise ValueError("zero direction")
        a = a * np.sqrt(np.dot(self.sizes * a, a) / np.dot(self.sizes * a, self.cubic(a)))
        root = optimize.root(
            lambda v: self.cubic(v) - v,
            a,
            jac=lambda v: self.jacobian(v) - np.eye(len(v)),
            tol=1e-12,
        )
        if (
            np.max(np.abs(self.cubic(root.x) - root.x)) > 1e-11
            or not np.all(np.isfinite(root.x))
            or np.linalg.norm(root.x) < 1e-8
        ):
            raise RuntimeError("nonzero shell root did not converge")
        return root.x

    def certify(self, root, radius=Fraction(1, 10**10)):
        """Rational Newton contraction on a sup-norm box. Return center, Y and Z.

        Y + Z*r < r proves a unique simple polynomial root in this box.
        All bounds after rounding the candidate and inverse use Python integers.
        """
        n = len(root)
        den, pre = 10**14, 10**8
        x = np.array([round(float(v) * den) for v in root], dtype=object)
        eye = np.eye(n, dtype=int).astype(object)
        inverse = np.linalg.inv(self.jacobian(root) - np.eye(n))
        b = np.array([[round(float(v) * pre) for v in row] for row in inverse], dtype=object)
        quadratic = self.counts @ x @ x
        f = quadratic @ x - x * den**2
        j = 3 * quadratic - eye * den**2
        y = Fraction(max(abs(b @ f)), pre * den**3)
        z0 = Fraction(max(abs(eye * pre * den**2 - b @ j).sum(axis=1)), pre * den**2)
        size = Fraction(max(abs(x)), den)
        bound = int(self.counts.sum(axis=(1, 2, 3)).max())
        z = z0 + Fraction(max(abs(b).sum(axis=1)), pre) * 6 * bound * (size + radius) * radius
        if y + z * radius >= radius:
            raise ValueError("Newton box failed to contract")
        return tuple(Fraction(v, den) for v in x), y, z

    def certified_directions(self, seeds):
        """Disjoint certified root boxes modulo field sign from prescribed directions."""
        radius = Fraction(1, 10**10)
        centers = np.empty((0, len(self.sizes)))

        def overlaps(a):
            dist = np.minimum(abs(centers - a).max(axis=1), abs(centers + a).max(axis=1))
            return np.any(dist <= 4 * float(radius))

        for seed in seeds:
            try:
                a = self.root(seed)
                if overlaps(a):
                    continue
                center, _, _ = self.certify(a, radius)
            except (RuntimeError, ValueError, np.linalg.LinAlgError):
                continue
            # ||v||₂²=∫v⁴ implies ||v||₂≤1. Rounding these box centers to
            # binary64 costs < 1e-15, covered by the extra 2r separation.
            center = np.asarray(center, dtype=float)
            if not overlaps(center):
                centers = np.vstack((centers, center))
        return centers

    def coefficients(self, a, cutoff=None):
        a = np.asarray(a)
        cutoff = int(self.reps.max()) if cutoff is None else cutoff
        shape = (cutoff + 1,) * self.reps.shape[1]
        out = np.zeros(shape)
        if cutoff < self.reps.max():
            raise ValueError("cutoff misses part of the shell")
        out[tuple(np.abs(self.modes).T)] = a[self.labels]
        return out


def _box(shape):
    return tuple(slice(0, n) for n in shape)


def _even_values(a, half_grid):
    """DCT-I extends each interior index to both signs in the Fourier series."""
    return fft.dctn(a, type=1, s=(half_grid + 1,) * a.ndim)


def _even_modes(values, shape):
    n = values.shape[0] - 1
    return (fft.dctn(values, type=1)[_box(shape)] / (2 * n) ** values.ndim).copy()


def even_cube(a, output_cutoff=None):
    """Exact retained coefficients of a³ up to FFT roundoff, also outside the input box."""
    b = a.shape[0] - 1
    c = b if output_cutoff is None else output_cutoff
    # Both input and requested modes must be interior (DCT Nyquist convention).
    m = fft.next_fast_len(max(b, c, (3 * b + c) // 2) + 1)
    return _even_modes(_even_values(a, m) ** 3, (c + 1,) * a.ndim)


def laplace_numbers(shape):
    axes = np.ogrid[tuple(slice(n) for n in shape)]
    return sum(k * k for k in axes)


def schur_feedback(u, radius_squared):
    """(P u³, -3P[u² L_Q^{-1}Q u³], -L_Q^{-1}Q u³), with the entire cubic tail."""
    b = u.shape[0] - 1
    m = 3 * b + 1
    physical = _even_values(u, m)
    cube = _even_modes(physical**3, (3 * b + 1,) * u.ndim)
    symbol = radius_squared - laplace_numbers(cube.shape)
    w3 = np.divide(-cube, symbol, where=symbol != 0, out=np.zeros_like(cube))
    feedback = _even_modes(3 * physical**2 * _even_values(w3, m), u.shape)
    shell = symbol[_box(u.shape)] == 0
    return shell * cube[_box(u.shape)], shell * feedback, w3


def solve_range(
    u, mu, radius_squared, coupling=1.0, source=0.0, tol=1e-13, maxiter=100, *, centered=False
):
    """Galerkin range contraction. centered=True allows arbitrary Fourier phases on T²."""
    u = np.asarray(u, dtype=complex if centered else float)
    if centered:
        b = (len(u) - 1) // 2
        k = np.arange(-b, b + 1)
        k2 = k[:, None] ** 2 + k**2
        cube = torus_cube
    else:
        k2 = laplace_numbers(u.shape)
        cube = even_cube
    if np.any(u[k2 != radius_squared]):
        raise ValueError("u must be supported on the shell")
    denom = mu - k2
    if np.any(denom[k2 != radius_squared] == 0):
        raise ValueError("another shell is resonant")
    inv = np.divide(1.0, denom, where=k2 != radius_squared, out=np.zeros_like(k2, dtype=float))
    w = np.zeros_like(u)
    for _ in range(maxiter):
        update = inv * (source - coupling * cube(u + w))
        if np.sum(abs(update - w)) <= tol:
            return update
        w = update
    raise RuntimeError("range iteration did not converge")


def solve_even_branch(seed, radius_squared, amplitude, coupling=1.0, source=None, tol=2e-12):
    """Newton–Krylov on the complete even Galerkin box, with a scaled shell row.

    The seed approximates φ/amplitude at μ=R²-λ amplitude². source(φ) can
    implement external forcing or the exact response of coupled degrees of freedom.
    """
    eps = float(amplitude)
    if not eps or not coupling:
        raise ValueError("nonzero amplitude and coupling required")
    k2 = laplace_numbers(seed.shape)
    delta = -coupling * eps**2
    shell = k2 == radius_squared
    denom = radius_squared - k2 + delta
    if np.any(denom[~shell] == 0):
        raise ValueError("detuning hits another shell")
    scale = np.where(shell, coupling * eps**2, denom)

    def residual(v):
        h = 0.0 if source is None else source(eps * v) / eps
        return (denom * v + coupling * eps**2 * even_cube(v) - h) / scale

    v = optimize.newton_krylov(residual, seed, f_tol=tol, maxiter=30)
    return eps * v


def solve_schur_branch(algebra, root, radius_squared, amplitude, coupling=1.0):
    """Continue a cubic root through the complete continuum quintic coefficient."""
    reps = tuple(algebra.reps.T)

    def equation(a):
        u = algebra.coefficients(a)
        _, feedback, _ = schur_feedback(u, radius_squared)
        return algebra.cubic(a) - a + coupling * amplitude**2 * feedback[reps]

    jac = algebra.jacobian(root) - np.eye(len(root))
    a = root.copy()
    for _ in range(20):
        residual = equation(a)
        if np.max(abs(residual)) < 1e-13:
            return a
        a -= np.linalg.solve(jac, residual)
    raise RuntimeError("quintic continuation did not converge")


def _centered_values(coeff, side):
    """Expand centered Fourier coefficients onto periodic nodes, on the last two axes."""
    b = (coeff.shape[-1] - 1) // 2
    pad = np.zeros((*coeff.shape[:-2], side, side), complex)
    ids = np.arange(-b, b + 1) % side
    pad[..., ids[:, None], ids] = coeff
    return fft.ifft2(pad, norm="forward")


def _centered_modes(values, b):
    ids = np.arange(-b, b + 1) % values.shape[-1]
    return fft.fft2(values, norm="forward")[..., ids[:, None], ids]


def torus_cube(a, output_cutoff=None):
    """Centered complex Fourier series on T², with arbitrary phases."""
    b = (len(a) - 1) // 2
    c = b if output_cutoff is None else output_cutoff
    side = max(3 * b + c, 2 * c, 2 * b) + 1
    return _centered_modes(_centered_values(a, side) ** 3, c)


def solve_scalar_t2(initial, mu, source, coupling=1.0, tol=1e-12):
    """Full real, sourced T² corrector, including at exact resonance.

    Inputs and result are centered Hermitian Fourier arrays. Real nodal Newton
    coordinates enforce reality while leaving spatial and temporal phases free.
    The linear multiplier preconditions the residual. A nonzero scale at its
    poles retains all shell equations, whose derivative comes from the cubic.
    """
    initial, source = np.asarray(initial), np.asarray(source)
    side = len(initial)
    b = (side - 1) // 2
    if (
        side % 2 != 1
        or initial.shape != (side, side)
        or source.shape != initial.shape
        or any(
            not np.allclose(v, v[::-1, ::-1].conj(), atol=1e-14, rtol=0) for v in (initial, source)
        )
    ):
        raise ValueError("expected two equal odd Hermitian Fourier boxes")
    k = np.arange(-b, b + 1)
    symbol = mu - k[:, None] ** 2 - k**2
    start = _centered_values(initial, side).real
    pole_scale = max(1e-8, 3 * abs(coupling) * np.mean(start**2))
    scale = np.where(abs(symbol) < pole_scale, pole_scale, symbol)

    def residual(samples):
        v = _centered_modes(samples, b)
        r = symbol * v + coupling * torus_cube(v) - source
        return _centered_values(r / scale, side).real

    result = optimize.newton_krylov(residual, start, f_tol=tol, maxiter=40)
    return _centered_modes(result, b)


def inversion_branch(directions, signs, cutoff, amplitude, coupling=1.0):
    """Continue any signed, equal-modulus support in the inversion-fixed T² space."""
    vectors = np.asarray(directions, dtype=int)
    if vectors.ndim != 2 or not len(vectors) or vectors.shape[1] != 2:
        raise ValueError("expected nonempty planar directions")
    r2 = int(vectors[0] @ vectors[0])
    if (
        len(signs) != len(vectors)
        or np.any(np.abs(signs) != 1)
        or np.any(np.sum(vectors**2, axis=1) != r2)
        or len(np.unique(np.vstack((vectors, -vectors)), axis=0)) != 2 * len(signs)
        or max(abs(mode_shell(2, r2)).ravel()) > cutoff
    ):
        raise ValueError("expected signed, distinct antipodal pairs on a resolved shell")
    b = cutoff
    k = np.arange(-b, b + 1)
    symbol = r2 - k[:, None] ** 2 - k**2
    d = coupling * amplitude**2
    if d == 0 or np.any((symbol != 0) & (symbol == d)):
        raise ValueError("detuned operator must be off resonance")
    scale = np.where(symbol == 0, d, symbol - d)
    seed = np.zeros_like(symbol, dtype=float)
    for v, sign in zip(vectors, signs):
        seed[tuple(b + v)] = seed[tuple(b - v)] = sign / np.sqrt(6 * len(signs) - 3)

    def residual(v):
        even = 0.5 * (v + v[::-1, ::-1])
        cube = torus_cube(even).real
        return ((symbol - d) * even + d * cube) / scale + (v - even)

    return amplitude * optimize.newton_krylov(residual, seed, f_tol=1e-12)


def dirac_interaction(psi, photon_mass_squared, charge=1.0, external_current=None, *, output_cutoff=None):
    """Return Fourier coefficients of e γ·A ψ, A, and the quartic action at J=0.

    ψ has shape (2,2B+1,2B+1), A and J use (t,x) components and cutoff 2B.
    The photon is eliminated over *every* current harmonic of the trial spinor.
    Set output_cutoff=3*B to also retain the full cubic Dirac force.
    """
    b = (psi.shape[-1] - 1) // 2
    c = b if output_cutoff is None else output_cutoff
    if not 0 <= c <= 3 * b:
        raise ValueError("Dirac output cutoff must lie between 0 and 3B")
    side = max(4 * b, 3 * b + c) + 1
    field = _centered_values(psi, side)
    currents = np.stack(
        (abs(field[0]) ** 2 - abs(field[1]) ** 2, 2 * (field[0].conj() * field[1]).real)
    )
    j = charge * _centered_modes(currents, 2 * b)
    src = j if external_current is None else j + external_current
    k = np.arange(-2 * b, 2 * b + 1)
    kx, kt = k[:, None], k[None, :]
    m2 = photon_mass_squared
    denom = kt**2 + kx**2 - m2
    on_shell = (
        float(m2).is_integer()
        and m2 >= 0
        and any(isqrt(int(m2) - i * i) ** 2 == int(m2) - i * i for i in range(isqrt(int(m2)) + 1))
    )
    if m2 <= 0 or on_shell:
        raise ValueError("a massive off-resonance Proca inverse is required")
    div = (kt * src[0] + kx * src[1]) / m2
    photon = (src - np.stack((kt * div, kx * div))) / denom
    at, ax = _centered_values(photon, side)
    coupled = np.stack((at * field[0] + ax * field[1], ax * field[0] - at * field[1]))
    # The eliminated action includes the external-source cross term and constant.
    action = -0.5 * np.vdot(src, photon).real
    return charge * _centered_modes(coupled, c), photon, action


def _dirac_symbol_2d(psi, k):
    """i γ·∂ on centered exp(+ik·X) coefficients."""
    return (
        -(GAMMA_X_2D @ psi.reshape(2, -1)).reshape(psi.shape) * k[:, None]
        - (GAMMA_T_2D @ psi.reshape(2, -1)).reshape(psi.shape) * k[None, :]
    )


def dirac_shell_jet(u, radius_squared, photon_mass_squared, charge=1.0):
    """T² reduced action W4, projected cubic force, and W6 at fixed m=R.

    Input u is a centered free-shell spinor. The returned kernel force uses
    the full cubic box. The sextic uses all cubic harmonics, including the negative
    Dirac eigenspace at momenta on the mass shell.
    """
    b = (u.shape[-1] - 1) // 2
    k = np.arange(-b, b + 1)
    m = np.sqrt(radius_squared)
    if radius_squared <= 0 or not np.allclose(
        _dirac_symbol_2d(u, k), m * u, atol=1e-13 * np.linalg.norm(u), rtol=1e-13
    ):
        raise ValueError("expected a positive-mass free-shell spinor")
    c = 3 * b
    force, _, w4 = dirac_interaction(u, photon_mass_squared, charge, output_cutoff=c)
    k = np.arange(-c, c + 1)
    denom = k[:, None]**2 + k**2 - radius_squared
    symbol_force = _dirac_symbol_2d(force, k)
    projected = np.where(denom == 0, (force + symbol_force / m) / 2, 0)
    # (D-m)^(-1)=(D+m)/(|k|²-m²) off shell, -1/(2m) on the other shell eigenspace.
    corrector = np.divide(
        symbol_force + m * force, denom, where=denom != 0,
        out=(projected - force) / (2 * m),
    )
    return w4, projected, -np.vdot(force, corrector).real


def rotating_dirac_wave(t, k, mass, photon_mass_squared, charge=1.0):
    """Exact homogeneous 4-spinor and real (Ax,Ay,Az,At) on the 2π torus.

    Component indices come last. k is an allowed positive temporal integer.
    """
    if k <= 0 or int(k) != k or mass <= 0 or photon_mass_squared <= 0 or charge == 0:
        raise ValueError("expected positive integer k, positive masses and nonzero charge")
    r2 = (k - mass) * (4 * k**2 - photon_mass_squared) / (2 * charge**2)
    if r2 <= 0:
        raise ValueError("a nonzero rotating wave requires r²>0")
    phase = k * np.asarray(t)
    zero = np.zeros_like(phase)
    psi = np.sqrt(r2) * np.stack((np.exp(-1j * phase), zero, zero, np.exp(1j * phase)), axis=-1)
    photon = (k - mass) / charge * np.stack(
        (np.cos(2 * phase), np.sin(2 * phase), zero, zero), axis=-1
    )
    return psi, photon


class StandingDiracBranch:
    """Bordered continuation, with a simple spinor kernel in a symmetry subspace.

    Real Fourier coefficients, kx even, kt odd, reflection t↦-t interchanges
    the spin components. External currents must respect these symmetries.
    """

    def __init__(self, cutoff, photon_mass_squared, charge=1.0, external_current=None):
        if cutoff < 1:
            raise ValueError("cutoff must include the spinor shell")
        self.b, self.m2, self.e = cutoff, photon_mass_squared, charge
        self.external = external_current
        self.k = np.arange(-cutoff, cutoff + 1)
        self.mask = (self.k[:, None] % 2 == 0) & (self.k[None, :] % 2 == 1)
        if external_current is not None:
            j = np.asarray(external_current)
            k = np.arange(-2 * cutoff, 2 * cutoff + 1)
            odd = (k[:, None] % 2 == 1) | (k[None, :] % 2 == 1)
            if (
                j.shape != (2, len(k), len(k))
                or np.any(j[:, odd])
                or np.any(j.imag)
                or not np.allclose(j, j[:, ::-1, ::-1].conj())
                or not np.allclose(j[0], -j[0, :, ::-1])
                or not np.allclose(j[1], j[1, :, ::-1])
            ):
                raise ValueError("external current breaks the continuation symmetries")

    def spinor(self, point):
        p = np.zeros((len(self.k), len(self.k)))
        p[self.mask] = point[:-1]
        return np.stack((p, p[:, ::-1]))

    def tangent_at_zero(self):
        p = np.zeros(self.mask.shape)
        p[self.b, self.b - 1] = 1.0
        return np.r_[p[self.mask], 0.0]

    def residual(self, point):
        psi = self.spinor(point)
        interaction, _, _ = dirac_interaction(psi, self.m2, self.e, self.external)
        free = _dirac_symbol_2d(psi, self.k)
        return free - point[-1] * psi - interaction

    def step(self, point, tangent, distance):
        unit = tangent / np.linalg.norm(tangent)
        predictor = point + distance * unit

        def bordered(v):
            return np.r_[self.residual(v)[0, self.mask].real, np.dot(v - predictor, unit)]

        solution = optimize.newton_krylov(bordered, predictor, f_tol=3e-13, maxiter=30)
        if np.max(abs(self.residual(solution))) > 1e-10:
            raise RuntimeError("full Dirac residual failed")
        return solution


def detector_spectrum(modes, clock, measure="hemisphere"):
    """Signed proper frequencies and weights on a finite shell, with W(0)=1.

    Time is last. 'hemisphere' uses equal weights at kt>0, 'point-vacuum'
    uses canonical 1/kt weights there, and 'microcanonical' uses all modes.
    Pass integer clock directions for exact cancellations on rational slopes.
    """
    k = np.asarray(modes)
    clock = np.asarray(clock, dtype=float)
    speed = np.linalg.norm(clock)
    if k.ndim != 2 or clock.shape != (k.shape[1],) or not np.isfinite(speed) or speed == 0:
        raise ValueError("expected a nonzero clock direction of the shell dimension")
    if measure in ("hemisphere", "point-vacuum"):
        k = k[k[:, -1] > 0]
    elif measure != "microcanonical":
        raise ValueError("unknown shell measure")
    if not len(k):
        raise ValueError("the selected measure has empty support")
    weights = 1.0 / k[:, -1] if measure == "point-vacuum" else np.ones(len(k))
    return (k @ clock) / speed, weights / weights.sum()


def gaussian_detector_response(gap, duration, frequencies, weights):
    """Leading response for exp(-τ²/(2T²)), with unit detector coupling.

    Positive gaps excite, negative gaps de-excite. Divide by √π T for the
    response per effective duration. Accepts scalar or array gaps.
    """
    if duration <= 0:
        raise ValueError("expected positive Gaussian duration")
    mismatch = np.asarray(gap)[..., None] + np.asarray(frequencies)
    return 2 * np.pi * duration**2 * (np.exp(-(duration * mismatch)**2) @ weights)


def shell_frequency_density(omega, radius, theta, *, hemisphere=True):
    """Proper-frequency density for uniform area on S³ or its kt>0 hemisphere."""
    if radius <= 0 or not 0 <= theta <= np.pi / 2:
        raise ValueError("expected positive radius and 0≤θ≤π/2")
    z = np.asarray(omega)
    chord = np.sqrt(np.maximum((radius - z) * (radius + z), 0))
    if hemisphere and theta < np.pi / 2:
        if theta == 0:
            chord = chord * (1 + np.sign(z))
        else:
            chord = chord + np.clip(z * np.cos(theta) / np.sin(theta), -chord, chord)
    return 2 * chord / (np.pi * radius**2)


def continuum_detector_response(gap, duration, radius, theta, *, hemisphere=True):
    """Finite Gaussian response integrated against the S³ projection density."""
    if duration <= 0:
        raise ValueError("expected positive Gaussian duration")
    def integrand(z):
        density = shell_frequency_density(z, radius, theta, hemisphere=hemisphere)
        return density * np.exp(-(duration * (gap + z))**2)

    # Resolve both cap boundaries and a narrow Gaussian even for long exposures.
    edge = radius * np.sin(theta)
    knots = [-edge, edge, -gap, -gap - 8 / duration, -gap + 8 / duration]
    points = sorted({z for z in knots if -radius < z < radius})
    area, _ = integrate.quad(integrand, -radius, radius, points=points, epsabs=1e-13)
    return 2 * np.pi * duration**2 * area


class PatchDetector:
    """Spatial integrals of φ²+τ²φ_t² and outward scalar Noether flux.

    All time dependence is retained as cosine/sine series of degree 2B.
    Cells have equal volume and the first cell is centered at the origin.
    """

    def __init__(self, a, half_width, response_time=1.0, bins=2):
        if bins < 2 or not 0 < half_width < np.pi:
            raise ValueError("invalid bins or source width")
        k = np.arange(a.shape[-1])
        mult = np.where(k == 0, 1.0, 2.0)
        modes = a * mult
        d = a.ndim - 1

        def gram(center, radius):
            def integral(n):
                return 2 * radius * np.cos(n * center) * np.sinc(n * radius / np.pi)

            return (
                0.5 * mult[:, None] * mult * (integral(k[:, None] - k) + integral(k[:, None] + k))
            )

        def moments(matrices):
            right = modes
            for axis, matrix in enumerate(matrices):
                right = np.moveaxis(np.tensordot(matrix, right, axes=(1, axis)), 0, axis)
            return modes.reshape(-1, len(k)).T @ right.reshape(-1, len(k))

        plus = k[:, None] + k
        minus = k[:, None] - k
        self.freq = np.arange(2 * k[-1] + 1)

        def series(index, coefficients):
            return np.bincount(
                index.ravel(), weights=coefficients.ravel(), minlength=len(self.freq)
            )

        cells = [gram(i * 2 * np.pi / bins, np.pi / bins) for i in range(bins)]
        weights = []
        rs = response_time**2 * k[:, None] * k
        for mats in product(cells, repeat=d):
            block = 0.5 * moments(mats)
            weights.append(series(abs(minus), block * (1 + rs)) + series(plus, block * (1 - rs)))
        self.weights = np.array(weights)
        face = np.outer(mult * np.cos(k * half_width), -mult * k * np.sin(k * half_width))
        interior = gram(0, half_width)
        self.flux = np.zeros(len(self.freq))
        for axis in range(d):
            mats = [interior] * d
            mats[axis] = face
            block = -k[:, None] * moments(mats)
            self.flux += series(abs(minus), block * np.sign(minus)) + series(plus, block)

    def at(self, t):
        angle = t * self.freq
        weights = np.maximum(self.weights @ np.cos(angle), 0.0)
        if weights.sum() == 0:
            raise ValueError("empty slice detector")
        p = weights / weights.sum()
        return -np.sum(xlogy(p, p)), self.flux @ np.sin(angle), p

    def epoch_bounds(self, left, right, panels=256):
        """Lower bounds for S' and Φ between nodes, with floating-point coefficients.

        Taylor bounds for each exact trigonometric polynomial and the normalized
        Shannon derivative. Raise when a cell could be empty at this resolution.
        """
        if panels < 1 or right <= left:
            raise ValueError("expected a nonempty epoch")
        h = (right - left) / (2 * panels)
        angles = (left + (2 * np.arange(panels) + 1) * h)[:, None] * self.freq
        co, si = np.cos(angles), np.sin(angles)
        w = co @ self.weights.T
        dw = -si @ (self.weights * self.freq).T
        dd = abs(self.weights) @ self.freq**2
        upper_dw = abs(dw) + h * dd
        low = w - h * upper_dw
        total = w.sum(axis=1, keepdims=True)
        total_low = low.sum(axis=1, keepdims=True)
        if low.min() <= 0:
            raise ValueError("refine panels or choose occupied detector cells")
        p = w / total
        dp = (dw - p * dw.sum(axis=1, keepdims=True)) / total
        lower_p = low / (w + h * upper_dw).sum(axis=1, keepdims=True)
        upper_p = (w + h * upper_dw) / total_low
        total_dw = upper_dw.sum(axis=1, keepdims=True)
        dp_bound = (upper_dw + upper_p * total_dw) / total_low
        ddp_bound = (dd + 2 * dp_bound * total_dw + upper_p * dd.sum()) / total_low
        curvature = (-np.log(lower_p) * ddp_bound + dp_bound**2 / lower_p).sum(axis=1)
        s_lower = np.min(-np.sum(dp * np.log(p), axis=1) - h * curvature)
        flux_lower = np.min(si @ self.flux) - h * np.dot(abs(self.flux), self.freq)
        return s_lower, flux_lower


def oscillator_pair(phi, coupling, profiles, rest, frequency_squared):
    """Eliminate two harmonic bodies coupled reciprocally to a real scalar on T²."""
    k = np.arange(phi.shape[0])
    drive = (profiles * np.where(k == 0, 1.0, 2.0)) @ phi
    denom = frequency_squared - k * k
    if np.any(denom == 0):
        raise ValueError("oscillator resonance")
    q = coupling * drive / denom
    q[:, 0] += rest
    return coupling * profiles.T @ q, q


def periodic_tail(gamma, distance, period=2 * np.pi):
    """Positive kernel of (-∂t²+γ²)⁻¹ on the circle, with both images."""
    if gamma <= 0 or period <= 0:
        raise ValueError("positive gap and period required")
    d = np.remainder(distance, period)
    return (np.exp(-gamma * d) + np.exp(-gamma * (period - d))) / (
        2 * gamma * -np.expm1(-gamma * period)
    )


def spectral_detector(a, t, spatial_threshold, response_time):
    """Binary Shannon entropy of measured slice power below/above a spatial k² cut."""
    l = np.arange(a.shape[-1])
    mult = np.where(l == 0, 1.0, 2.0)
    phi = a @ (mult * np.cos(l * t))
    velocity = a @ (-l * mult * np.sin(l * t))
    w = phi**2 + (response_time * velocity) ** 2
    for axis in range(w.ndim):
        shape = [1] * w.ndim
        shape[axis] = len(mult)
        w *= mult.reshape(shape)
    if w.sum() == 0:
        raise ValueError("empty slice detector")
    p = w[laplace_numbers(w.shape) <= spatial_threshold].sum() / w.sum()
    return -xlogy(p, p) - xlogy(1 - p, 1 - p), p


def compatible_field(modes, coefficients, position, carrier_frequency, coupling=1.0):
    """Exact sourced field *at* resonance with a nonzero resonant component.

    Multiply the shell wave by a fast spatial grating with zero cubic mean.
    Evaluate (φ, H) pointwise without allocating its large 4D Fourier box.
    """
    k = np.asarray(modes)
    b = abs(k).max()
    shell_bound = isqrt(int(k[0] @ k[0]))
    if carrier_frequency <= 3 * b + shell_bound or int(carrier_frequency) != carrier_frequency:
        raise ValueError("integer carrier must separate the full cubic from the shell")
    if np.any(np.sum(k * k, axis=1) != k[0] @ k[0]):
        raise ValueError("expected a single input shell")
    x = np.asarray(position)
    plane = coefficients * np.exp(1j * (k @ x))
    v = plane.sum()
    grad = 1j * (plane @ k[:, :-1])
    f = carrier_frequency
    z = f * x[:-1]
    # c³+3c+3/4=0, from the cubic mean of cos z + cos(2z).
    c = -2 * np.sinh(np.arcsinh(3 / 8) / 3)
    h = c + np.cos(z) + np.cos(2 * z)
    dh = -f * (np.sin(z) + 2 * np.sin(2 * z))
    ddh = -f * f * (np.cos(z) + 4 * np.cos(2 * z))
    phi = v * np.prod(h)
    source = coupling * phi**3
    for i in range(len(h)):
        source += np.prod(np.delete(h, i)) * (ddh[i] * v + 2 * dh[i] * grad[i])
    return phi, source


def secondary_square(amplitude, oblique, cutoff=15):
    """Sourced secondary branch at R²=25 in Fix(D4), with λ=1.

    Axis source coefficient -3a³, oblique shell coefficient a*oblique.
    At oblique=0 solve the transverse zero-eigenvalue condition.
    Return scaled axis amplitude, scaled detuning, and actual field.
    """
    a = amplitude
    if a <= 0 or cutoff < 5:
        raise ValueError("positive branch scale and resolved shell required")
    k2 = laplace_numbers((cutoff + 1,) * 2)
    axis = np.zeros(k2.shape)
    axis[5, 0] = axis[0, 5] = 1.0
    cross = np.zeros_like(axis)
    cross[4, 3] = cross[3, 4] = 1.0
    m = fft.next_fast_len(2 * cutoff + 1)

    def field(v):
        axial, detuning = v
        u = a * (axial * axis + oblique * cross)
        return u + solve_range(u, 25 + a * a * detuning, 25, tol=2e-16)

    def equations(v):
        axial, detuning = v
        phi = field(v)
        cube = even_cube(phi) / a**3
        if oblique != 0:
            slope = cube[3, 4] / oblique
        else:
            # Differentiate the range equation before dividing the shell row by B.
            phi2 = 3 * _even_values(phi, m) ** 2
            denom = 25 + a * a * detuning - k2
            inv = np.divide(1.0, denom, out=np.zeros_like(phi), where=k2 != 25)
            direction = cross.copy()
            for _ in range(100):
                dcube = _even_modes(phi2 * _even_values(direction, m), phi.shape)
                update = cross - inv * dcube
                if np.max(abs(update - direction)) < 2e-15:
                    break
                direction = update
            else:
                raise RuntimeError("transverse range linearization failed")
            slope = dcube[3, 4] / a**2
        return [detuning * axial + cube[0, 5] + 3, detuning + slope]

    root = optimize.root(equations, [1 + oblique**2 / 3, -12 - 29 * oblique**2], tol=1e-11)
    if max(abs(np.asarray(equations(root.x)))) > 1e-9:
        raise RuntimeError("secondary branch corrector failed")
    return root.x[0], root.x[1], field(root.x)
