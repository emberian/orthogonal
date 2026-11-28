"""Homogeneous quantum Dirac–Proca blocks and spatial ignition on a finite ring.

The oscillator zero point is retained. See notes/orthogonal-ignition.md for
ordering conventions, the domains of the infinite matrices and the spatial
Hamiltonians. Photon and pair cutoffs below are maximum occupations, inclusive.
"""
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply, spsolve

from orthogonal.riemannian_1d import SpectralGrid1D


@dataclass(frozen=True)
class Mode:
    """L normalizes the homogeneous mode. Spatial solvers take length from Ring."""
    m: float = 1.
    M: float = 1.
    e: float = 1.
    L: float = 1.

    def __post_init__(self):
        if min(self.m, self.M, self.L) <= 0:
            raise ValueError("m, photon mass M and circle length L must be positive")

    @property
    def h(self):
        """Coefficient of (c+c†) times the dimensionless spatial current."""
        return self.e / np.sqrt(2 * self.M * self.L)

    @property
    def kappa(self):
        return self.h**2 / self.M


def _position(max_n):
    if max_n < 0:
        raise ValueError("negative Fock cutoff")
    upper = sparse.diags(np.sqrt(np.arange(1, max_n + 1)), 1,
                         shape=(max_n + 1, max_n + 1), format="csr")
    return upper + upper.T


def fermion_block(p, branch, max_photon, difference=0):
    """Compression in a fixed n_a-n_b sector. Pair basis is |00>, |11>.

    Vacuum energy of free matter is set to zero in Ia, Ib and III.
    The III pair basis uses |11> = a† b♯ |00>, with Krein adjoint ♯.
    """
    if branch not in ("Ia", "Ib", "III") or difference not in (-1, 0, 1):
        raise ValueError("unknown fermion branch or occupation sector")
    x = _position(max_photon)
    osc = sparse.diags(p.M * (np.arange(max_photon + 1) + .5), format="csr")
    eye = sparse.eye(max_photon + 1, format="csr")
    if difference:
        energy = p.m * (difference if branch == "Ia" else 1)
        return osc + (energy - (p.kappa if branch == "III" else 0)) * eye
    ghost = branch == "III"
    base = osc if ghost else osc - p.kappa * eye
    return sparse.bmat([[base, (-1 if ghost else 1) * p.h * x],
                        [p.h * x, base + (0 if branch == "Ia" else 2*p.m) * eye]],
                       format="csr")


def collective_block(p, branch, max_photon, wells, active, twice_spin, difference=0,
                     *, local_gauss=False):
    """Identical wells, one photon. active counts the even wells, 2J labels spin.

    difference is the sum of the frozen single occupations' signed charges.
    The default integrates out one homogeneous A_t. local_gauss instead uses
    independent onsite squares with cell length L/wells and a uniform A_x.
    """
    singles = wells - active
    if (wells < 1 or not 0 <= twice_spin <= active <= wells or
            (active-twice_spin) % 2 or abs(difference) > singles or
            (singles-difference) % 2 or branch not in ("Ia", "Ib")):
        raise ValueError("incompatible collective spin or charge sector")
    k = np.arange(twice_spin + 1)
    z = 2*k - twice_spin
    x = _position(max_photon)
    up = sparse.diags(np.sqrt(k[1:]*(twice_spin+1-k[1:])), 1,
                      shape=(len(k), len(k)), format="csr")
    gauss = wells*active if local_gauss else z**2
    matter = p.m*(difference if branch == "Ia" else wells+z) - p.kappa*gauss
    diag = np.broadcast_to(np.asarray(matter), z.shape)[:, None] + p.M*(np.arange(max_photon+1)+.5)
    return sparse.diags(diag.ravel(), format="csr") + p.h*sparse.kron(up+up.T, x, format="csr")


def ia_quench(p, t):
    """Coherent amplitude in the + current channel and pair-flip probability."""
    u = (p.h / p.M) * np.expm1(-1j * p.M * np.asarray(t))
    return u, -.5 * np.expm1(-2 * np.abs(u)**2)


def boson_block(p, max_pair, max_photon, difference=0):
    """Real symmetric compression on |r+q_+,r+q_-,n>, r then n."""
    if max_pair < 0:
        raise ValueError("negative pair cutoff")
    x = _position(max_photon)
    r = np.arange(max_pair + 1)
    q = abs(difference)
    if int(q) != q:
        raise ValueError("integer occupation difference required")
    weights = np.sqrt(r[1:] * (r[1:] + q))
    up = sparse.diags(weights, 1, shape=(len(r), len(r)), format="csr")
    diag = (p.m*(2*r[:, None] + q + 1) - p.kappa*q**2
            + p.M*(np.arange(max_photon + 1) + .5))
    return sparse.diags(diag.ravel(), format="csr") + p.h*sparse.kron(up + up.T, x, format="csr")


def boson_vacuum(p, max_pair, max_photon, t):
    """Amplitudes after a vacuum quench in the neutral, hard-wall rectangle."""
    hamiltonian = boson_block(p, max_pair, max_photon)
    vacuum = np.zeros(hamiltonian.shape[0])
    vacuum[0] = 1
    return expm_multiply((-1j*t)*hamiltonian, vacuum).reshape(max_pair+1, max_photon+1)


def boson_range_distance(p, cutoff, difference=0, basis=(0, 0)):
    """Distance of a basis ket to (H+i) applied to a finite trial rectangle.

    Include the exterior row and column reached by H. Squared distances decrease
    to the diagonal of the positive deficiency-space projector for that charge.
    """
    if min(basis) < 0 or max(basis) > cutoff:
        raise ValueError("target must lie in the trial rectangle")
    stride = cutoff + 2
    hamiltonian = boson_block(p, cutoff+1, cutoff+1, difference)
    indices = np.arange(stride**2).reshape(stride, stride)[:-1, :-1].ravel()
    full = hamiltonian + 1j*sparse.eye(stride**2, format="csr")
    trial = full[:, indices]
    adjoint = trial.conj().T
    target = np.zeros(stride**2)
    target[basis[0]*stride + basis[1]] = 1
    # The Gramian is I + P H² P on the trial domain, hence positive definite.
    coeff = spsolve((adjoint @ trial).tocsc(), adjoint @ target)
    return np.linalg.norm(target - trial @ coeff)


def density_ratios(alpha, mass_ratio, W=1, Z=2):
    """FCC mean density and adopted atomic core density, both in units of ncrit."""
    if min(alpha, mass_ratio, W, Z) <= 0:
        raise ValueError("positive coupling, mass ratio and populations required")
    return (2*alpha*W / (3*np.sqrt(3)*np.pi**2*mass_ratio),
            np.pi/2 * Z * alpha**4 * mass_ratio**2)


@dataclass(frozen=True)
class Ring:
    """Divergence, gradient and spin regulator on a periodic collocation grid."""
    grid: SpectralGrid1D
    projection: np.ndarray | sparse.csr_matrix
    gradient: np.ndarray | sparse.csr_matrix
    divergence: np.ndarray | sparse.csr_matrix
    cutoff_norm: float

    @classmethod
    def staggered(cls, sites, dx):
        grid = SpectralGrid1D(sites*dx, sites)
        eye = sparse.eye(sites, format="csr")
        forward = eye[np.roll(np.arange(sites), -1)]
        grad = (forward - eye) / dx
        return cls(grid, eye, grad, -grad.T.tocsr(), 2/dx)

    @classmethod
    def spectral(cls, sites, length, modes):
        if modes < 0 or 3*modes >= sites:
            raise ValueError("exact quadratic Galerkin products need sites > 3*modes")
        cutoff = 2*np.pi*modes/length
        grid = SpectralGrid1D(length, sites, cutoff)
        projection = grid.project_real(np.eye(sites))
        grad = grid.dx_real(projection).T
        return cls(grid, projection, grad, grad, cutoff)

    def check(self, p):
        if self.cutoff_norm >= min(p.m, p.M):
            raise ValueError("all spatial symbols must lie strictly below both masses")


def classical_spark(ring, background=.04, peak=4., width=5., field=2., velocity=1.):
    """Smooth centered spinor and field spark. Background is a pure upper spinor."""
    distance = ring.grid.x - ring.grid.L_x/2
    # Periodised bump, locally exp(-x²/(2w²)).
    radius = ring.grid.L_x/np.pi * np.sin(np.pi*distance/ring.grid.L_x)
    bump = np.exp(-.5*(radius/width)**2)
    upper = np.sqrt(background)*(1-bump) + np.sqrt(peak/2)*bump
    lower = np.sqrt(peak/2)*np.exp(2j*np.pi/3)*bump
    return np.stack([upper, lower, field*bump, velocity*bump]) @ ring.projection.T


def classical_pole_spark(ring, scale, excess_field_momentum=.035):
    """Localized theorem data in m=M=e=1 units, on the staggered lattice."""
    equilibrium = (8/3)**.25
    if ring.grid.cutoff is not None or scale <= equilibrium**3/2:
        raise ValueError("finite staggered lattice and a realizable hot spin required")
    n = scale**4
    current = -.5*equilibrium**3*scale**3
    y = np.sqrt((n-current)*(n+current))
    state = np.zeros((4, ring.grid.N_x), dtype=complex)
    state[0] = .2
    state[:, ring.grid.N_x//2] = (np.sqrt(n/2), (current+1j*y)/np.sqrt(2*n),
                                  equilibrium*scale,
                                  (.5*equilibrium**2+excess_field_momentum)*scale**2)
    return state


def classical_rhs(ring, p, state):
    u, v, a, F = state
    a, F = a.real, F.real
    P, G, D = ring.projection, ring.gradient, ring.divergence
    jt = p.e * (abs(u)**2 - abs(v)**2)
    jx = 2*p.e * (u.conj()*v).real
    b = (D @ F - P @ jt)/p.M**2
    return np.stack([-G @ v - 1j*(p.m*u + p.e*(P @ (b*u + a*v))),
                     D @ u + 1j*(p.m*v + p.e*(P @ (a*u - b*v))),
                     F + G @ b, -p.M**2*a - P @ jx])


def classical_energy(ring, p, state):
    """Real reduced energy density, with periodic sum times dx conserved."""
    u, v, a, F = state
    a, F = a.real, F.real
    jt = p.e*(abs(u)**2 - abs(v)**2)
    return (.5*(F**2 + p.M**2*a**2) + p.m*(abs(u)**2 + abs(v)**2)
            + (u.conj()*(ring.gradient @ v) + v.conj()*(ring.divergence @ u)).imag
            + 2*p.e*a*(u.conj()*v).real
            - .5*(ring.divergence @ F - ring.projection @ jt)**2 / p.M**2)


def _integrate(rhs, initial, end, rtol, event=None, max_step=np.inf):
    shape = initial.shape
    def flat_rhs(t, y):
        return rhs(y.reshape(shape)).ravel()
    sol = solve_ivp(flat_rhs, (0., end), initial.ravel(), method="DOP853",
                    events=event, dense_output=True, rtol=rtol, atol=rtol*.01,
                    max_step=max_step)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def classical_evolution(ring, p, initial, end, stop_density, rtol=1e-8):
    """Adaptive IVP with dense output and a terminal peak-density crossing."""
    ring.check(p)
    initial = np.asarray(initial, dtype=complex) @ ring.projection.T
    def event(t, y):
        spin = y.reshape(initial.shape)[:2]
        return stop_density - np.max(np.sum(abs(spin)**2, axis=0))
    if event(0, initial) <= 0:
        raise ValueError("terminal density must exceed the initial peak")
    event.terminal = True
    event.direction = -1
    return _integrate(lambda st: classical_rhs(ring, p, st), initial, end, rtol, event)


def bloch_spark(ring, polarization=.9, angle=np.pi*.8, width=1.):
    """Local rotation of a stationary diagonal single-well density matrix."""
    if not 0 < polarization <= 1 or width <= 0:
        raise ValueError("a Bloch radius in (0,1] and positive width are required")
    distance = ring.grid.x - ring.grid.L_x/2
    # Compact support makes remote first passages independent of Gaussian tails.
    theta = angle*np.maximum(1 - (distance/width)**2, 0.)**3
    zero = np.zeros_like(theta)
    return np.stack([polarization*np.sin(theta), zero, -polarization*np.cos(theta),
                     zero, zero])


def bloch_rhs(ring, p, state, branch="Ib"):
    """Product-state spin expectations and classical Proca field, one well per cell."""
    x, y, z, a, F = state
    rho = 1/ring.grid.dx
    div_F = ring.divergence @ F
    if branch not in ("Ia", "Ib"):
        raise ValueError("Bloch chain requires a positive-norm fermionic branch")
    charge = p.e*rho*z
    projected_charge = ring.projection @ charge
    self_weight = ring.projection[0, 0]
    hz = (p.m if branch == "Ib" else 0.) + p.e*(
        div_F - projected_charge + self_weight*charge)/p.M**2
    hx = p.e*a
    return np.stack([-2*hz*y, 2*(hz*x-hx*z), 2*hx*y,
                     F + ring.gradient @ (div_F - projected_charge)/p.M**2,
                     -p.M**2*a - p.e*rho*(ring.projection @ x)])


def bloch_energy(ring, p, state, branch="Ib"):
    """Energy density with both the mean square and the onsite spin variance."""
    x, _, z, a, F = state
    rho = 1/ring.grid.dx
    charge_scale = p.e*rho
    mean = ring.divergence @ F - charge_scale*(ring.projection @ z)
    if ring.grid.cutoff is None:
        variance = 1-z**2
    else:
        variance = (ring.projection**2) @ (1-z**2)
    gauss = mean**2 + charge_scale**2*variance
    return (.5*(F**2 + p.M**2*a**2 - gauss/p.M**2)
            + rho*(p.e*a*x + (p.m if branch == "Ib" else 0.)*(1+z)))


def bloch_evolution(ring, p, initial, end, branch="Ib", rtol=1e-9):
    """Site Bloch vectors coupled to lattice or band-limited Proca variables."""
    ring.check(p)
    initial = np.array(initial, dtype=float, copy=True)
    initial[3:] = initial[3:] @ ring.projection.T
    return _integrate(lambda st: bloch_rhs(ring, p, st, branch), initial, end,
                      rtol, max_step=.25/max(p.m, p.M))


def first_crossings(times, samples, level):
    """Linearly interpolate a sampled first upcrossing per site. Missing = infinity."""
    times, samples = np.asarray(times), np.asarray(samples)
    out = np.full(samples.shape[1], np.inf)
    above = samples >= level
    out[above[0]] = times[0]
    for j in np.flatnonzero(~above[0] & above.any(axis=0)):
        k = np.argmax(above[:, j])
        a, b = samples[k-1:k+1, j]
        out[j] = times[k-1] + (times[k]-times[k-1])*(level-a)/(b-a)
    return out
