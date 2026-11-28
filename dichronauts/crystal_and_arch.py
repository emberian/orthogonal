"""Objective interval crystals and loaded structures in observer time.

Coordinates are (x, y, u). Bond forces below are covectors until the mass
metric is inverted. Each undirected edge is stored once.
"""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.linalg import schur
from scipy.optimize import brentq

from .deformable_matter import G3_METRIC as G

SIGN = G.diagonal()
EYE = np.eye(3)


def interval(r):
    r = np.asarray(r)
    return 0.5 * np.sum(r * SIGN * r, axis=-1)


def shell_volume(a, b, u_max):
    """Volume with a < D/2 < b and |u| < u_max, on either side of the cone."""
    if b <= a or u_max < 0:
        raise ValueError("need an ordered interval and a nonnegative cutoff")
    # Between these radii the section is a disk. Beyond them it is an annulus.
    start = np.sqrt(max(0.0, -2 * b))
    end = np.sqrt(max(0.0, -2 * a))
    length = max(0.0, min(u_max, end) - start)
    disk = length * (max(0.0, 2 * b) + length * (start + length / 3))
    annulus = 2 * (b - a) * max(0.0, u_max - end)
    return 2 * np.pi * (disk + annulus)


def cone_green(r, branch="symmetric"):
    """Locally integrable representative. Values on the singular cone are undefined."""
    r = np.asarray(r)
    D = 2 * interval(r)
    weight = {
        "symmetric": 0.5,
        "retarded": (r[..., 2] > 0),
        "advanced": (r[..., 2] < 0),
    }[branch]
    denominator = 2 * np.pi * np.sqrt(np.where(D < 0, -D, 1.0))
    return np.where(D == 0, np.nan, np.where(D < 0, weight / -denominator, 0.0))


def planetary_stress(position, density, newton_G):
    """One traction-free interior stress for Egan's uniform hyperboloidal world."""
    position = np.asarray(position)
    alpha = 4 * np.pi * newton_G * density / 3
    dyad = np.einsum("...i,...j->...ij", position, position)
    return 0.5 * density * alpha * (dyad - 2 * interval(position)[..., None, None] * G)


@dataclass(frozen=True)
class IntervalLaw:
    """One illustrative short-interval repulsion with a cohesive outer branch.

    Units set the repulsive-core interval and energy scale. Coupling is G_N m².
    The imaginary displacement smooths the symmetric gravitational distribution.
    """

    strength: float = 1.0
    core: float = 0.5
    gravity: float = 0.02
    smoothing: float = 0.1

    def __post_init__(self):
        if self.strength < 0 or self.core <= 0 or self.smoothing <= 0:
            raise ValueError(
                "need nonnegative core strength and positive interval scales"
            )

    def jet(self, s):
        s = np.asarray(s)
        w = 2 * s + 1j * self.smoothing
        energy = self.strength * (s**3 / 3 - self.core**2 * s) + self.gravity * np.imag(
            w ** (-0.5)
        )
        tension = self.strength * (s**2 - self.core**2) - self.gravity * np.imag(
            w ** (-1.5)
        )
        curvature = 2 * self.strength * s + 3 * self.gravity * np.imag(w ** (-2.5))
        return energy, tension, curvature


@dataclass(frozen=True)
class MasonryContact:
    """A joint closes when the magnitude of its signed interval decreases."""

    natural: np.ndarray
    stiffness: float

    def jet(self, s):
        signature = np.sign(self.natural)
        closure = np.maximum(signature * (self.natural - s), 0.0)
        return (
            signature * self.stiffness * closure**2 / 2,
            -self.stiffness * closure,
            signature * self.stiffness * (closure > 0),
        )


@dataclass(frozen=True)
class FunicularJoint:
    """Interval spring specified by its jet at the loaded geometry.

    A cable goes slack at zero tension. A mortared arch has bilateral joints.
    """

    reference: np.ndarray
    prestress: float
    curvature: float

    def jet(self, s):
        delta = s - self.reference
        tension = self.prestress + self.curvature * delta
        energy = delta * (self.prestress + self.curvature * delta / 2)
        curvature = np.full_like(delta, self.curvature)
        if self.prestress > 0 and self.curvature != 0:
            taut = tension > 0
            energy = np.where(taut, energy, -self.prestress**2 / (2 * self.curvature))
            return energy, np.maximum(tension, 0), curvature * taut
        return energy, tension, curvature


def bond_hessians(r, law):
    _, tension, curvature = law.jet(interval(r))
    cov = np.asarray(r) * SIGN
    return tension[:, None, None] * G + np.einsum("e,ei,ej->eij", curvature, cov, cov)


def born_huang(r, law, volume=1.0):
    """Second Piola stress and fully symmetric Born modulus, one edge per pair."""
    r = np.asarray(r)
    _, t, c = law.jet(interval(r))
    return (
        np.einsum("e,ea,eb->ab", t, r, r) / volume,
        np.einsum("e,ea,eb,ec,ed->abcd", c, r, r, r, r) / volume,
    )


def bloch_stiffness(k, r, ends, sites, law):
    """Cell Hessian using physical-position Bloch phases, including same-site edges."""
    ends = np.asarray(ends)
    eye = np.eye(sites)
    phase = np.expm1(1j * (np.asarray(r) @ k))
    diff = eye[ends[:, 1]] - eye[ends[:, 0]] + phase[:, None] * eye[ends[:, 1]]
    return np.einsum(
        "ea,eij,eb->aibj", diff.conj(), bond_hessians(r, law), diff
    ).reshape(3 * sites, -1)


def relaxed_acoustic(n, r, ends, sites, law, volume=1.0):
    """Stationary cell relaxation. Site zero fixes the translation gauge."""
    h = bond_hessians(r, law)
    ends = np.asarray(ends)
    incidence = (np.eye(sites)[ends[:, 1]] - np.eye(sites)[ends[:, 0]])[:, 1:]
    phase = np.asarray(r) @ n
    born = np.einsum("e,eij,e->ij", phase, h, phase)
    if sites == 1:
        return born / volume
    mixed = np.einsum("e,eij,ea->iaj", phase, h, incidence).reshape(3, -1)
    optical = np.einsum("ea,eij,eb->aibj", incidence, h, incidence).reshape(
        3 * (sites - 1), -1
    )
    return (born - mixed @ np.linalg.solve(optical, mixed.T)) / volume


def placement_tangent(C, S):
    """Full nominal-stress derivative at the identity (includes boundary terms)."""
    return np.einsum("ij,ab->iajb", G, S) + np.einsum("i,iajb,j->iajb", SIGN, C, SIGN)


def stable_tractions(tangent, normal, k, s, density=1.0):
    """Traction on the decaying Cauchy-data space via an ordered complex Schur basis.

    The material half-space extends along the inward Euclidean unit conormal.
    The determinant in this orthonormal frame has a basis-dependent phase.
    """
    normal, k = np.asarray(normal), np.asarray(k)
    if (
        s.real <= 0
        or not np.isclose(normal @ normal, 1)
        or not np.isclose(normal @ k, 0)
    ):
        raise ValueError("need Re(s)>0, a unit normal and a tangential k")

    def block(p, q):
        return np.einsum("iajb,a,b->ij", tangent, p, q)

    A, R = block(normal, normal), block(normal, k)
    lower = np.linalg.solve(
        A, np.column_stack((density * s * s * G + block(k, k), -1j * (R + R.T)))
    )
    companion = np.vstack((np.column_stack((np.zeros((3, 3)), EYE)), lower))
    tri, basis, count = schur(companion, output="complex", sort="lhp")
    if count != 3:
        raise ValueError("the normal pencil has no three-dimensional stable splitting")
    return tri.diagonal()[:3], 1j * R @ basis[:3, :3] + A @ basis[3:, :3]


def face_tractions(b, stress, normal, k, s):
    """Explicit roots and matrix in the lowered displacement basis for a b-solid.

    stress contains the diagonal second Piola entries. At imaginary s use the
    limiting branch from Re(s)>0, including at negative frequency.
    """
    k, stress, b = np.asarray(k), np.asarray(stress), np.asarray(b)
    if k[normal] != 0 or np.real(s) < 0:
        raise ValueError("need a tangential wavevector and Re(s)>=0")
    c = stress + SIGN[:, None] * b
    if np.any(c <= 0):
        raise ValueError("nonpositive bulk speed")
    root = np.sqrt(np.asarray(s * s + c @ (k * k), dtype=complex))
    if np.real(s) == 0 and np.imag(s) < 0:
        root = root.conj()
    decay = -root / np.sqrt(c[:, normal])
    matrix = np.diag(SIGN * c[:, normal] * decay)
    coupling = 1j * b[:, normal] * k
    matrix[:, normal] += coupling
    matrix[normal, :] -= coupling
    return decay, matrix


@dataclass(frozen=True)
class RingBending:
    """Raw second-difference bending with equal and opposite dead end couples."""

    triples: np.ndarray
    modulus: float
    end_moment: np.ndarray  # covector, conjugate to an unscaled edge difference

    def add_forces(self, position, force):
        left, mid, right = self.triples.T
        turn = (position[right] - position[mid]) - (position[mid] - position[left])
        moment = self.modulus * turn * SIGN - self.end_moment
        np.add.at(force, left, -moment)
        np.add.at(force, mid, 2 * moment)
        np.add.at(force, right, -moment)
        # The work of a constant end moment telescopes along each ring.
        return self.modulus * interval(turn).sum() - turn.sum(axis=0) @ self.end_moment


@dataclass
class Lattice:
    position: np.ndarray
    edges: np.ndarray
    mass: np.ndarray
    law: IntervalLaw | MasonryContact | FunicularJoint
    fixed: np.ndarray  # componentwise Dirichlet supports
    bending: RingBending | None = None

    def force_energy(self, position, gravity):
        """Scalar downwards gravity, or the potential gradient in a transported frame."""
        gradient = np.asarray(gravity)
        if gradient.ndim == 0:
            gradient = gravity * EYE[1]
        i, j = self.edges.T
        r = position[j] - position[i]
        energy, tension, _ = self.law.jet(interval(r))
        pair = tension[:, None] * (r * SIGN)
        force = np.zeros_like(position, dtype=float)
        np.add.at(force, i, pair)
        np.add.at(force, j, -pair)
        force -= self.mass[:, None] * gradient
        potential = energy.sum() + self.mass @ (position @ gradient)
        if self.bending is not None:
            potential += self.bending.add_forces(position, force)
        return force, potential

    def dynamical_matrix(self):
        """Dense M^-1 K on free components at a differentiable equilibrium."""
        nodes = np.eye(len(self.position))
        i, j = self.edges.T
        diff = nodes[j] - nodes[i]
        h = bond_hessians(self.position[j] - self.position[i], self.law)
        stiffness = np.einsum("ei,eab,ej->iajb", diff, h, diff, optimize=True)
        stiffness = stiffness.reshape(self.position.size, self.position.size)
        if self.bending is not None:
            i, j, k = self.bending.triples.T
            second = nodes[i] - 2 * nodes[j] + nodes[k]
            stiffness += self.bending.modulus * np.kron(second.T @ second, G)
        free = ~self.fixed.ravel()
        inverse_mass = (SIGN / self.mass[:, None]).ravel()[free]
        return inverse_mass[:, None] * stiffness[np.ix_(free, free)]


@dataclass
class Motion:
    position: np.ndarray
    velocity: np.ndarray
    energy: np.ndarray


def evolve(body, gravity, dt, steps, displacement=None, velocity=None):
    """Velocity Verlet for all free coordinates. Only listed supports take reactions."""
    if dt <= 0 or steps < 0:
        raise ValueError("need positive dt and nonnegative steps")
    p = body.position.copy()
    if displacement is not None:
        p += np.where(body.fixed, 0.0, displacement)
    v = np.zeros_like(p) if velocity is None else np.where(body.fixed, 0.0, velocity)
    mass = body.mass[:, None]

    def acceleration(q):
        force, potential = body.force_energy(q, gravity)
        return np.where(body.fixed, 0.0, force * SIGN / mass), potential

    a, potential = acceleration(p)
    energy = np.empty(steps + 1)
    for step in range(steps + 1):
        energy[step] = potential + 0.5 * np.sum(mass * v * v * SIGN)
        if step == steps:
            break
        v = v + 0.5 * dt * a
        p = p + dt * v
        a, potential = acceleration(p)
        v += 0.5 * dt * a
    return Motion(p, v, energy)


def grid_edges(shape):
    grid = np.arange(np.prod(shape)).reshape(shape)
    edges = []
    for axis in range(3):
        layers = np.moveaxis(grid, axis, 0)
        edges.append(np.column_stack((layers[:-1].ravel(), layers[1:].ravel())))
    return np.concatenate(edges)


def _spacing(law, signature, thrust):
    """Root on the longitudinally restoring branch: d phi'(signature*d²/2)=thrust."""

    def residual(d):
        return d * law.jet(signature * d * d / 2)[1] - thrust

    # Bracket from large separation down to the outermost crossing.
    if law.strength <= 0:
        raise ValueError(
            "the block spacing construction requires an outer cohesive branch"
        )
    upper = max(2.0, np.sqrt(4 * law.core))
    while residual(upper) < 0:
        upper *= 2
    for lower in np.linspace(upper, 0.0, 256)[1:]:
        if residual(lower) <= 0:
            return brentq(residual, lower, upper, xtol=1e-14)
        upper = lower
    raise ValueError("load exceeds the restoring branch of the bond law")


def standing_block(shape=(4, 5, 4), gravity=0.01, confined=False, law=None):
    """Static block of unit masses. Top and lateral grips can extend the specimen."""
    if len(shape) != 3 or min(shape) < 2 or gravity < 0:
        raise ValueError("need three extents >=2 and nonnegative gravity")
    law = IntervalLaw() if law is None else law
    nx, ny, nu = shape
    # The free top carries one nodal weight. Gripped positions are obtained
    # from a target extension at the top, with gravity balanced layer by layer.
    top_force = 1.2 * law.jet(1.2**2 / 2)[1] if confined else -gravity
    dy = [_spacing(law, 1, top_force - gravity * (ny - 2 - j)) for j in range(ny - 1)]
    dx = 1.2 if confined else _spacing(law, 1, 0.0)
    du = 1.2 if confined else _spacing(law, -1, 0.0)
    x, y, u = np.meshgrid(
        dx * np.arange(nx), np.r_[0.0, np.cumsum(dy)], du * np.arange(nu), indexing="ij"
    )
    pos = np.stack((x, y, u), axis=-1).reshape(-1, 3)
    fixed = np.broadcast_to((pos[:, 1] == 0)[:, None], pos.shape).copy()
    if confined:
        for axis in range(3):
            coord = pos[:, axis]
            fixed[:, axis] |= (coord == coord.min()) | (coord == coord.max())
    return Lattice(pos, grid_edges(shape), np.ones(len(pos)), law, fixed)


def embankment(axis, slope, shape=(5, 5, 5), law=None):
    """A base-supported wedge with a planar free top, made of connected columns."""
    if axis not in (0, 2) or min(shape) < 2:
        raise ValueError("use horizontal axis 0 or 2 and three extents >=2")
    law = IntervalLaw() if law is None else law
    coordinates = np.indices(shape, dtype=float).reshape(3, -1).T
    pos = coordinates.copy()
    pos[:, 1] *= 1 + slope * coordinates[:, axis] / (shape[1] - 1)
    if np.any(pos[coordinates[:, 1] > 0, 1] <= 0):
        raise ValueError("wedge has zero or negative column height")
    fixed = np.broadcast_to((coordinates[:, 1] == 0)[:, None], pos.shape).copy()
    return Lattice(pos, grid_edges(shape), np.ones(len(pos)), law, fixed)


def slide_acceleration(axis, slope, gravity):
    """Acceleration along a frictionless straight guide y=slope*h."""
    if axis not in (0, 2) or SIGN[axis] + slope**2 == 0:
        raise ValueError("need a non-null horizontal-span ramp")
    tangent = EYE[axis] + slope * EYE[1]
    return -gravity * slope * tangent / (SIGN[axis] + slope**2)


def sliding_slab(axis, slope, gravity, dt, steps, shape=(4, 4, 4), law=None):
    """Slide a deformable, initially unloaded 3D slab on an ideal frictionless guide.

    Coordinates of the result are in the lab. Only the basal normal coordinate
    is supported. The input shape counts sites in the orthonormal material frame.
    """
    if axis not in (0, 2) or min(shape) < 2:
        raise ValueError("need a horizontal span and three extents >=2")
    tangent_norm = SIGN[axis] + slope**2
    if tangent_norm == 0:
        raise ValueError("null slope has no regular constrained mass")
    tangent = EYE[axis] + slope * EYE[1]
    conormal = EYE[1] - slope * EYE[axis]
    normal_norm = conormal @ (SIGN * conormal)
    tangent_axis = axis if np.sign(tangent_norm) == SIGN[axis] else 1
    normal_axis = 1 if tangent_axis == axis else axis
    frame = EYE.copy()
    frame[:, tangent_axis] = tangent / np.sqrt(abs(tangent_norm))
    frame[:, normal_axis] = (
        np.sign(normal_norm) * SIGN * conormal / np.sqrt(abs(normal_norm))
    )
    law = IntervalLaw() if law is None else law
    spacing = [_spacing(law, sign, 0.0) for sign in SIGN]
    pos = np.indices(shape).reshape(3, -1).T * spacing
    fixed = np.zeros(pos.shape, dtype=bool)
    fixed[:, normal_axis] = pos[:, normal_axis] == 0
    body = Lattice(pos, grid_edges(shape), np.ones(len(pos)), law, fixed)
    result = evolve(body, gravity * frame[1], dt, steps)
    return Motion(result.position @ frame.T, result.velocity @ frame.T, result.energy)


def _funicular_stations(segments, span, height, gravity, mass):
    if segments < 2 or min(span, gravity, mass) <= 0 or height == 0:
        raise ValueError("need at least two segments, nonzero height and positive span, gravity, mass")
    h = np.linspace(-span / 2, span / 2, segments + 1)
    y = height * (1 - (2 * h / span) ** 2)
    turn_y = -8 * height / segments**2
    return h, y, mass * gravity / turn_y


def _ring_bending(grid, modulus, turn_y):
    if modulus < 0:
        raise ValueError("bending modulus must be nonnegative")
    if modulus == 0:
        return None
    triples = np.stack((grid[:-2], grid[1:-1], grid[2:]), axis=-1).reshape(-1, 3)
    return RingBending(triples, modulus, modulus * turn_y * EYE[1])


def funicular_ring(
    axis, *, height=-0.6, segments=10, span=4.0, gravity=0.04,
    mass=1.0, curvature=40.0, bending=0.0,
):
    """3D end-supported cable (height < 0) or mortared arch (height > 0).

    Curvature is phi'' with respect to signed interval. Bending abutments
    supply the dead end moments required by the parabolic equilibrium.
    """
    if axis not in (0, 2):
        raise ValueError("use horizontal axis 0 or 2")
    h, y, tension = _funicular_stations(segments, span, height, gravity, mass)
    pos = np.zeros((segments + 1, 3))
    pos[:, axis], pos[:, 1] = h, y
    nodes = np.arange(len(pos))
    edges = np.column_stack((nodes[:-1], nodes[1:]))
    fixed = np.zeros(pos.shape, dtype=bool)
    fixed[[0, -1]] = True
    law = FunicularJoint(interval(np.diff(pos, axis=0)), tension, curvature)
    return Lattice(pos, edges, np.full(len(pos), mass), law, fixed,
                   _ring_bending(nodes, bending, mass * gravity / tension))


def critical_ring_bending(thrust, span, segments):
    """Strict threshold for all pinned width modes, using unscaled differences."""
    if min(thrust, span) <= 0 or segments < 2:
        raise ValueError("need positive thrust and span and at least two segments")
    return thrust / ((span / segments) * 4 * np.sin(np.pi / (2 * segments)) ** 2)


def masonry_arch(
    axis,
    segments=10,
    width_nodes=3,
    courses=2,
    span=4.0,
    rise=0.6,
    gravity=0.04,
    mass=1.0,
    stiffness=40.0,
    bending=0.0,
):
    """Extruded funicular barrel with dry joints and optional bonded ring bending.

    The projected weight per station determines joint closure. Adjacent courses
    and transverse rows touch at their natural intervals, with no tensile ties.
    """
    if axis not in (0, 2) or min(segments, width_nodes, courses) < 2:
        raise ValueError("use axis 0 or 2, at least two segments, rows and courses")
    if min(span, rise, gravity, mass, stiffness) <= 0:
        raise ValueError("geometry, load and stiffness must be positive")
    shape = (segments + 1, width_nodes, courses)
    stations, rows, layers = np.indices(shape).reshape(3, -1)
    h, y, tension = _funicular_stations(segments, span, rise, gravity, mass)
    pos = np.empty((len(stations), 3))
    pos[:, axis] = h[stations]
    pos[:, 1] = y[stations] + layers * 0.5
    pos[:, 2 - axis] = (rows - (width_nodes - 1) / 2) * 0.6
    edges = grid_edges(shape)
    i, j = edges.T
    s = interval(pos[j] - pos[i])
    if np.any(np.abs(s) < 1e-14):
        raise ValueError("a null joint has no opening orientation")
    ring = stations[j] != stations[i]
    natural = s - np.sign(s) * ring * (tension / stiffness)
    fixed = np.broadcast_to(
        ((stations == 0) | (stations == segments))[:, None], pos.shape
    ).copy()
    return Lattice(
        pos, edges, np.full(len(pos), mass), MasonryContact(natural, stiffness), fixed,
        _ring_bending(np.arange(len(pos)).reshape(shape), bending, mass * gravity / tension),
    )


def slab_evolve(tangent, normal, k, spacing, displacement, velocity, dt, steps):
    """Evolve a tangential Fourier component of a 3D slab of unit density.

    Linear elements in depth, consistent elastic integration and lumped mass.
    Node zero has natural incremental traction. The omitted last node is fixed.
    The real field is Re(profile * exp(i k·X)).
    """
    normal, k = np.asarray(normal), np.asarray(k)
    q = np.array(displacement, dtype=complex, copy=True)
    v = np.array(velocity, dtype=complex, copy=True)
    if not np.isclose(normal @ k, 0) or not np.isclose(normal @ normal, 1):
        raise ValueError("need unit normal and tangential k")
    if (
        q.shape != v.shape
        or q.ndim != 2
        or q.shape[1] != 3
        or min(dt, spacing) <= 0
        or steps < 0
    ):
        raise ValueError(
            "need matching three-component nodal fields and positive spacings"
        )
    count = len(q)
    # Each row integrates one element (including the clamped last element).
    left = sparse.eye(count, format="csr")
    right = sparse.diags(np.ones(count - 1), 1, shape=(count, count), format="csr")
    diff, midpoint = right - left, (right + left) * 0.5
    mixed = diff.T @ midpoint
    mass = spacing * (midpoint.T @ midpoint + (diff.T @ diff) / 12)

    def block(p, r):
        return np.einsum("iajb,a,b->ij", tangent, p, r)

    R = block(normal, k)
    stiffness = (
        sparse.kron(diff.T @ diff / spacing, block(normal, normal))
        + 1j * sparse.kron(mixed, R)
        - 1j * sparse.kron(mixed.T, R.T)
        + sparse.kron(mass, block(k, k))
    ).tocsr()
    inv_mass = np.broadcast_to(SIGN / spacing, q.shape).copy()
    inv_mass[0] *= 2
    generator = -sparse.diags(inv_mass.ravel()) @ stiffness
    q, v = q.ravel(), v.ravel()
    acceleration = generator @ q
    for _ in range(steps):
        v += 0.5 * dt * acceleration
        q += dt * v
        acceleration = generator @ q
        v += 0.5 * dt * acceleration
    return q.reshape(count, 3), v.reshape(count, 3)
