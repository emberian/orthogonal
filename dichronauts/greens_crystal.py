"""Matter held together by the static field of the Dichronauts world itself.

Space is (x, y, u) with g = diag(1, 1, -1).  A field sourced by static matter obeys Egan's
equation  L phi = 4 pi sigma rho,  L = d_x^2 + d_y^2 - d_u^2  (sigma = +1 is his gravity).
Particles move by  m g X'' = -dU/dX.  Everything here is the companion of
notes/dichronauts-own-force-law.md; each function is the computation behind one statement there.

Sections
  1. point particles: the Earnshaw trace identity (no stable arrangement, any summation)
  2. lattices: tensors invariant under the integral automorphisms of a rational lattice
  3. radiating clouds: the periodic static problem has a pole on every resonance cone
  4. non-radiating clouds rho = L gamma: contact interaction, lattice energy, stress, spectra
"""
import itertools

import numpy as np

g = np.diag([1.0, 1.0, -1.0])


def interval(R):
    return np.einsum("...i,ij,...j->...", R, g, R)


# ---------------------------------------------------------------------------------------------
# 1. Point particles
# ---------------------------------------------------------------------------------------------

def point_pair_hessian(R, alpha=1.0, beta=0.0, power=0.5):
    """Hessian in R of  V = alpha |D|^(-power) [D<0] + beta |D|^(-power) [D>0],  D = R.g.R.

    tr(g^-1 Hess V) = L V = 6 V' + 4 D V'' = 2 power (2 power - 1) |D|^(-power-1) sign(D):
    it vanishes off the cone exactly for power = 1/2, the static field of a point source."""
    D = float(interval(R))
    coef = alpha if D < 0 else beta
    s = np.sign(D)
    d1 = -power * s * abs(D) ** (-power - 1)              # dV/dD
    d2 = power * (power + 1) * abs(D) ** (-power - 2)     # d2V/dD2
    gR = g @ R
    return coef * (2 * d1 * g + 4 * d2 * np.outer(gR, gR))


def cluster_dynamical_matrix(X, q, m=None, alpha=1.0, beta=0.0, power=0.5):
    """G^-1 H for a finite cluster with pair energy q_i q_j V(X_i - X_j); eigenvalues are omega^2."""
    n = len(X)
    m = np.ones(n) if m is None else np.asarray(m, float)
    H = np.zeros((3 * n, 3 * n))
    for i in range(n):
        for j in range(i + 1, n):
            h = q[i] * q[j] * point_pair_hessian(X[i] - X[j], alpha, beta, power)
            H[3*i:3*i+3, 3*i:3*i+3] += h
            H[3*j:3*j+3, 3*j:3*j+3] += h
            H[3*i:3*i+3, 3*j:3*j+3] -= h
            H[3*j:3*j+3, 3*i:3*i+3] -= h
    Ginv = np.kron(np.diag(1 / m), g)
    return Ginv @ H


# ---------------------------------------------------------------------------------------------
# 2. Tensors invariant under the automorphisms of a rational lattice
# ---------------------------------------------------------------------------------------------

def integral_automorphs(c=1):
    """Generators of a subgroup of O(Q, Z), Q = x^2 + y^2 - c u^2, for c = 1 (isotropic over Q)
    or c = 3 (anisotropic over Q: x^2 + y^2 = 3 u^2 has no rational solution).  Returned in an
    orthonormal frame (u rescaled by sqrt(c)) so that every matrix preserves g."""
    if c == 1:
        boost = np.array([[2.0, 1, 2], [1, 2, 2], [2, 2, 3]])       # the integral boost of the cubic lattice
    elif c == 3:
        boost = np.array([[2.0, 0, 3], [0, 1, 0], [1, 0, 2]])       # Pell: 2^2 - 3*1^2 = 1, acts on (x, u)
    else:
        raise ValueError(c)
    turn = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    scale = np.diag([1.0, 1.0, np.sqrt(c)])
    gens = [scale @ boost @ np.linalg.inv(scale), turn]
    for M in gens:
        assert np.allclose(M.T @ g @ M, g)
    return gens


def invariant_tensor_dimensions(gens):
    """Dimensions of (symmetric 2-tensors, 4-tensors with the elasticity symmetries) fixed by gens."""
    def fixed_dim(basis, act):
        B = np.array([b.ravel() for b in basis]).T
        rows = []
        for M in gens:
            images = np.array([act(b, M).ravel() for b in basis]).T
            rows.append(np.linalg.lstsq(B, images, rcond=None)[0] - np.eye(len(basis)))
        sv = np.linalg.svd(np.vstack(rows), compute_uv=False)
        return int(np.sum(sv < 1e-9 * sv.max()))

    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    sym2 = []
    for i, j in pairs:
        t = np.zeros((3, 3)); t[i, j] = t[j, i] = 1; sym2.append(t)
    el4 = []
    for a in range(6):
        for b in range(a, 6):
            t = np.zeros((3, 3, 3, 3))
            (i, j), (k, l) = pairs[a], pairs[b]
            for p, q_ in ((i, j), (j, i)):
                for r, s in ((k, l), (l, k)):
                    t[p, q_, r, s] = t[r, s, p, q_] = 1
            el4.append(t)
    return (fixed_dim(sym2, lambda t, M: M @ t @ M.T),
            fixed_dim(el4, lambda t, M: np.einsum("ia,jb,kc,ld,abcd->ijkl", M, M, M, M, t)))


# ---------------------------------------------------------------------------------------------
# 3. Radiating clouds: Gaussian monopoles on a lattice with a neutralising background
# ---------------------------------------------------------------------------------------------

def reciprocal_vectors(h, A, cut=70.0, kmax=40):
    B = 2 * np.pi * np.linalg.inv(h).T
    lam = np.linalg.eigvalsh(B.T @ A @ B).min()
    N = int(np.ceil(np.sqrt(cut / lam))) + 1
    if N > kmax:
        raise ValueError("lattice too dilute for the reciprocal sum")
    r = np.arange(-N, N + 1)
    n = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    return n @ B.T


def monopole_dynamical_matrix(h, A, k, sigma=-1.0):
    """omega^2-matrix g H(k) of unit Gaussian charges (covariance A) interacting through the static
    principal-value kernel -4 pi sigma / Q*(kappa), with a uniform neutralising background:
        H(k) = -(4 pi sigma / V) [ sum_K kappa kappa^T w(kappa)/Q*(kappa) - sum_{K != 0} K K^T w(K)/Q*(K) ],
    kappa = K + k, w = exp(-kappa.A.kappa).  For sigma = -1 the K = 0 term is the plasma projector."""
    K = reciprocal_vectors(h, A)
    V = abs(np.linalg.det(h))

    def lattice_sum(P, skip_zero):
        Q = interval(P)
        w = np.exp(-np.einsum("ni,ij,nj->n", P, A, P))
        keep = np.abs(Q) > 0 if skip_zero else np.ones(len(P), bool)
        return np.einsum("ni,nj,n->ij", P[keep], P[keep], w[keep] / Q[keep])

    H = -(4 * np.pi * sigma / V) * (lattice_sum(K + k, False) - lattice_sum(K, True))
    return g @ H


# ---------------------------------------------------------------------------------------------
# 4. Non-radiating clouds  rho = L gamma,  gamma a Gaussian of covariance A
# ---------------------------------------------------------------------------------------------

def cloud_pair_energy(R, Sig):
    """c = 4 pi sigma w^2 = 1.  U(R) = L n_Sig (R),  Sig = A_a + A_b, n_Sig the unit Gaussian."""
    nn, f, _, _, _ = _parts(np.atleast_2d(R), Sig)
    return nn * f


def _parts(R, Sig):
    Si = np.linalg.inv(Sig)
    p = R @ Si
    s = p @ g @ Si
    f = np.einsum("ni,ij,nj->n", p, g, p) - np.trace(g @ Si)
    nn = np.exp(-0.5 * np.einsum("ni,ni->n", R, p)) / np.sqrt((2 * np.pi) ** 3 * np.linalg.det(Sig))
    return nn, f, p, s, Si


def _grad(R, Sig):
    nn, f, p, s, _ = _parts(R, Sig)
    return nn[:, None] * (2 * s - p * f[:, None])


def _hess(R, Sig):
    nn, f, p, s, Si = _parts(R, Sig)
    H = (2 * (Si @ g @ Si))[None] - Si[None] * f[:, None, None] \
        - 2 * np.einsum("ni,nj->nij", p, s) - 2 * np.einsum("ni,nj->nij", s, p) \
        + np.einsum("ni,nj->nij", p, p) * f[:, None, None]
    return nn[:, None, None] * H


def lattice_vectors(h, A, cut=60.0, nmax=14):
    M = h.T @ np.linalg.inv(2 * A) @ h
    N = int(np.ceil(np.sqrt(cut / np.linalg.eigvalsh(M).min()))) + 1
    if N > nmax:
        raise ValueError("lattice too dense for the real-space sum")
    r = np.arange(-N, N + 1)
    n = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    n = n[np.any(n != 0, axis=1)]
    n = n[np.einsum("ni,ij,nj->n", n, M, n) < cut]
    return n @ h.T


def energy_real(h, A):
    """Energy per cell by the direct sum over lattice vectors (c = 1, R = 0 excluded)."""
    R = lattice_vectors(h, A)
    return 0.5 * np.sum(cloud_pair_energy(R, 2 * A))


def self_term(A):
    """U(0)/2: the constant by which the reciprocal sum differs from the direct one."""
    return 0.5 * cloud_pair_energy(np.zeros(3), 2 * A)[0]


def energy_and_stress(h, A):
    """Energy per cell (c = 1, without the R = 0 self term) and tau = dW/dF at F = I for a Bravais
    lattice h (columns) of identical co-oriented clouds.  tau is the full 3x3 derivative: its
    antisymmetric-in-g part is the torque density on the grain.  S = g tau is the second
    Piola stress in the convention P = g F S of notes/dichronauts-crystal-and-arch.md."""
    V = abs(np.linalg.det(h))
    K = reciprocal_vectors(h, A)
    q = np.einsum("ni,ij,nj->n", K, A, K)
    Q = interval(K)
    w = np.exp(-q)
    E = -0.5 / V * np.sum(Q * w)
    gradf = w[:, None] * (2 * K @ g - 2 * Q[:, None] * (K @ A))
    tau = -(E / V) * np.eye(3) + 0.5 / V ** 2 * np.einsum("nj,ni->ji", K, gradf)
    return E, tau


def psi(z, terms=200):
    """psi(z) = -d log p / d log z,  p(z) = sum_m exp(-m^2 z): decreases from 1/2 to 0."""
    m = np.arange(-terms, terms + 1)
    w = np.exp(-m * m * z)
    return z * np.sum(m * m * w) / np.sum(w)


def orthorhombic_energy(Ls, a):
    """Closed form for an axis-aligned orthorhombic lattice (L_x, L_y, L_u) and A = diag(a):
       2E = F_x F_y F_u [ (psi_x - 1/2)/a_x + (psi_y - 1/2)/a_y - (psi_u - 1/2)/a_u ],
       F_i = p(L_i^2 / 4 a_i) / sqrt(4 pi a_i),  psi_i = psi(L_i^2 / 4 a_i)."""
    F, bracket = 1.0, 0.0
    for i, sign in enumerate((1, 1, -1)):
        z = Ls[i] ** 2 / (4 * a[i])
        m = np.arange(-200, 201)
        F *= np.sum(np.exp(-m * m * z)) / np.sqrt(4 * np.pi * a[i])
        bracket += sign * (psi(z) - 0.5) / a[i]
    return 0.5 * F * bracket


_eps = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    _eps[_i, _j, _k], _eps[_i, _k, _j] = 1, -1
ROT = np.array([g @ _eps[k] for k in range(3)])       # basis of so(2,1): g ROT[k] antisymmetric


def cosserat_blocks(R, A, step=1e-5):
    """Pair Hessian blocks for clouds that translate (xi) and rotate rigidly in SO(2,1) (theta),
    A -> exp(theta.ROT) A exp(theta.ROT)^T.  The pair energy depends on (R, A_a + A_b)."""
    Sig = 2 * A
    VRR = _hess(R, Sig)
    dS = np.array([ROT[k] @ A + A @ ROT[k].T for k in range(3)])
    d2S = np.zeros((3, 3, 3, 3))
    for k in range(3):
        for l in range(3):
            S2 = 0.5 * (ROT[k] @ ROT[l] + ROT[l] @ ROT[k])
            d2S[k, l] = S2 @ A + A @ S2.T + ROT[k] @ A @ ROT[l].T + ROT[l] @ A @ ROT[k].T
    M = np.zeros((len(R), 3, 3))
    T = np.zeros((len(R), 3, 3))
    for l in range(3):
        M[:, :, l] = (_grad(R, Sig + step * dS[l]) - _grad(R, Sig - step * dS[l])) / (2 * step)
        dH = (_hess(R, Sig + step * dS[l]) - _hess(R, Sig - step * dS[l])) / (2 * step)
        for k in range(3):
            T[:, k, l] = 0.5 * np.einsum("nij,ij->n", dH, dS[k])
    W = 0.5 * np.einsum("nij,klij->nkl", VRR, d2S)
    return VRR, M, T, W


def bloch_hessian(R, blocks, k):
    """6x6 Bloch Hessian in (xi, theta) at wavevector k (c = 1)."""
    VRR, M, T, W = blocks
    ph = np.exp(1j * R @ k)
    H = np.zeros((6, 6), complex)
    H[:3, :3] = np.einsum("nij,n->ij", VRR, 1 - ph)
    H[:3, 3:] = -np.einsum("nij,n->ij", M, 1 + ph)
    H[3:, :3] = np.einsum("nji,n->ij", M, ph - 1)
    H[3:, 3:] = W.sum(0) + np.einsum("nij,n->ij", T, 1 + ph)
    return H


def kinetic_form(A, inertia=1.0):
    """Unit mass per cloud; the mass is distributed like gamma, so a rotation rate Omega carries
    kinetic energy (1/2) tr(Omega^T g Omega A).  Both blocks are indefinite."""
    K = inertia * np.array([[np.trace(ROT[k].T @ g @ ROT[l] @ A) for l in range(3)] for k in range(3)])
    G = np.zeros((6, 6))
    G[:3, :3], G[3:, 3:] = g, K
    return G


def spectra(h, A, fractions):
    """omega^2 / c over the given Brillouin-zone points: (frozen grain 3 per k, rotating grain 6 per k)."""
    R = lattice_vectors(h, A)
    blocks = cosserat_blocks(R, A)
    G = kinetic_form(A)
    frozen, full = [], []
    for f in fractions:
        k = np.linalg.solve(h.T, 2 * np.pi * np.asarray(f))
        H = bloch_hessian(R, blocks, k)
        frozen.append(np.linalg.eigvals(g @ H[:3, :3]))
        full.append(np.linalg.eigvals(np.linalg.solve(G, H)))
    return np.array(frozen), np.array(full)


# ---------------------------------------------------------------------------------------------

def main():
    rng = np.random.default_rng(0)
    print("1. Earnshaw trace of G^-1 H at random neutral 8-particle configurations")
    for alpha, beta in ((1, 0), (0, 1), (1, -1), (0.3, 2.0)):
        X = rng.normal(size=(8, 3)) * 2
        q = np.array([1.0, -1.0] * 4)
        ev = np.linalg.eigvals(cluster_dynamical_matrix(X, q, alpha=alpha, beta=beta))
        print(f"   alpha={alpha:4} beta={beta:4}: sum omega^2 = {ev.sum().real:+.2e} "
              f"(scale {np.abs(ev).max():.2e}); most negative Re omega^2 = {ev.real.min():+.3e}; "
              f"max |Im omega^2| = {np.abs(ev.imag).max():.3e}")

    print("2. invariant tensors under integral automorphs (symmetric rank 2, elastic rank 4)")
    for c in (1, 3):
        gens = integral_automorphs(c)
        print(f"   x^2+y^2-{c}u^2: one boost alone {invariant_tensor_dimensions(gens[:1])}, "
              f"boost + quarter turn {invariant_tensor_dimensions(gens)}  (SO(2,1)-isotropic: (1, 2))")

    print("3. Gaussian monopoles, static kernel: approach to the resonance cone Q*(k + K) = 0")
    h = 3.0 * np.diag([1, 1, np.sqrt(3)])
    A = 0.15 * np.eye(3)
    B = 2 * np.pi * np.linalg.inv(h).T
    K1 = B @ np.array([1.0, 0, 0])
    kappa0 = np.array([0.5, 0.2, np.hypot(0.5, 0.2)]) * 1.3      # a null covector
    print(f"   Q*(kappa0) = {interval(kappa0):+.1e}; nearest reciprocal vector K1 = {np.round(K1, 4)}")
    rows = []
    for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        for sgn in (1, -1):
            kappa = kappa0 + sgn * eps * np.array([0, 0, -1.0]) / (2 * kappa0[2])   # Q* ~ sgn*eps
            ev = np.linalg.eigvals(monopole_dynamical_matrix(h, A, kappa - K1))
            rows.append((sgn * eps, interval(kappa), ev.real.min(), np.abs(ev.imag).max()))
            print(f"   Q*={interval(kappa):+.2e}: min Re omega^2 = {ev.real.min():+.4e}, max |Im omega^2| = {np.abs(ev.imag).max():.4e}")
    big = [max(-r[2], r[3]) for r in rows]
    slope = np.polyfit(np.log([abs(r[1]) for r in rows[2:]]), np.log(big[2:]), 1)[0]
    print(f"   fitted exponent of the unstable omega^2 against |Q*|: {slope:+.3f} (lemma: -1/2)")

    print("4. non-radiating Gaussian clouds, c = +1 (for sigma = -1 flip every sign)")
    for b in (0.5, 2.0):
        A = np.diag([1.0, 1.0, b])
        worst = -np.inf
        for L in np.linspace(1.5, 7, 12):
            for Lu in np.linspace(1.5, 7, 12):
                _, tau = energy_and_stress(np.diag([L, L, Lu]), A)
                worst = max(worst, np.max(np.diag(g @ tau) / np.abs(np.diag(tau)).max()))
        print(f"   b={b}: largest normalised eigenvalue of S over a 12x12 tetragonal grid = {worst:+.3e} (negative definite)")
    fr = rng.uniform(-0.5, 0.5, (150, 3))
    print("   b    L    Lu   S = g tau (diag)                     frozen omega^2 range        rotating: Re range, max|Im|")
    for b, L, Lu in ((0.5, 3.0, 2.5), (0.5, 4.0, 3.5), (2.0, 3.0, 2.5), (2.0, 4.0, 4.5)):
        A = np.diag([1.0, 1.0, b]); h = np.diag([L, L, Lu])
        _, tau = energy_and_stress(h, A)
        fz, fu = spectra(h, A, fr)
        print(f"   {b:3} {L:4} {Lu:4}  {np.array2string(np.diag(g @ tau), formatter={"float_kind": lambda v: "%+.2e" % v})}  "
              f"[{fz.real.min():+.2e}, {fz.real.max():+.2e}]  [{fu.real.min():+.2e}, {fu.real.max():+.2e}], {np.abs(fu.imag).max():.1e}")


if __name__ == "__main__":
    main()
