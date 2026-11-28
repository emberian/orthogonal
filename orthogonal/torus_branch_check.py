"""Independent recount of the small inversion-fixed branches of
    Delta(phi) + mu*phi + lam*phi**3 = 0   on the 2-torus (period 2*pi),
bifurcating from the resonant shell |k|^2 = R2, for R2 = 1, 5, 25.

Written in wave 3 without reference to resonant_torus.py.  Three separate things are done:

1. Algebra.  With phi = sum_j a_j cos(k_j.X) over one k_j per antipodal pair, the shell
   projection of phi^3 is found by brute-force Fourier convolution (no use of the
   "chords of a circle" argument), giving the reduced cubic system; its real zeros are
   enumerated exactly as sign patterns and each Jacobian is checked nonsingular.
2. PDE.  Every reduced zero is continued by Newton's method on the full pseudo-spectral
   equation in the even subspace, at small detuning, and the solutions are checked distinct.
3. Symmetry.  The zeros are counted again modulo the symmetries that preserve the even
   subspace: the lattice point group D4, the three half-period translations, and phi -> -phi.

Run:  python3 orthogonal/torus_branch_check.py
"""
import itertools
import numpy as np


def shell_pairs(R2):
    pts = [(x, y) for x in range(-R2, R2 + 1) for y in range(-R2, R2 + 1) if x * x + y * y == R2]
    reps = [p for p in pts if p > (0, 0)]
    return sorted(reps)


def cubic_coefficients(R2):
    """c[j][(i1,i2,i3)] such that the cos(k_j.X) coefficient of (sum a_i cos(k_i.X))^3 is
    sum c * a_i1 a_i2 a_i3, by direct convolution of exponentials."""
    reps = shell_pairs(R2)
    p = len(reps)
    signed = [(i, s, (s * k[0], s * k[1])) for i, k in enumerate(reps) for s in (1, -1)]
    coeff = [dict() for _ in range(p)]
    for (i1, _, k1), (i2, _, k2), (i3, _, k3) in itertools.product(signed, repeat=3):
        q = (k1[0] + k2[0] + k3[0], k1[1] + k2[1] + k3[1])
        if q in reps:  # coefficient of exp(i q.X); cos coefficient is twice that, a_i/2 each
            j = reps.index(q)
            key = tuple(sorted((i1, i2, i3)))
            coeff[j][key] = coeff[j].get(key, 0.0) + 2 * (0.5 ** 3)
    return reps, coeff


def reduced(a, coeff):
    """F_j(a) = a_j - (P a^3)_j  (detuning scaled so that delta = -lam)."""
    out = np.array(a, float).copy()
    for j, c in enumerate(coeff):
        out[j] -= sum(v * a[k[0]] * a[k[1]] * a[k[2]] for k, v in c.items())
    return out


def jac(a, coeff, h=1e-6):
    p = len(a)
    J = np.zeros((p, p))
    for i in range(p):
        e = np.zeros(p); e[i] = h
        J[:, i] = (reduced(a + e, coeff) - reduced(a - e, coeff)) / (2 * h)
    return J


def enumerate_zeros(R2):
    reps, coeff = cubic_coefficients(R2)
    p = len(reps)
    # the brute-force coefficients must be the diagonal form 3/4 a_j^3 + 3/2 a_j sum_{i!=j} a_i^2
    for j, c in enumerate(coeff):
        for key, v in c.items():
            mult = sorted(key)
            ok = (mult == [j, j, j] and abs(v - 0.75) < 1e-12) or \
                 (mult.count(j) == 1 and len(set(mult)) == 2 and abs(v - 1.5) < 1e-12)
            assert ok, (R2, j, key, v)
    zeros = []
    for pattern in itertools.product((-1, 0, 1), repeat=p):
        s = sum(abs(x) for x in pattern)
        if s == 0:
            continue
        amp = 1 / np.sqrt(0.75 + 1.5 * (s - 1))
        a = amp * np.array(pattern, float)
        assert np.abs(reduced(a, coeff)).max() < 1e-12
        assert abs(np.linalg.det(jac(a, coeff))) > 1e-6
        zeros.append(pattern)
    return reps, coeff, zeros


def orbits(reps, zeros):
    """Orbits of sign patterns under D4, half-period translations and overall sign."""
    idx = {k: i for i, k in enumerate(reps)}

    def act_point(pattern, m):
        out = [0] * len(reps)
        for i, k in enumerate(reps):
            q = (m[0][0] * k[0] + m[0][1] * k[1], m[1][0] * k[0] + m[1][1] * k[1])
            if q not in idx:
                q = (-q[0], -q[1])   # cos is even
            out[idx[q]] = pattern[i]
        return tuple(out)

    def act_shift(pattern, t):
        return tuple(x * (-1) ** ((k[0] * t[0] + k[1] * t[1]) % 2) for x, k in zip(pattern, reps))

    d4 = []
    for r in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]]):
        d4.append(r)
        d4.append([[r[0][0], -r[0][1]], [r[1][0], -r[1][1]]])
    seen, n = set(), 0
    for z in zeros:
        if z in seen:
            continue
        n += 1
        stack = [z]
        while stack:
            w = stack.pop()
            if w in seen:
                continue
            seen.add(w)
            stack.append(tuple(-x for x in w))
            for m in d4:
                stack.append(act_point(w, m))
            for t in ((1, 0), (0, 1), (1, 1)):
                stack.append(act_shift(w, t))
    return n


def pde_newton(R2, reps, pattern, a=0.05, lam=1.0, N=None):
    """Newton on Delta(phi) + mu*phi + lam*phi^3 = 0 in the even subspace, mu = R2 - lam*a^2."""
    if N is None:
        N = 8 * int(np.ceil(np.sqrt(R2))) + 8   # 16 for R2=1, 32 for R2=5
    x = 2 * np.pi * np.arange(N) / N
    X, Y = np.meshgrid(x, x, indexing="ij")
    kk = np.fft.fftfreq(N, 1 / N)
    KX, KY = np.meshgrid(kk, kk, indexing="ij")
    lap = -(KX ** 2 + KY ** 2)
    mu = R2 - lam * a * a
    s = sum(abs(v) for v in pattern)
    amp = a / np.sqrt(0.75 + 1.5 * (s - 1))
    phi = sum(amp * v * np.cos(k[0] * X + k[1] * Y) for v, k in zip(pattern, reps))

    def res(f):
        return np.real(np.fft.ifft2(lap * np.fft.fft2(f))) + mu * f + lam * f ** 3

    # dense spectral Laplacian on the N x N grid (Kronecker sum of 1-D second-derivative matrices)
    d2 = np.real(np.fft.ifft(-(kk ** 2)[:, None] * np.fft.fft(np.eye(N), axis=0), axis=0))
    lap_dense = np.kron(d2, np.eye(N)) + np.kron(np.eye(N), d2)
    for _ in range(30):
        r = res(phi)
        if np.abs(r).max() < 1e-13:
            break
        jacobian = lap_dense + np.diag((mu + 3 * lam * phi ** 2).ravel())
        # the full-space Jacobian is singular along translations of a solution: take the
        # minimum-norm step and project back onto the even (inversion-fixed) subspace
        phi = phi + np.linalg.lstsq(jacobian, -r.ravel(), rcond=1e-10)[0].reshape(N, N)
        phi = 0.5 * (phi + np.roll(phi[::-1, ::-1], (1, 1), (0, 1)))
    even = np.abs(phi - np.roll(phi[::-1, ::-1], (1, 1), (0, 1))).max()
    return phi, np.abs(res(phi)).max(), even


def main():
    for R2 in (1, 5, 25):
        reps, coeff, zeros = enumerate_zeros(R2)
        p = len(reps)
        print(f"R2={R2}: pairs p={p}; reduced zeros {len(zeros)} = 3^p-1; modulo overall sign {len(zeros)//2}; "
              f"modulo D4, half-period shifts and sign: {orbits(reps, zeros)}")
    for R2 in (1, 5):
        reps, coeff, zeros = enumerate_zeros(R2)
        half = [z for z in zeros if next(v for v in z if v) > 0]
        sols, worst_res, worst_even = [], 0.0, 0.0
        for z in half:
            phi, r, ev = pde_newton(R2, reps, z)
            worst_res, worst_even = max(worst_res, r), max(worst_even, ev)
            sols.append(phi)
        dmin = min(np.abs(sols[i] - s * sols[j]).max() for i in range(len(sols)) for j in range(i) for s in (1, -1)) if len(sols) > 1 else float("nan")
        print(f"R2={R2}: full-PDE Newton from each of {len(half)} reduced zeros (a=0.05): "
              f"max residual {worst_res:.1e}, max evenness defect {worst_even:.1e}, "
              f"min sup-distance between distinct solutions (up to sign) {dmin:.3e}")


if __name__ == "__main__":
    main()
