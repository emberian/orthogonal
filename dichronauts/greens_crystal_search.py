"""Searches behind section 7 of notes/dichronauts-own-force-law.md.  Each prints one JSON object.

  python3 -m dichronauts.greens_crystal_search stationary A2 B SEED TRIALS
      all Bravais lattices: solve tau = 0 (zero stress and zero grain torque) from random starts for
      Gaussian clouds of covariance diag(1, A2, B), then compute the spectra of each distinct solution
  python3 -m dichronauts.greens_crystal_search held B
      tetragonal lattices held at fixed cell, clouds diag(1, 1, B): stress, frozen-grain spectrum,
      rotating-grain spectrum and the grain-relaxed long-wave tangent

Results used in the note are stored in dichronauts/results/.
"""
import json
import sys

import numpy as np
from scipy.optimize import least_squares

from dichronauts import greens_crystal as gc

g = gc.g


def tau_and_scale(h, A):
    V = abs(np.linalg.det(h))
    K = gc.reciprocal_vectors(h, A, cut=45.0, kmax=12)
    q = np.einsum("ni,ij,nj->n", K, A, K)
    keep = q < 45.0
    K, q = K[keep], q[keep]
    Q = gc.interval(K)
    w = np.exp(-q)
    gradf = w[:, None] * (2 * K @ g - 2 * Q[:, None] * (K @ A))
    E = -0.5 / V * np.sum(Q * w)
    tau = -(E / V) * np.eye(3) + 0.5 / V ** 2 * np.einsum("nj,ni->ji", K, gradf)
    scale = 0.5 / V ** 2 * (np.einsum("nj,ni->", np.abs(K), np.abs(gradf)) + np.sum(np.abs(Q) * w))
    return tau, scale


def verdict(ev):
    sc = np.abs(ev).max()
    im = np.abs(ev.imag).max() / sc
    return dict(min=float(ev.real.min()), max=float(ev.real.max()), imag=float(im),
                stable_c_plus=bool(ev.real.min() > -1e-7 * sc and im < 1e-7),
                stable_c_minus=bool(ev.real.max() < 1e-7 * sc and im < 1e-7))


def stationary(a2, b, seed, trials):
    A = np.diag([1.0, a2, b])
    rng = np.random.default_rng(seed)
    found = []
    for _ in range(trials):
        h0 = rng.uniform(1.5, 6.0) * (np.eye(3) + 0.5 * rng.normal(size=(3, 3)))
        if abs(np.linalg.det(h0)) < 2.0:
            continue

        def F(x):
            try:
                t, sc = tau_and_scale(x.reshape(3, 3), A)
                return (t / sc).ravel()
            except ValueError:
                return np.full(9, 10.0)
        try:
            r = least_squares(F, h0.ravel(), method="lm", xtol=1e-14, ftol=1e-14, max_nfev=600)
            t, sc = tau_and_scale(r.x.reshape(3, 3), A)
        except Exception:
            continue
        if np.isfinite(sc) and sc > 0:
            found.append((float(np.abs(t).max() / sc), float(sc), r.x.reshape(3, 3)))
    found.sort(key=lambda v: v[0])
    fr = np.random.default_rng(7).uniform(-0.5, 0.5, (60, 3))
    rows, seen = [], []
    for rel, sc, h in found:
        if rel > 1e-8:
            break
        try:
            r = least_squares(lambda x: gc.energy_and_stress(x.reshape(3, 3), A)[1].ravel() / sc,
                              h.ravel(), method="lm", xtol=1e-15, ftol=1e-15)
            h = r.x.reshape(3, 3)
            E, tau = gc.energy_and_stress(h, A)
            key = (round(abs(np.linalg.det(h)), 3), round(E, 7))
            if key in seen:
                continue
            seen.append(key)
            fz, fu = gc.spectra(h, A, fr)
        except Exception:
            continue
        rows.append(dict(h=h.tolist(), volume=float(abs(np.linalg.det(h))), E=float(E),
                         tau_over_scale=float(np.abs(tau).max() / sc), frozen=verdict(fz), rotating=verdict(fu)))
    return dict(cloud=[1.0, a2, b], seed=seed, trials=trials, converged=len(found),
                distinct_stationary=len(rows), lattices=rows)


def held(b, n=13):
    A = np.diag([1.0, 1.0, b])
    G = gc.kinetic_form(A)
    rng = np.random.default_rng(11)
    fr = np.vstack([rng.uniform(-0.5, 0.5, (80, 3)), 0.02 * rng.normal(size=(40, 3))])
    dirs = rng.normal(size=(200, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    rows = []
    for L in np.linspace(1.6, 7, n):
        for Lu in np.linspace(max(1.2, 1.6 * np.sqrt(b)), 8, n):
            h = np.diag([L, L, Lu])
            try:
                R = gc.lattice_vectors(h, A)
            except ValueError:
                continue
            blocks = gc.cosserat_blocks(R, A)
            S = g @ gc.energy_and_stress(h, A)[1]
            fz, fu = [], []
            for f in fr:
                H = gc.bloch_hessian(R, blocks, np.linalg.solve(h.T, 2 * np.pi * f))
                fz.append(np.linalg.eigvals(g @ H[:3, :3]))
                # the cloud is axisymmetric: its rotation about u (theta_3) does nothing and is dropped
                fu.append(np.linalg.eigvals(np.linalg.solve(G[:5, :5], H[:5, :5])))
            relaxed_bad = 0
            for nvec in dirs:
                H = gc.bloch_hessian(R, blocks, 1e-3 * nvec)[:5, :5]
                Heff = H[:3, :3] - H[:3, 3:] @ np.linalg.solve(H[3:, 3:], H[3:, :3])
                ev = np.linalg.eigvals(g @ Heff)
                relaxed_bad += bool(ev.real.min() <= 1e-9 * np.abs(ev).max() or np.abs(ev.imag).max() > 1e-6 * np.abs(ev).max())
            H0 = gc.bloch_hessian(R, blocks, np.zeros(3)).real
            rows.append(dict(L=float(L), Lu=float(Lu), S=[float(v) for v in np.diag(S)],
                             null_value=float(S[0, 0] + S[2, 2]), frozen=verdict(np.array(fz)),
                             rotating=verdict(np.array(fu)),
                             libron_omega2=[float(v) for v in np.sort(np.linalg.eigvals(np.linalg.solve(G[3:5, 3:5], H0[3:5, 3:5])).real)],
                             relaxed_directions_not_hyperbolic_c_plus=int(relaxed_bad), directions=len(dirs)))
    return dict(cloud=[1.0, 1.0, b], lattices=rows)


if __name__ == "__main__":
    if sys.argv[1] == "stationary":
        print(json.dumps(stationary(float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))))
    elif sys.argv[1] == "held":
        print(json.dumps(held(float(sys.argv[2]))))
