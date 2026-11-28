"""Independent re-computation of the three-level ladder ignition front.

Model (written from the note's equations, integrated here from scratch):

  Ring of N cells of length dx.  Cell j holds one normalised three-level well
  psi_j = (u_j, v_j, w_j) with bare energies (0, m, 2m) and a classical massive
  field pair (a_j, F_j).

      H = sum_j [ dx/2 (F_j^2 + M^2 a_j^2 - (D F)_j^2 / M^2)
                  + m (|v_j|^2 + 2 |w_j|^2) + e a_j J_j ],
      J_j = 2 Re( conj(d u_j + f w_j) v_j ),   (D F)_j = (F_j - F_{j-1}) / dx

      da/dt = F + (F_{j+1} - 2 F_j + F_{j-1}) / (dx M)^2
      dF/dt = -M^2 a - e J / dx - gamma F
      i du/dt = e d a v
      i dv/dt = e a (d u + f w) + m v
      i dw/dt = e f a v + 2 m w

  The field kinetic symbol is beta_k = 1 - (4 / (dx M)^2) sin^2(k dx / 2) > 0
  (the sign of the gradient term is the Riemannian one).  With gamma > 0,
  dH/dt = -gamma dx sum_j [F_j^2 - (D F)_j^2 / M^2].

  Parameters: m = e = dx = 2.1, M = 1, (d, f) = (0.66, 2).
  Cold rock: u = 1, everything else 0.  Spark: F = I0 in the centre cell.
  Front position: first time a cell has |v|^2 + |w|^2 >= 0.3 ("matter") or
  a^2 >= 1 ("light"); speed = dx * cells / time.

Time stepping here is adaptive DOP853 (scipy), not the repository's Strang
splitting.  Nothing is imported from orthogonal.quantum_and_ignition.

Run:  OMP_NUM_THREADS=1 python3 orthogonal/flare_front_check.py
About 20 minutes on one core, under 1.5 GB.  Section f alone calls the
repository's own integrator, as a cross-check of its time-step convergence.
"""
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

m, M, e, d, f = 2.1, 1.0, 2.1, .66, 2.0
DX = 2.1


def rhs(t, y, N, dx, gamma):
    ur, vr, wr, ui, vi, wi, a, F = y[:-1].reshape(8, N)
    ea = e*a
    out = np.empty(8*N + 1)
    o = out[:-1].reshape(8, N)
    o[0] = ea*d*vi
    o[1] = ea*(d*ui + f*wi) + m*vi
    o[2] = ea*f*vi + 2*m*wi
    o[3] = -ea*d*vr
    o[4] = -(ea*(d*ur + f*wr) + m*vr)
    o[5] = -(ea*f*vr + 2*m*wr)
    o[6] = F + (np.roll(F, 1) + np.roll(F, -1) - 2*F)/(dx*M)**2
    J = 2*((d*ur + f*wr)*vr + (d*ui + f*wi)*vi)
    o[7] = -M*M*a - e*J/dx - gamma*F
    # last component accumulates the energy handed to the bath
    out[-1] = gamma*dx*np.sum(F**2 - ((F - np.roll(F, 1))/(dx*M))**2) if gamma else 0.
    return out


def parts(Y, dx):
    """Per-cell (field kinetic, field potential, bare matter, interaction)."""
    ur, vr, wr, ui, vi, wi, a, F = np.moveaxis(Y, -2, 0)
    DF = (F - np.roll(F, 1, axis=-1))/dx
    J = 2*((d*ur + f*wr)*vr + (d*ui + f*wi)*vi)
    return (.5*dx*(F**2 - (DF/M)**2), .5*dx*(M*a)**2,
            m*(vr**2 + vi**2 + 2*(wr**2 + wi**2)), e*a*J)


def cold(N):
    y = np.zeros((8, N))
    y[0] = 1.
    return y


def kick(N, impulse):
    y = cold(N)
    y[7, N//2] = impulse
    return y


class Run:
    def __init__(self, y0, dx, T, gamma=0., rtol=1e-10, dts=.25):
        N = y0.shape[1]
        self.N, self.dx, self.gamma = N, dx, gamma
        T = dts*np.ceil(T/dts)
        self.t = dts*np.arange(int(round(T/dts)) + 1)
        t0 = time.time()
        s = solve_ivp(rhs, (0, T), np.append(y0.ravel(), 0.), method="DOP853",
                      t_eval=self.t, rtol=rtol, atol=rtol*1e-2, args=(N, dx, gamma))
        if not s.success:
            raise RuntimeError(s.message)
        self.wall, self.nfev = time.time() - t0, s.nfev
        self.Y = s.y[:-1].T.reshape(len(self.t), 8, N)
        self.bath = s.y[-1]
        self.pop = (self.Y[:, 1]**2 + self.Y[:, 4]**2 + self.Y[:, 2]**2 + self.Y[:, 5]**2)
        self.H = sum(parts(self.Y, dx)).sum(-1)

    def norm_error(self):
        return abs((self.Y[:, :6]**2).sum(1) - 1).max()

    def energy_error(self):
        return abs(self.H + self.bath - self.H[0]).max()

    def hits(self, kind="matter", level=None):
        """First crossing time by cell distance (right side), and left/right asymmetry."""
        S = self.pop if kind == "matter" else self.Y[:, 6]**2
        level = (.3 if kind == "matter" else 1.) if level is None else level
        out = np.full(self.N, np.inf)
        above = S >= level
        for j in np.flatnonzero(above.any(0)):
            k = np.argmax(above[:, j])
            out[j] = self.t[0] if k == 0 else (
                self.t[k-1] + (self.t[k]-self.t[k-1])*(level-S[k-1, j])/(S[k, j]-S[k-1, j]))
        c = self.N//2
        right, left = out[c:], out[c:0:-1]
        both = np.isfinite(right[:len(left)]) & np.isfinite(left)
        asym = abs(right[:len(left)][both] - left[both]).max() if both.any() else np.nan
        return right, asym


def speed(hit, dx, lo, hi, chunk=20):
    """Least-squares speed over cells lo..hi and the spread of chunk speeds."""
    cells = np.arange(lo, hi + 1)
    if not np.all(np.isfinite(hit[cells])):
        return np.nan, np.nan, np.nan, np.nan
    v = np.polyfit(hit[cells], dx*cells, 1)[0]
    starts = np.arange(lo, hi - chunk + 1, chunk)
    cv = dx*chunk/(hit[starts + chunk] - hit[starts])
    return v, cv.std(), cv.min(), cv.max()


def lock_cell(hit, dx, vfast, hi, chunk=10, tol=.003):
    """First cell after which every 10-cell chunk speed up to cell hi is within tol of vfast."""
    starts = np.arange(10, hi - chunk + 1, chunk)
    cv = dx*chunk/(hit[starts + chunk] - hit[starts])
    bad = np.flatnonzero(abs(cv - vfast) > tol)
    if len(bad) == 0:
        return starts[0], np.nan
    if bad[-1] == len(starts) - 1:
        return None, dx*(starts[-1] + chunk - 10)/(hit[starts[-1] + chunk] - hit[10])
    s0 = starts[bad[-1] + 1]
    return s0, dx*(s0 - 10)/(hit[s0] - hit[10])


def lock_text(hit, dx, vfast, hi):
    c, vslow = lock_cell(hit, dx, vfast, hi)
    if c is None:
        return "not locked by cell %d (mean v over [10,%d] = %.4f)" % (hi, hi, vslow)
    if c == 10:
        return "locked from cell 10"
    return "locked from cell %d (mean v over [10,%d] = %.4f)" % (c, c, vslow)


def P(*a):
    print(*a)
    sys.stdout.flush()


def potential(a, dx=DX):
    h = np.array([[0., e*d*a, 0.], [e*d*a, m, e*f*a], [0., e*f*a, 2*m]])
    return .5*(M*a)**2 + np.linalg.eigvalsh(h)[0]/dx


# ---------------------------------------------------------------- section 0
def section_static():
    P("\n== 0. static potential, dx = 2.1 ==")
    bar = minimize_scalar(lambda a: -potential(a), bounds=(.01, .6), method="bounded",
                          options={"xatol": 1e-12})
    well = minimize_scalar(potential, bounds=(1., 3.), method="bounded",
                           options={"xatol": 1e-12})
    P("curvature V''(0) = M^2 - 2 e^2 d^2/(m dx) = %.4f" % (M**2 - 2*e*e*d*d/(m*DX)))
    P("barrier a_bar = %.5f  V_bar = %.4e  dx V_bar = %.4e" % (bar.x, -bar.fun, -DX*bar.fun))
    P("well    a_*   = %.5f  V_*   = %.5f  dx V_* = %.5f" % (well.x, well.fun, DX*well.fun))
    h = np.array([[0., e*d*well.x, 0.], [e*d*well.x, m, e*f*well.x], [0., e*f*well.x, 2*m]])
    g = np.linalg.eigh(h)[1][:, 0]
    P("well populations (u,v,w) = %.3f %.3f %.3f" % tuple(g**2))
    return bar.x, -DX*bar.fun, well.x, DX*well.fun, g


# ---------------------------------------------------------------- section a
def section_linear():
    P("\n== a. linear spectrum around cold rock ==")
    for N in (48, 160):
        for gamma in (0., .16):
            n = 8*N
            y0 = np.append(cold(N).ravel(), 0.)
            jac = np.empty((n, n))
            eps = 1e-3   # rhs is quadratic in the state: central differences are exact
            for i in range(n):
                dy = np.zeros(n + 1)
                dy[i] = eps
                jac[:, i] = (rhs(0, y0 + dy, N, DX, gamma) - rhs(0, y0 - dy, N, DX, gamma))[:-1]/(2*eps)
            ev = np.linalg.eigvals(jac)
            zero = abs(ev) < 1e-9
            nz = ev[~zero]
            line = "N=%d gamma=%.2f: %d eigenvalues, %d zero (du), max Re = %.2e" % (
                N, gamma, n, zero.sum(), ev.real.max())
            if gamma == 0:
                k = 2*np.pi*np.arange(N)/(N*DX)
                beta = 1 - 4*np.sin(k*DX/2)**2/(DX*M)**2
                c2 = 2*e*e*d*d*m/DX
                B, C = m*m + beta*M*M, beta*(m*m*M*M - c2)
                disc = np.sqrt(B*B - 4*C)
                exact = np.sort(np.concatenate([np.sqrt((B - disc)/2), np.sqrt((B + disc)/2),
                                                np.full(N, 2*m)]))
                got = np.sort(nz.imag[nz.imag > 0])
                line += ", max|Re| = %.1e, |omega| vs closed form max diff = %.1e, min omega = %.4f" % (
                    abs(ev.real).max(), abs(got - exact).max(), got.min())
            else:
                coupled = nz[abs(abs(nz.imag) - 2*m) > 1e-9]
                line += (", %d undamped w modes at +-2m i, max Re over the %d coupled "
                         "(Re v, Im v, a, F) modes = %.3e" % (
                             len(nz) - len(coupled), len(coupled), coupled.real.max()))
            P(line)
    # energy Hessian per cell in (a, Re v): [[dx M^2, 2 e d], [2 e d, 2 m]]
    hess = np.array([[DX*M*M, 2*e*d], [2*e*d, 2*m]])
    P("energy Hessian block (a, Re v) eigenvalues: %.4f %.4f (positive: H has a strict "
      "local minimum at cold rock on the norm sphere)" % tuple(np.linalg.eigvalsh(hess)))
    k = np.linspace(0, np.pi/DX, 400001)
    beta = 1 - 4*np.sin(k*DX/2)**2/(DX*M)**2
    vg = abs(np.gradient(np.sqrt(beta)*M, k)).max()
    P("free lattice field: max group speed = %.4f; closed form sqrt((dx^2/2)(1-sqrt(1-4/dx^2))-1)"
      " = %.4f; the note's 1-sqrt(1-4/dx^2) = %.4f" % (
          vg, np.sqrt(DX**2/2*(1 - np.sqrt(1 - 4/DX**2)) - 1), 1 - np.sqrt(1 - 4/DX**2)))
    c2 = 2*e*e*d*d*m/DX
    B, C = m*m + beta*M*M, beta*(m*m*M*M - c2)
    disc = np.sqrt(B*B - 4*C)
    for name, s in (("lower", -1), ("upper", 1)):
        w = np.sqrt((B + s*disc)/2)
        P("dressed %s branch: omega in [%.4f, %.4f], max group speed = %.4f" % (
            name, w.min(), w.max(), abs(np.gradient(w, k)).max()))


# ---------------------------------------------------------------- section b
def section_sizes(well_energy):
    P("\n== b. front position vs time, I0 = 0.22, dx = 2.1 ==")
    P("windows in cells from the spark: early [10, 0.4h], late [0.5h, 0.9h], h = N/2;")
    P("the two fronts meet at cell h, so every fit ends >= 0.1 N cells before they meet.")
    keep = {}
    table = {}
    for gamma, sizes in ((0., (160, 320, 640, 1280)), (.16, (160, 320, 640))):
        for N in sizes:
            h = N//2
            T = 1.02*h*DX/.58 if gamma == 0 else 1.02*h*DX/.61
            r = Run(kick(N, .22), DX, T, gamma, dts=.5 if N > 640 else .25)
            hm, asym = r.hits("matter")
            hl, _ = r.hits("light")
            lo1, hi1, lo2, hi2 = 10, int(.4*h), int(.5*h), int(.9*h)
            ch = 10 if N == 160 else 20
            e1, e2 = speed(hm, DX, lo1, hi1, ch), speed(hm, DX, lo2, hi2, ch)
            l2 = speed(hl, DX, lo2, hi2, ch)
            P("gamma=%.2f N=%4d T=%6.1f wall=%5.1fs dH=%.1e dnorm=%.1e asym=%.1e | "
              "early[%d,%d] v=%.4f (chunks %.4f..%.4f sd %.4f) | late[%d,%d] v=%.4f "
              "(chunks %.4f..%.4f sd %.4f) | light late v=%.4f | t(cell %d)=%.2f" % (
                  gamma, N, T, r.wall, r.energy_error(), r.norm_error(), asym,
                  lo1, hi1, e1[0], e1[2], e1[3], e1[1], lo2, hi2, e2[0], e2[2], e2[3], e2[1],
                  l2[0], hi2, hm[hi2]))
            table[(gamma, N)] = (hm[:71:10].copy(), hl[:71:10].copy())
            if N == 160:
                k = np.searchsorted(r.t, 240.)
                cells = h + np.arange(0, 51)
                P("   N=160 state at t=240: H - H(0) = %.2f, bath = %.2f; cells 0..50: |a| in "
                  "[%.3f, %.3f], excited pop in [%.3f, %.3f]" % (
                      r.H[k] - r.H[0], r.bath[k], abs(r.Y[k, 6, cells]).min(),
                      abs(r.Y[k, 6, cells]).max(), r.pop[k, cells].min(), r.pop[k, cells].max()))
            if N == sizes[-1]:
                keep[gamma] = r
            else:
                del r
    P("\nfirst matter crossing at cells 0,10,...,70 (compare across N: same until wrap)")
    for key, (hm, hl) in table.items():
        P("gamma=%.2f N=%4d matter" % key, " ".join("%7.2f" % x for x in hm))
    for key in ((0., 160), (.16, 160)):
        P("gamma=%.2f N=%4d light " % key, " ".join("%7.2f" % x for x in table[key][1]))
    hm = table[(.16, 160)][0]
    P("gamma=0.16 N=160 10-cell intervals from cell 10:", " ".join("%.3f" % x for x in np.diff(hm[1:7])))
    return keep


def section_transient(keep):
    P("\n== b'. conservative front: irregular slow mode and locked fast mode ==")
    r = keep[0.]
    h = r.N//2
    hm, _ = r.hits("matter")
    vfast = speed(hm, DX, int(.5*h), int(.9*h))[0]
    P("fast-mode speed (N=1280 late window) = %.4f; 'locked from cell c' = every 10-cell chunk "
      "speed from c to 0.9h within 0.003 of it" % vfast)
    P("N=1280 rtol=1e-10 I0=0.22: " + lock_text(hm, DX, vfast, int(.9*h)))
    r = Run(kick(1280, .22), DX, 1.02*640*DX/.58, 0., rtol=1e-12, dts=.5)
    hm, _ = r.hits("matter")
    P("N=1280 rtol=1e-12 I0=0.22 (wall %.0fs, dH=%.1e): " % (r.wall, r.energy_error())
      + lock_text(hm, DX, vfast, 576))
    for lo, hi in ((10, 100), (100, 200), (200, 300), (300, 400), (400, 500), (500, 576)):
        v = speed(hm, DX, lo, hi, 10)
        P("   cells [%d,%d]: v=%.4f (10-cell chunks %.4f..%.4f sd %.4f)" % (lo, hi, *v[:1], v[2], v[3], v[1]))
    del r
    P("ensemble, N=640, rtol=1e-9, I0 = 0.22 (1 + k 1e-9):")
    for k in range(5):
        r = Run(kick(640, .22*(1 + k*1e-9)), DX, 1.02*320*DX/.58, 0., rtol=1e-9)
        hm, _ = r.hits("matter")
        P("   k=%d: t(cell 10)=%.3f t(cell 60)=%.3f  " % (k, hm[10], hm[60]) + lock_text(hm, DX, vfast, 288))
        del r
    return vfast


# ---------------------------------------------------------------- section c
def section_wake(keep, well_energy, well_state, a_star):
    P("\n== c. front amplitude and wake, largest rings ==")
    for gamma, r in keep.items():
        N, c, h = r.N, r.N//2, r.N//2
        hm, _ = r.hits("matter")
        fk, fp, bm, it = parts(r.Y, DX)
        P("gamma=%.2f N=%d: bins of cells; peak = max over [hit, hit+15]; wake = time mean over "
          "[hit+40, hit+140]" % (gamma, N))
        P(" cells      peak|a| mean (min..max)   peak pop | field kin  field pot  bare    inter   total |"
          "  |u|^2  |v|^2  |w|^2 | <a> rms over cells, rms a")
        edges = np.linspace(10, .85*h, 8).astype(int)
        for lo, hi in zip(edges[:-1], edges[1:]):
            pk, pp, rows = [], [], []
            for cell in range(lo, hi):
                j = c + cell
                k0, k1 = np.searchsorted(r.t, [hm[cell], hm[cell] + 15])
                ka, kb = np.searchsorted(r.t, [hm[cell] + 40, hm[cell] + 140])
                if kb >= len(r.t):
                    continue
                pk.append(abs(r.Y[k0:k1, 6, j]).max())
                pp.append(r.pop[k0:k1, j].max())
                y = r.Y[ka:kb, :, j]
                rows.append([fk[ka:kb, j].mean(), fp[ka:kb, j].mean(), bm[ka:kb, j].mean(),
                             it[ka:kb, j].mean(), (y[:, 0]**2 + y[:, 3]**2).mean(),
                             (y[:, 1]**2 + y[:, 4]**2).mean(), (y[:, 2]**2 + y[:, 5]**2).mean(),
                             y[:, 6].mean(), (y[:, 6]**2).mean()])
            if not rows:
                continue
            q = np.mean(rows, 0)
            P(" %4d-%-4d  %.3f (%.3f..%.3f)       %.3f   | %6.3f    %6.3f   %6.3f  %6.3f  %6.3f | "
              "%.3f  %.3f  %.3f | %.3f  %.3f" % (
                  lo, hi, np.mean(pk), np.min(pk), np.max(pk), np.mean(pp), q[0], q[1], q[2], q[3],
                  q[:4].sum(), q[4], q[5], q[6], np.sqrt(np.mean(np.array(rows)[:, 7]**2)),
                  np.sqrt(q[8])))
        # energy bookkeeping per cell swept, between the times the front is at 0.2h and 0.8h
        ca, cb = int(.2*h), int(.8*h)
        ka, kb = np.searchsorted(r.t, [hm[ca], hm[cb]])
        swept = 2*(cb - ca)
        tot = [x.sum(-1) for x in (fk, fp, bm, it)]
        P(" per cell swept between cells %d and %d: field kinetic %+.3f, field potential %+.3f, "
          "bare matter %+.3f, interaction %+.3f, to bath %+.3f" % (
              ca, cb, *[(x[kb] - x[ka])/swept for x in tot], (r.bath[kb] - r.bath[ka])/swept))
        P(" field energy gained per cell swept = %.3f; matter+interaction lost per cell = %.3f; "
          "static well depth dx|V_*| = %.3f" % (
              (tot[0][kb] + tot[1][kb] - tot[0][ka] - tot[1][ka])/swept,
              -(tot[2][kb] + tot[3][kb] - tot[2][ka] - tot[3][ka])/swept, -well_energy))
        if gamma:
            cells = np.arange(10, int(.5*h)) + c
            y = r.Y[-1][:, cells]
            P(" damped wake at final time, cells 10..%d: |a| in [%.4f, %.4f] (a_* = %.4f), "
              "sign changes of a: %d, excited pop in [%.3f, %.3f], max|F| = %.2e" % (
                  int(.5*h), abs(y[6]).min(), abs(y[6]).max(), a_star,
                  np.sum(np.diff(np.sign(y[6])) != 0), r.pop[-1][cells].min(),
                  r.pop[-1][cells].max(), abs(y[7]).max()))
        # precursor: lower crossing levels
        P(" late-window speed by crossing level (cells %d..%d):" % (int(.5*h), int(.9*h)))
        for kind, levels in (("matter", (.01, .1, .3, .6, .9)), ("light", (1e-12, 1e-6, .04, 1., 3.))):
            out = []
            for lev in levels:
                hh, _ = r.hits(kind, lev)
                out.append("%g: %.4f" % (lev, speed(hh, DX, int(.5*h), int(.9*h))[0]))
            P("   %s  " % kind + "   ".join(out))


# ---------------------------------------------------------------- threshold
def ignites(impulse, gamma, N=96, T=300., cell=20):
    r = Run(kick(N, impulse), DX, T, gamma, rtol=1e-9)
    hm, _ = r.hits("matter")
    late = r.t > T - 50
    return np.isfinite(hm[cell]), np.isfinite(hm).sum(), abs(r.Y[:, 6]).max(), \
        r.pop.max(), abs(r.Y[late, 6]).max(), r.pop[late].max()


def section_threshold(barrier_energy):
    P("\n== c'. spark threshold (N=96, T=300, ignition = cell 20 crosses pop 0.3) ==")
    kin = .5*DX*(1 - 2/(DX*M)**2)
    P("H(0) = %.5f I0^2; rigorous no-ignition bound H(0) < dx V_bar gives I0 < %.4f" % (
        kin, np.sqrt(barrier_energy/kin)))
    for gamma in (0., .16):
        scan = np.round(np.arange(.04, .221, .02), 3)
        res = [ignites(x, gamma)[0] for x in scan]
        P("gamma=%.2f scan:" % gamma, " ".join("%.2f:%s" % (x, "Y" if y else "n") for x, y in zip(scan, res)))
        lo = scan[np.flatnonzero(~np.array(res))[-1]]
        hi = scan[np.flatnonzero(res)[0]]
        while (hi - lo)/hi > .005:
            mid = .5*(lo + hi)
            if ignites(mid, gamma)[0]:
                hi = mid
            else:
                lo = mid
        s = ignites(lo, gamma)
        P("gamma=%.2f threshold I0 in (%.4f, %.4f); H(0)/(dx V_bar) at threshold = %.2f" % (
            gamma, lo, hi, kin*hi*hi/barrier_energy))
        P("   just below (I0=%.4f): cells ever crossing pop 0.3: %d, max|a| = %.3f, max pop = %.3f; "
          "over t in [250,300]: max|a| = %.4f, max pop = %.4f" % (lo, s[1], s[2], s[3], s[4], s[5]))
        s = ignites(.035, gamma)
        P("   I0=0.035: max|a| = %.4f, max pop = %.4f, crossings %d" % (s[2], s[3], s[1]))


# ---------------------------------------------------------------- section e
def section_variants(a_star, well_state, vfast):
    P("\n== e. spark shape, tolerance, cell size ==")
    N, c = 320, 160
    x = np.arange(N) - c

    def gauss(amp, width):
        y = cold(N)
        y[7] = amp*np.exp(-.5*(x/width)**2)
        return y

    def displaced(a0):
        y = cold(N)
        y[6, c] = a0
        return y

    def nucleus(cells):
        y = cold(N)
        sel = abs(x) <= cells//2
        y[0, sel], y[1, sel], y[2, sel] = well_state[:, None]
        y[6, sel] = a_star
        return y

    def superposed():
        y = cold(N)
        y[0, c] = y[1, c] = np.sqrt(.5)
        return y

    shapes = (("F kick 0.22, one cell (reference)", kick(N, .22)),
              ("F kick 0.60, one cell", kick(N, .6)),
              ("F kick 2.00, one cell", kick(N, 2.)),
              ("Gaussian F kick, amp 0.15, sigma 3 cells", gauss(.15, 3.)),
              ("a displaced to 1.0, one cell", displaced(1.)),
              ("3 cells placed in the polarised well", nucleus(3)),
              ("one well in (u+v)/sqrt2, field zero", superposed()))
    P("N=320; late window cells [80,144]; speeds for matter level 0.3")
    for gamma in (0., .16):
        for name, y0 in shapes:
            r = Run(y0, DX, 590., gamma)
            hm, asym = r.hits("matter")
            v1, v2 = speed(hm, DX, 20, 64), speed(hm, DX, 80, 144)
            P("gamma=%.2f %-42s ignites=%s early v=%.4f late v=%.4f (chunks %.4f..%.4f) %s; "
              "max change of a from t=0: %.2e" % (
                  gamma, name, np.isfinite(hm[144]), v1[0], v2[0], v2[2], v2[3],
                  lock_text(hm, DX, vfast, 144) if gamma == 0 and np.isfinite(hm[144]) else "",
                  abs(r.Y[:, 6] - r.Y[0, 6]).max()))
    P("\ntolerance refinement, N=320, I0=0.22: hit times at cells 10, 60, 144 and late speed")
    for gamma in (0., .16):
        for rtol in (1e-8, 1e-10, 1e-12) if gamma == 0 else (1e-8, 1e-12):
            r = Run(kick(N, .22), DX, 590., gamma, rtol=rtol)
            hm, _ = r.hits("matter")
            P("gamma=%.2f rtol=%.0e nfev=%7d dH=%.1e: %.3f %.3f %.3f  v=%.4f  %s" % (
                gamma, rtol, r.nfev, r.energy_error(), hm[10], hm[60], hm[144],
                speed(hm, DX, 80, 144)[0], lock_text(hm, DX, vfast, 144) if gamma == 0 else ""))
    P("\ncell size (one well per cell, so dx is a model parameter, not a discretisation; "
      "beta_k > 0 needs dx > 2/M), I0=0.6, N=320")
    for dx in (2.05, 2.2, 2.4, 2.8):
        curv = M**2 - 2*e*e*d*d/(m*dx)
        well = minimize_scalar(lambda a: potential(a, dx), bounds=(.5, 3.), method="bounded")
        for gamma in (0., .16):
            r = Run(kick(N, .6), dx, 800., gamma)
            hm, _ = r.hits("matter")
            n = np.isfinite(hm[:145]).sum()
            v1, v2 = speed(hm, dx, 20, 64), speed(hm, dx, 80, 144)
            P("dx=%.2f V''(0)=%+.3f dx*V_*=%+.3f gamma=%.2f: cells crossed of 0..144 (one side) %3d, "
              "early v=%.4f late v=%.4f length/time = %.4f cells/time" % (
                  dx, curv, dx*well.fun, gamma, n, v1[0], v2[0], v2[0]/dx))
    P("\ndamping dependence, dx=2.1, I0=0.22, N=320, late window [80,144]")
    for gamma, I0 in ((.01, .22), (.04, .22), (.32, .22), (.32, 2.), (.64, .22), (.64, 2.), (2., 2.)):
        r = Run(kick(N, I0), DX, 700., gamma)
        hm, _ = r.hits("matter")
        v = speed(hm, DX, 80, 144)
        P("gamma=%.2f I0=%.2f: late v=%.4f (chunks %.4f..%.4f), cells crossed of 0..144: %d" % (
            gamma, I0, v[0], v[2], v[3], np.isfinite(hm[:145]).sum()))


def section_repository_integrator():
    """Cross-check only: the repository's Strang scheme under time-step refinement."""
    import os
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from orthogonal.quantum_and_ignition import (
        Mode, Ring, first_crossings, ladder_energy, ladder_evolution, ladder_spark)
    P("\n== f. the repository's Strang integrator, N=160, I0=0.22, t<=240, refined in dt ==")
    P("matter crossings at cells 0,10,...,60 and max |H(t)-H(0)|")
    ring, p = Ring.staggered(160, DX), Mode(m=m, M=M, e=e)
    for loss in (0., .16):
        for dt, every in ((.04, 5), (.02, 10), (.005, 40), (.00125, 160)):
            t, y = ladder_evolution(ring, p, ladder_spark(ring, .22), dt, int(round(240/dt)),
                                    sample_every=every, loss=loss)
            hit = first_crossings(t, abs(y[:, 1])**2 + abs(y[:, 2])**2, .3)[80::10][:7]
            E = np.array([ladder_energy(ring, p, x) for x in y[::10]])
            P("gamma=%.2f dt=%.5f: %s  max|dH| = %.4f" % (
                loss, dt, " ".join("%7.2f" % x for x in hit), abs(E - E[0]).max()))


if __name__ == "__main__":
    start = time.time()
    a_bar, barrier_energy, a_star, well_energy, well_state = section_static()
    section_linear()
    keep = section_sizes(well_energy)
    vfast = section_transient(keep)
    section_wake(keep, well_energy, well_state, a_star)
    del keep
    section_threshold(barrier_energy)
    section_variants(a_star, well_state, vfast)
    section_repository_integrator()
    P("\ntotal wall time %.0f s" % (time.time() - start))
