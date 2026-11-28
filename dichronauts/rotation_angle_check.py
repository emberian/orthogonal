"""Independent check of the critical angle for a body rotated in the (u, t) plane.

A rest-frame acoustic pencil  P(sigma, xi) = det(-sigma^2 I + Q(xi)),  Q(xi) symmetric positive
definite and quadratic in the rest covector xi = (xi_x, xi_y, xi_3), is strictly hyperbolic in rest
time.  Rotating the body by theta mixes rest time with the third rest axis (both are time-like in
(+,+,-,-), so the mixing is a Euclidean rotation):
    sigma = cos(theta) omega - sin(theta) k_u,     xi_3 = cos(theta) k_u + sin(theta) omega.
Claim tested: lab time is hyperbolic (six real omega for every real k) exactly when
tan(theta) < 1/c_*, c_*^2 = largest eigenvalue of Q(e_3).  This is the statement that the covector
dt lies in the hyperbolicity cone of P; nothing here uses the derivation in the notes.

Run:  python3 dichronauts/rotation_angle_check.py
"""
import numpy as np


def random_pencil(rng):
    # Q(xi)_{ij} = sum_ab xi_a xi_b C[a][b]_{ij}, built as a sum of squares so that Q(xi) > 0
    mats = rng.normal(size=(4, 3, 3, 3))          # 4 terms, each a 3x3 matrix-valued linear form in xi
    def Q(xi):
        out = 0.05 * np.dot(xi, xi) * np.eye(3)
        for m in mats:
            B = np.einsum("a,aij->ij", xi, m)
            out = out + B @ B.T
        return out
    return Q


def lab_frequencies(Q, theta, k):
    c, s = np.cos(theta), np.sin(theta)
    def P(w):
        sigma = c * w - s * k[2]
        xi = np.array([k[0], k[1], c * k[2] + s * w])
        return np.linalg.det(-sigma ** 2 * np.eye(3) + Q(xi))
    nodes = np.cos(np.pi * (np.arange(7) + 0.5) / 7) * 6.0
    coeffs = np.polyfit(nodes, [P(w) for w in nodes], 6)
    return np.roots(coeffs)


def main():
    rng = np.random.default_rng(2)
    for trial in range(4):
        Q = random_pencil(rng)
        cstar = np.sqrt(np.linalg.eigvalsh(Q(np.array([0, 0, 1.0]))).max())
        theta_star = np.arctan(1 / cstar)
        ks = rng.normal(size=(600, 3))
        ks /= np.linalg.norm(ks, axis=1)[:, None]
        report = []
        for frac in (0.5, 0.9, 0.99, 1.01, 1.1, 1.5):
            theta = min(frac * theta_star, np.pi / 2)
            worst = max(np.abs(lab_frequencies(Q, theta, k).imag).max() for k in ks)
            axial = np.abs(lab_frequencies(Q, theta, np.array([0, 0, 1.0])).imag).max()
            report.append(f"{frac:4.2f}: max|Im omega| {worst:8.2e} (axial {axial:7.1e})")
        print(f"pencil {trial}: c_* = {cstar:.4f}, theta_* = arctan(1/c_*) = {theta_star:.4f} rad")
        for line in report:
            print("   theta/theta_* =", line)


if __name__ == "__main__":
    main()
