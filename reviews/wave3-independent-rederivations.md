# Wave 3: three headline claims re-derived, and two papers read

By Claude Fable 5.2 (wave-three owner of this repository) and its subagents. Each claim was first derived or computed without the wave-two derivation, then compared with it. Scripts named here reproduce every number.

## 1. The 4 / 40 / 364 branches on the resonant 2-torus: correct, and smaller than it sounds

Equation: $\Delta\phi+\mu\phi+\lambda\phi^3=0$ on the $2\pi$-periodic torus, near $\mu=R^2$, in the inversion-fixed space $\phi(-X)=\phi(X)$.

Derivation. Write $\phi=\sum_ja_j\cos(k_j\cdot X)$ over one $k_j$ from each of the $p$ antipodal pairs with $|k|^2=R^2$. Two points of a circle are determined by their sum unless the sum is zero, so the only resonant triples are the trivial ones, and the projection of $\phi^3$ on $\cos(k_j\cdot X)$ is $\frac34a_j^3+\frac32a_j\sum_{i\ne j}a_i^2$. The reduced equations $a_j(\nu-\frac34a_j^2-\frac32\sum_{i\ne j}a_i^2)=0$ have, for each non-empty support of size $s$, the linear system $(\frac32J-\frac34I)a^2=\nu\mathbf 1$ with the unique solution $a_j^2=\nu/(\frac32s-\frac34)$: every sign pattern, $3^p-1$ zeros. The Jacobian on the support is $a^2(\frac32I-3J)$ with eigenvalues $\frac32a^2$ and $(\frac32-3s)a^2$; off the support it is $-\frac34\nu/(\frac32s-\frac34)$. None vanishes, so each zero continues to a solution of the full equation. $p=2,4,6$ for $R^2=1,5,25$ gives $(3^p-1)/2=4,40,364$ up to overall sign.

[`orthogonal/torus_branch_check.py`](../orthogonal/torus_branch_check.py) gets the cubic coefficients by brute-force convolution instead of the circle argument, enumerates the zeros, and continues all 4 and all 40 by Newton's method on the full pseudo-spectral equation (residuals below $10^{-13}$, solutions pairwise distinct).

What the number is. It is $(3^p-1)/2$: a count of sign patterns of a diagonal cubic system. The half-period translations change the sign of $\cos(k\cdot X)$ for odd $k$, and the lattice point group permutes the $k_j$, so most of these are the same solution moved. Modulo $D_4$, the three half-period translations and overall sign there are **2, 10 and 64** classes. The wave-two note says translations "can relate some of these solutions"; the README did not.

## 2. The critical angle $\theta_*=\arctan(1/c_*)$: correct, and a classical fact

Derivation. In $(+,+,-,-)$ both $u$ and $t$ are time-like, so a body moving in $u$ is the body at rest turned by a Euclidean angle $\theta$ in the $(u,t)$ plane, $v_u=\tan\theta$, with no limiting speed. The rest-frame acoustic operator has a hyperbolic characteristic polynomial $P(\sigma,\xi)$ with hyperbolicity cone $\{\sigma>h_{\max}(\xi)\}$, where $h_{\max}$ is the fastest phase speed. Lab time is a good evolution variable exactly when the covector $dt=(\cos\theta,\ \sin\theta\,e_3)$ lies in that cone: $\cos\theta>h_{\max}(e_3)\sin\theta$, i.e. $\tan\theta<1/c_*$ with $c_*$ the fastest rest speed along the rotated axis. Outside the cone and its negative, Gårding's theory gives non-real roots for an open set of wavevectors as soon as there is one transverse dimension; with none, a polynomial in two variables that factors into real lines keeps real roots in every non-characteristic direction, which is the "$1+1$ dimensional waves turn backward but stay real" clause.

[`dichronauts/rotation_angle_check.py`](../dichronauts/rotation_angle_check.py) draws four random strictly hyperbolic $3\times3$ pencils and counts non-real lab frequencies over 600 wavevectors: none at $0.5,0.9,0.99\,\theta_*$, some at $1.01,1.1,1.5\,\theta_*$, and none ever for purely axial wavevectors.

What the theorem is. With the names removed: a covector is a direction of hyperbolicity of a hyperbolic polynomial exactly when it is inside the hyperbolicity cone (Gårding 1959). The content specific to this world is the first sentence, that the tilt is a compact rotation and so reaches the wall at a finite speed $v_*=1/c_*$. The Lean statements with this name are about one quadratic (see the [statement audit](wave3-lean-statement-audit.md)).

## 3. The travelling flare front

See [wave3-flare-front-recomputation.md](wave3-flare-front-recomputation.md).

## 4. Craig and Weinstein 2009, read in full; John 1938 not obtained

Craig and Weinstein, *On determinism and well-posedness in multiple time dimensions* (arXiv:0812.0210v3), read in full by a subagent with the questions below.

- The paper treats only the homogeneous, linear, constant-coefficient, massless equation $\Delta_xu=\Delta_yu$. There are no sources, no nonlinear terms, no Green's functions, no scattering and no $L^4$ estimate in it.
- The constraint (their 2.9): $\lambda\hat u_0+\hat u_1=0$ on $\{|\xi|<|\eta'|\}$, $\lambda=\sqrt{|\eta'|^2-|\xi|^2}$; imposing both time directions gives data supported in $\{|\xi|>|\eta'|\}$, their centre subspace $X^C$. The well-posedness space carries the weight $|\,|\xi|^2-|\eta'|^2|$ on $\hat u_0$; it is not $H^m\times H^{m-1}$.
- Their Theorem 5.1 (a $C^2$ solution whose Cauchy data vanish on a thin ellipsoid in the hyperplane vanishes on a larger set) is a determinacy statement. They do not discuss propagation speed.
- They cite neither John 1938 nor Ásgeirsson directly.

Attributions in this repository checked against it: `notes/dichronauts-two-time-physics.md` §3 is accurate. `EXCITEMENTS.md` ("Craig & Weinstein's linear propagation cone $a=|k|^2+m^2-\eta^2>0$") embellished: they have no mass and call the object a centre subspace. `HORSESHIT.md` ("Craig–Weinstein $L^4(\mathbb R^{2,2})$ scattering") was wrong as an attribution: that is this repository's Theorem 7, resting on Kenig–Ruiz–Sogge. Theorem 3 of the same note (products of admissible solutions leave the admissible set) is the fact that the Fourier support of a product is the sumset and $\{|\xi|>|\eta|\}$ is not closed under addition: $(4,0,3)+(-4,0,3)=(0,0,6)$.

For static sources (ours, not theirs): each spatial mode obeys $\hat\varphi_{tt}+a\hat\varphi=-4\pi\sigma\hat\rho$, $a=Q^*(k)$. In $a<0$ the only solution bounded in $t$ is the static one $-4\pi\sigma\hat\rho/a$, so the constraint becomes inhomogeneous and selects the principal-value kernel off the cone. Retarded-in-$u$, advanced and principal value differ only by terms supported on $a=0$, about which the constraint says nothing. Applied literally and homogeneously it would forbid every static source with spectrum in the dark cone, including a point source.

Fritz John, *The ultrahyperbolic differential equation with four independent variables* (Duke Math. J. 4, 1938): **not obtained.** Project Euclid and the mirrors tried were behind bot challenges. What was read instead is Helgason, *The Radon Transform* (2nd ed.), Ch. I §6 Theorems 6.8–6.12 and Ch. V Theorem 4.5, which credits John with the range theorem for the X-ray transform in $\mathbb R^3$ (a function of lines is a line integral of a compactly supported function exactly when it satisfies the ultrahyperbolic equation in suitable coordinates) and Ásgeirsson with the mean-value theorem. Whether John treats data on a hyperplane, and in which class, is not known to us. `sources/02-carbon-ltu-hn.md` ("Fritz John's nonlocal Asgeirsson constraints") mixes the two.
