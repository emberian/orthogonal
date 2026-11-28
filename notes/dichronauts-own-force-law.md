# Can the world's own static field hold a *Dichronauts* solid together?

Wave 3. Space is $(x,y,u)$ with $g=g^{-1}=\operatorname{diag}(1,1,-1)$, $D(R)=R^Tg\,R$, $Q^*(k)=k^Tg^{-1}k$, and $L=\partial_x^2+\partial_y^2-\partial_u^2$. A static field obeys Egan's equation $L\varphi=4\pi\sigma\rho$ ($\sigma=+1$ is his gravity; $\sigma=-1$ is the other sign a second, charge-like field could have). A particle of mass $m$ moves by $m\,g\,\ddot X=-\partial U/\partial X$, so a mode $e^{i\omega t}$ has $\omega^2$ an eigenvalue of $G^{-1}H$ with $G$ the (indefinite) kinetic form and $H$ the Hessian of the energy. "Stable" means all $\omega^2$ real, non-negative and semisimple. Code: [greens_crystal.py](../dichronauts/greens_crystal.py), [greens_crystal_search.py](../dichronauts/greens_crystal_search.py), tests in [test_greens_crystal.py](../tests/test_greens_crystal.py), stored search output in [dichronauts/results/](../dichronauts/results/).

The question, from the review after wave one: Theorem 3.2 of [dichronauts-matter.md](dichronauts-matter.md) says a stress-free objective solid cannot be hyperbolic, and [dichronauts-crystal-and-arch.md](dichronauts-crystal-and-arch.md) §3 says prestress helps exactly when some null covector has $\ell^TS\ell>0$. Wave two chose such prestresses by hand. Does matter made from the field equation itself come out prestressed that way?

**Answer.** No, and the way it fails says what the solids have to be.

1. Point particles: impossible for a reason older than the lattice sum. Earnshaw's theorem survives the change of signature (§2).
2. A crystal on a rational lattice whose particles carry no orientation is elastically *isotropic* under any summation that respects the lattice: its stress is $p\,g^{-1}$, which is exactly zero on every null covector (§3).
3. For extended charges the static problem on a lattice has a pole wherever a reciprocal vector, or a phonon wavevector plus a reciprocal vector, is null. These poles are dense. Extensive matter exists only if every constituent's charge distribution has a Fourier transform that vanishes on the null cone (§4).
4. Such constituents are the "non-radiating sources" of wave theory: $\rho=L\gamma$ with $\gamma$ localized. They are neutral, they cannot be $SO(2,1)$-symmetric, and their mutual energy is a finite-range contact term $4\pi\sigma\int\gamma_a L\gamma_b$ with no cone tails. The frame-selecting overlap envelope that wave two had to assume is forced, and its form is derived (§5).
5. For Gaussian $\gamma$ everything is closed-form. Free-standing crystals exist (oblique lattices only) and every one found is unstable. Held at fixed cell, $\sigma=+1$ matter is stable in a window **if the grain cannot turn**, with a prestress that is *negative* on every null covector; when the clouds may rotate the same lattices fail in the long-wave limit, as the null-covector theorem predicts. $\sigma=-1$ matter has the "right" prestress everywhere and is stable nowhere (§6).

So the prestress criterion is a correct necessary condition that this matter never turns into a solid, and the only stable configurations found evade it by not being objective. What Egan's solids must be made of is in §7, and what is still open in [OPEN.md](../OPEN.md).

## 1. What Egan says, and the pair law

Egan's equation for the potential is $\partial_x^2\varphi+\partial_y^2\varphi-\partial_u^2\varphi=4\pi G\rho$ ([World, extra](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html#GRAVITY)). He does not give a point-particle law. On the main page he says that for point-like charged particles "any force that goes to infinity as the distance between two particles gets smaller will be singular on the entire cone for each particle", that one could "spread out the charge on each particle over a three-dimensional region", and that predicting atoms "would not be a trivial exercise" ([World](https://www.gregegan.net/DICHRONAUTS/01/World.html)). In the introduction he argues that particles far apart in coordinates but near each other's cones still interact, so matter at low density is "more like a liquid than a gas" ([Double Plus, Double Minus](https://www.gregegan.net/DICHRONAUTS/00/DPDM.html)).

The even, $SO(2,1)$-invariant solutions of $LE=\delta$ are (wave two, [crystal note](dichronauts-crystal-and-arch.md) §1)
$$
 E=-\frac{\mathbf 1_{D<0}}{4\pi\sqrt{-D}}+\beta\,\frac{\mathbf 1_{D>0}}{\sqrt{D}},\qquad
 \widehat E(k)=-\,\mathrm{p.v.}\frac1{Q^*(k)}+\beta'\,\delta(Q^*(k)).
$$
The first term is the half-retarded, half-advanced propagator of the $2{+}1$ wave operator with $u$ as its "time". The second is a solution of the homogeneous equation. The Fourier form follows from the transverse transform $-\sin(k|u|)/(2k)$ computed there, since $\int_{-\infty}^{\infty}-\frac{\sin(k|u|)}{2k}e^{-i\eta u}\,du=-\mathrm{p.v.}\,(k^2-\eta^2)^{-1}$. Nothing in the equation fixes $\beta$. Craig and Weinstein's paper has no sources in it; extending their constraint to a static source (our derivation, [reading notes](../reviews/wave3-independent-rederivations.md) §4) selects the principal value off the cone and is silent on $Q^*=0$, where the choices differ. The results below hold for every $\beta$ unless stated.

## 2. Point particles: Earnshaw's theorem survives

**Theorem 1.** Let $U=\sum_{i<j}q_iq_jV(X_i-X_j)$ where $V$ satisfies $LV=0$ at every separation that occurs (any $\beta$, any mixture of fields of this kind, any charges and masses). Then at every configuration $\operatorname{tr}(G^{-1}H)=0$. No equilibrium is stable, finite or periodic, whatever rule is used to sum the pairs.

*Proof.* The diagonal block of $H$ for particle $i$ is $\sum_{j\ne i}q_iq_j\,\partial^2V(X_i-X_j)$ and $G^{-1}$ acts on it as $m_i^{-1}g^{-1}$. Since $\operatorname{tr}(g^{-1}\partial^2V)=LV=0$, every block has zero trace. The $\omega^2$ sum to zero, so they are not all positive; all zero and semisimple would need $G^{-1}H=0$. Any summation rule for a lattice assigns to $H$ a limit of finite sums of pair Hessians, and the trace is linear. $\square$

This is Earnshaw's theorem with $\Delta$ replaced by $L$. It is stated because it removes the route proposed after wave one (a lattice of point masses under the Green's function) before any question of convergence: every restoring force has to come from something that does not solve the field equation. For $V=|D|^{-1/2}$ on either side of the cone, $6V'+4DV''=0$; for any other power the trace is $2p(2p-1)|D|^{-p-1}\operatorname{sign}D$. The test checks random eight-particle clusters for four choices of $(\alpha,\beta)$ and that the power $p=1$ gives a nonzero trace.

## 3. Rational crystals of structureless particles are isotropic

**Theorem 2.** Let $\Lambda$ be a lattice on which $D$ is a multiple of a rational quadratic form, with a rational basis of particles that carry no orientation. Let $\Gamma\subset SO^+(2,1)$ be the group of lattice automorphisms that fix the crystal. Any tensor attached to the crystal by a $\Gamma$-equivariant rule is $SO(2,1)$-invariant. In particular a stress is $S=p\,g^{-1}$ and a modulus tensor with the elastic symmetries is $\lambda\,g^{-1}\!\otimes g^{-1}+\mu\,(\text{the symmetrized }g^{-1}\!\otimes g^{-1})$.

*Proof.* $\Gamma$ has finite index in the integral orthogonal group of the form, which is a lattice in $SO(2,1)$ (Borel and Harish-Chandra), hence Zariski dense (Borel density; $SO(2,1)$ is simple and non-compact). Invariance of a tensor is a polynomial condition on the group element. $\square$

Consequences: $\ell^TS\ell=p\,\ell^Tg^{-1}\ell=0$ on every null covector, so the prestress criterion fails with equality; and the acoustic tensor is the isotropic one, whose squared speeds are $\mu Q^*(n)$ twice and $(\lambda+2\mu)Q^*(n)$, of both signs. The group that makes the invariant pair sums diverge (the Pell orbits of wave two) is the same group that forbids anisotropy. A crystal in this space is as symmetric as a glass unless its constituents carry a direction. `invariant_tensor_dimensions` checks the algebra on explicit integral generators for $x^2+y^2-u^2$ and for $x^2+y^2-3u^2$: one boost alone leaves $(2,5)$ independent invariants of rank two and four; a boost and a quarter turn leave $(1,2)$.

## 4. Extended charges: a pole on every resonance cone

Take rigid clouds of unit charge with form factor $F(k)$ on a Bravais lattice of cell volume $V$, with a uniform neutralizing background, and the static principal-value law.

**Theorem 3.** (i) A periodic density has a periodic static potential if and only if $\hat\rho(K)=0$ at every nonzero null reciprocal vector. (ii) The dynamical matrix is
$$
 gH(k)=-\frac{4\pi\sigma}{V}\Big[\sum_{K}\frac{g\,\kappa\kappa^T}{Q^*(\kappa)}|F(\kappa)|^2-\sum_{K\ne0}\frac{g\,KK^T}{Q^*(K)}|F(K)|^2\Big],\qquad\kappa=k+K .
$$
(iii) Near a wavevector where one $\kappa$ is null with $F(\kappa)\ne0$, two eigenvalues are $\pm\sqrt{c\,\beta_1/Q^*(\kappa)}\,(1+o(1))$, with $c=-4\pi\sigma|F|^2/V$ and $\beta_1=\kappa^TM_0\,g\kappa$ the rest of the matrix evaluated on the null polarization. On one side of the cone an $\omega^2$ goes to $-\infty$; on the other a complex pair does.

*Proof.* (i) is the Fredholm alternative mode by mode: $-Q^*(K)\hat\varphi(K)=4\pi\sigma\hat\rho(K)$. (ii) is the Hessian of $U(R)=-4\pi\sigma\int\frac{d^3k}{(2\pi)^3}|F|^2e^{ik\cdot R}/Q^*$ summed by Poisson's formula. (iii) Write the matrix as $M_0+(c/\varepsilon)ab^T$ with $a=g\kappa$, $b=\kappa$, $b^Ta=\varepsilon=Q^*(\kappa)$. Its characteristic equation is $1+(c/\varepsilon)\,b^T(M_0-z)^{-1}a=0$, and $b^T(M_0-z)^{-1}a=-\varepsilon/z-\beta_1/z^2-\dots$, so $z^2-cz-c\beta_1/\varepsilon+\dots=0$. $\square$

The $K=0$ term away from the cone is the plasma term: $g\kappa\kappa^T/Q^*$ is a projector, so one mode has $\omega^2=-4\pi\sigma/V$ at every wavelength (an oscillation for $\sigma=-1$, Jeans growth for gravity) and its polarization is $g k$, not $k$. Near the cone that projector has unbounded norm, and (iii) applies with $K=0$ as well: long waves in directions close to null are unstable at a rate that grows without bound as the direction approaches the cone.

The null cones centred on the reciprocal lattice are dense in $k$-space (a null line in a direction with rationally independent components is dense in the torus $\mathbb R^3/\Lambda^*$). So unless $F$ vanishes on the cone, every neighbourhood of every wavevector contains unbounded growth, and the energy as a function of strain has a dense set of poles. Running the static law on Gaussian charges on the lattice $3\,\mathrm{diag}(1,1,\sqrt3)$, which has no null reciprocal vector, and approaching the cone of $K=(2\pi/3,0,0)$:

| $Q^*(\kappa)$ | $\min\operatorname{Re}\omega^2$ | $\max|\operatorname{Im}\omega^2|$ |
|---:|---:|---:|
| $+10^{-4}$ | $-74.6$ | $0$ |
| $-10^{-4}$ | $-0.84$ | $73.8$ |
| $+10^{-6}$ | $-738.7$ | $0$ |
| $-10^{-6}$ | $-0.84$ | $737.9$ |

The fitted exponent is $-0.498$ against the lemma's $-1/2$.

*Scope.* This is the instantaneous static law, which is what a pair potential means. With the field's own dynamics in $t$ the denominator becomes $Q^*(\kappa)-\omega^2$: the pole turns into a coupling with a field mode of frequency $\omega^2=Q^*(\kappa)$, finite on the spacelike side, and on the dark-cone side into the sector that Craig and Weinstein's constraint removes from the free field. That coupled problem has not been solved here. The static statement (i) is exact as it stands: a periodic crystal whose charge density has a component on a null reciprocal vector has no static field at all, and one that is close has a field that grows with the size of the body. That is Egan's binding "along the cone", and it is not extensive.

## 5. Atoms are non-radiating sources

**Theorem 4.** Let $\gamma$ be a Schwartz function and $\rho=L\gamma$. Then $\hat\rho$ vanishes on the null cone, the symmetric potential of $\rho$ is $4\pi\sigma\gamma$ (as localized as $\gamma$, with no cone singularity), and two such clouds interact by
$$
 U_{ab}=4\pi\sigma\int\gamma_a\,L\gamma_b\,d^3x ,
$$
which vanishes when their supports are disjoint. Conversely a compactly supported $\rho$ with $\hat\rho=0$ on the real null cone is $L\gamma$ with $\gamma$ compactly supported. Such a $\rho$ has zero total charge. No nonzero integrable $\gamma$ is $SO(2,1)$-invariant.

*Proof.* $\hat\rho=-Q^*\hat\gamma$. $E*L\gamma=\gamma$ for the symmetric $E$, and $\beta D_+^{-1/2}*L\gamma=0$. The converse is division of an entire function of exponential type by the irreducible polynomial $Q^*$, on whose complex zero set it vanishes because the real cone is Zariski dense in it; the quotient satisfies the same Paley–Wiener bounds (the classical theorem on non-radiating sources). $\hat\rho(0)=0$ by continuity. An invariant function is constant on the hyperboloids $D=\text{const}$, each of infinite area. $\square$

With §4 this is the selection rule: extensive static matter is made of neutral clouds $\rho=L\gamma$. In our universe a spherically symmetric neutral atom has no outside field by Gauss's law. Here no bounded object can have the symmetry, so the property has to be built into the charge distribution, and the object necessarily carries a frame: a positive-definite shape. This is Egan's grain, as a property of one atom. The mutual energy depends on the invariant interval *and* on that frame, and has finite range, which is the "rest-frame overlap envelope" assumed in wave two.

For Gaussians $\gamma=w\,n_A$ (unit Gaussian of covariance $A$), with $\Sigma=A_a+A_b$, $p=\Sigma^{-1}R$ and $c=4\pi\sigma w^2$,
$$
 U_{ab}(R)=c\,n_\Sigma(R)\,\big[p^Tg^{-1}p-\operatorname{tr}(g^{-1}\Sigma^{-1})\big].
$$
A test compares this with direct quadrature of $\int\gamma_aL\gamma_b$ (and checks that the Euclidean Laplacian gives a different number).

## 6. The Gaussian crystal

Clouds of covariance $A$ sit on a Bravais lattice with cell matrix $h$; all carry the same orientation. A cloud may translate ($\xi$) and rotate rigidly in $SO(2,1)$ ($\theta$), with its unit mass distributed like $\gamma$, so the kinetic form on rotations is $\frac12\operatorname{tr}(\Omega^Tg\,\Omega A)$, also indefinite. Results are quoted for $c=+1$; for $\sigma=-1$ every energy, stress and $\omega^2$ changes sign.

**Energy.** By Poisson summation $E(h)=-\frac{c}{2V}\sum_{K\ne0}Q^*(K)e^{-K^TAK}$ plus a constant. For an axis-aligned orthorhombic cell this factorizes. With $p(z)=\sum_me^{-m^2z}$, $\psi=-d\log p/d\log z$, $z_i=L_i^2/4a_i$ and $F_i=p(z_i)/\sqrt{4\pi a_i}$,
$$
 2E/c=F_xF_yF_u\Big[\frac{\psi_x-\tfrac12}{a_x}+\frac{\psi_y-\tfrac12}{a_y}-\frac{\psi_u-\tfrac12}{a_u}\Big].
$$

**Proposition 5 (no aligned tetragonal equilibrium).** For $a_x=a_y$ and $L_x=L_y=L$, $\partial E/\partial L<0$ for $c>0$ at every $(L,L_u)$.

*Proof.* $2E/c=G\,\partial_aF_\perp-F_\perp\partial_bG$ with $F_\perp=p(z)^2/4\pi a$, $G=p(z_u)/\sqrt{4\pi b}$. $F_\perp$ decreases in $L$ and $\partial_bG\le0$, so the second term decreases. $\partial_aF_\perp=-(4\pi a^2)^{-1}p^2(1-2\psi)$, and $p^2(1-2\psi)$ increases in $z$: its derivative is $2p^2[-\psi'-\psi(1-2\psi)/z]$, positive at both ends from the two theta-function expansions ($\psi\simeq\frac12-\frac{2\pi^2}{z}e^{-\pi^2/z}$ for $z\lesssim5$, $\psi\simeq2ze^{-z}$ for $z\gtrsim2$) and checked on a grid of 500 points across $0.02\le z\le80$ in the tests. $\square$

So in this family $S_{xx}=S_{yy}<0$ always. Over 845 tetragonal lattices and five cloud shapes $b=a_u/a_x\in\{0.3,0.6,2,4,8\}$, the value of the stress on the null covectors, $S_{xx}+S_{uu}$, is negative on all 845. **$\sigma=+1$ matter has $\ell^TS\ell<0$ on every null covector; $\sigma=-1$ matter has $\ell^TS\ell>0$ on every null covector.**

**Free-standing crystals.** A lattice is free when the full $3\times3$ derivative $\tau=\partial W/\partial F$ vanishes: zero stress and zero torque on the grain. Solving $\tau=0$ from random oblique cells:

| cloud $A$ | random starts | distinct free lattices | stable, frozen grain ($c>0$ / $c<0$) | stable, rotating grain ($c>0$ / $c<0$) |
|---|---:|---:|---:|---:|
| diag(1, 1, 0.3) | 400 | 3 | 0 / 0 | 0 / 0 |
| diag(1, 1, 0.6) | 400 | 8 | 0 / 0 | 0 / 0 |
| diag(1, 1, 1.8) | 400 | 9 | 0 / 0 | 0 / 0 |
| diag(1, 1, 4) | 400 | 9 | 0 / 0 | 0 / 0 |
| diag(1, 0.5, 1.6) | 400 | 3 | 0 / 0 | 0 / 0 |
| diag(1, 2, 0.5) | 400 | 7 | 0 / 0 | 0 / 0 |
| diag(1, 0.4, 2.5) | 400 | 1 | 0 / 0 | 0 / 0 |
| diag(1, 0.7, 0.2) | 400 | 3 | 0 / 0 | 0 / 0 |
| diag(1, 1.5, 3) | 400 | 4 | 0 / 0 | 0 / 0 |
| diag(1, 0.3, 0.6) | 400 | 5 | 0 / 0 | 0 / 0 |

Residuals $|\tau|$ are at most $4\times10^{-10}$ of the sum of the absolute values of the terms, so these are genuine equilibria: 52 distinct free-standing lattices. Every one has $\omega^2$ of both signs (or complex) over 60 sampled zone points, with the grain frozen and with the grain free. The starts are random, so this is a sample of the equilibria and not a classification (an earlier run of the same search with a different draw order found 47).

**Held crystals.** At fixed tetragonal cell (forces and torques vanish by symmetry):

| $b$ | lattices | frozen grain stable, $c>0$ | frozen grain stable, $c<0$ | rotating grain stable, either sign |
|---:|---:|---:|---:|---:|
| 0.3 | 169 | 2 | 0 | 0 |
| 0.6 | 169 | 6 | 0 | 0 |
| 2 | 169 | 11 | 0 | 0 |
| 4 | 169 | 28 | 0 | 0 |
| 8 | 169 | 34 | 0 | 0 |

"Stable" is tested on 80 random zone points and 40 near $k=0$. Example, $b=4$, $L=6.55$, $L_u=5.60$, $c=+1$: $S=\operatorname{diag}(-2.5\times10^{-7},-2.5\times10^{-7},-2.9\times10^{-5})$; frozen grain, $\omega^2\in[1.4\times10^{-8},7.5\times10^{-3}]$ over the zone and long-wave squared speeds in $[2.4\times10^{-6},6.0\times10^{-2}]$; rotating grain, $\min\operatorname{Re}\omega^2=-7.7\times10^{-5}$.

On all 81 frozen-stable lattices the long-wave tangent with the grain relaxed (the static Schur complement in $\theta$) has a non-positive or complex branch in at least 170 of 200 sampled directions. This is the necessity half of the null-covector criterion acting on a system it was not built for: with the grain eliminated the energy is objective, its prestress is non-positive on the null cone, so no hyperbolic tangent exists. The frozen-grain crystal is stable because a fixed grain makes the energy non-objective, which is outside the hypotheses of Theorem 3.2 and of the criterion.

**What this says about the criterion.** In this matter the sign of the coupling decides everything and the two tests disagree. $\sigma=-1$: the prestress is positive on the whole null cone at every density, and not one lattice is stable in any sense tested. $\sigma=+1$: the prestress has the wrong sign, the objective theory fails as predicted, and the only stable solids are compressed ones whose grain is not allowed to turn. The criterion is necessary for objective simple materials. It is far from sufficient, and nature's sign for it here comes with moduli of the wrong sign.

## 7. What Egan's solids must then be made of

Collecting what is proved and what is computed:

- **Not point particles** and not any arrangement held by massless static fields alone (Theorem 1).
- **Not structureless particles on a rational lattice** (Theorem 2): the grain has to live in the constituents.
- **Neutral, non-radiating constituents** $\rho=L\gamma$ for anything extensive (Theorems 3 and 4). Anything else binds along cones, non-extensively, and under the static law is violently unstable. That non-extensive binding is what Egan describes for his liquid.
- **A grain that cannot follow the deformation.** With gapped, freely turning constituents the long-wave theory is objective, and then a free body ($S=0$) is excluded by Theorem 3.2 and a loaded one needs $\ell^TS\ell>0$, which Gaussian $\sigma=+1$ matter never has. The one stable solid found is compressed and has its grain pinned from outside. Egan's own picture, grains of sand "blocked by all the grains around them", is a pinned grain at the scale of sand. At the scale of atoms the computation says the pinning cannot come from the same contact energy: the libration is gapped and relaxes.
- **Load.** No free-standing Gaussian crystal is stable. The stable ones are held against a stress that is negative in every direction (they push outward).

What is not settled: other cloud shapes; a second species; whether a self-equilibrated residual stress with $\ell^TS\ell>0$ at every point can exist in a finite free body ($\int S\,dV=0$ forces it to change sign for each fixed $\ell$); the free surface of the frozen-grain solid; and the field's dynamics in $t$ in place of the static law. These are in [OPEN.md](../OPEN.md).
