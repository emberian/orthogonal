# Resonant universes and local arrows on a periodic time axis

A compact Euclidean field can carry energy out of a region while its slice participation entropy increases. There are sourceless nonlinear examples. On the simplest square branch this lasts a quarter of a time circle, and energy keeps flowing outward for another quarter after the entropy starts decreasing. On Egan's four-torus there are examples involving all 1,872 shell modes. The thermodynamic interpretation depends on what a detector counts. In particular the free canonical energy in **every spatial Fourier mode** is constant, even during coherent focusing.

Use Haar probability measure, angles of period $2\pi$, Fourier waves $e^{ik\cdot X}$, time last, and $\Delta e_k=-|k|^2e_k$. Egan's unit-length coordinates are $X/(2\pi)$, so $R^2=90$ corresponds to $\omega_m^2=4\pi^2\,90$ in those coordinates. His sourced scalar equation has $-H$ on the right in his source convention. His photon is a transverse vector. Here the real scalar cubic is a specified interaction, and the spinor is classical and commuting. A fixed transverse polarization perpendicular to a roll also gives a vector roll for a componentwise Helmholtz equation with isotropic $|A|^2A$ interaction. General scalar superpositions carry no automatic vector constraint. [Compact boundary conditions and the 1,872 modes](https://www.gregegan.net/ORTHOGONAL/04/EMExtra.html#FTORSP) · [Cauchy data](https://www.gregegan.net/ORTHOGONAL/04/EMExtra.html#TCD) · [Free scalar quantisation](https://www.gregegan.net/ORTHOGONAL/07/QMExtra.html#CQS)

## 1. What the scalar reduction actually eliminates

Write $L=\Delta+R^2$, $\delta=\mu-R^2$, $P=1_{\{|k|^2=R^2\}}$, $Q=1-P$. Let $G_\mu=(L+\delta)^{-1}Q$, and write $\phi=u+w$ with $Pu=u$, $Qw=w$. The two **exact continuum equations** are
$$
 w=G_\mu[H-\lambda(u+w)^3],\qquad
 0=\delta u+P[\lambda(u+w)^3-H].
$$

**Local range theorem.** In the Fourier algebra with norm $\|v\|_s=\sum_k(1+|k|)^s|\hat v_k|$, $s\ge0$, put $g=\min_{k\notin K}|\mu-|k|^2|>0$. On $\|w\|_s\le b$ the range map sends the ball into itself if $\|QH\|_s+|\lambda|(\|u\|_s+b)^3\le gb$. Its Lipschitz constant is at most $3|\lambda|(\|u\|_s+b)^2/g$. These follow directly from the multiplier bound and submultiplicativity. For small data there is a unique analytic $w$, of size $O((\|QH\|_s+|\lambda|\|u\|_s^3)/g)$. Smoothness for smooth data follows by elliptic bootstrapping. One can equivalently use the algebra $H^s$, $s>d/2$, with its product constant. The kernel equation is the gradient of the original energy restricted to this graph, since its range derivative vanishes there. For $H=0$ and $\delta=O(\|u\|^2)$ it is
$$
 \delta u+\lambda P u^3-3\lambda^2 P[u^2G_{R^2}u^3]+O(\|u\|^7)=0 .
$$
The shell energy through degree four is $\mathcal J=\delta\|u\|_2^2/2+\lambda\int u^4/4$. The degree-six correction is $-\lambda^2\langle Qu^3,G_{R^2}u^3\rangle/2$. For $u=a\cos(k\cdot X)$ one gets $w=\lambda a^3\cos(3k\cdot X)/(32R^2)+O(a^5)$ and the fundamental cosine equation gains $3\lambda^2a^5/(128R^2)$. Dropping $w$ changes the equation even on a roll.

At exact resonance the compatibility condition is $PH=\lambda P\phi^3$. For zero source and fixed $\lambda\ne0$, taking the inner product with $u$ gives $0=\lambda\int u^4+O(\|u\|^6)$, impossible for sufficiently small nonzero solutions by finite dimensionality and $\int u^4\ge\|u\|_2^4$. Small sourceless branches move to the side $\delta\lambda<0$. At $\lambda=0$, Egan's $PH=0$ and undetermined homogeneous amplitudes are recovered. With a resonant drive a nonlinear solution can instead have $PH\ne0$.

**Dealiasing.** For Fourier cutoff $B$ in every coordinate, a cubic can reach $3B$. To keep outputs through $C$ a periodic product grid needs $N>3B+C$ in every coordinate. For $C=B$ this is approximately twice the trial length. On a $3/2$-padded grid a third harmonic can wrap back into the trial box. Successive quadratic products work only if their intermediate support is retained. The full sourced $T^2$ corrector uses Hermitian Fourier coefficients, real nodal Newton variables, and retains its kernel equations even at exact resonance. The code uses odd centered Fourier boxes for general phases and DCT-I for independent coordinate reflections. Its range iterations solve the truncated range equation. Its quintic calculation separately retains the **entire** $3B$ cube, including the part beyond the Galerkin cutoff. To project $u^2w_3$ back onto $B$ takes a periodic length greater than $6B$. These are exact polynomial convolutions up to floating-point roundoff. Finite grids still leave an infinite-dimensional truncation error for the full solution. [Fourier algebra and solvers](../orthogonal/resonant_torus.py)

## 2. Circle geometry, multiplicity and phase locking

Choose one $k_j$ from each of the $p=|K|/2$ antipodal pairs of a nonzero planar shell, and write $u=\sum_j(z_j e_{k_j}+\bar z_j e_{-k_j})$. Four points on a circle with $k_1+k_2=k_3+k_4$ give two chords with the same midpoint. A noncentral midpoint fixes the chord uniquely, since the chord is perpendicular to its radius. At the center both chords are diameters. Counting these possibilities gives
$$
 (Pu^3)_{k_j}=3 z_j\bigl(2\sum_i |z_i|^2-|z_j|^2\bigr),\qquad
 \int u^4=6\sum_j|z_j|^4+24\sum_{i<j}|z_i|^2|z_j|^2.
$$
Thus the cubic critical directions are precisely the nonempty supports with equal active moduli and arbitrary phases. A single complex exponential has constant modulus and solves the complex $|\phi|^2\phi$ equation with $\delta=-\lambda|a|^2$. For the literal $\phi^3$ it generates $3k$. Every pattern made of these integer frequencies has a period lattice. Eight and twelve free modes give multi-directional periodic patterns.

**Exact local classification with a center of inversion fixed.** Set $\delta=-\lambda a^2$, $a>0$, $u=a v$. Choose any $s$ pairs and put $v_{k_j}=\pm(6s-3)^{-1/2}$ on them, zero elsewhere. Every such choice gives a smooth continuum branch in the real inversion-fixed space $\phi(-X)=\phi(X)$. These exhaust the nonzero small solutions in this space at fixed sufficiently small detuning. On the active coordinates the scaled Jacobian of $Pv^3-v$ is $12zz^T-6r^2 I$, $r^2=(6s-3)^{-1}$. Its radial eigenvalue is 2, its remaining active eigenvalues are $-6r^2$, and each missing coordinate has eigenvalue $3r^2$. The implicit function theorem applies after the range reduction, including for $s=1,p$. Equivariance makes the fixed-space zero a zero of the original equation. Conversely, taking a scalar product bounds $\|u\|/a$ above and below on small nonzero branches. Compactness then gives a limiting cubic root, and local uniqueness exhausts its neighborhood.

| $R^2$ | Pairs | Lattice orbits | Inversion-fixed branches modulo overall sign |
|---:|---:|---|---:|
| 1 | 2 | axes | 4 |
| 5 | 4 | $(1,2)$ | 40 |
| 25 | 6 | $(0,5)$ and $(3,4)$ | 364 |

At fixed sufficiently small detuning, the last column is $(3^p-1)/2$. The fixed origin and axes matter to this count. Translations and lattice rotations can relate some of these solutions. It includes a roll in any one direction, two-direction squares or rhombi, and full-support patterns. In $\mathrm{Fix}(D_4)$ at 25 there are exactly four locally, modulo sign. Their leading amplitudes give the axial square, the oblique orbit, and both relative signs of the mixed branch. Inactive amplitudes can acquire higher-order corrections. A continuous orbit of translated rolls already precludes assigning a physically inequivalent solution to every point of a critical sphere.

**An obstruction even after quotienting translations.** At 5 take $k_j=(1,2),(1,-2),(2,1),(2,-1)$, $|z_j|=1$, $z_j=e^{i\theta_j}$. The phase-dependent part of $\langle Qu^3,G_5u^3\rangle$ is exactly
$$
 \tfrac{36}{5}\{\cos(2\theta_1+2\theta_2-\theta_3-\theta_4)
 +\cos(\theta_1-\theta_2-2\theta_3+2\theta_4)\}.
$$
One way to verify the coefficient is to form the eight signed directions, accumulate the $8^3$ ordered triples at $q$, then sum $|(u^3)_q|^2/(5-|q|^2)$ off shell. For the first harmonic the multiset is $[k_1,k_1,k_2,k_2,-k_3,-k_4]$. For each split into two triples of multiplicities $m_j,s_j-m_j$, add $(3!)^2/\prod_j[m_j!(s_j-m_j)!]$ divided by $5-|\sum m_j k_j^{\rm signed}|^2$, omitting shell triples. This gives $18/5$ for each exponential. The other relation and its negative follow by lattice symmetry. The only nonzero phase exponents of length at most six with even total degree are these four, as the same finite sum checks. For instance $(\pi/2,0,0,0)$ has a nonzero phase gradient and cannot be the limiting direction of a branch. The quartic has identically zero phase derivative for *all* moduli, so a small radial correction cannot cancel this leading phase force.

For full support at 5, quotienting translations leaves precisely the two phase angles displayed. The integer relation matrix has rank two and coprime maximal minors (including 3 and 4), hence its torus kernel is connected and equals the translation torus. Each angle must be $0$ or $\pi$. To lift these four locks, solve the nonsingular amplitude rows first, divide the remaining phase gradient by its leading nonzero power of $a$, and use the nonsingular diagonal cosine Hessian in the quotient. This gives four full-support branches before quotienting lattice isometries. Degenerate critical manifolds require this extra equation.

**Global rolls.** Put $\theta=k\cdot X$, $s=2K(p)/\pi$, $0\le p<1$, with $K$ the complete elliptic integral. For $\lambda>0$ the field $A\operatorname{cn}(s\theta\mid p)$ has $\mu=R^2s^2(1-2p)$ and $\lambda A^2=2pR^2s^2$. For $\lambda<0$ use $A\operatorname{sn}(s\theta+K(p)\mid p)$, $\mu=R^2s^2(1+p)$, $|\lambda|A^2=2pR^2s^2$. Substitution of the Jacobi differential equations proves both formulas, and the period $4K$ gives single-valued fields. $K\to\infty$ yields arbitrarily large amplitudes. The positive-coupling continuation passes through $\mu=0$ and continues mathematically into $\mu<0$.

**A secondary bifurcation at 25.** The source is a control parameter here. Drive just the axial orbit, each Fourier coefficient $-3\lambda a^3$, and set $\delta=\lambda a^2 d$. In $\mathrm{Fix}(D_4)$ write $aA,aB$ for the per-vector axial and oblique coefficients. After dividing by $\lambda a^3$ the two rows start with
$$
 A(d+9A^2+24B^2)+3,\qquad B(d+12A^2+21B^2).
$$
At $B=0$ the range solution lies on $5\mathbb Z^2$ by uniqueness, so the second exact analytic row is divisible by $B$. The two equations, after division of the second by $B$, have Jacobian in $(A,d)$ equal to $\left(\begin{smallmatrix}15&1\\24&1\end{smallmatrix}\right)$ at $(A,B,d)=(1,0,-12)$, $a=0$. Thus for all sufficiently small $a$ the pure branch has a transverse kernel and meets a genuine mixed continuum branch there. Along the pure branch the crossing slope of the divided row is $1-24/15\ne0$. At leading order the mixed branch has $A=1+B^2/3+O(B^4)$ and $d=-12-29B^2+O(B^4)$. The continuum corrections are $O(a^2)$ and can distinguish the signs of $B$. For $a=.08$, $B=0,-.07,+.07$, cutoff 15 gives respectively $d=-12.001185,-12.142692,-12.144306$. The zero-amplitude transverse test differentiates the range solve. In the sourceless local classification the missing-orbit eigenvalue is already nonzero. Coexistence of the two orbits by itself does not imply a secondary crossing.

## 3. Integrating out the photon

Use periodic spin structure and $\gamma^t=\sigma_z$, $\gamma^x=\sigma_x$. On $e^{-ik\cdot X}$ the positive-mass shell projector is $(I+\gamma\cdot k/R)/2$. Write $j(v)=v^\dagger\gamma v$ without charge and $M=m_{\rm ph}>0$. The Proca Hessian is $P_A(q)=(|q|^2-M^2)I-qq^T$. Away from a photon shell,
$$
 A=P_A^{-1}(e j(\psi)+J),\qquad
 P_A^{-1}(q)=\frac{I-qq^T/M^2}{|q|^2-M^2}.
$$
In particular $A_0=-(e j_0+J_0)/M^2$. This sign follows by varying $\langle A,P_A A\rangle/2-\langle A,ej+J\rangle$. The photon is quadratic in the spinor. Its elimination adds $-\langle ej+J,P_A^{-1}(ej+J)\rangle/2$ to the action. For $J=0$ solve the spinor range equation with the gapped inverse of $i\gamma\cdot\partial-R$ on its complement. Its correction is $O(\|u\|^3)$, since the eliminated Dirac term is cubic. Boundedness of the Proca multiplier on the Fourier algebra suffices, including its longitudinal part. The resulting leading interaction on the spinor kernel is the **four-spinor quartic**
$$
 W_4(u)=-\frac{e^2}{2}\sum_q \hat j(q)^*P_A^{-1}(q)\hat j(q).
$$
The reduced quadratic part is $(R-m)\|u\|^2$, and the remaining action starts at degree six on the bifurcation scale. The free-kernel current is conserved, so nonzero Fourier currents are transverse. The formula also works before imposing conservation during a Newton iteration. A specified external current adds a quadratic background potential and can shift the linear crossing. [Egan's coupled action](https://www.gregegan.net/ORTHOGONAL/07/QMExtra.html#CEM) · [Proca conventions](https://www.gregegan.net/ORTHOGONAL/04/EMExtra.html#RP)

For a unit plane spinor the current is constant of length one and $W_4=e^2/(2M^2)$. At amplitude $\rho$ there is an exact constant-potential branch $m=R+e^2\rho^2/M^2$. For the unit standing spinor $(e^{-it},e^{it})/\sqrt2$ the current is $(0,\cos 2t)$ and $W_4=-e^2/[4(4-M^2)]$. Consequently $m-1=-e^2\rho^2/[2(4-M^2)]+O(\rho^4)$. These are opposite signs **at the same** $M^2=2.5$. For $M^2>4R^2$ all current-transfer momenta of a free spinor lie below the photon pole and the quartic is nonnegative. Off resonance alone gives no common sign.

The standing wave has a simple real kernel after requiring real Fourier coefficients, even $k_x$, odd $k_t$, and exchanging spin components under $t\mapsto-t$. A complex spinor with real Fourier coefficients is allowed here. The free complement is invertible, and the mass row has nonzero derivative after dividing out the amplitude. This proves the local continuum branch. In `StandingDiracBranch` a secant predictor and a perpendicular arclength hyperplane correct the field **and** $m$ by Newton–Krylov. All spinor products use a padded two-dimensional grid, retain photon transfers up to twice the spinor cutoff, and test the full complex Dirac residual after correction. With $e=1$, cutoff 5 and four arclength steps of .05, $(M^2,\rho^2,m)$ reaches $(2.5,.07855,.9743274)$ or $(4.5,.06859,1.072191)$. The first steps give $(.0050000,.9983354)$ and $(.0050000,1.0050188)$ in $(\rho^2,m)$. An additional external $J_x=.008\cos 2x$ excites spatial spinor sidebands under the same corrector. It is a prescribed longitudinal drive and is handled by the full Proca inverse.

## 4. The 4D quartet algebra and branch counts

For a pair sum $s$, put $F_s=\{(i,j):k_i+k_j=s\}$. The ordered hypergraph is exactly the disjoint union of $F_s\times F_s$. A radix of $4\max|k_i|+1=37$ encodes each pair sum injectively. The integer histogram has **299,041 occupied sums**, $\sum_s |F_s|=3,504,384$, $|F_0|=1,872$, and **$\sum_s |F_s|^2=80,871,696$ ordered quartets** including permutations and repeated vertices. The $3{,}504{,}384$ stored sum codes and $37^4$ bins permit individual fibers to be recovered without materializing eighty million four-tuples. The integer engine makes no timing assumption.

| Absolute sorted representative | Orbit size | Possible absolute time indices |
|---|---:|---|
| 0039 | 48 | 0, 3, 9 |
| 0158 | 192 | 0, 1, 5, 8 |
| 0457 | 192 | 0, 4, 5, 7 |
| 1229 | 192 | 1, 2, 9 |
| 1267 | 384 | 1, 2, 6, 7 |
| 1348 | 384 | 1, 3, 4, 8 |
| 2556 | 192 | 2, 5, 6 |
| 3366 | 96 | 3, 6 |
| 3447 | 192 | 3, 4, 7 |

The size formula is $4!\,2^{\#\text{nonzero}}/\prod m_i!$, with $m_i$ the multiplicities of the distinct absolute entries. The real fixed dimensions are 9 for $B_4$ and 30 for $O_h\times\mathbb Z_2$ (spatial signed permutations and time reversal). With spatial $O_h$ alone the 27 nonzero-time classes also admit sine phases, giving real dimension 57.

For a representative $n_i$ the integer tensor $C_{ijkl}$ counts ordered triples from orbits $j,k,l$ summing to $n_i$. Then $(Pv^3)_i=C_{ijkl}v_jv_kv_l$ with sums over repeated indices. The metric on coefficients is $\mathrm{diag}(|O_i|)$. This tensor includes couplings *between* the nine orbits. Dividing by orbit sizes a second time would give a different bifurcation problem.

**Variational existence.** For any of these fixed spaces of dimension $D$, solve the radial derivative of the exact reduced energy with $u=ar\theta$, $\|\theta\|=1$, $\delta=-\lambda a^2$. Its leading nonzero radial root is $r=(\int\theta^4)^{-1/2}$ and its radial derivative is nonzero uniformly on the compact sphere. Substitution gives a smooth even function on $S^{D-1}$, hence a function on real projective space. The Lusternik–Schnirelmann category bound gives at least $D$ antipodal solution pairs for each sufficiently small $a$. The mod-two degree-one cohomology generator has nonzero $(D-1)$st power, giving category at least $D$, and the $D$ affine charts give the upper bound. An invariant gradient at a fixed point lies in the fixed space, so each is a solution of the continuum PDE. This argument counts points at each detuning. Individual smooth branch germs follow from a simple scaled root or a further phase reduction.

**Certified smooth branches.** For $f(v)=Cv^3-v$, `OrbitCubic.certify` rounds a candidate center $x$ and approximate inverse $B$ to rationals. With $r=10^{-10}$ and $c=\max_i\sum_{jkl}C_{ijkl}$ it computes, in integer/rational arithmetic,
$$
 Y=\|Bf(x)\|_\infty,\qquad Z=\|I-BDf(x)\|_\infty+
 6\|B\|_\infty c(\|x\|_\infty+r)r .
$$
$Y+Zr<r$ proves a unique root of $f$ in the box by contraction of $v-Bf(v)$ and an invertible derivative throughout. Applying the analytic continuum reduction at $a=0$ then proves a branch at sufficiently small nonzero $a$. The certificate concerns the limiting polynomial. An explicit maximum continuum amplitude would require additional estimates. Distinct boxes and their negatives are checked for separation. We retain coordinate axes and origin and quotient overall field sign. The larger symmetry space contains every $B_4$ solution.

The count obtained this way is **at least 715** $B_4$-invariant branch pairs. In the 30-dimensional calculation 431 pairs certify, of which 429 have coefficients on a single $B_4$ orbit differing by more than $10^{-8}$ (box diameter $2\,10^{-10}$). Thus there are **at least 1,144** $O_h\times\mathbb Z_2$-invariant pairs in all, including at least 429 that break $B_4$. These bounds count actual branches. Exhausting the seed directions does not exhaust the real roots. For perspective the elementary Bézout bound on *simple* pairs is $(3^D-1)/2$, already 9,841 at $D=9$.

The following reproduces the box enumeration. A different floating-point root finder can discover different basins. Only successful, separated rational certificates contribute.

```python
from itertools import chain, combinations, product
import numpy as np
from orthogonal.resonant_torus import QuartetAlgebra, mode_shell

quartets = QuartetAlgebra(mode_shell(4, 90))
full = quartets.tensor()
ternary = (s for s in product((0., 1., -1.), repeat=9)
           if next((x for x in s if x), 0) == 1)
full_boxes = full.certified_directions(ternary)

spatial = quartets.tensor(distinguish_time=True)
axes = np.eye(len(spatial.reps))
pairs = (axes[i] + sign*axes[j] for i, j in combinations(range(len(axes)), 2)
         for sign in (-1, 1))
seeds = chain(axes, pairs, [np.ones(len(axes)), spatial.reps[:, -1] % 2])
spatial_boxes = spatial.certified_directions(seeds)
keys = np.sort(spatial.reps, axis=1)
groups = [np.all(keys == k, axis=1) for k in np.unique(keys, axis=0)]
broken = sum(any(np.ptp(x[g]) > 1e-8 for g in groups) for x in spatial_boxes)
```

**Complete quintic feedback and an independent Galerkin solve.** The all-positive root seeded by the all-ones direction has per-vector amplitudes, in the table order,
$$
 (.00585294,.00467786,.00469112,.00472671,.00467786,.00469112,
 .00472671,.00585294,.00472671).
$$
Another root of the 30-dimensional equations follows from the indicator of odd $|k_t|$. The odd-time-frequency support is invariant under cubic interaction and distinguishes the time axis. In both cases the positive entries are bounded away from zero by the root certificates. With $\lambda=1$, $a=.05$, continuation of $Pv^3-v-3a^2 P[v^2G_{90}v^3]=0$ moves the scaled root by $4.186\,10^{-6}$ and $7.614\,10^{-6}$ respectively in max norm. A separate Newton–Krylov solve uses every coefficient through box cutoff $B$, the original local cubic, and the full detuned multiplier. The table compares its $P\phi/a$ with the quintic root. The last column evaluates the **unprojected** differential residual of the finite polynomial through $3B$ in Fourier max norm.

| Symmetry and seed | $B$ | Shell discrepancy | Full residual |
|---|---:|---:|---:|
| $B_4$, all | 10 | $2.38\,10^{-6}$ | $4.23\,10^{-7}$ |
| | 14 | $2.88\,10^{-7}$ | $2.82\,10^{-7}$ |
| | 18 | $1.97\,10^{-8}$ | $8.96\,10^{-8}$ |
| Spatial cubic, odd time | 10 | $3.00\,10^{-6}$ | $7.16\,10^{-7}$ |
| | 14 | $3.69\,10^{-7}$ | $4.82\,10^{-7}$ |
| | 18 | $2.35\,10^{-8}$ | $1.93\,10^{-7}$ |

The retained Fourier residuals in these solves are below $2.3\,10^{-18}$. They test a different error from the exterior residual. The infinite-dimensional branch theorem above uses the analytic range inverse, independently of grid refinement.

## 5. What an observer can measure

Choose a spatial patch partition or spatial Fourier bins and a fixed detector response time $\tau>0$. In a patch $C_i$ use
$$
 w_i(t)=\int_{C_i}(\phi^2+\tau^2\phi_t^2)\,dx,\quad p_i=w_i/\sum_j w_j,\quad
 S=-\sum_i p_i\log p_i .
$$
In Fourier bins sum $|\hat\phi_k|^2+\tau^2|\partial_t\hat\phi_k|^2$ instead. This measures how the positive quadratic signal is shared across specified detector channels. The two measurements answer different questions about localization. For $N$ independent detections with cell counts $N_i/N\simeq p_i$, $\log(N!/\prod N_i!)=NS+O(\log N)$ at fixed partition and positive limiting fractions (with $S$ evaluated at the empirical fractions). This gives an operational coarse-grained multiplicity. Egan's equilibrium entropy counts particle or cavity occupations and requires an ensemble and energy-exchange mechanism. The field calculation alone supplies neither thermalisation nor an irreversible material temperature history. Egan's free matter energy lies between zero and the rest energy. His negative temperatures refer to a decreasing density of accessible states, and his cavity emission law includes a frequency-dependent speed. [Physical introduction](https://www.gregegan.net/ORTHOGONAL/00/PM.html) · [Riemannian thermodynamics](https://www.gregegan.net/ORTHOGONAL/05/Thermodynamics.html) · [Black body through pair gas](https://www.gregegan.net/ORTHOGONAL/05/ThermodynamicsExtra.html#BB)

For actual transport use the scalar stress-energy current. Multiplying the PDE by $\phi_t$ gives the signed local balance
$$
 E=\tfrac12(\phi_t^2-|\nabla_x\phi|^2+\mu\phi^2)+\tfrac\lambda4\phi^4,
 \qquad \partial_tE+\nabla_x\cdot(\phi_t\nabla_x\phi)=H\phi_t .
$$
Thus $\Phi=\int_{\partial\Omega}\phi_t\partial_n\phi\,d\sigma$ is genuine energy flow through a closed surface. Its plus sign matters. The signed energy $E$ cannot serve as a probability density. For a free propagating spatial mode, the canonical oscillator energy $|\dot\phi_k|^2+(R^2-|k|^2)|\phi_k|^2$ is constant, including for arbitrary interference between the two time signs. The corresponding spectral entropy is constant for *every* free solution for which it is defined. A local arrow in patch participation can nevertheless occur on a single spacetime shell with many directions.

Periodicity gives $\int_0^{2\pi} S'\,dt=0$. A single traveling mode translates its pattern and has fixed spectral participation. A standing mode with a separable spatial profile has fixed normalized patch participation with this detector. For independent uniform phases, the ensemble is invariant under time translation and reversal if the two time orientations have equal laws, so the mean flux vanishes under reversal. For a quadratic detector $z^*Dz$ with independent complex phases and fixed moduli, the variance for Hermitian $D$ is $\sum_{i\ne j}|D_{ij}|^2|z_i z_j|^2$, by phase pairing. Large numbers of effectively independent cells can yield small relative fluctuations. Long monotonic intervals and small fluctuations per realization do not follow from shell size alone. At the origin the coherent 1,872-mode solution has leading intensity $(\sum_k a_k)^2$. Randomizing each antipodal pair phase gives expected intensity $\sum_k a_k^2$, a factor of 1,864.27 smaller. This comparison uses the free leading directions. Generic independent phases need not solve the nonlinear BVP.

### A sourceless Janus solution on the square

Take the $R^2=1$ square, symmetric under coordinate exchange and reflection, with
$$
 \phi=c(\cos x+\cos t)+O(c^3),\qquad c=2a/3,\qquad \mu=1-\lambda a^2 .
$$
By branch uniqueness $\phi(x+\pi,t+\pi)=-\phi(x,t)$. Put $\Omega=[-\pi/2,\pi/2]$, use its complement for the second equal-volume bin, and take $\tau=1$. For the leading field the total detector weight is $3\pi c^2$ and
$$
 p_\Omega=\tfrac12+\tfrac{4}{3\pi}\cos t,\qquad \Phi=2c^2\sin t .
$$
Almost 92.45% of the signal lies in one half at the neck. **For every sufficiently small nonzero $c$**, $S$ strictly increases on $(0,\pi/2)$ and $\Phi>0$ on $(0,\pi)$. Indeed normalized weights converge in $C^2$ to the displayed ones. Reflection forces $p'(0)=p'(\pi)=0$ and $\Phi(0)=\Phi(\pi)=0$, so the errors in $p'$ and $\Phi/c^2$ are $O(c^2)\sin t$ uniformly on the half-circle. The simultaneous half-shift gives $p_\Omega(\pi-t)=1-p_\Omega(t)$, hence exactly $p_\Omega(\pi/2)=1/2$. The sign of $p'\log((1-p)/p)$ proves the entropy claim. At negative times the orientation reverses. At the antipode the signal concentrates in the other half. This is reversible transport on a global continuum solution with self-interaction. At $\lambda=1$, $a=.2$ the square gives $S(0)=.26351$, $S(\pi/2)=.69315$ nats and $\Phi(\pi/2)=.03472$.

### A sourceless epoch on the 1,872-mode torus

Both certified positive directions in section 4 give a continuum proof with a simple spectral detector. Split spatial wavenumbers at $|k_x|^2=81$ (here $k_x$ denotes the whole three-vector) and set $\tau=.02$. On the leading shell the lower spatial bin corresponds to temporal indices $l=|k_t|\ge3$. Each spatial coefficient has one standing frequency, so its initial weight $w_l(0)$ is multiplied by
$$
 D_l(t)=\cos^2(lt)+\tau^2 l^2\sin^2(lt).
$$
Use the per-vector Fourier weights $w=|v_i|^2(2-1_{l=0})$, summed over the signed **four**-vectors to incorporate the coherent sum over the two time signs. For the all-shell and odd-time roots respectively the initial lower-bin fractions are .68479 and .70661. At $t=.12$ they are .58355 and .61056. For *all* $0\le t\le .12$, lower-bin weight exceeds upper-bin weight. Bounding $\cos(lt)\ge1-(.12l)^2/2$ and $D_l\le1$ gives weight ratios at least 1.310 and 1.492 using the root boxes. All entries fit inside $10^{-10}$ of their certified centers, which affects either lower bound by less than .001.

The logarithmic rate $-D'_l/D_l$ equals
$$
 \frac{2l(1-\tau^2 l^2)\tan(lt)}{1+\tau^2l^2\tan^2(lt)} .
$$
On this interval the factor multiplying $2l\tan(lt)$ exceeds $.86$ for all $l\le9$ and is at most one. For $l\ge3$ its rate exceeds every $l\le2$ rate by a strict margin proportional to $t$ because $l\tan(lt)$ grows at least quadratically relative to $2\tan(2t)$ because $\tan z/z$ increases. Thus the heavier bin loses relative weight and the binary entropy strictly increases. At $t=.12$ its leading values have risen from .62321 to .67912 nats and from .60516 to .66850 respectively.

For $\Omega=[-.15,.15]^3$ and $0<t\le.12$, all positive-frequency cosine factors of these leading waves are positive on the cube. Each contribution to $v_t$ and to each outward face derivative is nonpositive, with strictly negative contributions on an open face patch. Hence the flux is strictly positive, with a positive linear coefficient at $t=0$. The normalized field and detector moments converge with two derivatives as $a\to0$. Time reflection fixes both derivatives' zeros at the neck, and the strict margins proportional to $t$ persist for the **true nonlinear continuum branches** for sufficiently small $a$. This establishes both observables on a common interval. A coherent shell direction needs to solve the reduced equations for this inference.

A separate test uses $3^3$ equal spatial cells, $\tau=.15$, and the same flux cube. At $a=.05$, $B=18$, the full Galerkin solution gives

| Seed | $S(0)$ | $S(.2)$ | $\Phi(.2)$ | Lower $S'$ on $[.025,.2]$ | Lower $\Phi$ there |
|---|---:|---:|---:|---:|---:|
| All 1,872 | 3.02851 | 3.08087 | .47188 | .08664 | .11504 |
| Odd time | 3.20625 | 3.22753 | .39230 | .02919 | .09614 |

Here `PatchDetector` integrates the Fourier polynomials over each cell and face using cosine Gram matrices. Their weights and flux are time polynomials of degree $2B$. On each of 1,024 panels of half-width $h$, $|w_i''|\le\sum_n n^2|w_{in}|$ bounds $w_i,w_i'$ about the midpoint. Differentiating $w_i=p_i\sum_jw_j$ bounds $p_i',p_i''$ and hence $|S''|\le\sum_i (|p_i''\log p_i|+|p_i'|^2/p_i)$. Subtract $h\sup|S''|$ from midpoint $S'$ and use the corresponding first-derivative bound for flux. These float64 margins check the intervals of the trial polynomial between slices. The continuum argument uses the separate spectral-bin proof above. Global phase alignment increases participation in many spatial bins as the packet spreads. Increasing resolution changes the magnitude of this coarse-grained effect.

### A compatible source exactly at the free resonance

There is also a closed construction with $PH=0$ **at** $\mu=R^2$, simultaneously retaining a nonzero free-shell component. Take a real shell wave $v$ and
$$
 h(y)=c_0+\cos y+\cos 2y,\qquad c_0^3+3c_0+3/4=0,
 \qquad g(x)=\prod_j h(Fx_j),\qquad \phi=gv .
$$
Choose an integer $F>4\max|k_j|$. The mean of $h^3$ is zero while $\langle h\rangle=c_0\ne0$. The Fourier supports give $P\phi=c_0^{d-1}v$ and $P\phi^3=0$. Indeed any nonzero spatial carrier coordinate of $g^3$ shifts the cube beyond the shell in that coordinate. Prescribe the explicit drive
$$
 H=(\Delta_x g)v+2\nabla_x g\cdot\nabla_x v+\lambda g^3v^3.
$$
Substitution solves the continuum BVP identically, with $PH=0$ for every $\lambda$. The source is designed and spatially distributed. This provides an exact-resonance comparison to spontaneous branches under detuning.

On $T^2$ use $v=\cos x+\cos t$ and $F$ divisible by four. Each half of the spatial circle gets half of $\int g^2$ and half of $\int g^2\cos^2 x$ by $\pi$-periodicity. The cross term gives $p_\Omega=1/2+C\cos t$ with $C>0$. The boundary has $g'=0$ and $\Phi=2h(0)^2\sin t$. On $T^4$ choose the all-shell positive $v$, $F=80$ and face coordinate $\pi/20$, where $\partial_n g=0$. Flux is the surface integral of $g^2v_t\partial_n v>0$ up to zeros of the grating on the faces, for $0<t\le.12$. An instrument restricted to spatial $|k_j|\le9$ sees exactly $c_0^3v$. The two-bin entropy calculation therefore applies verbatim to this explicitly filtered detector. The exact field contains the high spatial frequencies that the instrument cannot resolve.

### Reciprocal emitter and absorber

A pair of prescribed opposite currents would not by itself model two bodies. Introduce actual oscillator coordinates $q_i(t)$ with rest positions $b_i$ and form factors $h_i(x)$, $i=1,2$:
$$
 H=g\sum_i h_i q_i,\qquad q_i''+\Omega^2(q_i-b_i)=g\langle h_i,\phi\rangle_x .
$$
These follow from a reciprocal bilinear coupling. With Haar spatial averaging the conserved quantity is field energy plus $\sum_i(q_i'^2+\Omega^2(q_i-b_i)^2)/2-g\sum_iq_i\langle h_i,\phi\rangle$. The signed power delivered to the field by each body is $g q_i\langle h_i,\phi_t\rangle$. Its integral around a cycle vanishes for each periodic oscillator by its equation and integration by parts.

Place identical signed multipole profiles at 0 and $\pi$. Choose $h_1=(\partial_x^4+\partial_x^2)f$ for an even smooth bump with positive second Fourier coefficient, $h_2=h_1(x-\pi)$. Then each body separately has $\hat h(0)=\hat h(\pm1)=0$, hence the drive satisfies $P_1H=0$ for **every** history of the two bodies. A compactly supported bump of width less than $\pi/4$ works. For the numerical example $\hat f_k=\binom{16}{8+|k|}/[12\binom{16}{8}]$ up to $|k|=8$, i.e. a multiple of $\cos^{16}(x/2)$. Its derivatives preserve the high-order zero at the opposite body. Put $b=(-1,1)$, $\Omega^2=2$, and solve the two oscillator equations by the **periodic** multiplier $(2-l^2)^{-1}$ in the scalar Newton residual.

Fix a sufficiently small square-branch amplitude from above. In the independently even space its fixed-detuning linearization is invertible, as are the two oscillator blocks at $g=0$. Thus for sufficiently small $g$ these are exact coupled periodic continuum solutions. The first spatial harmonic surviving the profile in $\langle h_i,\phi_t\rangle$ comes from $3c^3\cos^2 x\cos t$, through $w=(3\lambda c^3/8)\cos 2x\cos t+\cdots$ in that channel. It contributes $-(3\lambda c^3/8)\widehat h_1(2)\sin t$ to both overlaps (the hat here denotes the second Fourier coefficient of either profile). The other cubic terms surviving the spatial filter are static. Consequently the two powers have opposite signs on the open positive half-cycle for $\lambda,g>0$, taking $g$ sufficiently small after fixing $c$. Reflection and smooth dependence preserve the endpoint factors $\sin t$. Outward flux from the source half persists over the same half-cycle. The entropy still grows on every closed interior subinterval of the outgoing quarter for sufficiently weak coupling. At the negative-time mirror epoch the work reverses. The scale hierarchy matters because the bodies couple to a harmonic generated by the nonlinearity.

At $a=.2$, $g=.001$, cutoff 13, the two powers at $t=1$ are $+5.11\,10^{-7}$ and $-4.68\,10^{-7}$ with $\Phi=.02904$. $S$ rises from .26430 to .69125 by $t=1.5$. The field is on the detuned branch $\mu=.96$ and its source has exactly zero projection on the parent shell. Flux also transports stored field energy, which explains the different scales. These bodies exchange energy reversibly. Their model adds no unmeasured heat reservoir.

### Period scaling and precursor leakage

All temporal frequencies are integer multiples of $2\pi/L_t$. Nonlinear solutions change amplitudes, harmonics and detuning while obeying this same periodicity. Uniformly dilating all coordinates converts an angular arrow interval $I$ to duration $L_t|I|/(2\pi)$ with the corresponding rescaling of PDE parameters. Under $X'=bX$, $\phi'(X')=\phi(X'/b)$ take $(\mu',\lambda',H')=(\mu,\lambda,H)/b^2$ with the source pulled back. There is no general monotonicity in shell richness. For instance the squares at $R^2=5^{2j}$ contain the axial sublattice $5^j\mathbb Z^2$, on which the basic square solution repeats $5^j$ times per cycle after rescaling its parameters. Their ambient shells grow ($4(2j+1)$ points by factoring $5=(2+i)(2-i)$ in the Gaussian integers). Individual necks can become shorter. Arbitrary changes of the time period alone can also remove the resonance.

For spatial $|k|^2>\mu$, $\gamma_k=\sqrt{|k|^2-\mu}$, let $d$ be the shorter time distance, $T=L_t$. Summing the two-sided line Green function over images gives
$$
 G_\gamma(d)=\frac{e^{-\gamma d}+e^{-\gamma(T-d)}}{2\gamma(1-e^{-\gamma T})},
 \qquad \hat\phi_k=-G_{\gamma_k}*(\hat H_k-\lambda\widehat{\phi^3}_k).
$$
The derivative jump of $G$ is $-1$, and its integral over one circle is $1/\gamma^2$. Thus a change of **effective drive** confined to a sink at distance at least $d$ contributes at most $e^{-\gamma d}\|\Delta H_{\rm eff,k}\|_{L^1(dt)}/[\gamma(1-e^{-\gamma T})]$. For the super-band sector use the minimum *spatial* gap in this bound. $|k_x|^2+k_t^2>\mu$ alone does not imply evanescence in time. An antipodal point impulse has response ratio $G(T/2)/G(0)=\operatorname{sech}(\gamma T/2)$, equal to $1.0395\,10^{-5}$ at $\gamma=\sqrt{15}$, $T=2\pi$. In-band and shell Green functions have different behavior.

For the full nonlinear response the change in effective drive itself extends around the circle. At a nonconstant background the linearized term $3\lambda\phi^2\Delta\phi$ converts spatial modes. A concrete test at $\mu=1.75$, $\lambda=1$ supports $\phi_0=.2\cos 2x$ with its exact stationary source. Add to **each** $k=\pm4$ source coefficient a pulse with time coefficients $10^{-4}(-1)^l e^{-.02 l^2}$, $|l|\le16$, centered at $\pi$. Subtracting the stationary solution from the nonlinear Galerkin solution gives changes in the $t=0$ slice coefficients of $-4.80\,10^{-9}$ at $k=4$ and $-9.55\,10^{-7}$ at $k=0$. The latter harmonic receives the product of the $\cos4x$ part of $\phi_0^2$ with the drive's response. It has an oscillatory periodic inverse. This supplies a mechanism and a scale for leakage that a single exponential in the super-band gap misses. Near a bifurcation the inverse of the shell Jacobian can further amplify it. [Egan's periodic near field](https://www.gregegan.net/ORTHOGONAL/04/EMExtra.html#OCURR) · [Refutation and verification tests](../tests/test_resonant_torus.py)

The results determine exact planar branch counts in the stated fixed space, a forced secondary crossing, and certified lower bounds in four dimensions. An exhaustive four-dimensional census, global continuation of every mixed branch, and an entropy-production law for interacting matter in thermal equilibrium remain open.
