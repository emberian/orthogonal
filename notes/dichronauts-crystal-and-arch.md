# Crystals, free surfaces and bridges in *Dichronauts*

Use one observer time $t$, material volume $dX$, $g=g^{-1}=\operatorname{diag}(1,1,-1)$, and positive scalar masses. Covectors pair with displacements by ordinary contraction. Raising a force index changes its $u$ sign. A positive squared wave speed means positive spectrum of $g^{-1}Q/\rho$. Strong hyperbolicity also requires uniform real diagonalizability. All the examples with diagonal bulk symbols have a fixed polarization basis.

Three distinctions determine the answer. A unit gravitational point source and an infinite gravitating world have different boundary data. A freely relaxing cell and a cell with massless-frequency internal mechanisms have different acoustic degrees of freedom. A free surface samples terms in nominal traction which cancel out of the bulk wave equation. The calculations and time evolutions are implemented in [crystal_and_arch.py](../dichronauts/crystal_and_arch.py) and checked in [test_crystal_and_arch.py](../tests/test_crystal_and_arch.py).

> *Attribution:* The theorems, counterexamples, 3D solvers and verification tests in this note, [crystal_and_arch.py](../dichronauts/crystal_and_arch.py) and [test_crystal_and_arch.py](../tests/test_crystal_and_arch.py) are due to GPT-6.2 Astra, with the §5 bridge synthesis completed with Gemini 4 Carbon.

## 1. What the static field actually supplies

**Unit-source normalization.** Put $r^2=x^2+y^2,\ D=r^2-u^2=2s$. For $\square=\Delta_{xy}-\partial_u^2$, the temporally oriented and symmetric distributions (orientation here refers to the *spatial* coordinate $u$) are
$$
 E_\pm=-\frac{\mathbf1_{\pm u>0}\mathbf1_{D<0}}{2\pi\sqrt{-D}},
 \qquad E_{\rm sym}=\frac{E_++E_-}{2}
 =-\frac{\mathbf1_{D<0}}{4\pi\sqrt{-D}} .
$$
Each solves $\square E=\delta_{(0,0,0)}$. The proposed coefficient $-1/(2\pi)$ on the *entire* double cone gives $2\delta$.

**Proof.** Fourier transform in $x,y$ with phase $\exp(-i\xi\cdot x)$, $k=|\xi|$. The transform of the positive cap density $\mathbf1_{r<|u|}/(2\pi\sqrt{u^2-r^2})$ is $\sin(k|u|)/k$, with the continuous value at $k=0$. Indeed the cap integral is the projection of the uniform measure on a hemisphere of radius $|u|$, normalized to total mass $|u|$. Reflection across its equator gives the same horizontal Fourier integrand on the other hemisphere. Integrating over the full sphere along the $\xi$ axis gives the stated sinc. Thus the oriented kernels solve $-(\partial_u^2+k^2)\widehat E=0$ on either side, are continuous at zero, and have derivative jump $-1$. This proves the distribution identity and uniqueness with the corresponding one-sided support by uniqueness of the Fourier ODE. The symmetric solution is the even one supported in the double cone within this advanced/retarded construction. General fundamental solutions differ by arbitrary homogeneous **solutions of the PDE**.

The distribution $D_+^{-1/2}=\mathbf1_{D>0}/\sqrt D$ satisfies $\square D_+^{-1/2}=0$ even at the vertex. One direct check uses $(r^2+a^2)^{-1/2}$, whose transverse transform is $2\pi e^{-ak}/k$ for $\Re a>0$. To see the transform, invert in polar coordinates using $J_0$'s angular average and integrate the exponential in $k$, giving $\int_0^\infty e^{-ak}J_0(kr)\,dk=1/\sqrt{a^2+r^2}$. Take real parts at $a=\epsilon+iu$ and let $\epsilon\downarrow0$. The transform limit is $2\pi\cos(ku)/k$, locally integrable in two Fourier dimensions, and has zero derivative jump. In position space the limit follows by local integrability of the inverse square root across either regular sheet (or by radial integration in $r^2$); the vertex contributes no mass under degree $-1$ scaling. Away from the cone the radial equation is $4D f''+6f'=0$. At a smooth cone point the inverse square root is locally integrable but its differentiated force requires a distributional derivative. There is no finite pair force at the cone and differentiating the indicator as an independent delta times $1/\sqrt0$ is undefined.

Egan's density fills $-R^2<D<R^2$ all the way to coordinate infinity. With $a=2\pi G_N\rho/3$, its interior potential is $aD$, giving acceleration $-2aX$ on *both* causal types. The exterior pieces at $\pm D\ge R^2$ are $\pm a(3R^2-2R^3/\sqrt{|D|})$. Matching the value and first derivative supplies these pieces with no surface delta. The $D>0$ exterior has a spacelike inverse-distance term. The whole solution is regular at $D=0$. Egan specifies neither a vacuum Green function nor a microscopic repulsive potential. The point-source choice and the following constitutive examples are additional assumptions. [Egan, gravitational field](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html#GRAVITY) · [Egan, solid, liquid, cone plasma](https://www.gregegan.net/DICHRONAUTS/00/DPDM.html#SLP)

For an oriented pair $R=X_j-X_i$, the force vector on $i$ is $+T R$, $T=\phi'(s)$, after raising its force covector $TgR$. Thus $T<0$ repels the endpoints in coordinates on *either* causal type. For two positive masses the symmetric point potential in the dark region is $-G_N m_i m_j/\sqrt{-2s}$, and **its $T$ is negative**. It vanishes in the spacelike open region. Positive density on the infinite world and a pair of isolated positive point masses need not attract in the same way.

For an explicit scalar law used below take
$$
 \phi(s)=K(s^3/3-a_0^2s)+G_Nm^2\,\Im(2s+i\delta)^{-1/2}.
$$
Use the principal branch. The second term smooths the symmetric gravitational distribution, and the first gives coordinate repulsion at small $|s|$ and a cohesive branch farther out. The derivative of the gravity term is $-G_Nm^2\,\Im(2s+i\delta)^{-3/2}$. There is one law for both bond signatures. The example uses $K=1,a_0=1/2,G_Nm^2=.02,\delta=.1$ in lattice units. Its chosen cohesive term goes beyond Egan. If both gravity and added repulsion have $T\le0$ on every occupied interval, their pair virial is negative semidefinite. A finite free cluster with at least one strictly repulsive nonzero bond cannot even be in static balance without other forces: contract its nodal equations with $g^{-1}X_i$ and sum to obtain $\sum_e T_e|R_e|^2=0$, where the last norm is Euclidean.

## 2. Long-wave theorems

### The all-pairs obstruction

**Lattice theorem.** Let $\Lambda$ be a full-rank Bravais lattice for which $D$ in lattice coordinates is a real multiple of a rational quadratic form. Every shell containing a nonzero lattice vector contains infinitely many, including the null shell if occupied away from the origin. In particular on $\mathbb Z^3$, $(N,m,N)$ already supplies infinitely many sites with $D=m^2$ for every integer $m$. The theorem also covers negative and nonsquare represented values.

**Proof.** A boost has eigenvalues $\lambda,1,\lambda^{-1}$ with $\lambda>1$. Its powers give distinct images of any vector outside its fixed line. On the cubic lattice the Pell unit $3+2\sqrt2$ gives the integral boost
$$
 B=\begin{pmatrix}2&1&2\\1&2&2\\2&2&3\end{pmatrix}.
$$
It acts on $(x+y,u)$ by $(v,u)\mapsto(3v+4u,2v+3u)$ and fixes $x-y$. Its fixed line and the fixed line of its conjugate by a spatial quarter turn intersect only at zero. Hence at least one of the two orbits is infinite for **each** nonzero seed. More generally any nonsquare positive integer $d$ supplies a Pell unit $p+q\sqrt d>1$, $p^2-dq^2=1$, $q>0$. One realization on the same cubic lattice uses $P=\left(\begin{smallmatrix}p&dq\\q&p\end{smallmatrix}\right)$ acting by $X\mapsto P^2 X(P^2)^T$ on $X=\left(\begin{smallmatrix}u+x&y\\y&u-x\end{smallmatrix}\right)$. This preserves $-\det X=D$ and the future cone. Since $P^2\equiv I\bmod 2$, the diagonal entries retain equal parity and $(x,y,u)$ stay integral, also under the inverse. The action lies in the identity component by connectedness of $SL(2,\mathbb R)$ and has unbounded powers.

For the general theorem, diagonalize the rational form over $\mathbb Q$ and rescale to $A x^2+B y^2-C u^2$ with $A,B,C$ positive integers. In these coordinates the given lattice is commensurable with $\mathbb Z^3$. Take $v=(1,n,0)$ with norm $a_n=A+B n^2$. Infinitely many integers $n>0$ have $Ca_n$ nonsquare. Otherwise the consecutive differences of the eventual integer square roots would converge to $\sqrt{CB}$ and thus be eventually constant, forcing $CA+CBn^2$ to be the square of a linear polynomial, impossible since $CA>0$. In the rational basis $(v,e_u,v^\perp)$, where $v^\perp$ is a rational spatial perpendicular, use a Pell solution for $d=Ca_n$. The block $\left(\begin{smallmatrix}p&Cq\\a_n q&p\end{smallmatrix}\right)$ preserves $\operatorname{diag}(a_n,-C)$ and fixes the third basis vector. It preserves the lattice $\Lambda'$ spanned by that basis. Choose an integer $k$ with $k\Lambda'\subset\Lambda\subset k^{-1}\Lambda'$. A power of the boost acts trivially on the finite quotient $k^{-1}\Lambda'/k\Lambda'$ and hence preserves $\Lambda$ in both directions. Two choices of $n$ give distinct fixed lines, completing the orbit argument.

**One symmetry alone.** An arbitrary lattice invariant under one infinite-order Lorentz transformation has infinite valency on its infinite orbits. Its fixed vectors need separate treatment. For example take $(x,y,u)=(i,\sqrt{\alpha}\,j,\sqrt2\,k)$ for integers $i,j,k$ and positive irrational $\alpha$. The Pell map $(i,k)\mapsto(3i+4k,2i+3k)$ is a lattice boost fixing the $y$ axis. On $D=\alpha$, irrationality forces $j=\pm1$ and $i^2=2k^2$, so this occupied shell has exactly **two** sites.

On an infinite occupied shell at $s_0=D/2$, $\phi(s_0)\ne0$ gives $\sum_{R\ne0}|\phi(s_R)|=\infty$. Independently, the bond Hessian is $K_R=Tg+U(gR)(gR)^T$, $T=\phi'(s_0)$, $U=\phi''(s_0)$. With Euclidean operator norm, $\|K_R\|\ge |T|$ by testing a unit vector perpendicular to $gR$. If $T=0$, $\|K_R\|=|U||R|^2$. Lattice discreteness makes the lengths unbounded and only finitely many lie in any ball. Thus $\sum\|K_R\||R|^2=\infty$ whenever either derivative is nonzero on that shell. A constant potential illustrates why the energy and stiffness statements have different hypotheses.

**Continuum theorem.** At fixed $u$, planar polar coordinates give $dx\,dy=2\pi\,ds$ after angular integration, with $s\ge-u^2/2$. The exact truncated volume for any finite $a<b$ is
$$
 V_{a,b}(U)=2\pi\int_0^U\!\big[(u^2+2b)_+-(u^2+2a)_+\big]\,du,
 \qquad z_+=\max(z,0).
$$
For $0\le a<b$ this is exactly $4\pi U(b-a)$ at every cutoff. For $a<0$ some central slices are clipped or empty. Once $U\ge\sqrt{(-2a)_+}$ each additional unit of cutoff contributes exactly $4\pi(b-a)$. Hence **every open interval** has infinite shell volume. For example $-8<s<-2$ has zero volume at $U=1$. The tests integrate the disk and annulus areas independently on spacelike, timelike and crossing shells.

At uniform continuum number density $\rho_0$, half the absolute interaction weight per particle is $\frac{\rho_0}{2}\int|\phi(s_R)|\,d^3R$. This also gives the mean per particle in a homogeneous Poisson sprinkling since the other points around a typical point have intensity $\rho_0$. For $|u|>\sqrt{(-2a)_+}$ the contribution per unit $u$ from $a<s<b$ is $\pi\rho_0\int_a^b|\phi(s)|ds$. If this integral is positive the absolute mean diverges, including for smooth compactly supported interval potentials. A one-sign potential has divergent energy of that sign. Cancellations in a signed prescription would require additional summation data. Bombelli, Henson and Sorkin prove the related impossibility of selecting a nontrivial finite-valency graph equivariantly from a Poisson sprinkling. [Bombelli, Henson and Sorkin, *Discreteness without symmetry breaking*](https://arxiv.org/abs/gr-qc/0605006)

For a correlated amorphous solid the relevant measure counts other particles **conditional on a particle at the origin**. The same proof works with a positive lower bound on its pair density over the distant shell. Uniform bulk density alone leaves that measure undetermined. Even a randomly translated cubic lattice has uniform one-point intensity and no pairs at $0<s<1/2$. For an irrational Bravais form (not proportional to a rational form), the Oppenheim theorem gives a different proof: its represented values are dense, so every subinterval contains infinitely many distinct values. A continuous potential nonzero on an interval is bounded away from zero on some subinterval, giving infinite absolute weight per site without assuming continuum shell counts. Lattice orientation by itself does not determine arithmetic type. [Lindenstrauss and Margulis, *Effective estimates on indefinite ternary forms*](https://math.huji.ac.il/~elon/Publications/oppenheim.pdf)

An interval cutoff therefore cannot select the finite bonds used below. An independently specified reference bond graph supplies material structure and can still have objective energies under superposed spatial Lorentz transformations. A microscopic alternative would be a rest-frame overlap envelope, for example $\exp[-(x^2+y^2+u^2)/\xi^2]$ multiplying a smooth bounded interval kernel with bounded derivatives. This extra frame suppresses high-$|u|$ neighbors at fixed interval and makes the absolute energy and weighted Hessian sums converge. The crystal calculations assume a neighbor mechanism of this kind or a given graph. They do not derive that mechanism from the pair invariant.

### Bravais cells

Count each undirected offset once and divide by cell volume $V$. Equivalently sum over both orientations and divide by $2V$. Write $\ell=gR$, $U=\phi''(s)$. Differentiating $s$ twice gives
$$
 K_R=Tg+U\ell\ell^T,\quad S=\sum T RR^T/V,\quad
 C^{ABCD}=\sum U R^A R^B R^C R^D/V .
$$
These formulas follow also by substituting $s(FR)=s(R)+R^T G_F R$ with $G_F=(F^TgF-g)/2$ in the cell energy. Opposite neighbors balance nodal forces for **every** homogeneous $F$. A free cell additionally requires its affine variation to vanish, including variations of shape. A vanishing scalar pressure alone would only test one variation. Since $P=gFS$, this gives $S=0$ at invertible $F$.

The exact Fourier stiffness per volume is $\sum 4\sin^2(k\cdot R/2)K_R/V$. Dividing by $\epsilon^2$ at $k=\epsilon n$ gives
$$
 Q(n)=g\,n^TSn+g(C^{iAjB}n_An_B)_{ij}g .
$$
This proves the Born–Huang limit including geometric stiffness and full Cauchy symmetry. Finite interaction graphs suffice. For infinitely many bonds one needs convergence of the energy derivatives and $\sum\|K_R\||R|^2<\infty$ for this dominated limit. The all-pairs theorem above identifies a geometric obstruction to this bound. Unscreened or conditionally summed ionic/gravitational lattices can have nonlocal or nonanalytic dispersion and need separate boundary/summation data.

**Zero stress obstruction.** At $S=0$, set $A(n)=gQ(n)g$; $v^TA(n)v=C[n\odot v,n\odot v]$ is unchanged when $n,v$ are exchanged. For completeness suppose $gQ$ avoided the closed negative real axis on the entire sphere. The symmetric forms $(1-h)A(n)+hg$ would be nonsingular for $0\le h\le1$, since singularity would require eigenvalue $-h/(1-h)$. Their unique negative Euclidean eigenline is a continuous line bundle over projective directions throughout this homotopy (project onto the isolated negative spectrum). The constant endpoint trivializes it, giving an even unit section $f(n)$ at $h=0$. Reciprocity implies $n^TA(f(n))n<0$, hence $n\cdot f(f(n))\ne0$ because the orthogonal complement of the negative eigenline is positive. This continuous scalar is odd on a connected sphere. Contradiction. The proof works for one negative direction in every dimension $d\ge2$. A zero speed and a strictly growing mode are different possible failures. The result is about leading acoustic speed, and the lattice has a finite Brillouin zone. [Wave 1 theorem](dichronauts-matter.md) · [Reciprocity proof](../reviews/wave2-blind-astra-thm32.md) · [Independent audit](../reviews/wave2-blind-claude-thm32.md)

### Relaxing a basis

Use $E(F,w)$ per cell, with internal translations removed and $E_w(I,w_0)=0$. If $H=E_{ww}$ is invertible, the implicit function theorem gives a unique local stationary branch, with $w_F=-H^{-1}E_{wF}$. This requires stationarity; $H$ can be indefinite, and invertibility alone promises neither energy minimization nor optical dynamical stability. Objectivity and uniqueness carry the branch equivariantly, $w_*(\Lambda F)=\Lambda w_*(F)$ locally. Equivalently write $w=Fz$, where $z$ is invariant, and eliminate $z$ at fixed $F$. Two nearby gradients with the same $F^TgF$ differ by a left proper orthochronous Lorentz transformation. The Gram map is a submersion at $I$ since $\delta G=\operatorname{sym}(g\,\delta F)$ is onto. It admits a local smooth section. Consequently $W=E(F,w_*(F))/V=\widehat W(G_F)$ locally and
$$
 VW_F=E_F,\qquad VW_{FF}=E_{FF}-E_{Fw}H^{-1}E_{wF}.
$$
Thus the first derivative includes all internal bond tensions, and vanishes exactly at zero macroscopic stress.

Here is the dynamical identification. In the physical-position Bloch gauge a bond difference is $e^{ik\cdot R}v_\beta-v_\alpha$. On translations it is $i\epsilon(n\cdot R)v+O(\epsilon^2)$; on internal shifts it starts with the ordinary relative incidence. The bond Hessian therefore gives an acoustic block $\epsilon^2 E_{FF}[\,\cdot\otimes n,\,\cdot\otimes n]+o(\epsilon^2)$, a mixed block of order $i\epsilon$ with one affine and one internal variation, and optical block $H+O(\epsilon)$. The same differentiation applies to finite-range many-body cell interactions through their relative displacements. A uniform cell energy alone does not specify an arbitrary nonlocal dynamical law. Use the mass-center basis to separate kinetic blocks. At $\omega=O(\epsilon)$ the inverse optical pencil is $H^{-1}+O(\epsilon)$, so division of the dynamic Schur complement by $V\epsilon^2$ gives precisely $Q_{\rm eff}(n)=W_{FF}[\,\cdot\otimes n,\,\cdot\otimes n]$ with mass density $(\sum m_\alpha)/V$ multiplying $g$. The factors $i$ and its conjugate give a **subtraction** of the mixed product. Fixing one site gives the same static Hessian by a translation gauge change. Internal stationarity, including self-stress, leaves the preceding reciprocity proof intact. **A gapped basis cannot evade the zero-macrostress theorem.**

For a concrete gapped zero-stress cell put the second site at $e_x/3$. Two intersite bonds run by $e_x/3,-2e_x/3$, with $T=3,3/2$; their nodal forces cancel. A same-site $e_x$ bond has $T=-1$, cancelling their combined $xx$ virial. Add same-site bonds $(0,1,\pm1)$ with $T=0$. A common scalar law can assign $\phi''=2$ at the four distinct signed intervals. The relative optical squared speeds at zero are the eigenvalues of $2g(K_1+K_2)$ for unit site masses, all at least 9. Along $n=e_y$ only the last two bonds enter the affine symbol, the mixed block vanishes and the timelike acoustic squared speed is $-2$. This illustrates a growing branch despite internal tension and a stable optical gap.

**A singular basis really can change the conclusion.** If there is an internal kernel, eliminate only the invertible block. The remaining Bloch pencil contains translations, mechanisms, their masses and gradient couplings. Replacing $H^{-1}$ with a pseudoinverse silently discards part of this pencil. Even the existence of a differentiable stationary branch requires $E_{wF}$ to take values in $\operatorname{ran}H$. A completely decoupled spectator of zero stiffness leaves the old obstruction and adds zero modes. In the other direction the following *pair-crystal counterexample* has exclusively positive long-wave speeds and total $S=0$.

Take four interpenetrating translated graphs, initially with independent translations. The prototype cell of volume one has
$$
 S_*=\begin{pmatrix}1&-3/4&-5/6\\-3/4&1&-5/6\\-5/6&-5/6&2\end{pmatrix},
 \qquad C^{iiii}=100\,g_{ii}
$$
with the other components zero. An explicit realization uses once-counted integer offsets $e_x,e_y,e_u,(1,1,0),(2,0,1),(0,2,1)$. Specify a *single* smooth scalar law by Hermite interpolation of $\phi'$ in the table. The integral of the Hermite polynomial is one possible energy.

| $s$ | $\phi'$ | $\phi''$ |
|---:|---:|---:|
| $1/2$ | $41/12$ | $100$ |
| $-1/2$ | $17/6$ | $-100$ |
| $1$ | $-3/4$ | $0$ |
| $3/2$ | $-5/12$ | $0$ |

Substitution in the two Born sums gives the displayed tensors. For polarization $i$ the squared speed at unit density is $n^T(S_*+100e_i e_i^T)n$. Each of the three matrices is positive definite: its complementary principal pair has positive diagonal and determinant ($7/16$ or $47/36$), and expansion in entry $ii$ gives $\det(S_*+100e_i e_i^T)=-14/9+100\det(S_{*,\hat i\hat i})>0$. In fact the exact Bloch matrices are diagonal before changing frames, so positivity persists in a punctured neighborhood of zero.

Boost by $L=\left(\begin{smallmatrix}2&1&2\\1&2&2\\2&2&3\end{smallmatrix}\right)$ and apply the four quarter-turns about $u$ to four copies of this boosted graph. These are integral unit-determinant Lorentz transformations, preserving a common translation lattice. Each retains uniform hyperbolicity by polarization similarity and invertible pullback of $n$. The $uu$ entry of $LS_*L^T$ vanishes since $(2,2,3)S_*(2,2,3)^T=0$. Its metric trace is zero too. The four rotations cancel all mixed entries and average the spacelike block to half its trace times the identity, hence their total stress is zero. The mean-translation subspace alone is generally not invariant at nonzero wavevector. All twelve displacement branches are acoustic; crossings between independent branches are semisimple. Distinct basis offsets avoid coincident sites. Intergraph contacts with energy proportional to $(s-s_{\rm ref})^4$ can connect the graph without changing any of these linearizations. This engineered singular example establishes the limit of a universal no-go. It makes no claim of binding a freely cut finite specimen. The separate graphs carry stresses, and the vanishing of their total cell stress imposes no microscopic termination condition.

## 3. Exactly which prestress sign can help?

**Prestress criterion for existence of a local objective tangent.** At $F=I$ in signature $(d-1,1)$, there is a modulus $C$ with uniformly diagonalizable, strictly positive squared speeds in all directions **if and only if**
$$
             \exists\,\ell\ne0:\quad \ell^Tg^{-1}\ell=0,\qquad \ell^T S\ell>0 .
$$
For a *specified* $C$, the raised symbol equals its zero-stress symbol plus $(n^TSn/\rho)I$. It retains exactly the same eigenspaces and Jordan blocks. Thus for a uniformly real-diagonalizable zero-stress symbol the exact test is $n^TSn>-\rho\,\lambda_{\min}(g^{-1}Q_0(n)/\rho)$ in every unit direction. A scalar shift cannot repair a nonreal or defective branch. The existence criterion above permits general hyperelastic moduli.

**Necessity.** Adding $q\det F$ changes $S$ by $qg^{-1}$ and leaves the bulk acoustic tensor unchanged: the determinant is affine on rank-one lines, and polarization gives its vanishing acoustic matrix. It can change boundary tractions. If $S\le0$ on the null cone, some $S-qg\preceq0$. Indeed minimize the convex coercive function $\lambda_{\max}(S-qg)$ over $q$. Its one-sided slopes are the extreme Rayleigh quotients of $-g$ in the maximizing eigenspace, by the variational formula and compactness. At a minimum they bracket zero. Some unit maximizing vector is therefore null (interpolate in the eigenspace, or take the single vector if both slopes vanish). Its value is $\ell^TS\ell\le0$, proving the matrix inequality. Subtract the corresponding volume term and keep its adjusted strain Hessian fixed. Removing the remaining negative-semidefinite prestress *raises* every squared eigenvalue by the nonnegative scalar $-n^T(S-qg)n/\rho$. A hyperbolic initial tangent would give a zero-stress tangent with strictly positive spectrum everywhere. Section 2 rules this out. The same argument rules out even avoidance of the closed negative real axis.

**Sufficiency.** Choose a Lorentz frame whose time leg approaches a positive null direction by a large boost. After a spatial rotation the boosted $S_{uu}$ and $S_{11}$ have the same positive leading term of order $e^{2\lambda}$; the entries between direction 1 and transverse spatial directions are $O(e^\lambda)$, and the transverse block is bounded. This follows by substituting the boost legs $\cosh\lambda\,e_u+\sinh\lambda\,e_1$ and $\sinh\lambda\,e_u+\cosh\lambda\,e_1$ in the bilinear form. Hence $S_{\rm space}+S_{uu} I\succ0$ for a finite sufficiently large boost. Choose $-S_{uu}<a<\lambda_{\min}(S_{\rm space})$. In Astra's symmetric $b$-tensor construction use $b_{iu}=a$ for spatial $i$, all space-space entries $K$, and $b_{uu}=-K$. In detail $C^{iiii}=b_{ii}$, $C^{ijij}=-C^{iijj}=b_{ij}$ and their elastic symmetry images are the only nonzero entries. At unit density the bulk matrix is diagonal with entries $n^T S n+\epsilon_i\sum_A b_{iA}n_A^2$, $\epsilon_i=g_{ii}$. For a spatial row the time diagonal is $S_{uu}+a>0$ and $K I$ is added to its spatial block. For the time row its spatial block is $S_{\rm space}-aI\succ0$ and $K$ is added to its time diagonal. The ordinary positive-definite Schur test succeeds in all rows for large $K$. Transform the objective energy back to the original frame. The fixed polarization basis and compact unit sphere give uniform strong hyperbolicity. This proves the criterion.

In particular $S\prec0$, $S\preceq0$, and either sign of pure hydrostatic $S=-p g^{-1}$ all fail. The latter is *indefinite* for $p\ne0$; ordinary coordinate negative definiteness and hydrostatic pressure are distinct hypotheses. A positive ordinary eigenvalue by itself is insufficient, as $S=g^{-1}$ illustrates. Rank-one tension $S=2e_u e_u^T$ works, and so does mixed rank-two $S=\operatorname{diag}(-1/2,0,2)$, both already with $b_{ij}=\epsilon_i\epsilon_j$. Then $\rho c_i^2=n^T(S+g)n$ in every polarization. Arbitrarily small positive multiples of Astra's original $b$ added to this $b$ separate the three speeds everywhere while retaining positivity. For a timelike-normal free face take $S=\operatorname{diag}(2,2,0)$, $b_{ij}=-\epsilon_i\epsilon_j$. Here $S-g=I$. A nonzero rank-one negative arch stress fails the criterion on either span.

**Planetary load.** In Egan's uniform interior set $\alpha=4\pi G_N\rho/3$. Static balance at $F=I$ reads $\partial_A S^{iA}=\rho\alpha X^i$. An isotropic pressure has $dp=-\rho\,d\varphi$; the two free surfaces at $D=\pm R^2$ have different potentials, so no single such pressure vanishes on both in the connected interior. There is a simple anisotropic equilibrium with *both* tractions free:
$$
             S(X)=\tfrac12\rho\alpha(XX^T-Dg).
$$
Indeed $S\,gX=0$ and $\operatorname{div}(XX^T-Dg)=(4-2)X$. The vanishing traction permits extension by zero outside the matter without a surface force. At every $X\ne0$ this stress is positive on some null covector since $S(\ell,\ell)=\rho\alpha(\ell\cdot X)^2/2$ there. At the center it vanishes. This is a statically admissible answer to what planetary loading *can* supply. A body with a spatially specified stored energy linear in $G_F$ to this order realizes the stress; no equation in Egan fixes its elastic moduli, selects this stress over divergence-free additions, or proves it arises from microscopic repulsion. For a finite free body wholly immersed in the same linear external field, integration against $X$ instead yields $\int S=-\rho\alpha\int XX^T$ at $F=I$. The infinite-world solution cannot be substituted into this finite-volume virial while discarding its remote cut tractions. [Egan, interior force law](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html#GRAVITY)

## 4. The free-surface determinant

Work at unit density from here on. Use $N$ pointing *into* the half-space and a real $k\cdot N=0$. Reversing the sign of all tractions leaves their kernel unchanged. For a general tangent $\mathcal A=W_{FF}$, put $A=\mathcal A[N,N]$, $R=\mathcal A[N,k]$, $K=\mathcal A[k,k]$, contracting derivative indices in the given order. In the ansatz $e^{st+ik\cdot X+\kappa N\cdot X}v$ the normal pencil and traction are
$$
 [A\kappa^2+i(R+R^T)\kappa-K-s^2g]v=0,\qquad
 t=(A\kappa+iR)v.
$$
The determinant of the three traction columns on the decaying subspace is the Lopatinskii determinant. For strongly hyperbolic bulk with nonzero speeds $A$ is invertible. No root crosses the imaginary $\kappa$ axis for $\Re s>0$: that would be a real spatial covector with a growing temporal frequency. Deform $k$ to zero and $s$ to positive real, where $\kappa=\pm s/c_i(N)$. This proves the $3+3$ splitting counting multiplicities. At a defective decay root use a basis for the invariant space of Cauchy data $(v,\partial_N v)$, including generalized solutions. The ordered-Schur routine evaluates $[iR,\ A]$ on that space. Changes of nonsingular frame multiply the determinant by a nonzero factor. For uniformity take the limiting stable space from $\Re s>0$, normalize $|s|^2+|k|^2=1$, and use degree-one frequency scaling on derivative data.

For diagonal $S$ and a $b$-solid, define $c_{iA}=S_{AA}+\epsilon_i b_{iA}>0$ (these are **squared** speeds), choose coordinate normal $j$, and put
$$
 t_i=\sum_{a\ne j}c_{ia} k_a^2,\quad z=s^2,\quad
 p_i=\sqrt{c_{ij}}\sqrt{z+t_i},\qquad \kappa_i=-p_i/c_{ij}.
$$
Choose the square roots of positive real part, with one-sided limits on the cut. Work in lowered unknowns $g v$ and multiply the traction by $g$. The bulk columns are the coordinate vectors and the boundary matrix is
$$
 {\cal L}_{ii}=-\epsilon_i p_i,\qquad
 {\cal L}_{aj}=+i b_{aj}k_a,\qquad {\cal L}_{ja}=-i b_{aj}k_a\quad(a\ne j)
$$
with all other entries zero. Direct differentiation of $P=gFS$ gives the diagonal normal derivatives; $C^{ajaj}=b_{aj}$ and $C^{aajj}=-b_{aj}$ give the two tangential terms. The off-diagonal terms cancel in the bulk divergence but survive on the face. Up to an overall constant sign the determinant is
$$
 \left(\prod_{a\ne j}p_a\right)
 \left(p_j-\sum_{a\ne j}\epsilon_j\epsilon_a b_{aj}^2 k_a^2/p_a\right). \tag{1}
$$
Use its multiplied-out continuous value at glancing. For $k=0,\Re s>0$ it is nonzero. Homogeneity reduces the other cases to $|k|=1$.

### Genuinely traction-free equilibria

For $b_{ij}=\mu\epsilon_i\epsilon_j$, $S_{jj}=0$, all $p_i=p$ with $p^2=c_N(z+t)$, $c_N=\mu\epsilon_j>0,\ t=k^T(S+\mu g)k$. Formula (1) reduces exactly to
$$
                   \det{\cal L}=\pm p\,c_N\,(s^2+k^T S k).
$$
Thus every direction can be read off without a search. The $p=0$ branch is glancing, with zero depth decay and a nonzero limiting Cauchy vector of zero traction. On the second branch $p^2=\mu^2\epsilon_j k^Tgk$. When this is positive the solution is localized. For $k^TSk<0$ it grows at rate $\sqrt{-k^TSk}$, for positive $k^TSk$ it is a neutral Rayleigh wave. Zero gives a static surface mode. When $p^2<0$ the zero lies on the limiting oscillatory spectrum, with no decay into the interior. Coincidence $p=0$ is a glancing threshold. These distinctions matter for the uniform Kreiss condition, which fails at all such limiting zeros.

For $S=\operatorname{diag}(-1/2,0,2)$, $\mu=1,\ j=y$, the whole bulk has $c^2=\frac12n_x^2+n_y^2+n_u^2>0$. The surface is exponentially unstable precisely at $|k_x|>2|k_u|$. At $ |k_u|<|k_x|<2|k_u|$ it has localized neutral waves. At smaller $|k_x|$ the second branch is oscillatory in depth. For the positive-semidefinite variant $S=\operatorname{diag}(1,0,2)$, there are no growing waves and the localized branch is neutral wherever $|k_x|>|k_u|$. For $S=\operatorname{diag}(2,2,0),\mu=-1,j=u$ the determinant has no open-right-half-plane zero for any $k$; every nonzero $k$ has glancing and a limiting oscillatory zero. Thus zero normal prestress alone decides neither bulk stability nor the free-surface condition.

### Astra's original solid under fixed equilibrium traction

Take $S=3I$, $b=\left(\begin{smallmatrix}4&3&2\\3&2&1\\2&1&1\end{smallmatrix}\right)$. A fixed nominal load supplies $P_0N$, with zero incremental load. A follower pressure or a dynamical fluid would have its own incremental traction and determinant. The following result is for the prescribed zero incremental nominal traction. [Original material and support assumptions](../reviews/wave1-astra-dichronauts.md)

| Normal | Wavevector on the face | Result |
|---|---|---|
| $u$ | Every nonzero $k$ | No growing root. Limiting radiation zero, no localized Rayleigh wave. |
| $x$ or $y$ | Both tangential components nonzero | A growing, oscillating surface wave for **every** such direction. |
| $x$ or $y$ | Along the other spacelike axis | Neutral localized Rayleigh wave embedded in the decoupled timelike bulk continuum. |
| $x$ or $y$ | Along $u$ | No growing or localized wave. Limiting radiation zero. |

**Proof for time normal.** The secular bracket is $p_u+\sum b_{au}^2 k_a^2/p_a$. Every summand with nonzero coefficient has positive real part for $\Re s>0$. Below the bulk thresholds (evanescent in depth) the terms are positive real. On the cut put $z=-v+i0$, $h_i=\sqrt{c_{ij}(v-t_i)}$ for each propagating channel. With the normal and all coupled tangential channels propagating, the equation is $h_u=\sum b_{au}^2 k_a^2/h_a$. The left side increases and the right side decreases from infinity at the fastest coupled threshold to zero at infinity. Since $t_u$ is the slowest, there is one radiation zero. In intermediate intervals any coupled evanescent term has strictly positive real part. An uncoupled tangential polarization adds its own glancing zero. Complex conjugation covers the other frequency sign. The boundary determinant therefore lacks a uniform lower bound even on this face.

**Proof for space normal, including oblique directions.** Let $l$ be the other spacelike axis, $a=k_l^2$, $J=t_j,\ L=t_l,\ U=t_u,\ A_0=9a,\ B_0=b_{uj}^2(1-a)$. For $0<a<1$ the secular equation is
$$
                H(z)=p_j-A_0/p_l+B_0/p_u=0. \tag{2}
$$
Both material sign and the choice of square-root sheet are essential. Write $c_i=c_{ij}$. The constants for the two problems are

| $j$ | $(c_j,c_l,c_u)$ | $(J,L,U)$ | $B_0$ |
|---|---|---|---|
| $x$ | $(7,6,1)$ | $(5+a,4+a,2)$ | $4(1-a)$ |
| $y$ | $(5,6,2)$ | $(4+2a,5+2a,2-a)$ | $1-a$ |

Here $L=5+2a$ and $J=4+2a$ on the $y$-normal face because the remaining spacelike wave direction is $x$. At $z\ge-U$, $p_jp_l>A_0$: even their product at $-U$ is at least $\sqrt{30\cdot2\cdot3}>9$. There are no static, positive-real-$s$, or fully subsonic roots. At $a=1$, $B_0=0$, and $p_jp_l=A_0$ has exactly one root $z_0$ in $(-\min(J,L),-U)$, by strict monotonicity. For nonreal $z$ both square roots have arguments strictly between $0$ and $\pi/2$ or both strictly between $-\pi/2$ and $0$, so their product cannot equal $A_0>0$. Both fields in the real-root solution decay and the oscillatory $u$ field has zero amplitude. The remaining $p_u$ factor vanishes at its glancing threshold. At $a=0$ the coupled equation $p_jp_u=-B_0$ has no root off the cut: two square roots in the right half-plane cannot have negative real product. It has one radiation zero above the two thresholds, and the uncoupled $p_l$ has a glancing zero.

Starting just below $a=1$, the simple root $z_0$ goes into the **upper** half $z$-plane. On the upper lip $B_0/p_u=-iB_0/h_u$. The derivative of $p_j-A_0/p_l$ at $z_0$ is positive. The other first-order changes of coefficients are real. The implicit function theorem therefore gives $\Im z=B_0/(h_u H'(z_0))+O((1-a)^2)>0$, with the derivative at $a=1$. Its square root has $\Re s>0$.

For clarity, here is the continuation argument that rules out an unseen stable angular window. Zeros cannot escape to infinity on compact $a$-intervals because $H\sim\sqrt{c_jz}$. On either open interval with one or two propagating channels but not all three, (2) has either an uncancelled imaginary part from $B_0/p_u$ with the other two real, or a single nonzero real part. The multiplied determinant is nonzero at the $l,u$ thresholds since their couplings are nonzero. At the fastest-frequency end $v>\max(J,L)$ the zeros satisfy
$$
 B_0=f(v)=\sqrt{c_u(v-U)}
          \left(\sqrt{c_j(v-J)}+\frac{A_0}{\sqrt{c_l(v-L)}}\right).
$$
For $j=y$ the first summand alone is at least $\sqrt{10(L-U)(L-J)}>1$. This also excludes a zero there at the normal threshold by the intermediate-interval real part (at $v=J$, $-A_0/p_l\ne0$). For $j=x$, $J=L+1$, $f$ is strictly increasing. In fact $2\sqrt{v-U}\,f'/\sqrt{c_u}$ is
$$
 \sqrt7(2v-U-J)/\sqrt{v-J}
  -(A_0/\sqrt6)(L-U)/(v-L)^{3/2}>0.
$$
The inequality follows from $(w+1)^{3/2}/\sqrt w\ge3\sqrt3/2$ for $w=v-J>0$, $A_0\le9$, and $J-U>L-U$. Thus there is one simple radiation zero if $B_0>f(J)$ and none if $B_0<f(J)$. A simple cut zero stays on the cut locally by the real implicit equation for $v$. At equality use $p_j$ as the regular local parameter; $H=p_j+$ an analytic function of $p_j^2$, with derivative one at zero. On the imaginary $p_j$ axis that equation is purely imaginary, so its unique nearby zero stays on that axis (possibly on the other sheet). No open-half-plane zero can leave through this threshold. These are all real boundary points for the upper $z$-plane. The argument principle on small contours around the interior zeros preserves their number with multiplicity through collisions. Consequently an unstable zero persists on the whole connected interval $0<a<1$. Every interior zero supplies a decaying surface mode. Rescaling $k,s,\kappa$ together produces unbounded growth rate with frequency, violating a Hadamard wave estimate.

At $k_l^2=k_u^2=1/2$, numerical solutions are $s=0.05014410+2.06179326i$ on $x$ and $s=0.02189894+2.13185807i$ on $y$. Independently assembling the full 81-entry tangent and restricting its traction to the ordered stable Schur space gives a vanishing smallest singular value in both cases. Bulk dispersion alone misses both roots.

## 5. Loaded structures in three dimensions

### Direct dynamics and the standing block

For nodes of mass $m_i$, each step evaluates the current intervals, scatters $+TgR,-TgR$ at the endpoints, adds $-m_i\gamma e_y$, and multiplies by $g^{-1}/m_i$. Velocity Verlet integrates all unconstrained components. A fixed coordinate has a support reaction and zero support power. The monitored energy is $\sum m_i(\dot X_i^Tg\dot X_i/2+\gamma Y_i)+\sum\phi(s)$. There is no balancing array of reference forces. Storage and work per step are $O(V+E)$ for $V$ vertices and $E$ edges.

The block has $4\times5\times4$ unit masses, axes connected by the same regularized law in §1, and downward $\gamma=.01$. For the base-supported specimen the horizontal spacings solve $T(\epsilon d^2/2)=0$ on the longitudinally restoring branch. Number vertical links $j=0,\ldots,N_y-2$ from the base. The vertical balance $d_jT(d_j^2/2)=-(N_y-1-j)\gamma$ enforces every free nodal equation including the top row. Each horizontal surface is terminated simply by omitting neighbors beyond it. In the comparison specimen actual roller grips set lateral spacings to $1.2$ and hold top height. The top link then has the transmitted force $1.2T(1.2^2/2)>0$; count the remaining weights downward to determine the lower spacings. The fixed foundation takes all base components. These grips apply explicit boundary reactions and the top is in tension. Releasing them while retaining the foundation produces a transient. Passive isotropic ambient compression would not realize these grips.

The axis-bond Hessians are diagonal at these equilibria. A vertical chain contributes $T$ to the *raised* transverse stiffness of each polarized bond. The base-only specimen thus has a growing transverse mode. In the gripped specimen every $T>0$ and every $2s\phi''>0$ at the actual spacings; the scalar tangent graph weights are $T$ or $T+2s\phi''$. For every polarization the connected graph has a pin, so its Dirichlet quadratic form is positive and its linear motion bounded. The lowest $x$-polarized squared frequencies are $-0.09768242$ and $2.36782022$ respectively. A $10^{-5}$ modal displacement at rest evolves for four time units with amplitude ratios $1.889$ and $0.992$, as predicted by $\cosh(\sqrt{-\omega^2}t)$ and $\cos(\omega t)$.

A separate slab calculation tests the free-surface prediction directly in 3D. Fourier transform in the two tangential coordinates and use linear finite elements in depth with consistent elastic integration and lumped kinetic mass. The first node has the variational free traction and the far end is clamped. For element jump $Dq$, average $Mq$, and spacing $h$, the integrated normal stiffness uses $D^*AD/h$, the mixed stiffness $iD^*RM-iM^*R^TD$, and the tangential stiffness $h(M^*KM+D^*KD/12)$. This directly retains both boundary cross terms. For the mixed rank-two solid choose $k=(1,0,1/4)$, $s=\sqrt{3/8}$, $\kappa=-\sqrt{15/16}$. Initialize the vector null mode of (1) and its growing velocity. At depth 16 and $t=1$, halving $h$ from .16 to .08 reduces the surface displacement error by more than a factor of three against $e^s$ evolution. Both tangential derivatives and all three displacements participate.

### Slopes

For a frictionless guide $y=mh$ with horizontal span axis of sign $\epsilon$, substitution in the particle Lagrangian gives
$$
       (\epsilon+m^2)\ddot h=-\gamma m,\qquad
       \ddot y=-\gamma m^2/(\epsilon+m^2).
$$
With an $x$ span, height accelerates downward. With a $u$ span and $|m|<1$, it accelerates upward; with $|m|>1$ it accelerates downward faster than free fall. At $|m|=1,\epsilon=-1$ the constrained inertia vanishes and the loaded sliding equation is inconsistent. For example the vertical accelerations in units of $\gamma$ at slopes $1/2,2$ are $+1/3,-4/3$ on the mixed plane. This is a particle constrained to the face. A deformable embankment on a foundation has different admissible motions. [Egan, falling uphill](https://www.gregegan.net/DICHRONAUTS/00/DPDM.html#FUP) · [Egan, constrained inertia in toppling](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

In the wedge run a $5^3$ connected grid has a fixed horizontal foundation and a planar free top $Y=4+h/4$, once along each horizontal axis. The other two extents and initial lattice law agree. Cutting/stretching the columns initializes a loaded release, with no claim of initial equilibrium. At $\gamma=.01,\ t=.5,\ \Delta t=.01$, maximum absolute component displacements are .05567 for the $x$ span and .05317 for the $u$ span. Both mean heights decrease by about .00597. All three coordinates remain dynamical. In a second experiment an initially stress-free $4^3$ slab slides on an ideal frictionless planar guide. In the orthonormal tangent/normal frame just the basal normal coordinate is fixed; the lab potential $\gamma y$ is pulled back with that frame. On the steep mixed ramp the normal is timelike and the tangential span is spacelike. A basal node starting at the origin follows $\tfrac12 t^2\mathbf a_{\rm guide}$ to roundoff while the upper layers develop a different vertical velocity. At $t=.3,\gamma=.1$ the basal changes in height are $-.0009,+.0015,-.0060$ for the shallow $x$, shallow $u$, and steep $u$ cases respectively. A deforming foundation-supported wedge and matter free to slide on it have different motions.

### The arch thrust line, and why compression buckles

Parameterize the centerline by projected horizontal span $h$, with $r'=e_h+y'e_y$, $g(e_h,e_h)=\epsilon$. Let $w(h)$ be vertical weight per unit projected span and write the transmitted **raised** force as $V=-H r'$ for a two-force joint in coordinate compression. Force balance $V'=w e_y$ gives $H>0$ constant and
$$
   y''=-w/H,\qquad y(h)=y(0)+y'(0)h-H^{-1}\int_0^h(h-\xi)w(\xi)\,d\xi .
$$
The horizontal **covector** component is $-\epsilon H$; the vertical component is $-Hy'$. For uniform projected weight, supports at $\pm L/2$ and crown rise $f$ give $y=f(1-4h^2/L^2)$, $H=wL^2/(8f)$. This applies on both spans. For constant weight $w_0$ per unit proper arclength put $b=w_0/H$. Integration from a horizontal crown gives $y=y(0)-(\cosh(bh)-1)/b$ for a spacelike span, and $y=y(0)+(\cos(bh)-1)/b$ for the timelike span while $|bh|<\pi/2$. Indeed $y''=-b\sqrt{|\epsilon+y'^2|}$. At a null tangent normalized axial force and proper arclength cease to give a regular unit-tangent description. The projected-load vector balance itself has no division by the tangent norm. On each finite non-null tangent the invariant thrust magnitude is $H\sqrt{|\epsilon+y'^2|}$.

Define a dry contact by a signed natural interval $s_0\ne0$, signature $\sigma=\operatorname{sign}s_0$ and closure $c=[\sigma(s_0-s)]_+$. Its potential is $\sigma Kc^2/2$; thus $T=-Kc\le0$ for **both** causal types and the open joint transmits zero force. This law implements repulsion in the acceleration vector when the joint closes. A positive unsigned spring energy for shortening a timelike proper length would instead pull the two particles toward one another in coordinates. The criterion defining this masonry is joint opening and repulsion. For a ring built with that unsigned energy, a shortened timelike joint has $T>0$; vertical balance with positive downward weight would require an upward-curving funicular through that joint. The work conjugate to increasing proper length is $T\sigma\sqrt{2|s|}$, which changes sign across signatures. No coordinate-index stiffness or tensile tie is prescribed. The law is a model assumption for non-null contacts of fixed causal type, with finite stiffness and no friction, bending moment or adhesive strength. Evolution here stays on the original causal branches.

The barrel has ten equal projected segments, three nodes across its width and two courses in height. Each row follows the parabola, with transverse and inter-course dry joints joining the rows. Every free station has unit nodal mass. For spacing $d=L/10$, set $w=m\gamma/d$. Its form-found ring joint must have $T=-H/d$; making the natural interval $s_0=s+\sigma H/(dK)$ supplies exactly that closure. Cross joints initially just touch. At each interior node $T(r_{\rm next}-r_{\rm prev})$ is vertical and has magnitude $m\gamma$ because the central second difference of a quadratic is exact. The two abutments are the only pins. In the run $L=4,f=.6,K=40,\gamma=.04$. Each of the six rings carries $H=1/3$, and each abutment takes vertical reaction $1.32$ including its own masses. Its horizontal covector magnitude is 2 and the sign reverses between spans. An asymmetric displacement of one midspan row closes the joint on its advancing side, transfers force to its neighboring row, and opens the joint behind it. This is a discrete hinged, compression-only barrel, a limiting masonry model with no rotational stiffness assigned to a voussoir.

For a ring perturbation in the width direction, identical across the courses and width at a given station, every transverse and inter-course difference is unchanged to first order. The ring first interval variation vanishes. With pinned ends, each sine mode $v_i=\sin(q\pi i/10)$ has
$$
 \omega_q^2=\frac{4T}{m}\sin^2(q\pi/20)<0,\qquad 1\le q\le9 .
$$
Indeed raising the geometric stiffness $Tg$ gives $TI$ on either transverse polarization. A rank-one macroscopic ring stress also has $S(n,n)\propto T(r'\cdot n)^2\le0$. On the shallow $u$-arch the longitudinal proper-length sign differs all along the ring and a sliding particle would rise; the **raised transverse stiffness still has the same negative sign**. At $q=9$ the nonlinear 3D integrations on both spans amplify the $10^{-5}$ width kick by $3.1171$ after one time unit, agreeing with the linear cosh law to $10^{-4}$. Static thrust closure, a stable supported block, and stability of a free arch are therefore three distinct experimental outcomes. Finite-thickness voussoirs, friction, or a load-bearing outer medium would require their own constitutive and contact data.

### Suspension cables and bending-stiffened arches

**Hanging suspension cables.** Invert the parabolic arch ($L=4,\ N=10,\ d=L/N=0.4,\ \gamma=.04,\ m=1$) to crown sag $f=-0.6<0$, with $y_k=f(1-4h_k^2/L^2)$ and constant vertical second difference $\Delta^2 y=-8f/N^2=+0.048$. Nodal balance $T\Delta^2 y=m\gamma$ flips the scalar bond derivative to coordinate tension $T=+5/6>0$ and horizontal thrust $H=Td=1/3>0$ on **both** $(x,y)$ and $(u,y)$ spans. Each pinned abutment ($k=0,N$) supplies vertical reaction $+0.22$ (half the weight of the nine free nodes plus its own $0.04$ nodal weight) and horizontal **covector** reaction $\mp\epsilon H=\mp\epsilon/3$, whose raised support vector $\mp\frac13 e_h$ pulls outward on either span. In `FunicularJoint`, $\delta=s-s_{\rm ref}$ has taut tension $\phi'(s)=T+U\delta$ ($U=\phi''(s_{\rm ref})$), truncated continuously at zero on the slack branch $T+U\delta\le0$ with $C^1$ constant energy $-T^2/(2U)$ when $T>0$ and $U\ne0$ (and kept bilateral when $T\le0$ or $U=0$).

Because every equilibrium chord $R_e=d\,e_h+\Delta y_e\,e_y$ has zero out-of-plane width component, $(\ell_e)_w=(gR_e)_w=0$ decouples the nine width degrees of freedom from the eighteen in-plane coordinates. On the width polarization $g_{ww}=-\epsilon$, the bond covector stiffness $Tg_{ww}=-\epsilon T$ and nodal inertia $mg_{ww}=-\epsilon m$ cancel signs upon index raising, yielding the positive Dirichlet operator $(T/m)\Delta_{\rm Dir}$ on **both** $(x,y)$ and $(u,y)$ spans:
$$
 \omega_{q,{\rm width}}^2=\frac{T}{m}\lambda_q
  =\frac{4T}{m}\sin^2\!\left(\frac{q\pi}{2N}\right)>0,
 \qquad \lambda_q=4\sin^2\!\left(\frac{q\pi}{2N}\right),\quad 1\le q\le N-1,
$$
spanning $[0.081572,\,3.251761]$ for $N=10$.

In the span–vertical plane ($g_2=\operatorname{diag}(\epsilon,1)$ on $(h,y)$), the bond Hessian $K_R=Tg+U(gR)(gR)^T$ raises to $g_2^{-1}K_R^{(2)}=TI_2+UR\ell^T$ ($\ell=g_2R$). On the $g_2$-orthogonal pair $\{n_e,R_e\}$ with $n_e=(-\Delta y_e,\epsilon d)^T$ ($\ell_e^T n_e=0$, $\ell_e^T R_e=2s_e$), each single bond has raised eigenvalues $T$ (transverse in-plane) and $T+2s_e U$ (longitudinal), and covector pairings $n_e^T K_{R_e}^{(2)}n_e=2\epsilon s_e T$, $R_e^T K_{R_e}^{(2)}R_e=2s_e(T+2s_e U)$. This separates three regimes:

1. **Spacelike $(x,y)$ cable ($\epsilon=+1,\ s_e\in[0.080288,0.103328]>0,\ M_2=mI_{18}\succ0$).** At $U=+40$, both $T>0$ and $T+2s_e U>0$, so the global covector stiffness $K\succ0$ is positive definite on a positive kinetic metric: all 18 in-plane $\omega^2\in[0.156082,\,29.668810]$ are real and positive, and finite-amplitude 3D motion under random displacement/velocity kicks over $t=48$ ($\Delta t=0.04$) remains bounded and taut ($\max|\delta X|<0.008$, $\min T_e=0.714>0.7$).
2. **Shallow $(u,y)$ cable ($\epsilon=-1,\ |\Delta y_e/d|\le0.54<1,\ s_e\in[-0.079712,-0.056672]<0$, kinetic metric $\operatorname{diag}(1,-1)$ on $(y,u)$) at large positive $U=+40$.** Because $s_e<0$, $U=+40$ makes $T+2s_e U\in[-5.544,-3.700]<0$, so $2s_e(T+2s_e U)>0$ and $-2s_e T>0$: every $K_{R_e}^{(2)}\succ0$ is Euclidean positive definite, hence $K\succ0$ fails to flip the negative $u$-mass sign when raised by $g^{-1}$. By Sylvester's law of inertia on $K^{1/2}M_2^{-1}K^{1/2}$, the 18 real in-plane eigenvalues have inertia $(9,9)$, with **9 negative longitudinal modes** down to $-20.905255$ (and 9 positive up to $3.265841$), driving slack collapse within $t=1$ ($\max|\delta X|>0.08$, $\min T_e=0$).
3. **Shallow $(u,y)$ cable at small nonnegative $U\in\{0,0.1\}$ vs. negative $U=-40$.** Keeping $U\ge0$ small preserves $T+2s_e U>0$ on $s_e<0$, so $(K_{R_e})_{uu}=-T+Ud^2<0$ stays negative and multiplying by $g^{-1}=\operatorname{diag}(1,1,-1)$ produces **positive** raised $u$-stiffness. At $U=0$, $g^{-1}K_R=(T/m)I_3$ gives 9 three-fold degenerate positive levels $(T/m)\lambda_q\ge0.081572$. Because $\Delta y_e$ is odd across midspan while $(v_{e+1}^{(q)}-v_e^{(q)})^2$ is even for each sine mode $q$, first-order degenerate perturbation within every $(y,u)$ pair is diagonal with real shifts $+(U/m)\alpha_q$ and $-(U/m)d^2\lambda_q$, splitting each double root along the real axis without Krein collision for small $|U|$. At both $U=0$ and $U=0.1$, **all 27 modes are real and strictly positive** ($\min\omega^2=0.081572$ and $0.080009>0.079$), and nonlinear 3D gravity motion at $U=0.1$ stays bounded and taut over $t=48$ ($\max|\delta X|=0.00761<0.008$, $\min T_e=0.833>0.7$). By contrast, choosing $U=-40$ to enforce $T+2s_e U>0$ at large stiffness pushes negative-Krein $u$-branches across opposite-parity positive-Krein $y$-branches in the non-Hermitian operator $M_2^{-1}K$, inducing complex Krein flutter ($\max|\Im\omega^2|=0.1728>0.17$, alongside $\min\Re\omega^2=-9.03\times10^{-5}<-8\times10^{-5}$).

**Second-gradient bending and critical arch modulus.** On a compressive arch ($f=+0.6,\ T=-5/6<0,\ H=1/3$), define Lorentz-objective discrete ring bending (`RingBending`) on interior station triples $(k-1,k,k+1)$ via unscaled second differences $\tau_k=X_{k+1}-2X_k+X_{k-1}$:
$$
 V_{\rm bend}=\sum_{k=1}^{N-1}\Big(\tfrac12\kappa_{\rm bend}\,\tau_k^Tg\tau_k-M_0^T\tau_k\Big),
 \qquad M_0=\kappa_{\rm bend}\,\Delta^2 y\,e_y.
$$
Since $\sum_{k=1}^{N-1}\tau_k=(X_N-X_{N-1})-(X_1-X_0)$ telescopes to the two end chords, $M_0$ supplies equal and opposite dead abutment moments balancing the parabolic curvature $\tau_k^{(0)}=\Delta^2 y\,e_y=(m\gamma/T)e_y$. Every equilibrium moment covector $\kappa_{\rm bend}g\tau_k^{(0)}-M_0$ vanishes, preserving exact static nodal balance (including at $k=1,N-1$) while leaving zero incremental moment at the pins $k=0,N$. Restricting $\tau_k$ to the $N-1$ free interior nodes gives $-\Delta_{\rm Dir}$, so its Hessian is $\kappa_{\rm bend}(\Delta_{\rm Dir}^2\otimes g)$; raising with $M^{-1}=\frac1m(I_{N-1}\otimes g^{-1})$ cancels $g^{-1}g=I_3$ in **all three** polarizations.

Combining compressive prestress $T=-|T|=-H/(L/N)$ with $\kappa_{\rm bend}$ yields the exact pinned spectrum (for all width modes at any $U$, and for all 27 modes of the mortared arch at $U=0$):
$$
 \omega_q^2=\frac{\lambda_q}{m}\big(-|T|+\kappa_{\rm bend}\lambda_q\big),
 \qquad \lambda_q=4\sin^2\!\left(\frac{q\pi}{2N}\right),\quad 1\le q\le N-1.
$$
Because $\lambda_q$ increases with $q$, the fundamental $q=1$ crosses zero last, fixing the exact critical modulus
$$
 \kappa_{\rm crit}=\frac{|T|}{4\sin^2(\pi/(2N))}
  =\frac{H}{(L/N)\,4\sin^2(\pi/(2N))}\approx8.51322046
 \qquad(H=\tfrac13,\ L=4,\ N=10).
$$
With nonzero axial curvature on the mortared arch (`funicular_ring(..., height=0.6)`), the $(x,y)$ span at $U=+40$ adds positive semidefinite covector stiffness $U\ell_e\ell_e^T\succeq0$ on a Euclidean kinetic metric, so $\kappa_{\rm bend}=1.01\,\kappa_{\rm crit}$ already stabilizes **all 27 modes** ($\omega^2\in[0.000816,\,153.309]$). On the shallow $(u,y)$ span with $U=-40$ ($T+2s_e U>0$), $\kappa_{\rm bend}=1.01\,\kappa_{\rm crit}$ stabilizes the width modes but fails in-plane ($\min\Re\omega^2=-0.0875$, $\max|\Im\omega^2|=4.632$) because $UR_e\ell_e^T$ still couples nearby opposite-Krein branches; increasing bending to $\kappa_{\rm bend}=10\,\kappa_{\rm crit}$ separates the $\kappa_{\rm bend}\lambda_q^2$ levels past the axial coupling scale and stabilizes **all 27 modes** ($\omega^2\in[0.62239,\,1317.86]$, $\Im\omega^2=0$). Finally, adding bonded ring bending along each of the six rings of the two-course dry-joint barrel `masonry_arch` leaves cross-joint intervals unperturbed to first order under a uniform $q=1$ width kick $10^{-5}\sin(\pi(h+2)/4)$ while ring joints remain closed ($10^{-10}\ll |T|/K=1/48$). Over $t=5$ ($200$ Verlet steps at $\Delta t=0.025$) on both $(x,y)$ and $(u,y)$ barrels, $\omega_1^2=(\text{factor}-1)\frac56\lambda_1$ switches cleanly from hyperbolic buckling at $0.5\,\kappa_{\rm crit}$ ($\omega_1^2=-0.040786$, amplification $\cosh(5\sqrt{-\omega_1^2})=1.55465$) to cosine oscillation at $1.5\,\kappa_{\rm crit}$ ($\omega_1^2=+0.040786$, factor $\cos(5\omega_1)=0.53205$), matching 3D nonlinear evolution to $2\times10^{-9}$.
