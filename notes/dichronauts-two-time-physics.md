# Which clock can evolve a solid in *Dichronauts*?

An acoustic characteristic can lie wholly in a negative-definite spacetime plane. As a solid turns in that plane, a sound ray first becomes simultaneous in the laboratory, then runs backwards on the laboratory clock. The solid can remain smooth throughout. This gives an exact material-dependent limit on the use of a clock for initial data. A scalar field with the spacetime metric itself as its principal symbol has a different problem. Even in the rest laboratory, prescription of arbitrary data requires control of exponentially growing modes.

We use light speed one, put covectors in the order $(x,y,u,t)$, and use angular frequency in the phase $k\cdot x-\omega t$. Section 1 concerns bulk tangent equations, §2 treats boundary-driven acceleration, common clocks and sliding contact, §3 treats interacting real fields, and §4 treats a flexible string in ordinary Minkowski spacetime. The corresponding routines are in [two_time_physics.py](../dichronauts/two_time_physics.py).

> *Attribution:* The theorems, proofs, solvers, and verification tests in this note, [two_time_physics.py](../dichronauts/two_time_physics.py), and [test_two_time_physics.py](../tests/test_two_time_physics.py) are due to **GPT-6.2 Astra**.

## 1. Hyperelasticity with two negative directions

Let $F^A{}_\mu=\partial_\mu f^A$ have rank three and a timelike kernel. Choose locally one of its two unit generators $U$, with $g(U,U)=-1$. Only this choice of flow orientation is required. Write $H^{AB}=F^A{}_\mu g^{\mu\nu}F^B{}_\nu$, $D_{AB}=(H^{-1})_{AB}$, $F^{A\mu}=g^{\mu\nu}F^A{}_\nu$. Restriction identifies $U^\perp$ with the material tangent space, whose induced metric is $D$. Indeed,
$$
h_{\mu\nu}=g_{\mu\nu}+U_\mu U_\nu=F^A{}_\mu D_{AB}F^B{}_\nu .
$$
Both sides vanish on $U$ and agree on the basis $F^{A\mu}$ of its complement. Thus $D$ and $H$ have inertia $(2,1,0)$. A reference metric $G$ of the same inertia specifies zero strain by $D=G$. Stress there is a separate constitutive choice.

Choose material number form $\Omega=\nu(X)\sqrt{|\det G|}\,d^3X$ in oriented coordinates, $\nu>0$. Its pullback annihilates $U$. The determinant formula for the squared norm of a three-form gives
$$
 n^2=-\tfrac1{3!}(f^*\Omega)_{\alpha\beta\gamma}(f^*\Omega)^{\alpha\beta\gamma}
     =\nu^2|\det G|\,|\det H|=\nu^2\det(GH),\qquad n>0.
$$
Each determinant in the product is negative. The material three-volume has negative squared norm, in contrast to the Lorentzian formula (4.5) of Beig and Schmidt. The oriented current dual to the closed pullback is $\pm nU$, hence $\nabla_\mu(nU^\mu)=0$. Differentiation at fixed $X$ gives $2\,dn=n D_{AB}dH^{AB}$.

**Proposition 1 (stress and symbol).** Take action $-\int\rho\,dV_g$, $\rho=n\epsilon(X,H)$, and set $\tau_{AB}=2\partial\epsilon/\partial H^{AB}$ with symmetric-matrix derivatives. Then
$$
 T_{\mu\nu}=\rho U_\mu U_\nu+n\tau_{AB}F^A{}_\mu F^B{}_\nu,\qquad
 M_{AB}(k)=-\mu_{AB}(U\cdot k)^2+\mathcal U_{ACBD}p^C p^D,\quad
 p^C=F^{C\mu}k_\mu,
$$
where
$$
\begin{split}
 \mu_{AB}&=n(\epsilon D_{AB}+\tau_{AB}),\\
 \mathcal U_{ACBD}/n&=\tau_{AB}D_{CD}+\tau_{AC}D_{BD}+D_{AC}\tau_{BD}
 +4\epsilon_{,AC\,BD}
 +\epsilon(D_{AC}D_{BD}-D_{AD}D_{BC}).
\end{split}
$$

*Proof.* $2\rho_{,AB}=\mu_{AB}$. Metric variation gives $T=2\rho_{,AB}F^A F^B-\rho g$, which yields the stated decomposition. Material variation gives $\nabla_\mu(\partial\rho/\partial F^A{}_\mu)=\partial\rho/\partial X^A$ in body coordinates. Its principal tensor is the Hessian
$$
 M^{\mu\nu}{}_{AB}=2\rho_{,AB}g^{\mu\nu}
                 +4\rho_{,AC\,BD}F^{C\mu}F^{D\nu}.
$$
Use $g^{\mu\nu}=D_{CD}F^{C\mu}F^{D\nu}-U^\mu U^\nu$ and $dD=-D(dH)D$. The two $\epsilon D_{AB}D_{CD}$ terms cancel. The remaining determinant term is antisymmetric in $C,D$ and drops out on $k\otimes k$. This calculation uses the constitutive derivatives of Beig and Schmidt, §§2–4. Their positive-mass symmetrizer uses a positive material metric. Here even the unstressed inertial form is indefinite. Tahvildar-Zadeh's small-shear characteristic analysis likewise assumes ordinary Lorentzian spacetime. [Beig and Schmidt, *CQG* **20**, 889–904 (2003)](https://arxiv.org/abs/gr-qc/0211054) · [Tahvildar-Zadeh, *Ann. IHP A* **69**, 275–307 (1998)](https://www.numdam.org/item/AIHPA_1998__69_3_275_0/)

For example, in a $D$-orthonormal material frame $D=J=\mathrm{diag}(1,1,-1)$, $\epsilon>\|\tau\|_{2\to2}$ suffices to preserve inertia $(2,1,0)$. Along $\epsilon J+s\tau$, $0\le s\le1$, the smallest singular value is at least $\epsilon-\|\tau\|$. This bound is sharp for arbitrary stresses of a given norm. An exact test at a specified state is $\det(\epsilon J+\tau)<0$ and $\lambda_{\max}(\epsilon J+\tau)>0$, by counting signs of the three real eigenvalues. A stress of either sign can change the number of inertial directions.

### An exact uplift of the grained material

In reference units $n_0=1$, set $G=J$, $E=(D-G)/2$ and
$$
 \epsilon=e+S:E+\tfrac12 C[E,E].
$$
Here $S,C$ are the stress and modulus in the *placement* formulation of [Wave 1, Theorems 3.2–3.3](dichronauts-matter.md). At $F_\mathrm{space}=I$, $\tau=-JSJ$ and $\mu=eJ-JSJ$. Tension in the placement energy contributes negative pressure to the stress–energy tensor.

For completeness, a static rank-one variation $F_\mathrm{space}=I+s\,a k^T$ has $n=1+s\alpha$, $\alpha=k^Ta$, near $s=0$. Its inverse is $I-s\,a k^T/(1+s\alpha)$ and $D=F_\mathrm{space}^{-T}JF_\mathrm{space}^{-1}$. Consequently
$$
 (nE)'(0)=-Ja\odot k,\qquad (nE)''(0)=(a^TJa)kk^T
$$
where $\odot$ symmetrizes with factor $1/2$. The second variation in this direction is exactly $a^TQ(k)a=(a^TJa)(k^TSk)+C[Ja\odot k,Ja\odot k]$. This also proves that the determinant piece $en$ supplies no rank-one static stiffness. At $S=0$ the obstruction in Wave 1 applies verbatim, since scaling the mass $J$ by $e>0$ preserves the forbidden spectral half-line. In ordinary time units $e=m_0 c_{\rm light}^2+O(1)$, the inertial matrix divided by $c_{\rm light}^2$ tends to $m_0J$ and $Q$ is fixed. This is the small-sound-speed limit. Comparing stresses alone to $e$ does not bound sound speeds unless the moduli are small on that scale too.

For Astra's $S=3I$ and symmetric rows $b_1=(4,3,2)$, $b_2=(3,2,1)$, $b_3=(2,1,1)$, the minor and major symmetries with $C^{ijij}=-C^{iijj}=b_{ij}$ for $i\ne j$, $C^{iiii}=b_{ii}$, cancel every off-diagonal acoustic entry. The three rest sheets $\omega'^2=\sum_j d_{ij}k_j'^2$ have row coefficients
$$
 d_{1j}=\frac{3+b_{1j}}{e-3},\qquad d_{2j}=\frac{3+b_{2j}}{e-3},\qquad
 d_{3j}=\frac{3-b_{3j}}{e+3}.
$$
For $e>3$ these are positive and strictly ordered by row in each column, so every nonzero spatial direction has six distinct roots. At $e=3$ two inertias vanish. Maintaining the static reference tractions or using a bulk cell remains necessary.

## 2. The compact rotation theorem

The unit flow and the third rest vector are $U=(0,0,\sin\theta,\cos\theta)$ and $Z=(0,0,\cos\theta,-\sin\theta)$. They have norms $-1$, mutual product zero, and the other two axes are unchanged. Lab motion has $v_u=\tan\theta$. At $\pi/2$, $U=\partial_u$ and $Z=-\partial_t$. The rest time covector is $-U^\flat$.

**Theorem 2.** Suppose the frozen constitutive pencil above has six simple real rest-frequency roots for each nonzero rest spatial covector and $\det\mu\ne0$. Let $c_*$ be the largest positive rest *phase* speed at unit axial spatial covector $du'$ ($c_*^{-1}$ is the smallest positive axial slowness). In three spatial dimensions, lab $dt$ is a hyperbolic direction exactly for
$$
 0\le\theta<\theta_* = \arctan(1/c_*),\qquad 0\le\theta\le\pi/2 .
$$
At equality the slice is characteristic. At greater angles either another sheet makes it characteristic, or some real spatial frequency has a nonreal pair. Axial data alone never exhibit such a pair.

*Proof for an arbitrary grain.* Write $P(\sigma,\xi)=\det[-\mu\sigma^2+Q(\xi)]$ in the rest frame. Its positive roots $h_i(\xi)$ are smooth, even and homogeneous of degree one for $\xi\ne0$ by strictness and the implicit function theorem. A zero root would be at least double. Every nonzero real characteristic point is smooth, since $P_\sigma\ne0$ there. In frequency coordinates the lab-time line direction is $d=(\cos\theta,\sin\theta\,e_3)$. Thus $P(d)$ is proportional to $\prod_i(\cos^2\theta-h_i(e_3)^2\sin^2\theta)$. The first zero is the stated angle.

Here are details that turn this first zero into an iff. For $P(d)\ne0$, hyperbolicity means every real line parallel to $d$ meets the degree-six surface in six real roots counted with multiplicity. A hyperbolic line through a smooth zero $z$ must cross it simply. Indeed if the multiplicity were $r\ge2$, displace the line to $z+\varepsilon b+sd$ with $DP(z)b\ne0$. On the scale $s=|\varepsilon|^{1/r}w$ the rescaled polynomial converges on bounded sets to $Aw^r\pm DP(z)b$, $A\ne0$. At least one sign gives a simple nonreal root which persists under the displacement. This proves the claim. Along an interval with $P(d)\ne0$ the hyperbolic directions are closed by continuity of polynomial roots. They are open here as well. Use the compact unit sphere in $d^\perp$ for base points of lines, simple roots there, and the nonzero leading coefficient. Compactness and continuity preserve all real simple roots under small changes of $d$. Homogeneity and translation along $d$ cover the other lines. The interval from zero to the first wall therefore consists of hyperbolic directions.

Beyond that wall, on the outer sheet $\sigma=h_*(\xi)$ the crossing derivative of $\sigma-h_*(\xi)$ along $d$ equals $\cos\theta-\sin\theta\,\partial_3 h_*(\xi)$. At $\xi=\pm e_3$ the two values have opposite signs by evenness and Euler's identity. Connectedness of the direction sphere supplies a tangent line. When $P(d)\ne0$ the preceding displacement argument gives a nonreal frequency. It yields an open set of bad wavevectors, and homogeneity scales the growth rate without bound. This argument needs at least two spatial dimensions. It specifies existence even when the individual sheets are not quadrics.

*Explicit discriminants.* Put $C=\cos\theta$, $S=\sin\theta$ in this paragraph. For $k_x=k_y=0$ each axial factor is $(C\omega-Sk_u)^2-c^2(Ck_u+S\omega)^2$. For an ellipsoidal sheet, put $D_\perp=c_x^2 k_x^2+c_y^2 k_y^2$. Subtracting $D_\perp$ gives exactly
$$
 A\omega^2-2(1+c^2)CS k_u\omega+(S^2-c^2 C^2)k_u^2-D_\perp=0,\quad A=C^2-c^2 S^2,
$$
$$
 \Delta=4[c^2 k_u^2+A D_\perp].
$$
Indeed $(1+c^2)^2C^2S^2-(C^2-c^2S^2)(S^2-c^2C^2)=c^2$. In 1+1 dimensions with $k_u\ne0$ the roots are $k_u(S\pm cC)/(C\mp cS)$. Both stay real on either side. One passes through projective infinity at the wall and the finite root stays simple. With $k_u=0$ and $D_\perp>0$ the wall equation has no finite root. Beyond it the exact bad wedge is $D_\perp>c^2 k_u^2/|A|$, with growth $\sqrt{|A|D_\perp-c^2 k_u^2}/|A|$. A small transverse component at fixed nonzero $k_u$ can leave both roots real. At $\theta=\pi/2$ pure transverse data still fail. This explicitly distinguishes divergence of a coordinate speed from collision at a finite frequency. For the grained material $c_*^2=5/(e-3)$, so $v_*=\sqrt{(e-3)/5}$ can be on either side of one.

### 2.1. A slab driven at one face

**Theorem 2a.** There is a source-free relativistic grain with a free axial face, positive energy density and six simple real rest roots throughout the slab precisely on the branch $0<a\ell<1/(6e)$, $e\ge8$. At the limiting thickness the longitudinal axial speed vanishes at the **driven** face. A transverse shear pulse crosses every local lab-clock wall in central proper time.

Use the same inverse-strain energy as in §1, with $S^0=\operatorname{diag}(3,3,0)$ and the same $b$ except $b_{33}=-1$. With transverse stretches one, the original $S=3I$, $b_{33}=1$ grain has only one free axial state, at $E_{33}=-3$. There the longitudinal static stiffness is positive and its inertia is negative at positive energy density. Even the axial frequency fails to be real. The change of normal tangent modulus and prestress in the present example preserves the lateral tension that supplies shear stiffness.

*Equilibrium.* Put $r=a^{-1}(-\cos a\tau,\sin a\tau)$ in $(u,t)$ and use the tube $r+zZ(a\tau)$ locally in angle. Its metric is $dx^2+dy^2-dz^2-L^2d\tau^2$, $L=1-az$. Keep $x,y$ periodic, let $f=(x,y,F(z))$, $s=F'>0$, and write $v=s^{-2}$ for the squared axial placement stretch. Then $n=s$, $E_{33}=(1-v)/2$ and
$$
 \rho(s)=s\epsilon,\quad \epsilon=e-(1-v)^2/8,\qquad
 p(s):=\rho'(s)=e+(3v^2-2v-1)/8 .
$$
The first two label equations vanish by translation symmetry. The third is $d(Lp)/dz=0$. Metric variation gives $T^{zz}=\rho-sp$, $T^{\tau\tau}=\rho/L^2$ and zero shear. Indeed $\nabla_\mu T^{\mu z}=0$ reads $(LT^{zz})'-L'\rho=-s(Lp)'=0$. The vacuum face $z=\ell$ has $T^{zz}=0$, hence $v=1$ and $p=e$. The constant flux and its unique continuation from that face are
$$
 Lp=eL(\ell),\qquad
 v(z)=\frac{1+2\sqrt{1-6ea(\ell-z)/L(z)}}3,\qquad
 F(z)=\int_0^z v(\xi)^{-1/2}\,d\xi .
$$
Only $z=0$ needs applied traction, of normal stress $T^{zz}(0)=s v(1-v)/2$ there. The discriminant first vanishes at $z=0$ when $a\ell=1/(6e)$, well before the coordinate horizon. A thicker tube has no real continuation to the actuator. This threshold depends on the constitutive law and on which face is driven.

*Bulk check.* Set $l_i=(1,1,\sqrt v)_i$, $j_i=J_{ii}$ and $S_i=(2+v,(5+v)/2,(v-1)/2)_i$, the current material tensions. In physical displacement variables the signed inertia and the coefficient of $k_j^2$ in sheet $i$ are
$$
 m_i=s(\epsilon j_i-l_i^2 S_i),\qquad
 q_{ij}=s l_j^2(j_i S_j+l_i^2 b_{ij}),\qquad d_{ij}=q_{ij}/m_i .
$$
To obtain $q$, pull a spatial wave covector back by the placement gradient $B=\operatorname{diag}(l_i)$. The second placement variation is $J_{ii}\sum S_j(l_j k_j)^2$ plus the modulus term from $JB$ on both polarization indices. The $C^{iijj}=-C^{ijij}$ cancellation holds at diagonal $B$. Changing integration volume supplies $s$. For $m$, Proposition 1 gives $s(\epsilon J-JBSB^TJ)$ after transforming label increments to displacements.

For $1/3<v\le1$, $m_1,m_2>0$ and $m_3=-sp<0$. The three numerators of row 3 after removing the common $l_j^2$ and reversing sign are $2-v,(5-v)/2,(3v-1)/2$. Each is positive and at most $S_j+b_{2j}$, while $p>\epsilon-S_2$. Row 1 adds one to each row-2 numerator and adds $(1-v)/2$ to its denominator. Since $S_j+b_{2j}\le6$ and $\epsilon-S_2>4$, the row-1 ratios are strictly larger. Thus $d_{1j}>d_{2j}>d_{3j}>0$ in every column. At the fold $d_{33}=v(3v-1)/(2p)=0$ while all inertias remain invertible. At the free face the tangential tensions are both three. A reference-null vector such as $(1,0,1)$ has positive stress quadratic form there.

*Pulse.* Take displacement along $x$, independent of $x$, with transverse dependence $e^{ik_y y}$. Reflection in $x$ decouples it. The quadratic action gives
$$
 M w_{\tau\tau}=(K w_z)_z-Vw,\qquad
 M=m_1/L,\quad K=Lq_{13},\quad V=Lq_{12}k_y^2 .
$$
Both ends have zero incremental shear traction $Kw_z=0$ and the normal loading receives no linear correction from this shear. On every subcritical closed slab $M,K$ are smooth and bounded away from zero. Integration by parts conserves $\int (M|w_\tau|^2+K|w_z|^2+V|w|^2)\,dz/2$. The regular Neumann Sturm–Liouville operator in $L^2(M\,dz)$ evolves smooth compatible data for all $\tau$ by its cosine and sine propagators. An axial outgoing characteristic has $dz/d\tau=L\sqrt{d_{13}}$, so $dt/d\tau=L(\cos a\tau-\sqrt{d_{13}}\sin a\tau)$. The lab slice is characteristic at $a\tau=\theta_*(z)=\arctan(1/\sqrt{d_{13}(z)})$. For $e=12$, $a=1$, $a\ell=0.8/72$, the free and driven faces reach the wall at $1.130286$ and $1.233981$ respectively. The flux-difference evolution in `slab_shear_wave` propagates a pulse with $k_y=90$ from $\tau=1.12$ to $1.24$ with reflecting faces. The maximum sampled displacement discrepancy between successive meshes falls from $0.1153$ (48 and 96 cells) to $0.0225$ (96 and 192 cells). Local proper time at fixed $z$ is $L\,d\tau$.

### 2.2. Common clocks on the projective circle

**Theorem 2b.** The constant time-plane clocks of body $m$ form the open arc $I_m$ of radius $\alpha_m=\arctan(1/c_{*,m})$ about $\theta_m$ modulo $\pi$. This follows from Theorem 2 by a common rotation and sign reversal of the covector. A common clock exists precisely when the **closed** arcs about $\theta_m+\pi/2$ of radii $\beta_m=\arctan c_{*,m}$ leave a gap. For the diagonal sheets here this also decides existence among **all spacetime hyperplane normals**. In each rest frame the clock components must satisfy $k_T^2>d_{ix}k_x^2+d_{iy}k_y^2+d_{iz}k_Z^2$ for every sheet. Dropping $k_x,k_y$ preserves every inequality and leaves the same time-plane projection for all bodies. Extending this last projection argument to a grain with mixed axial–transverse terms would require a separate hypothesis.

For identical bodies the cover criterion is exactly $g_{\max}\le 2\beta$, where $g_{\max}$ is the largest cyclic gap between consecutive sorted body angles (including the wrap). Each gap is covered from its two ends. Two bodies therefore have disjoint good arcs for oriented separation $\Delta\in[2\alpha,\pi-2\alpha]$ mod $\pi$ if $c_*\ge1$. If $c_*<1$, every pair shares the midpoint clock along its shortest projective arc. For $N$ equally spaced bodies the gap is $\pi/N$. At arbitrary placements at least one gap is this large, so the **minimum possible** number that kills all common clocks is
$$
 N_{\min}=\left\lceil\frac{\pi}{2\arctan c_*}\right\rceil .
$$
Equality suffices because characteristic endpoints are excluded. Three equally spaced bodies suffice already at $c_*=1/\sqrt3$. Coincident bodies can share a clock for any $N$. This is an obstruction to a common affine time, and to a common differential at a point where the cones must coexist. Bodies confined to disjoint regions can admit a time function whose differential varies across space. The arc calculation alone does not decide existence of such a foliation.

### 2.3. A frictionless sliding contact can grow on a common clock

**Theorem 2c.** Two identical, strictly hyperbolic grains can have positive compressive contact pressure, no exponentially growing surface mode at zero slip, and a decaying-in-depth, exponentially growing mode at a relative angle strictly inside their common-clock regime.

*Contact determinant.* Take an unstrained grain of the diagonal class above, $m_i=e j_i-S_i$, $q_{ij}=j_i S_j+b_{ij}$, $d_{ij}=q_{ij}/m_i>0$. Across $y=0$ use a common graph displacement $h=w_y^-=w_y^+$, where $w_i$ denotes physical displacement along the respective rest axes. Let $P=-S_y$ be the base pressure. On a frictionless material face $T^{\mu\nu}n_\nu=P n^\mu$, with $P$ allowed to fluctuate. Linearize on the **moving graph**, with $n=dy-dh$ to first order. In the rest frame the spatial stress is $-n_{\rm mat} BSB^T$ to first order in displacement, with $B=I+\nabla w$ and $\delta n_{\rm mat}=-\operatorname{div} w$. Varying both traction and normal gives
$$
 w_{i,y}=-j_i h_{,i}\quad(i=x,Z),\qquad
 \delta P=-q_{yy}w_{y,y}+q_{xy}w_{x,x}-q_{Zy}w_{Z,Z}.
$$
For example the rotated-normal contribution to the tangential $i$ equation is $(S_i-j_i S_y)h_{,i}$. The time component is the material kinematic equation. Pressure continuity supplies the sixth scalar condition after matching $h$ and imposing two shear conditions per face.

Use $\exp i(k_x x+k_u u_{\rm mid}-\omega t_{\rm mid})$, $\Im\omega>0$. For tilt $\delta=\pm\theta/2$ from the midpoint clock define
$$
 \Omega=\omega\cos\delta-k_u\sin\delta,\qquad k=k_u\cos\delta+\omega\sin\delta,\qquad
 \kappa_i=\sqrt{(d_{ix}k_x^2+d_{iZ}k^2-\Omega^2)/d_{iy}},\quad\Re\kappa_i>0 .
$$
A common hyperbolic clock excludes purely oscillating normal roots at growing frequency, so this branch exists throughout the upper half-plane. Set $\partial_y=\sigma\kappa_i$ on each polarization, $\sigma=+1$ below and $-1$ above. Eliminating the two tangential displacements gives $\delta P=-\sigma Z_\delta h$ and the reduced Lopatinskii determinant
$$
 Z_\delta=q_{yy}\kappa_y-q_{xy}k_x^2/\kappa_x-q_{Zy}k^2/\kappa_Z,\qquad
 D=Z_{-\theta/2}+Z_{+\theta/2}.
$$
Every upper-half-plane zero reconstructs all six amplitudes. Conversely $h=0$ would force all six to vanish. Squaring a dispersion equation can lose the decay condition. The comparison in ordinary elastodynamics is the generalized Rayleigh wave for frictionless contact. [Ranjith and Rice (2001)](https://esag.harvard.edu/rice/190_Ranjith_Ri_JMPS_01.pdf)

*An instability caused by slip.* Choose $e=20$, $S=(3,-1,6)$ and
$$
 b=\begin{pmatrix}0&2&-5\\2&3&-4\\-5&-4&1\end{pmatrix},\qquad
 m=(17,21,-26),\qquad q=\begin{pmatrix}3&1&1\\5&2&2\\-8&-3&-5\end{pmatrix}.
$$
Here $P=1$, all three speed rows are positive and strictly increasing down each column, and $c_*=\sqrt{5/26}$. At zero slip put $t_i=d_{ix}k_x^2+d_{iZ}k_u^2$ and $\lambda=\omega^2$. Multiplication of $Z$ by $\kappa_Z$ gives $2\kappa_y\kappa_Z-k_x^2\kappa_Z/\kappa_x+3k_u^2$. For $\Im\lambda>0$ the product has strictly negative imaginary part. The ratio has nonnegative imaginary part since $t_Z\ge t_x$ and its argument is half the difference of the arguments of $t_Z-\lambda$ and $t_x-\lambda$. Conjugation covers the lower half-plane. For $\lambda<0$, $2\kappa_y\kappa_x>k_x^2$ directly from $q,m$. This exhausts $\Im\omega>0$ and excludes growing modes for every tangential wavevector at rest.

Now take $k_x=k_u=1$, $\tan(\theta/2)=8/15$, hence $C=15/17$, $S=8/17$ in the following limit. Both bulks admit the midpoint clock and the clock of the lower body. On $\omega=i\gamma$ the two impedances are conjugates. At zero frequency the three positive decay rates are $2/17,\sqrt{551/578},\sqrt{1773/867}$ and $D(0)<-9$. At large $\gamma$,
$$
 \frac{D(i\gamma)}{2\gamma}\longrightarrow
 2\sqrt{(21 C^2-2 S^2)/2}-3S^2\sqrt{3/(26 C^2-5 S^2)}>0 .
$$
Continuity gives a genuine growing surface mode. Numerically $\gamma=0.00319686510$ at $\theta=0.97991465$ radians, well below $2\theta_*=2.31504504$. Scaling both wavenumbers scales $\gamma$ by the same factor. This is a Hadamard surface instability of the coupled problem even though each bulk admits the same Cauchy data plane. Here $2\theta_*$ bounds the chosen midpoint construction. The two subluminal bodies always share some projective clock by Theorem 2b. The sign change establishes instability at this slip angle without locating the first unstable angle.

For the original $S=3I$ grain, the unstrained interface would have $P=-3$ and requires a bilateral tensile constraint. Even that formal interface has a growing mode **at rest**. At $e=13$, $k_x=1,k_u=0$, $D(0)/2=5\sqrt{6/5}-6\sqrt{6/7}<0$ whereas $D(i\gamma)\to+\infty$, with root $\gamma=0.09573996$. At $\theta=1.2$, $k_x=k_u=1$ it has a root $\gamma=0.03710475$. Bulk axial speed alone determines neither the contact pressure nor the contact spectrum.

## 3. Local interactions and a nonlocal Cauchy constraint

Write $a(k,\eta)=|k|^2+m^2-\eta^2$ for $k=(k_x,k_y)$ and $A=a(D)$. For $a>0$ the linear oscillator has frequency $\Omega=\sqrt a$. For $a<0$ its solutions are $b_+e^{\gamma t}+b_-e^{-\gamma t}$, $\gamma=\sqrt{-a}$. Thus $\gamma f+g=0$ removes the forward-growing solution and imposing the backwards condition as well sets $f=g=0$ in this region. At $a=0$ the solution is $f+tg$. The threshold is null in Lebesgue measure on $\mathbb R^3$ and can carry entire modes on a torus. Craig and Weinstein's massless theorems use the **adapted** squared norm $\int(|a||\hat f|^2+|\hat g|^2)$ and its spatial derivative versions. The mass shift follows by the same Fourier calculation. Near $a=0$ this norm does not give a Euclidean derivative uniformly, even at arbitrarily large frequency. In particular the usual $H^s\times H^{s-1}$ wave estimate for arbitrary center data would gain a derivative from $\sin(t\Omega)/\Omega$, which is approximately $t$ near glancing. [Craig and Weinstein, *Proc. R. Soc. A* **465**, 3023–3046 (2009), §§2–3](https://arxiv.org/abs/0812.0210)

### Theorem 3. Generic leakage, protected data, and the UV obstruction

For $p=2,3$, the center of the linear equation is not invariant for $N(\phi)=\lambda\phi^p$, $\lambda\ne0$. Each product leaks on an open dense subset of real center fields in $H^s$, $s>3/2$, on the standard spatial torus or $\mathbb R^3$. There are exceptions to the assertion about *every* field.

*Proof.* Choose $P=(4K,0,3K)$, $Q=(-4K,0,3K)$ with $K$ a positive integer much larger than $m+1$. Both lie strictly inside. In the real trigonometric polynomial with Fourier coefficients one at $\pm P,\pm Q$, the coefficient of the square at $P+Q=(0,0,6K)$ is two. The coefficient of the cube at $2P+Q=(4K,0,9K)$ is three. The respective $\gamma^2$ there are $36K^2-m^2$ and $65K^2-m^2$. Even, nonnegative smooth Fourier bumps around the four frequencies give real Schwartz examples in the continuum, with positive product on neighborhoods of the same outputs. For a smooth solution starting at $(f,0)$, projection $P_E$ onto $a<0$ gives $(P_E\phi)_{tt}(0)=-\lambda P_E f^p$ and $(P_E\phi)_t(0)=0$. The stable constraint has nonzero first time derivative there as well. These are compatibility statements, valid even as tests on a proposed solution.

In either domain, pairing the forbidden output with the chosen coefficient or a supported bump gives a continuous homogeneous polynomial functional $L(f^p)$ on the center $H^s$ algebra domain (multiplication takes values in the *ambient* algebra). For the example $h$ just given, $L((f+zh)^p)$ is a polynomial in the real number $z$ with nonzero leading coefficient. Its nonzero set is open and dense. Choosing successive larger $K$ gives a residual set leaking at unbounded scales. A fixed band-limited input produces only bounded frequencies at this first multiplication.

On the torus a real wave depending only on $x$, with $m>0$, has all its harmonics strictly in the center, for either nonlinearity. More generally a single spacelike lattice phase and its harmonics have this property. On $\mathbb R^3$ at $m>0$ a nonzero real packet supported sufficiently near zero has its first three convolution powers inside. At $m=0$ a narrow real pair of packets around $\pm(K,0,0)$ can keep its *cube* inside. For the *square* of any nonzero real $L^2$ field on $\mathbb R^3$, $\widehat{f^2}(0)>0$ and continuity actually forces leakage into the massless elliptic cone near zero. These examples distinguish generic, universal and single-step assertions.

An explicit high-frequency obstruction follows without assuming a cascade. On the torus the linear solution from the four modes above has a common factor $\cos(\Omega t)$, $\Omega^2=7K^2+m^2$. At order $p$ in input amplitude the forced forbidden coefficient is
$$
 -\lambda d_p\int_0^t \frac{\sinh(\gamma(t-s))}{\gamma}\cos^p(\Omega s)\,ds,
 \qquad (d_2,d_3)=(2,3).
$$
Expanding $\cos^p$ in cosines gives positive weights summing to one, with harmonics $0,2$ or $1,3$. Each cosine of frequency $b$ contributes $(\cosh(\gamma t)-\cos(bt))/(\gamma^2+b^2)$. For fixed $t>0$ the magnitude grows on the scale $e^{\gamma t}/K^2$. Normalizing the input by any fixed Sobolev power costs only a polynomial. Hence an unconstrained solution map on these center data, differentiable $p$ times at zero into a fixed Sobolev space and satisfying the equation there by differentiation, is impossible. The unrestricted linear Cauchy map is already unbounded. This proves a UV instability mechanism with an explicit rate. Finite-time divergence of each individual nonlinear packet would be a stronger, generally false claim.

### Theorem 4. Global energy solutions of the projected cubic

Let $P$ be the orthogonal Fourier projector on $\eta^2\le(1-\delta)|k|^2+m^2$, $0<\delta\le1$. For real data in $P H^1\times P L^2$, the restricted action gives
$$
 \phi_{tt}+A\phi+\lambda P(\phi^3)=0.
$$
For $\lambda\ge0$ this equation has a unique global mild solution in $C(H^1)\cap C^1(L^2)$, continuously dependent on the data on compact time intervals, on $\mathbb R^3$ and $\mathbb T^3$. Its Hamiltonian is
$$
 \mathscr H=\tfrac12\big(\|\phi_t\|_2^2+\|A^{1/2}\phi\|_2^2\big)+\tfrac\lambda4\|\phi\|_4^4 .
$$

*Proof.* Vary against projected test functions and use $P=P^*$. On its range, $a\ge\delta|k|^2$ and
$$
 \|\partial_u f\|_2^2\le(1-\delta)\|\nabla_{xy}f\|_2^2+m^2\|f\|_2^2,\qquad
 \|f\|_{H^1}^2\le (1+m^2)\|f\|_2^2+\frac{2-\delta}{\delta}\|A^{1/2}f\|_2^2 .
$$
It is the *mass-inclusive* form that bounds $\delta\|\nabla_{xy} f\|^2$. The reverse graph-norm bound follows from $a\le |k|^2+m^2$. Thus $D(A^{1/2})=P H^1$ in the inhomogeneous graph norm. The usual three-dimensional Sobolev inequality and interpolation give $\|f\|_6\lesssim\|f\|_{H^1}$, $\|f\|_4^4\le\|f\|_2\|f\|_6^3$. Hölder gives $\|P(f^3-g^3)\|_2\lesssim(\|f\|_{H^1}^2+\|g\|_{H^1}^2)\|f-g\|_{H^1}$. On bounded time intervals the spectral cosine and sine propagators are bounded on the graph energy space since $|\sin(t\sqrt a)/\sqrt a|\le|t|$. The retarded integral is therefore a contraction on a ball in $C(H^1)\cap C^1(L^2)$ for sufficiently short time depending only on its radius. This gives local existence, uniqueness, continuous dependence and the finite-norm continuation criterion.

For smooth fields multiplication by $\phi_t$ conserves $\mathscr H$, since $P\phi_t=\phi_t$. For energy data use Fourier ball cutoffs on both the initial data and the nonlinearity. The cutoffs are self-adjoint and commute with $P$ and $A$. Their solutions satisfy the same energy identity, and the contraction estimate gives strong convergence on each local existence interval (strong convergence of the cutoffs is uniform on the compact image of the continuous forcing). The $L^4$ bound passes the identity to the limit. Now $\|\phi(t)\|_2\le\|\phi(0)\|_2+|t|\sqrt{2\mathscr H}$. Together with the graph estimate this excludes finite-time norm blowup in either direction.

The energy alone need not control the inhomogeneous $H^1$ norm uniformly in all time. At threshold on the torus with $\lambda=0$, a zero-frequency mode with velocity grows linearly. In the continuum the quadratic form lacks a spectral gap near $(k,\eta)=(0,\pm m)$ (or the origin at $m=0$). The case $\delta=1,m=0$ in $L^2(\mathbb R^3)$ has trivial range. A quadratic force has potential $\lambda\phi^3/3$ of indefinite sign. On the torus the massless spatial constant solves $q''=-\lambda q^2$. For $\lambda>0$, $q(0)<0$, $q'(0)=0$, energy quadrature gives finite-time escape to $-\infty$ since $\int_1^\infty s^{-3/2}ds<\infty$. The cubic defocusing hypothesis matters.

For the first-order complex variant $i\psi_t=A\psi+\lambda P(|\psi|^2\psi)$ on $\mathbb R^3$, the same cone even gives a uniform global $H^1$ bound. Mass $\|\psi\|_2^2$ and energy $\langle\psi,A\psi\rangle+\lambda\|\psi\|_4^4/2$ are conserved by self-adjointness, first for regularized data and then by continuity. For local existence, the free full-space kernel is a product of three Fresnel kernels, of absolute value $(4\pi|t|)^{-3/2}$, and the group is unitary on $L^2$. The homogeneous Strichartz estimate for $(q,r)=(8/3,4)$, applied also to first derivatives, bounds the free solution in $Y=C H^1\cap L^{8/3}W^{1,4}$. Integration of this estimate controls the retarded term by its $L^1H^1$ forcing norm. Since $W^{1,4}\hookrightarrow L^\infty$, the cubic in this norm is bounded by $CT^{1/4}\|\psi\|_Y^3$, with the corresponding difference bound. The sharp $P$ acts only on $H^1$ in this argument. Contraction and the two conservation laws close the proof. For energy approximation, smooth Fourier cutoffs can equivalently be placed on both sides of the variational potential, preserving mass and converging strongly in the contraction norm. [Keel and Tao, *Amer. J. Math.* **120**, 955–980 (1998)](https://www-users.cse.umn.edu/~keel/endpoint.pdf)

### A two-sided inverse, an obstruction, and a bounded nonlinear center

With prescribed center traces $(b,d)$ and oscillator frequencies $\Omega$, a bounded orbit of the **unprojected** equation must satisfy, mode by mode,
$$
 \begin{aligned}
 \hat\phi_C(t)&=b\cos(\Omega t)+d\,\sin(\Omega t)/\Omega
 -\int_0^t\sin(\Omega(t-s))\widehat N_C(s)\,ds/\Omega,\\
 \hat\phi_E(t)&=\frac1{2\gamma}\int_{\mathbb R} e^{-\gamma|t-s|}\widehat N_E(s)\,ds .
 \end{aligned}                                                    \tag{1}
$$
The second kernel inverts $-\partial_t^2+\gamma^2$ and has a positive sign. At zero it fixes *both* forbidden traces: the velocity kernel is $\tfrac12\operatorname{sgn}(s)e^{-\gamma|s|}$. The combination $\phi'_E(0)+\gamma\phi_E(0)$ equals $\int_0^\infty e^{-\gamma s}\widehat N_E(s)\,ds$. This is the nonlinear future-compatibility condition for forward evolution. Threshold modes require their own equation $\phi''_0=-N_0$. On $\mathbb R^3$, the evanescent inverse has time-kernel mass $\gamma^{-2}$, unbounded at glancing. Even with a gap, the center integral in (1) is unbounded on arbitrary bounded histories (use forcing $\cos\Omega t$). Small amplitude alone does not give a contraction in the uniform-in-time norm.

**Theorem 5 (obstruction on the stated domain).** On $\mathbb R_t\times\mathbb T^3$, with $m=0$ and real quadratic interaction $\lambda\ne0$, every solution bounded in $L^2$ for all time vanishes. Indeed, its spatial average $y$ satisfies $y''=-\lambda\langle\phi^2\rangle$. Thus a bounded function on the entire line is concave or convex, hence constant (a nonzero secant slope would force growth on a half-line). Its second derivative gives $\phi=0$. This argument also works distributionally for energy solutions. Changing threshold data or prescribing admissible evanescent traces cannot produce a full graph of bounded solutions tangent to $X^C$ under the hypotheses in the question.

**Theorem 6 (gapped graph and global bounded orbits).** On the standard $2\pi$-torus take $m^2\notin\mathbb Z$, $N=\lambda\phi^p$, $p=2$ or $3$. In the adapted higher energy space
$$
 \|Y\|_s^2=\sum_j\langle j\rangle^{2s}(|a_j||q_j|^2+|v_j|^2),\qquad s>3/2,
$$
there is a local $C^1$ invariant graph over the full linear center, tangent at zero. In the invariant sector of fields independent of $x,y$, an entire neighborhood on the graph consists of globally bounded solutions of the original PDE. The same sector theorem holds directly in $H^1(\mathbb T_u)\times L^2$. It keeps infinitely many forbidden modes. In the full higher-dimensional space the graph construction alone guarantees invariance while the orbit is small.

*Proof.* There is a two-sided spectral gap $|a_j|\ge g_0^2=\mathrm{dist}(m^2,\mathbb Z)>0$. In coordinates $(\sqrt{|a|}q,v)$ the free center propagator is a rotation. The stable and unstable evanescent coordinates are its orthogonal lines $v=\mp\gamma q$, with evolutions $e^{\mp\gamma t}$. The forcing $(0,-N)$ maps a radius-$r$ ball in the energy space to itself up to a bound $C r^p$, since $H^s$ is a multiplication algebra and controls $q$ through the gap. In the one-dimensional sector the gap and $|a_j|=|m^2-j^2|$ instead identify $s=0$ with $H^1\times L^2$, and $H^1\hookrightarrow L^\infty$ supplies the product estimate. Multiply the nonlinearity by a smooth cutoff of $\|Y\|_s^2/r^2$ equal to one on the unit ball and zero beyond four. This gives a globally Lipschitz source $B_r$ with constant $O(r^{p-1})$, bounded second derivative for fixed $r$, and $\|B_r(Y)\|\le C\|Y\|^p$.

On continuous histories with norm $\sup_t e^{-\beta |t|}\|Y(t)\|_s$, use (1) in first-order form. Integrate the center source from $0$ to $t$, the stable source from $-\infty$ to $t$ and minus the unstable source from $t$ to $+\infty$, with their respective propagators. The three integral operator norms sum to at most $1/\beta+2/(g_0-\beta)$: in the center interval $|s|\le|t|$ on one half-line, and in the two tails use $|s|-|t|\le|s-t|$. Strong continuity follows by dominated convergence in these integrals. Choose $0<p\beta<g_0$ and $r$ so small that the map contracts in the weights $\beta$, $2\beta$ and $p\beta$. For each center trace $z$, the unique fixed history satisfies $\|Y_z\|_\beta\le C\|z\|_s$. Reading both evanescent traces at zero defines a graph $h(z)$. The bound on $B_r(Y_z)$ integrated against $e^{-g_0|t|}$ gives $\|h(z)\|_s\le C'\|z\|_s^p$. Time translation preserves the history class and the fixed-point equation with the new center trace. Hence every point of the orbit lies on this graph. The cutoff selects one local graph, with no intrinsic uniqueness asserted for local center manifolds.

For differentiability, solve the same linear integral equation with multiplier $DB_r(Y_z)$ and free center input $\Delta z$. Its solution is $O(\|\Delta z\|)$ in weight $\beta$. Taylor's formula with bounded $D^2B_r$ bounds the nonlinear remainder by $O(\|\Delta z\|^2)$ in weight $2\beta$, using the Lipschitz dependence of fixed histories in weight $\beta$. Contraction in $2\beta$ and evaluation at zero yield a Fréchet derivative of the graph. The difference of two such derivative equations has source bounded by $C\|z-z'\|\|\Delta z\|$ in weight $2\beta$, proving continuity.

In the one-dimensional sector there are only finitely many center modes $|j|<m$. The true conserved Hamiltonian on the graph equals
$$
 \mathscr H(z,h(z))=\tfrac12\|z\|_0^2+
 O(\|z\|_0^{2p}+\|z\|_0^{p+1}).
$$
Indeed the evanescent quadratic form is bounded in absolute value by $\|h\|_0^2/2$, and the potential $\lambda\int q^{p+1}/(p+1)$ has the indicated bound by the one-dimensional embedding. For a mild orbit inside the cutoff ball the energy identity follows by testing the spatial Fourier truncation with its truncated velocity. The tail error in $N(q)$ tends to zero in $L^2$ uniformly on compact time intervals, since $q$ is continuous in $H^1$. Equivalently one can differentiate each finite sum and pass to the limit. Higher adapted norms on this finite center are equivalent. A small sphere in $z$ inside the cutoff therefore has strictly larger energy than every sufficiently small initial point. A first exit in either time direction is impossible. The cutoff history is a bounded solution of the original equation for all time. Translation invariance of the cutoff and fixed-history uniqueness keep this sector inside the full graph. For arbitrary three-dimensional data, $\mathscr H$ controls only the *unweighted* center norm to quadratic order. The trapping proof does not bound the full higher norm there.

**A bounded orbit with a measurable graph correction.** Take $m=3/2$, winding one and a small positive turning amplitude $b$. The scalar oscillator $q''+m^2q+\lambda q^p=0$, $q(0)=b$, $q'(0)=0$, has a periodic orbit in the potential well about zero. Energy quadrature between its two simple turning points gives period tending to $2\pi/m$ (rescale $q=bQ$ and use continuous dependence and the transverse velocity-zero crossing near $\pi/m$). Write $q(s)=F(\nu s)$ with $F$ $2\pi$-periodic. Then
$$
 \phi(t,u)=F(u-\omega t),\qquad \omega^2=\nu^2-1>0
$$
solves the original field equation exactly. Its small smooth history lies on the graph by fixed-history uniqueness. For each evanescent harmonic $j$, (1) requires
$$
 F_j=\frac{\lambda(F^p)_j}{j^2-m^2+j^2\omega^2},\qquad (\phi_t)_j(0)=-ij\omega F_j .
$$
Since $F=b\cos+O(b^p)$ over one cycle, the $j=p$ trace is nonzero of order $b^p$ for $\lambda\ne0$. This proves curvature in the sense of a genuinely nonlinear graph (the first nonzero correction is cubic for $p=3$). The solver shoots to the opposite turning point, reflects by time reversal, and the tests independently integrate the two-sided Green kernel. At $\lambda=0.7$, halving $b$ from $0.08$ to $0.04$ reduces the first evanescent displacement harmonic by factors $4.0355$ (quadratic) and $7.9911$ (cubic). The nonlinear period also changes. These are bounded periodic orbits.

For a separate test with two distinct center phases, `two_sided_orbit` iterates (1) directly. The finite Galerkin product uses ordinary integer addition of Fourier triples. The time integrals use the trapezoidal rule, with zero exterior forcing outside the window and decaying exterior tails. Use $m=0.75$, $\lambda=1$, phases $(1,0,1)$, $(-1,0,1)$ with coefficient $b=0.015$ and velocities $-imb$, and their conjugates. Retain those four modes and the pair $\pm(1,0,3)$ generated by the cube. The infinite-window leading displacement at $(1,0,3)$ is $3b^3/(8-m^2+9m^2)=8.1\times10^{-7}$. On $[-4,4]$ the nonlinear iterates give $8.187\times10^{-7}$ with 80 time intervals and $8.124\times10^{-7}$ with 160. This compares a finite-window, six-mode calculation with the leading graph coefficient. The spatially continuous scattering estimate below is analytic.

### Theorem 7. A full cubic scattering graph in continuous space

On $\mathbb R_t\times\mathbb R^3$, for any $m\ge0$ and either sign of the real cubic coupling, (1) has a unique small $L^4(\mathbb R^4)$ solution for every sufficiently small center trace $z$ in the following norm. Put $r=\sqrt{|a|}$ and define the trace Hilbert space $\mathcal H$ by completion away from $a=0$ in
$$
 \|(f,g)\|_{\mathcal H}^2=\int_{\mathbb R^3}\big(r|\hat f|^2+r^{-1}|\hat g|^2\big)\,dk\,d\eta .
$$
The solution has continuous uniformly bounded $\mathcal H$ traces. Its evanescent initial data are a real analytic function $h(z)=O(\|z\|_{\mathcal H}^3)$. The graph is locally invariant and tangent to the **entire** $a>0$ subspace in this topology. At both ends of time the solution scatters in $\mathcal H$ to generally different free center waves. Here $\mathcal H$ is scale-critical for the massless cubic. It uses a different glancing weight from Craig and Weinstein's linear energy space. The theorem uses no sharp angular cut on the data.

*Proof.* The spacetime estimate needed here has two sheets of different metric signatures. For either region $B=C,E$ let
$$
 T_{B,b} h(t)=\mathcal F_x^{-1}\big[\mathbf1_B\,e^{ibt r}r^{-1/2}h\big],
 \qquad b\ne0,
$$
where $\mathcal F_x$ transforms all three initial-slice variables. We claim $\|T_{B,b}\|_{2\to L^4_{t,x}}\le C|b|^{-1/4}$. For $|b|=1$ use the uniform Sobolev inequality for a nondegenerate, nonelliptic real quadratic principal part in four dimensions at exponents $(4/3,4)$. In its resolvent form, for $D_-(\tau,\xi)=a(\xi)-\tau^2$ and $D_+(\tau,\xi)=a(\xi)+\tau^2$, it gives $\|(D_\pm(D)-i\varepsilon)^{-1}F\|_4\le C\|F\|_{4/3}$ uniformly in $\varepsilon>0$. Both signatures satisfy its hypotheses, and $m^2$ is an allowed constant term. Taking the imaginary part of the pairing with $F$ and passing to the limit gives $\int|\widehat F|^2\delta(D_\pm)\le C'\|F\|_{4/3}^2$. One can restrict first to compact smooth patches away from glancing and take an increasing exhaustion by positivity. The two roots have measures $d\xi/(2r)$ on each branch. Duality gives the claimed extension estimate on either branch, and rescaling $t$ gives the factor for general $b$. This is where dispersion in the spatial variables enters. [Kenig, Ruiz and Sogge, *Duke Math. J.* **55**, 329–347 (1987)](https://doi.org/10.1215/S0012-7094-87-05518-9) · [Jeong, Kwon and Lee, Theorem 1.1](https://arxiv.org/abs/1510.05741)

For $C$, the free solution is a sum of $T_{C,\pm1}$ applied to $L^2$ amplitudes bounded by $\|z\|_{\mathcal H}$. The full sine convolution is a difference of $T_{C,\pm1}T_{C,\pm1}^*$ divided by $2i$, mapping $L^{4/3}$ into $L^4$. Retaining only $s<t$ preserves this bound. To see the time truncation directly, bisect the time axis successively into intervals of equal forcing mass $\int\|F(s)\|_{4/3}^{4/3}ds$. Up to null sets the ordered pairs $s<t$ consist of a left child for input and the corresponding right child for output at a unique level. At level $j$ the disjoint right children give an $L^4$ bound $C2^{j/4}2^{-3j/4}\|F\|_{4/3}$, summable in $j$. One may add a vanishing strictly positive integrable density to define the partitions on gaps. Reverse the order for $t<0$ and restrict to the appropriate half-line for the integral from zero. Moreover, at each time the pair of trace components in the scaled variables $(\sqrt r\,\hat\phi,\hat\phi_t/\sqrt r)$ is bounded in $L^2$ by $C\|F\|_{4/3}$, by the adjoint extension estimate on the forcing restricted to the interval from zero to $t$.

For $E$, use the Fourier transform of the Cauchy density $w(b)=1/[\pi(1+b^2)]$. The identity $e^{-r|t-s|}=\int w(b)e^{ib(t-s)r}db$ realizes the second convolution in (1) as
$$
 \tfrac12\int_{\mathbb R}w(b)T_{E,b}T_{E,b}^*\,db.
$$
It is bounded $L^{4/3}\to L^4$ since $\int w(b)|b|^{-1/2}db<\infty$. For its displacement trace after multiplication by $\sqrt r$, the adjoint bound gives at most $C\int w(b)|b|^{-1/4}db\,\|F\|_{4/3}$, uniformly in $t$. For the velocity trace divided by $\sqrt r$, differentiate the exponential kernel first. The additional factor is $-\operatorname{sgn}(t-s)$ in the scaled trace, so the very same bound applies to the two time half-lines separately. All identities initially hold for smooth test functions tested away from glancing and extend by these bounds. Continuity of the traces follows from strong continuity of the phase multipliers and absolute continuity of the $L^{4/3}$ norm under time truncation, or by approximating the source by smooth compactly supported functions. In particular, no $L^p$ cone-multiplier assertion for a standalone sharp spatial projector is needed.

Write $Lz$ for the free solution and $K$ for the **signed** sum of the two forcing maps in (1). Then $\phi=Lz+K(\lambda\phi^3)$ contracts on an $L^4$ ball of radius $2C\|z\|_{\mathcal H}$, since $\|u^3-v^3\|_{4/3}\le(\|u\|_4^2+\|u\|_4\|v\|_4+\|v\|_4^2)\|u-v\|_4$. The bounds above give the asserted traces, and differentiation against tests gives the field equation. The analytic implicit function theorem at zero applies to this bounded cubic polynomial with identity linearization. Trace evaluation of the evanescent forcing gives the analytic graph and its cubic bound. It is genuinely curved when $\lambda\ne0$: take the positive Fourier bumps in the cube example in Theorem 3 with zero initial velocity. The free wave has a nonnegative Fourier measure on the two frequency branches. Its cube has nonzero positive convolution measure at the chosen forbidden spatial output. Evaluation of the evanescent displacement at zero weights its temporal frequencies $\tau$ by $(\gamma^2+\tau^2)^{-1}>0$. Thus the cubic Taylor coefficient of $h$ paired with an output bump is nonzero.

Translating a small solution in time preserves its $L^4$ norm and (1) with its new center trace. Uniqueness on the small ball gives local invariance. For scattering, the adjoint estimate bounds the change of the free interaction-picture center trace on a tail by $C\|\phi^3\|_{L^{4/3}(\mathrm{tail})}\to0$. It has limits at both ends. The evanescent response to a source of compact time support decays strongly in $\mathcal H$ at each end, by the multiplier $e^{-\gamma |t-t_0|}$ acting on the trace beyond the source. There is no atom at $\gamma=0$. Density of time-compact sources and the uniform trace bound give decay for $\phi^3$ itself. This proves the scattering claim. The argument relies on the cubic exponents and continuous spatial dispersion. The closed periodic orbits of Theorem 6 need neither.

## 4. The rotating flexible hoop in ordinary Minkowski spacetime

The 2007 discussion was followed by Egan's own curved-hoop perturbation calculation, high-frequency limit and numerical pulses. Circular elastic strings also have an earlier literature on finite-mode instabilities. We derive the dispersion in the inertial angular coordinate, so that a stationary change of shape has frequency zero. [Egan, *Rotating Elastic Rings, Disks and Hoops*, “Vibrations of a relativistic hoop”](https://www.gregegan.net/SCIENCE/Rings/Rings.html) · [Carter and Martin, *Ann. Phys.* **227**, 151–171 (1993)](https://arxiv.org/abs/hep-th/0306111) · [Natário, Queimada and Vicente, *CQG* **35**, 075003 (2018)](https://arxiv.org/abs/1712.05416)

**Theorem 8 (characteristics and curvature).** Use a one-dimensional body with one particle per unit reference length, proper stretch $s=1/n$, positive rest energy $E(s)$ per reference length, energy per current length $U=E/s$ and tension $T=E'$. Assume $E\in C^2$ and positive longitudinal inertia $U-T>0$. The longitudinal and transverse squared rest speeds are
$$
 \ell=c_L^2=-\frac{dT}{dU}=\frac{s^2 E''}{E-sE'},\qquad
 c_T^2=\frac{T}{U}=\frac{sE'}{E}.
$$
A freely rotating circular equilibrium of lab radius $R$, relaxed radius $R_0$ and lab rim speed $v\ge0$ satisfies
$$
 v^2=c_T^2(s),\qquad R=R_0 s\sqrt{1-v^2}.
$$
These implicitly give all equilibrium stretches $\lambda_0(v)=s$. Multiple branches are possible for a general law. The four characteristic velocities in the laboratory are
$$
 0,\qquad \frac{2v}{1+v^2},\qquad
 \frac{v+c_L}{1+v c_L},\qquad \frac{v-c_L}{1-v c_L}.
$$
On an interval of tensile stretch, real, positive, strictly subluminal rest speeds are equivalent to $0<sE'<E$ and $0<s^2E''<E-sE'$. Equality of a speed to one is the luminal boundary, zero speed is degeneracy. These conditions govern the wavefront even at finite radius.

*Proof.* On the embedded worldsheet with induced Lorentzian metric $h$, use action $-\int U(n)dV_h$, $n^2=h^{ab}f_a f_b$ for a spacelike label gradient. Variation gives stress $S^{ab}=U e_0^ae_0^b-T e_1^ae_1^b$ in the material orthonormal frame, since $n U_n=U-T$ and $T=-p$. Tangential balance is $\nabla_a S^{ab}=0$, and normal variation of the embedding gives $S^{ab}K_{ab}=0$, with $K$ its second fundamental form. In a straight rest string the number and tangential momentum equations linearize to $d_t+w_z=0$, $w_t+\ell d_z=0$ for fractional density and rapidity increments $d,w$. Here $dp/d\log n=(U-T)\ell$. Normal balance gives $U h_{tt}-T h_{zz}=0$ for a small normal displacement. This proves both rest speeds. On the equilibrium cylinder the only nonzero curvature in lab orthonormal directions is $K_{zz}=-1/R$, so $S^{zz}=\Gamma^2(Uv^2-T)=0$ with $\Gamma=(1-v^2)^{-1/2}$. Conservation of labels gives $2\pi R\Gamma n=2\pi R_0$. Boosting the four rest characteristics gives the stated velocities.

For finite wavelength take lab time $t/R=\tau$ and lab angle $\varphi$. Write the perturbed radius $R(1+h)$, fractional density change $d=\delta n/n$ and rapidity change $b=\Gamma^2\delta v$ relative to the local lab frame. To first order the intrinsic metric divided by $R^2$ is $-d\tau^2+(1+h)^2d\varphi^2$. Set $D=\partial_\tau+v\partial_\varphi$, $B=v\partial_\tau+\partial_\varphi$. The linear equations are
$$
 Dd+Bb+h_\tau=0,\qquad Db+\ell Bd+v h_\tau=0,\qquad
 (1+v^2)h_{\tau\tau}+2v h_{\tau\varphi}-(v^2+\ell)d-2v b=0 .       \tag{2}
$$
In detail, $\nabla_a(n e_0^a)=0$ is the first equation after differentiating the volume factor $1+h$. The tangent projection of the acceleration divided by $\Gamma$ is $Db+v h_\tau$: the orthonormal tangent frame has boost connection $h_\tau d\varphi$ at first order. The pressure gradient supplies $\ell Bd$. In the normal equation the equilibrium lab energy and flux are $U(1+v^2)$ and $Uv$, and the equilibrium azimuthal stress vanishes. Varying $\Gamma^2(Uv^2-T)$ gives $U[(v^2+\ell)d+2v b]$. Finally the induced changes in $K_{\tau\tau}/R$ and $K_{\tau\varphi}/R$ are $h_{\tau\tau}$ and $h_{\tau\varphi}$. Thus (2) includes the tension-curvature coupling even in the axisymmetric mode. Winding fixes the mean of $d+vb+h$. Nonzero-frequency modes automatically satisfy the corresponding zero variation.

For $e^{i(j\varphi-\sigma\tau)}$, $j\in\mathbb Z$, put $A=jv-\sigma$, $B_0=j-v\sigma$. The first two rows are $(A,B_0,-\sigma)$ and $(\ell B_0,A,-v\sigma)$ on $(d,b,h)$. The last row is $(v^2+\ell,2v,(1+v^2)\sigma^2-2vj\sigma)$. Their determinant gives the exact dispersion $\sigma C_j(\sigma)=0$, $\omega=\sigma/R$, where
$$
 C_j=[(1+v^2)\sigma-2vj](A^2-\ell B_0^2)
       +(v^2+\ell)(A-v B_0)+2v(vA-\ell B_0).                       \tag{3}
$$
A time-independent shape perturbation can have zero azimuthal stress to first order. Curvature contributes the terms linear in $(\sigma,j)$ in the cubic, hence contributes two orders lower in $j$ than the characteristic part. More directly, introduce $p=h_\tau$ in (2). The spatial derivative block on $(d,b)$ has the two boosted sound speeds, that on $(h,p)$ has speeds $0,2v/(1+v^2)$. All couplings between blocks are undifferentiated. On the regular tensile branch the principal part diagonalizes with constant eigenvectors. Duhamel iteration along these transport lines bounds the support by the fastest characteristic from the initial support. An initial jump in its characteristic amplitude propagates along that ray (the finite-dimensional transport equation for its leading jump has an invertible evolution). This establishes the signal front independently of finite-mode phase velocities.

**Failure thresholds.** For a specified constitutive branch, the following give exact tests.

- Compression $T<0$ gives transverse buckling with imaginary short-wave speed, with threshold $T=0$. A free spinning tensile circle requires $0<T/U<1$. Loss of longitudinal stiffness occurs at $E''=0$, followed by a longitudinal short-wave instability if $E''<0$ with positive inertia. $E=sE'$ is the zero-enthalpy singularity. The first superluminal longitudinal signal occurs on crossing $s^2E''=E-sE'$. Loss of the lab time coefficient on the already acausal branch occurs at $v^2\ell=1$.
- Curvature can destabilize a finite azimuthal mode with both rest speeds causal. For $C_j=A_3\sigma^3+A_2\sigma^2+A_1\sigma+A_0$, $A_3=(1+v^2)(1-\ell v^2)\ne0$, define
  $$
  \mathcal D_j=18A_3A_2A_1A_0-4A_2^3A_0+A_2^2A_1^2-4A_3A_1^3-27A_3^2A_0^2 .
  $$
  A growing exponential exists at $j$ iff $\mathcal D_j<0$, since this is $A_3^4$ times the product of squared root differences of a real cubic. Zero discriminant is a collision locus. A repeated real frequency can have polynomial drift and requires its eigenspace for boundedness. For $j=0$ the breathing pair has $\sigma^2=[3v^2-v^4+\ell(1-3v^2)]/A_3$. For $|j|=1$ translations yield extra zero modes. For general $|j|\ge2$ the discriminant criterion need not require an infinite search: set $\sigma=jz$, divide (3) by $j^3$, and take its discriminant in $z$ as a polynomial in $w=j^{-2}$. Its negative intervals in $0<w\le1/4$ contain a physically unstable mode precisely when they contain a reciprocal integer square. For instance, $v=1/2$, $\ell=1/50$, $j=2$ gives a conjugate pair even though all characteristics are subluminal.
- A string with prescribed positive density and no damage variable has no local void-nucleation rule. Homogeneous dilution reaches vacuum at $n\downarrow0$ or $s\to\infty$. A limiting dead tension may occur there. Separation at a finite stretch instead requires an end to the constitutive branch or a fracture energy. Neither $\mathcal D_j=0$ nor a luminal characteristic supplies such a law.

**Egan's law.** In his normalization $E=1+K^2(s-1)^2$, $0<K<1/\sqrt2$. Put $Q^2=1+K^2$. The tensile equilibrium has
$$
 v^2=2K^2s(s-1)/E,\quad E-sE'=Q^2-K^2 s^2,\quad
 \ell=2K^2 s^2/(Q^2-K^2s^2).
$$
Hence the actual curved-hoop signal reaches light speed at $s=Q/(\sqrt3 K)$, before the enthalpy vanishes at $s=Q/K$. Compression begins below $s=1$. Beyond the first threshold the high-frequency signals are superluminal throughout the positive-inertia tensile branch. In particular, a pole of a lab coordinate velocity on that branch occurs later, when $4K^4s^3(s-1)=E(Q^2-K^2s^2)$. This is Egan's $q(s)=0$ after expansion. These are three distinct limits. With $K=1/2$, $s=3/2$, one obtains $v^2=6/17$, $\ell=18/11$ and the bad branch can be identified from the wavefront itself. Egan also found finite-mode dispersion and numerical evidence for this wavefront in his later treatment. [Egan, “Pulsations, vibrations and stability”](https://www.gregegan.net/SCIENCE/Rings/Rings.html)

**A causal competing law.** For $0<d<1$, choose $E(s)=(ds+s^{-d})/(1+d)$. It is relaxed at one, has $E-sE'=s^{-d}>0$, and $c_L^2=d$ at all stretches. Its tensile equilibrium speed $v^2=d(1-s^{-1-d})/(d+s^{-1-d})$ increases from zero to one at infinity. Thus $\lambda_0(v)=[(d+v^2)/(d(1-v^2))]^{1/(1+d)}$. Every finite tensile stretch has strictly subluminal fronts. Its tension increases to $T_\infty=d/(1+d)$, with a finite solution of $E'(s)=T_{\rm load}$ for $0\le T_{\rm load}<T_\infty$. At $T_\infty$ the infimum of $E-T_\infty s$ is attained only in the infinite-stretch limit, and above it the load potential is unbounded below. This is an exact dilution threshold for the specified loading. Modal stability of a rotating equilibrium is separately decided by (3).

The ring solver propagates each Fourier coefficient of (2) by its four-dimensional matrix exponential. The tests compare its entire characteristic polynomial to (3), including the zero root and multiplicities. For $v=0.5$, $\ell=0.02$ the growing $j=2$ mode has $\operatorname{Im}(\omega R)=0.185831$. In the causal competing law, $d=0.49$, $s=1.2$ give the forward longitudinal front $0.828222$. At $t/R=0.65$ a compact density and rapidity pulse has excited radial motion. The maximum field more than $0.02$ radians beyond the predicted outer support falls from $2.17\times10^{-4}$ on 63 angular points to $6.29\times10^{-6}$ on 125. These Fourier tails converge toward the support bound proved from (2).
