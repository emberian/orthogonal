> **Provenance:** Wave-1 cross-family review and constructive analysis by **GPT-6.2 Astra** (`codex`, 2026-11-27). Originates the $b$-matrix prestressed grained solid, the $h(Y) = 3 + \rho\gamma Y$ Dirichlet-supported block under gravity, the boundary-traction/periodic-cell prestress caveat, the passive viscosity boundedness criterion $H(n)v_-(n) = 0$ with $D^{xxxx}=D^{yyyy}=\eta$, and rigid spatial-boost covariance ($\lambda_{\text{crit}} = +\infty$).

# Toppling and deformable matter in *Dichronauts*

The thin rod with a fixed foot runs away at **infinite rapidity**. The thin rod with a freely sliding foot runs away at **finite rapidity** $\tfrac12\log 3$. The rectangular prism in the supplement has a **sign change in its pivot inertia** at height equal to width. The interactive program has a fourth and quite different threshold, a **world-coordinate cutoff of $10^6$**. None of these is a loss of bulk elastic hyperbolicity.

A deformable medium can support stable waves with the proposed kinetic term. Its mechanical energy then has negative-energy modes. Positive elastic stiffness in every polarization is incompatible with stable waves in every polarization. A viscosity that lowers mechanical energy can amplify a negative-energy wave, even at an unbounded rate as wavelength goes to zero. A rigid spatial boost of an entire constitutive law preserves its wave characteristics at every finite rapidity. These conclusions follow with one chosen evolution time $t$.

## 1. The primary sources and the three mechanical experiments

Chapter 00 selects an observer time, treats $u$ as a remaining timelike *spatial* direction, and discusses the consequences of indefinite kinetic energy for ramps and collisions. Its argument for binding near the null cone and its proposed phases of matter supply physical motivation. Chapter 01 constructs a gravitational field and describes grain by the relative orientations of neighboring constituents. Its supplement computes the change between geological and solar directions. Neither supplies elastic moduli, a viscosity, a shear strength, or a tilt-dependent constitutive law. Chapter 02 describes the interactive rigid blocks. Chapter 03 changes the contact assumptions to obtain solvable examples. [00, especially lines 94–190 and 243–335](https://www.gregegan.net/DICHRONAUTS/00/DPDM.html) · [01, especially lines 176–240](https://www.gregegan.net/DICHRONAUTS/01/World.html) · [01 supplement](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html) · [02, lines 39–54](https://www.gregegan.net/DICHRONAUTS/02/Interactive.html) · [03](https://www.gregegan.net/DICHRONAUTS/03/Toppling.html)

Write $\gamma>0$ for gravitational acceleration, $g=\mathrm{diag}(1,1,-1)$ for the metric, and $c=\cosh\lambda,\ s=\sinh\lambda,\ \omega=\dot\lambda$. On a $y,u$ diagram a line initially vertical has Euclidean tilt $\theta$ from vertical given by $\tan\theta=\tanh\lambda$. Take the outward branch $\lambda\geq0$, initially upright with angular speed $\omega_0$. Reflection gives the other side. All the singularities below concern the nonrelativistic rigid-body equations specified by Egan. [03 supplement, lines 7–26](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

### Fixed foot

In $(y,u)$ order use the moving orthonormal frame $p=(c,s), h=(s,c)$, so $p'=h,\ h'=p$ for differentiation in $\lambda$, and $g(h,h)=-1$. A mass element $m\,da/L$ at $r=a p,\ 0\le a\le L$, has $g(\dot r,\dot r)=-a^2\omega^2$. Integration gives
$$
 T=-mL^2\omega^2/6,\qquad U=m\gamma Lc/2,\qquad
 \omega^2=\omega_0^2+(3\gamma/L)(c-1),\qquad
 \ddot\lambda=(3\gamma/2L)s .
$$
The last equation follows also from variation of $T-U$, including at a turning point. The center of mass is $Lp/2$, so the pivot reaction is $m[\gamma e_y+(L/2)(p\omega^2+h\ddot\lambda)]$. In the supplement's component order this gives
$$
 R_u=\tfrac m4s[\gamma(9c-6)+2L\omega_0^2],\qquad
 R_y=\tfrac m4[\gamma(1-3c)^2+2Lc\omega_0^2].
$$
The equalities reproduce the printed force and energy. For $\omega_0>0$, substituting $\phi=i\lambda/2$ in $\int d\lambda/\omega$ also gives the printed $-2iF(i\lambda/2\mid6\gamma/(L\omega_0^2))/\omega_0$. Its tail has $dt/d\lambda=O(e^{-\lambda/2})$. Thus the ideal solution reaches **$\lambda\to\infty,\ \theta\to45^\circ$ in finite time**. Both reaction components grow on the scale $e^{2\lambda}$. Exactly upright at rest is an unstable equilibrium and stays there with exact data. The pin is assumed to supply both force components at any magnitude. [03 supplement, lines 32–112](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

### Foot on a perfectly smooth horizontal plane

Horizontal momentum conservation fixes the center's $u$ coordinate for zero initial horizontal momentum. Use $r=(a c,(a-L/2)s)$. Integrating $a^2s^2-(a-L/2)^2c^2$ over the rod gives
$$
 T=-\frac{mL^2}{24}(4-3c^2)\omega^2,\qquad U=\frac{m\gamma L}{2}c,\qquad
 q(\lambda):=\omega^2=\frac{\omega_0^2+(12\gamma/L)(c-1)}{4-3c^2}.
$$
Only a vertical reaction acts. Since $y_{\rm cm}=Lc/2$, it is $N=m[\gamma+(L/2)(c q+s q'/2)]$. Substitution gives
$$
 N=m\,\frac{2\gamma[4+3c(c-2)]+Lc\omega_0^2}{2(4-3c^2)^2}.
$$
The numerator stays positive up to the singularity ($4+3c(c-2)=1+3(c-1)^2$), so contact is compressive throughout this branch. The effective inertia vanishes at
$$
 \boxed{\lambda_*=\operatorname{arcosh}(2/\sqrt3)
 =\operatorname{artanh}(1/2)=\tfrac12\log 3,\qquad
 \theta_*=\arctan(1/2)=26.565051177\ldots^\circ .}
$$
For an outward solution from a kick, putting $\delta=\lambda_*-\lambda$ gives $\omega\asymp\delta^{-1/2}$, $N\asymp\delta^{-2}$, and $t_*-t\asymp\delta^{3/2}$. This configuration is at finite size. The vertical motion of the center contributes just enough positive inertia to cancel the negative inertia of rotation about the center. Again, an exactly upright rod released from exact rest stays upright. [03 supplement, lines 114–186](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

### Rectangular prism pivoting on its lower edge

Take uniform material coordinates $0\le a\le L,\ 0\le b\le w$, with $r=a p+b h$. The third dimension factors out. At $\lambda>0$ the pivot is the lowest corner in cross-section. Since $g(\partial_\lambda r,\partial_\lambda r)=b^2-a^2$,
$$
 I_{\rm pivot}=\frac m3(w^2-L^2),\quad
 U=\frac{m\gamma}{2}(Lc+ws),\quad
 I_{\rm pivot}\ddot\lambda=-\frac{m\gamma}{2}(Ls+wc).
$$
In particular, for $\Delta=L^2-w^2\ne0$,
$$
 \omega^2=\omega_0^2+\frac{3\gamma}{\Delta}[L(c-1)+ws].
$$
This verifies the printed finite-width energy and speed. The quadrature can even be reduced to an ordinary elliptic integral. Write $\omega^2=A+Bz+C/z$ with $z=e^\lambda$, $A=\omega_0^2-3\gamma L/\Delta,\ B=3\gamma(L+w)/(2\Delta),\ C=3\gamma(L-w)/(2\Delta)$. Then $dt=dz/\sqrt{z(Bz^2+Az+C)}$ on the outward branch. [03 supplement, lines 188–216](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

| Uniform cross-section | Outward edge-pivot dynamics |
|---|---|
| $L>w$ | Negative inertia. Once the edge is selected, $\ddot\lambda>0$ even at $0^+$ for $w>0$. An intact ideal prism runs to infinite rapidity in finite time. Finite material strength can intervene earlier. |
| $L<w$ | Positive inertia and increasing $U$. A finite kick turns at the unique $\lambda_{\rm turn}\ge0$ solving $L(c-1)+ws=(w^2-L^2)\omega_0^2/(3\gamma)$. Small outward tilts are restoring. Return to full-face contact requires a contact or impact law to predict subsequent motion. |
| $L=w$ | Exactly zero pivot inertia at every rapidity. The one-coordinate equation would require $0=-(m\gamma L/2)e^\lambda$. There is **no regular outgoing pinned-edge solution**. An upright full face can support a static weight. The singular edge equation cannot establish its response to a kick. |

Chapter 03 describes fragments eventually becoming no taller than wide. The strict restoring inequality in the edge calculation is $w>L$, with $w=L$ its degenerate boundary. These claims use the pin stipulated in the supplement. An ordinary unilateral contact must also be able to supply the calculated reaction, and a friction-limited foot can slip. A prism placed flat and supported across its base need not select an edge spontaneously. [03, lines 80–105](https://www.gregegan.net/DICHRONAUTS/03/Toppling.html)

**Where the prism shears.** Cut at $a=\mu L$. The upper piece has mass $m(1-\mu)$ and centroid coordinates $(\bar a,\bar b)=(L(1+\mu)/2,w/2)$ in the moving frame. Its required contact force is its mass times $\ddot r_{\rm cm}+\gamma e_y$. Using $e_y=c p-s h$ gives its normal component along $p$ and signed shear component along $h$,
$$
 N_\mu=m(1-\mu)(\bar a\omega^2+\bar b\ddot\lambda+\gamma c),\qquad
 S_\mu=m(1-\mu)(\bar b\omega^2+\bar a\ddot\lambda-\gamma s).
$$
The shear magnitude is $|S_\mu|$. For a tall prism on the outward branch, $B_0=L\ddot\lambda/2>0$. Differentiating the quadratic gives its signed maximum at the vertex
$$
 v=\frac{\gamma s-w\omega^2/2}{L\ddot\lambda}
 =\frac{(1-\alpha^2)(5s-\omega_0^2 w/\gamma)+3\alpha}
              {3(s+\alpha c)}-1,\qquad \alpha=w/L .
$$
This is Egan's $\mu_{\max}$ before restriction to the physical interval. At $\lambda=0,\ 0<w<L$ it is negative for a nonzero kick and zero for zero kick. At large rapidity $v\to(2-5\alpha)/3$, giving $1/3$ at $\alpha=1/5$ and a vertex at or below the base in the limit for $\alpha\ge2/5$. The ratio $2/5$ concerns the **location** of peak signed shear. The inertia changes sign at $1$. [03 supplement, lines 218–248](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

There is a qualification to the supplement's wording about *magnitude*. In fact $S_\mu=mB_0(1-\mu)(1-2v+\mu)$. The exact absolute maximum is found by comparing the endpoints and the vertex if it lies in $[0,1]$. For $0<v<1$ the two candidate magnitudes in units of $mB_0$ are $|1-2v|$ at the base and $(1-v)^2$ at the vertex. The base wins if $v>2-\sqrt2$. For example, at $w/L=0.01$ and large tilt the vertex tends to $0.65$ while the base has the greatest shear magnitude. This reversal matters if fracture responds to either sign of traction. Dividing by the cut area gives the mean shear stress for this segment model. Predicting a first-break angle requires a strength and a failure law, for example the first $\lambda$ with $\max_\mu |S_\mu|/A_{\rm cut}\ge\tau_{\rm fail}$ for uniform shear strength. No value of $\tau_{\rm fail}$, nor a post-fracture contact law, is specified.

## 2. What the interactive program actually computes

The supplied script name resolves locally one directory above the path in the question. The copy inspected has SHA-256 `6a7537bce7479510f83f2271736c3b97161f41ec0371dca54be4acae2baae254`. The line numbers below refer to that copy. The program uses three.js vectors with the **JS $x$ axis timelike**, JS $y$ vertical and JS $z$ spacelike. Its Lorentz dot is $y_1y_2+z_1z_2-x_1x_2$. Blocks have a mass, center of mass, linear and angular velocity, and a signed inertia tensor integrated by tetrahedral dissection. Vertices move with a common rigid translation and Lorentz rotation. Gravity is $(0,-9.8,0)$. [JavaScript, lines 8–55, 358–401, 423–500, 628–696 and 4002–4085](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

**Contact geometry.** The ground is the plane $y=0$. After a bounding-sphere rejection, `groundContact` clips each eligible face against $y<0$, interpolates edge crossings at $y=0$, and keeps the polygon of greatest projected area. A positive area is required. The stored depth `PD` is the most negative vertex height on that polygon. Between blocks it rejects broken bodies and disjoint bounding spheres or boxes, tests signed face planes, intersects edges and faces, and constructs the portions of faces inside the other block. It selects the largest-area face region separately on each block. For a vertex $v$ on one region and the opposing selected plane $g(n,v)=d$, it takes $y_i=\min(0,\epsilon_n[g(n,v)-d])$, with $\epsilon_n=g(n,n)=-1$ for face indices 0,1 and $+1$ for 2–5. It evaluates **both** selected regions, each time accumulating equal and opposite forces and the corresponding moments about each center. Ground contact uses one region and a stationary second body. Initial placements include preset sink and ramp tilt to approximate loaded equilibrium. [JavaScript, lines 2030–2166, 2172–2227, 2618–2707 and 3265–3303](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

**Normal elasticity and damping.** For a polygon vertex, $v_{\rm rel}$ includes both bodies' linear velocities and the local velocities from rotation. The code forms $\dot y_i=\epsilon_n g(n,v_{\rm rel})$ and tangential slip $r_i=v_{\rm rel}-\dot y_i n$. It skips polygons with fewer than three vertices or with neither penetration nor approach past $10^{-8}$ at any vertex. For each surviving fan triangle, let $P=|\det(v_1-v_0,v_2-v_0,n)|$, twice the projected area used in the force calculation. It skips $P<10^{-8}$. With $K=5000,\ f=\mathrm{DFAC}$, the actual force contribution on the penetrating body is
$$
 F_n=-n\left[\frac{KP}{6}\sum_{i=0}^2 y_i+
               f\,\frac{2\sqrt K}{K}\frac{KP}{6}\sum_{i=0}^2\dot y_i\right].
$$
The torque uses the first moment of the same linearly interpolated depth and depth-rate loads, with the Lorentz cross product. Equivalently the vertex force weights for this moment are $-KP[(\sum_j y_j)+y_i]/24$ times $n$, and likewise for the damping term with $\dot y$. There is no final compression-only clamp on the bracket. Unloading a still-overlapping polygon can reverse the computed normal force. The implementation uses a depth penalty and a rate term. It has no impulse restitution coefficient, no air drag and no viscosity in the interior of a block. [JavaScript, lines 1615–1628, 1646–1765 and 2733–2751](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

**Friction.** The coefficient is $0.5$. For block–block contact the code disables friction on both integrations if either selected face is its block's designated ramp top (`rampIndex=3` for ramps, $-1$ for plain blocks). Ground contact always passes friction accumulators. It skips friction if all tangential slips are componentwise below $0.02$, or if it finds no vertex with $|g(r_i,r_i)|>10^{-8}$ to construct its tangent basis. The routine resolves variation of slip across the polygon, including subdivision at velocity null lines in a mixed-sign tangent plane. On a terminal subtriangle it uses the centroid slip $\bar r$ and adds
$$
 F_{\rm fr}=\frac{0.5\,K P\sum_i y_i}{6}\,
            \frac{\bar r}{\sqrt{|g(\bar r,\bar r)|}} .
$$
It pairs this with the depth-weighted moment and the opposite force on the other body. Subtriangles with $P<10^{-4}$ are skipped. Approximately equal vertex slips (component tolerance $10^{-4}$) terminate immediately, otherwise the centroid subdivision recurses to level 2 after the geometric splitting. A degenerate mixed-quadrant barycentric solve can also skip a triangle. The load scale is the **elastic** pressure. There is no static sticking cone or adjustable static-friction coefficient. The variable `rvsign` is computed but unused. For uniform non-null slip the force vector opposes the coordinate slip for either causal type, so its mechanical power $g(F_{\rm fr},r)$ is **positive** for timelike slip and negative for spacelike slip. The absolute value inside the square root accommodates either type but gives no nonzero lower bound at a null centroid. A blanket inequality for signed mechanical-energy loss does not follow from the page's description of inelastic contacts. [02, lines 39–49](https://www.gregegan.net/DICHRONAUTS/02/Interactive.html) · [JavaScript, lines 1677–1723, 1767–1985, 1990–2026, 2126–2127, 2693–2706 and 3233–3237](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

**Numerical settling.** Initially $f=0.5$. A friction force or torque reversal (negative *Euclidean* dot with the previous value) adds $0.1$ to the global `EDAMP` and doubles `FREV` up to 8, separately for each such test. Each classification with any moving body in contact adds $0.005$ to `EDAMP`. With none, it resets `EDAMP` to zero and `FREV` to one. It sets $f=1-0.5e^{-\mathrm{EDAMP}}$. A body is halted and its velocities zeroed if both linear and angular velocities have all components below $0.02$ in absolute value and both accelerations have all components below $0.05$, with kinetic friction omitted for that decision. Friction is added for bodies classified as moving. Nominal substeps are at most $0.01$, or $0.005/\mathrm{FREV}$ in contact at the supplied debug setting. The penetration-change target is $10^{-4}$, with up to eight attempts and a floor of one tenth the trial step. [JavaScript, lines 8–18, 70–85, 1384–1394, 1617–1628, 2862–2870, 3421–3498 and 4054–4122](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

**Disintegration.** In `rotateCen`, any transformed vertex containing NaN breaks the block. With `check` true, any absolute world-coordinate component **strictly greater than $10^6$** also breaks it. Physics rotations pass true. Interactive dragging rotations can pass false. Separately, `showCoords` breaks a block whose center of mass contains NaN or any absolute component above $10^6$ when the routine is called. `declareBroken` sets `broken=true`, clears `moving`, and hides the mesh and its ground shadow. Broken objects are skipped in pair contact and motion classification. The $10^4$ axis / step-$\cosh$ checks during rotation instead trigger step halving in that branch. No program path here computes a breaking stress, splits a block, or creates fragments. The world-coordinate check depends on position, size and pivot, so it has no unique equivalent rapidity. [JavaScript, lines 423–431, 524–541, 642–671, 1490–1522, 2150–2159, 3407–3419, 3846–3851 and 4002–4008](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

The program also has an elastic-energy diagnostic. Lines 1736–1740 use the signed normal type in the energy accumulator. Its expression reuses the depths at polygon indices 1 and 2 even on later fan triangles, where the force uses indices `t+1` and `t+2`. The guard spells its second argument `addEP1` instead of `addEPE1`; the actual ground and pair calls supply a truthy first accumulator and short-circuit that reference. The force rules above come directly from the force accumulators. [JavaScript, lines 1727–1747, 2126–2127 and 2703–2706](https://www.gregegan.net/DICHRONAUTS/scripts/DichronautsInteractive.js)

## 3. A continuum model with a single evolution time

Use material coordinates $X^A$ and the fixed positive integration measure $d^3X$ ($\sqrt{|\det g|}=1$ in these axes). The placement is $\chi^i(X,t)=X^i+\xi^i(X,t)$, $F^i{}_A=\partial_A\chi^i$, with reference density $\rho>0$. Latin spatial and capital material indices distinguish the two vector spaces even when their reference frames coincide. Velocities are vectors, forces in virtual work are covectors. The matrix $M=\rho g$ maps acceleration to force density. The uniform downward acceleration $b=-\gamma e_y$ has potential per unit mass $\Phi(\chi)=\gamma\chi^y$, so $-\partial_i\Phi=g_{ij}b^j$.

A frame-indifferent finite-strain law can be built from the strain
$$
 G_{AB}=\tfrac12(F^i{}_A g_{ij}F^j{}_B-g_{AB}),\qquad
 \dot G=\operatorname{sym}(F^Tg\dot F).
$$
Take $W=\widehat W(X,G)$; material directors or a material-frame positive quadratic form can occur in $\widehat W$. Left multiplication of $F$ by a constant Lorentz rotation preserves $G$. Let $\mathcal R(X,G,\dot G)$ be a dissipation potential per reference volume. Set $S=\widehat W_G,\ V=\mathcal R_{\dot G}$, both symmetric. Vary the action with density $\frac12\dot\chi^T M\dot\chi-W-\rho\Phi$ and add the virtual force $-\int V:\delta_{\dot\chi}\dot G\,dX$ evaluated on a virtual velocity. A colon in the formulas contracts a covariant and a contravariant strain tensor. Integrating by parts gives the nominal (first Piola) stress and equation
$$
 P_i{}^A=g_{ij}F^j{}_B(S^{BA}+V^{BA}),\qquad
 M_{ij}\ddot\chi^j=\partial_A P_i{}^A-\rho\,\partial_i\Phi.
 \tag{1}
$$
The boundary traction covector is $P_i{}^A N_A$. For a general gradient energy $W(X,F)$ and Rayleigh potential $\mathcal R(X,F,\dot F)$ the same derivation gives $P=W_F+\mathcal R_{\dot F}$. Quadratic Kelvin–Voigt dissipation is $\mathcal R=\tfrac12\dot G_{AB}D^{ABCD}(X,G)\dot G_{CD}$.

At an undeformed, stress-free reference, write $z_i=g_{ij}\xi^j$ and $e_{AB}=(\partial_A z_B+\partial_B z_A)/2$. The quadratic energy is $\tfrac12 e_{AB}C^{ABCD}e_{CD}$. A hyperelastic Hessian and a quadratic Rayleigh Hessian have both minor symmetries and major pair-exchange symmetry. In particular one may not prescribe unrelated forces in the two reciprocal shear experiments $z=a\,f(n\cdot X)$ and $z=n\,f(a\cdot X)$. The linear law in (1) is
$$
 \sigma_i{}^A=g_{iB}(C^{BACD}e_{CD}+D^{BACD}\dot e_{CD}),\qquad
 M_{ij}\ddot\xi^j=\partial_A\sigma_i{}^A-\rho\gamma\,\delta_i^y.
 \tag{2}
$$
The force of gravity drops out of the incremental bulk equation about an equilibrium for a dead load with fixed reference density.

For an equilibrium $F_0$ under load it is the **full Hessian in $F$** that governs incremental elasticity. With $C=\widehat W_{GG}$ at that state,
$$
 \mathcal A_{iA jB}=g_{ij}S^{AB}
       +(gF_0)_{iK}\,C^{KALB}\,(gF_0)_{jL},\qquad
 \mathcal B_{iA jB}=(gF_0)_{iK}\,D^{KALB}\,(gF_0)_{jL}.
 \tag{3}
$$
Indeed, differentiating $P=gF S$ gives the first term from varying $F$ and the second from varying $S$. Here the viscous stress is zero at zero rate. The first term is the geometric stiffness from prestress. Omitting it can change even the signs of the wave speeds. The acoustic matrices on *vector* polarizations $a$ for a real material covector $n$ are
$$
 Q(n)_{ij}=\mathcal A_{iA jB}n_A n_B,\qquad H(n)_{ij}=\mathcal B_{iA jB}n_A n_B .
 \tag{4}
$$
They are ordinary real symmetric matrices, while $M^{-1}Q$ need only be self-adjoint in the indefinite mass form. At zero stress, $a^TQ(n)a=C[e,e]$ for $e=(ga)\odot n$, with $\odot$ denoting the symmetric product. This specifies every contraction and sign in the algebraic tests below.


## 4. Dynamic Cauchy problem

### Elastic waves and strict hyperbolicity

Freeze the coefficients at a homogeneous state. Normalize $n$ on an auxiliary **Euclidean** unit sphere of covectors, so that timelike and null covectors are both tested. Insert $\xi=a\exp[ir(n\cdot X-ct)]$, $r>0$, in the elastic incremental equation. This gives $Q(n)a=c^2 M a$. Thus the following condition is **necessary and sufficient for strict hyperbolicity with respect to $t$** of the second-order elastic system.
$$
 \boxed{\text{For every }|n|=1,\quad A(n)=M^{-1}Q(n)
        \text{ has three distinct, real, strictly positive eigenvalues.}}
 \tag{5}
$$
Indeed its six characteristic speeds are the two signed square roots of each eigenvalue. A zero gives a double zero, a repeated eigenvalue gives coincident characteristics, and a negative or complex eigenvalue gives a nonreal speed. An explicit real polynomial test is available. Put $T=\operatorname{tr}A,\ J=((\operatorname{tr}A)^2-\operatorname{tr}(A^2))/2,\ d=\det A$. At every $n$ require $T,J,d>0$ and
$$
 T^2J^2-4J^3-4T^3d-27d^2+18TJd>0 .
$$
This is the discriminant of $z^3-Tz^2+Jz-d$, the product of squared root differences. For a real cubic it is positive exactly for three distinct real roots. Given positive product, the alternative to three positive roots is two negative roots $-a,-b$ and one positive root $c$. Positive trace would force $c>a+b$, contradicting $J=ab-c(a+b)>0$.

Strict hyperbolicity suffices for the homogeneous Sobolev Cauchy estimate. On the compact unit sphere the gaps and speeds in (5) are uniformly bounded below. The spectral projectors $\prod_{\ell\ne j}(A-z_\ell I)/(z_j-z_\ell)$ are uniformly bounded. The scalar oscillators on their ranges give a frequency-independent estimate for $(r\widehat\xi,\partial_t\widehat\xi)$, and bounded frequencies are controlled on finite time intervals. The **necessary and sufficient strong-hyperbolicity test** in this wave norm allows repeated positive roots, provided $A(n)$ is uniformly real diagonalizable (a bounded diagonalizer and inverse, after normalization). To see necessity, scale time by $r$ and use the reduced wave matrix with off-diagonal blocks $I,-A$. A growing exponential or a Jordan polynomial in scaled time violates the uniform estimate. An estimate for all frequencies also bounds the entire reduced group, in both time directions by time reversal. Averaging the pullbacks of the Euclidean norm by this group over increasingly long symmetric intervals gives, by compactness in finite dimension, an invariant positive norm uniformly equivalent to the Euclidean one. In that norm its generator is skew-adjoint and has an orthonormal eigenbasis. A zero eigenvalue of $A$ gives a Jordan chain in the wave reduction. Conversely, superposition in a uniformly conditioned eigenbasis proves the estimate. Repeated ordinary shear speeds can therefore be perfectly well posed.

On a smooth inhomogeneous, nonlinear background these are tests of the *frozen principal symbol*. Separated roots in an open neighborhood, uniform estimates and smooth coefficients give the usual local smooth hyperbolic evolution up to loss of regularity. At principal order one can take the sum of squared norms of the characteristic projections as a positive symmetrizer. No Hessian measured at one resting configuration guarantees global smooth nonlinear evolution or covers a change of contact conditions.

Two sign tests are particularly informative.

1. When (5) holds, the eigenvectors of $A$ are mutually $M$-orthogonal by $Q=Q^T$. They have nonzero $M$-norm since they form a basis and $M$ is nondegenerate. In an $M$-normalized eigenbasis, $M=\mathrm{diag}(s_j)$ with two $+1$'s and one $-1$, and $Q=\mathrm{diag}(s_j z_j)$. Thus $Q$ has inertia $(2,1)$ in *every* direction. The same conclusion holds with repeated positive semisimple speeds by diagonalizing the nondegenerate metric on each eigenspace.
2. If $Q(n)>0$, $M^{-1}Q$ is similar to the symmetric matrix $Q^{1/2}M^{-1}Q^{1/2}$. Congruence preserves inertia, so exactly one squared speed is negative in that direction. Arbitrarily short waves grow like $\exp(r\sqrt{|z|}\,t)$. Even a positive-definite energy on all small strains has this problem. Replacing Euclidean isotropic elasticity just by metric contractions also fails. With $C^{ABCD}=\ell g^{AB}g^{CD}+\mu(g^{AC}g^{BD}+g^{AD}g^{BC})$, $Q=\mu(n^Tg^{-1}n)g+(\ell+\mu)nn^T$ at zero stress. On $n^Ta=0$ the squared speed is $\mu(n^Tg^{-1}n)/\rho$, changing sign across the spatial null cone for $\mu\ne0$. Setting $\mu=0$ leaves zero transverse speeds.

### Kelvin–Voigt evolution

For a mode $\exp(st+ir n\cdot X)$ the full equation is
$$
 [Ms^2+r^2H(n)s+r^2Q(n)]a=0.
 \tag{6}
$$
A nonzero acoustic viscosity introduces a derivative of total order three and an extra power of $r$ in wave scaling. There are two different questions here. In the ordinary second-order, strictly hyperbolic **wave** class the conditions are $H(n)=0$ for all $n$ in the principal differential operator, and (5). A genuine Kelvin–Voigt system has its own well-posedness question. Even ordinary forward diffusion has no finite wave speed. For passive $H\ge0$, a nonzero imaginary-axis frequency $s=i\omega$ in (6) requires $a^*H a=0$, by taking imaginary parts, hence $Ha=0$. In particular all three distinct elastic polarizations can remain undamped real-frequency waves only if $H=0$.

For completeness there is an exact **algebraic Cauchy test for the mixed equation**, including indefinite or singular $H$. This version specifies the function space so “well posed” has a definite meaning. Take constant coefficients on all of space with data in $H^{s_0+1}\times H^{s_0}$; the inhomogeneous low-frequency weight is $h_r=\sqrt{1+r^2}$. Form the six-dimensional matrix on $(h_r\widehat\xi,\dot{\widehat\xi})$,
$$
 L(r,n)=
 \begin{pmatrix}0&h_r I\\-r^2 M^{-1}Q(n)/h_r&-r^2M^{-1}H(n)\end{pmatrix}.
$$
The necessary and sufficient test is that there exist $\beta\in\mathbb R,\ K<\infty$ such that for all $r\ge0,\,|n|=1$ and complex $z$ with $\Re z>\beta$,
$$
 zI-L\ \text{is invertible},\qquad
 (\Re z-\beta)\|(zI-L)^{-1}\|\le K .
 \tag{7}
$$
This is a quantified matrix inequality on $C,D,M$, with $Q,H$ from (3)–(4). It can be written with real polynomial inequalities by introducing $h_r>0,\ h_r^2=1+r^2$, separating the real and imaginary parts, and using $(zI-L)^*(zI-L)\succeq[(\Re z-\beta)/K]^2 I$. Merely testing the signs of the six growth rates at each fixed wave number omits uniform control of the propagators.

Here is a proof of sufficiency as well as necessity. Fourier transformation identifies the Cauchy estimate with a bound on $e^{tL(r,n)}$ uniform in frequency on compact time intervals. Iteration gives $K_0e^{\beta t}$ for $t\ge0$, and its Laplace transform gives (7). Conversely, each entry $f(z)$ of the resolvent is a proper rational function of degree bounded by six. On the line $\Re z=\beta+1/t$, its absolute value is at most $Kt$. The real and imaginary parts as functions of $\Im z$ are real rational functions of uniformly bounded degree. Their derivatives therefore have a dimension-bounded number of zeros unless identically zero. On each monotonicity interval their variation is at most $2Kt$; hence the integral of $|\partial_{\Im z}f|$ is at most a dimension-dependent constant times $Kt$. Invert the Laplace transform entrywise on that line and integrate by parts once. The boundary term vanishes since $f$ tends to zero, the oscillatory exponential supplies $1/t$, and the resulting bound is $\mathrm{const}\,K e^{\beta t+1}$ for every frequency. Fourier synthesis gives existence, uniqueness and continuous dependence, first on band-limited data and then by density. This test handles finite-rate instabilities within a well-posed initial-value problem. Uniform-in-time stability is a stronger requirement.

## 5. Energy, dissipation and timelike polarization

Multiply (1) by $\dot\chi^i$ and integrate by parts. With time-independent gravity, define
$$
 E=\int_\Omega\left(\tfrac12\dot\chi^T M\dot\chi+W+\rho\gamma\chi^y\right)dX .
$$
For prescribed tractions include their power, or include their potential in $E$ if conservative. The exact identity is
$$
 \frac{dE}{dt}=\int_{\partial\Omega}\dot\chi^iP_i{}^A N_A\,dS
                      -\int_\Omega V^{AB}\dot G_{AB}\,dX .
 \tag{8}
$$
An ideal stationary support contributes zero power. For a quadratic Rayleigh law, the **necessary and sufficient local passivity condition** is
$$
 D[e,e]\ge0\quad\text{for every symmetric strain rate }e .
 \tag{9}
$$
It is positivity as a quadratic form on six independent covariant components. At invertible $F$, $\operatorname{sym}(F^Tg\dot F)$ can realize any symmetric tensor, proving necessity for a pointwise law. Only the pair-symmetric part of a linear viscosity contributes to its power. In a nonlinear rate law the precise condition is $V(G,\dot G):\dot G\ge0$ for every admissible state and rate. A convex differentiable dissipation potential minimized at zero suffices.

There is a finer distinction if the requirement is only **integrated** $\dot E\le0$ for constant coefficients on the whole space or a periodic cell. Plancherel gives exactly $H(n)\succeq0$ for every direction, by testing Fourier polarizations and summing them (or using localized Fourier packets). Periodic wave directions are dense. The same sufficiency holds for zero-trace velocities by zero extension, and high-frequency interior tests give necessity on an open body with homogeneous coefficients. Other boundary restrictions can change the admissible rates. Condition (9) is stronger than this rank-one condition. In a chosen material frame the quadratic form $2 e:e-(\operatorname{tr}e)^2$, with Euclidean component contractions in this example, is negative at $e=I$ but equals $|a|^2|n|^2$ at $e=a\odot n$. Thus the distinction survives the minor and major tensor symmetries.

**A passive damper can produce unlimited heat.** Consider one timelike displacement amplitude with inertia $-m$, elastic curvature $-k$ and a Rayleigh coefficient $d\ge0$, with $m,k>0$.
$$
 -m\ddot q+d\dot q-kq=0,\qquad
 E=-\tfrac12(m\dot q^2+kq^2),\qquad \dot E=-d\dot q^2 .
$$
At $d=0$ the motion oscillates stably. At $d>0$ the exponents are $(d\pm\sqrt{d^2-4mk})/(2m)$ and both have positive real part. The signed energy tends to $-\infty$ for nonzero data, and the cumulative dissipated energy is unbounded. The continuum version with $m=1,\ d=\eta r^2,\ k=c_0^2r^2$ even has a root $s\sim\eta r^2$ at high frequency. More generally $H(n)>0$ makes $M^{-1}H(n)$ have a strictly negative eigenvalue by the same congruence argument as for positive $Q$. Setting $s=r^2z$ in (6) gives the limiting polynomial $\det(z^2M+zH)$, with a positive nonzero root. Continuity of roots gives arbitrarily fast growth. In a purely mechanical model there is no temperature variable. If the dissipated power in (8) is assigned to heat in an isolated system, monotone mechanical energy alone places no upper bound on that heat.

There is a further thermodynamic distinction for the exact, unrestricted quadratic kinetic model. At any fixed placement the canonical velocity factor contains $\int_{\mathbb R^3} \exp[-\beta\rho(v_x^2+v_y^2-v_u^2)/2]\,dv$. For $\beta>0$ it diverges in $v_u$, for $\beta<0$ it diverges in $v_x,v_y$, and $\beta=0$ gives infinite volume. Stable small vibrations therefore do not supply a normalizable ordinary Gibbs state for unrestricted velocities. Egan explicitly limits the toppling model to low velocities. [03 supplement, lines 20–26](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

**Which passive viscosities actually preserve bounded oscillations?** There is a sharper iff in the case of (5). For each fixed nonzero wave vector assume $H\succeq0$, and let $v_-(n)$ be the elastic eigenvector of negative $M$-norm. All solutions of this Fourier mode are bounded forward in time if and only if
$$
                         H(n)v_-(n)=0 . \tag{10}
$$
For sufficiency, in the $M$-orthogonal elastic eigenbasis, (10) decouples the single negative oscillator. Its energy with sign reversed is positive and conserved. The remaining two have positive mechanical energy with nonpositive rate. Their sum with the sign-reversed energy bounds all amplitudes. If (10) holds in every direction the bounds are uniform in the high-frequency wave norm by compactness and the spectral gaps in (5).

For necessity, suppose all trajectories at the chosen wave vector are bounded. Start with negative total modal energy. Equation (8) forces its limit to be strictly negative. In finite dimension a bounded trajectory has a nonempty invariant limit set; the energy is constant there, so $H\dot q=0$ all along a limiting orbit. That orbit solves the conservative equation. The distinct nonzero oscillator frequencies and linear independence of their sines and cosines imply $H v_j=0$ for each polarization present. Negative energy requires the negative polarization to be present. This proves (10). In fact when (10) fails there is exponential instability for this mode. Every imaginary eigenvalue comes from an undamped simple elastic mode and is semisimple. A generalized vector for the pencil would require $v_j^*(2sM+r^2H)v_j=0$, impossible for $s\ne0$ and $v_j^*Mv_j\ne0$. Zero is excluded by (5). Thus polynomial growth on the imaginary axis cannot explain unboundedness. Condition (10) concerns bounded amplitudes, whereas (7) concerns finite-time Cauchy estimates. A closed heat balance requires a thermal constitutive law in addition to these mechanical tests.


## 6. A block under gravity and examples of deformable solids

A static state must first exist. It solves $\partial_A P_{0i}{}^A=\rho\gamma\delta_i^y$, with the tractions, displacements and any unilateral contacts of the actual block. In particular the support must carry the weight. Integrating the equation over a wholly free block shows why that block cannot rest in uniform gravity. Uniform gravity is a linear potential in placement and has zero bulk second variation. It can nevertheless change $F_0,S$, the contact patch and the incremental boundary conditions.

**Static ellipticity.** For the incremental bulk system, ordinary ellipticity is exactly $\det Q(n)\ne0$ for all $n\ne0$. This follows by substituting a spatial Fourier mode in the static equation. Energetic strong ellipticity (the positive Legendre–Hadamard condition with the given virtual-work pairing) is exactly
$$
              a^T Q(n)a\ \ge \kappa |a|^2 |n|^2,\qquad \kappa>0 .
 \tag{11}
$$
For a fixed homogeneous tangent, strict rank-one positivity gives this uniform bound by compactness. It is a local stiffness test. Boundary complementing conditions, rigid modes and coercivity of the *whole* supported second variation are separate matters. At a prestressed state use (3). Viscosity drops out of every static equation. Equations (5) and (11) cannot hold together for the specified nonsingular mass form, by the inertia proof in §4. Ordinary ellipticity is compatible with (5), and indeed follows from it.

**Lyapunov stability.** A coercive mechanical energy minimum in the full displacement–velocity phase space is impossible if freely varying $u$-velocities are allowed. At fixed equilibrium placement, an arbitrarily small such velocity decreases the energy. Even a static minimum of potential energy alone need not be dynamically stable. Conversely, an indefinite mechanical energy does not prove Lyapunov instability. Coupled oscillators can have a different, positive conserved norm.

The exact linear stability criterion for a *specified supported finite system*, with independent admissible displacement coordinates, nonsingular constrained mass $M_b$, tangent stiffness $K_b$ and viscous matrix $B_b$, is
$$
 L_b=\begin{pmatrix}0&I\\-M_b^{-1}K_b&-M_b^{-1}B_b\end{pmatrix}:
 \qquad \Re s\le0\ \text{for every eigenvalue, with every imaginary-axis
 eigenvalue semisimple}.
 \tag{12}
$$
It is necessary and sufficient since the solution is $e^{tL_b}$, and its Jordan factors are polynomials in $t$ times $e^{st}$. At $B_b=0$ this reduces to positive, semisimple squared frequencies in all retained displacement degrees of freedom. An unpinned translational zero mode can drift linearly in time; quotient it out only if stability *modulo* rigid motions is intended. A singular constrained mass, as in the square edge-pivot example, requires a constrained differential-algebraic analysis. In continuum phase space the analogous exact condition is a well-defined evolution with $\sup_{t\ge0}\|S(t)\|<\infty$ in the chosen norm. This is equivalent to linear Lyapunov stability by scaling initial data. For a Fourier or normal-mode decomposition one needs a uniform bound over modes, including any boundary modes. Eigenvalues of the bulk acoustic matrix alone cannot decide it.

Here are explicit existence and non-uniqueness examples.

* **An exactly stable, supported, deformable block.** Use the objective finite-placement energy $W_0(F)=\tfrac h2\sum_A g(F_A,F_A)$, $h>0$, $D=0$. The sum uses a positive material-frame tensor; in this frame it is the identity. The nominal stress is $h g F$ and the full tangent is constant. Take a box of height $H_0$, periodic for perturbations in the horizontal material coordinates and fixed at its top and bottom faces. With constant density, a gravity-loaded equilibrium is
  $$
  \chi_0=(X,\ Y+\rho\gamma Y(Y-H_0)/(2h),\ U).
  $$
  Its placement gradient is invertible if $h>\rho\gamma H_0/2$; its divergence of stress carries exactly the specified body force. The supports supply the reactions. The perturbation $v=\chi-\chi_0$ satisfies $\rho\ddot v=h\Delta_{\rm mat}v$ component by component because $g^{-1}g=I$. Integration by parts with the stated boundaries conserves $\int (\rho|\dot v|^2+h|\nabla v|^2)/2$ with ordinary Euclidean component squares. The fixed faces give the Poincaré bound on $\|v\|$ by integration along $Y$. Thus the equilibrium is Lyapunov stable in $H^1\times L^2$ for the **exact equations**. It has ordinary static ellipticity and a repeated wave speed $\sqrt{h/\rho}$. It is a prestressed, supported model. Removing a support, requiring a natural traction-free reference, or replacing the material-frame sum by a contraction with $g^{-1}$ would require a new calculation.
* **An objective nonlinear material with strictly separated waves.** At $\rho=1,\ F_0=I$ set $\widehat W(G)=3\sum_iG_{ii}+\tfrac12 C[G,G]$. The reference stress $S=3I$ is held by boundary tractions, or one can study bulk perturbations in a periodic cell. Define $b$ by
  $$
      b=\begin{pmatrix}4&3&2\\3&2&1\\2&1&1\end{pmatrix}.
  $$
  Choose $C^{iiii}=b_{ii}$; for $i\ne j$, choose $C^{ijij}=b_{ij}$, $C^{iijj}=-b_{ij}$, extend by both minor symmetries and major symmetry, and set the remaining components to zero. The two contributions to each off-diagonal acoustic entry cancel. With $d_i=\sum_j b_{ij}n_j^2$ one obtains
  $$
      Q(n)=3|n|^2g+\operatorname{diag}(d_1,d_2,d_3).
  $$
  For unit $n$ the squared speeds are $3+d_1,\ 3+d_2,\ 3-d_3$. The first exceeds the second by 1, the second exceeds the third, and the third is at least 1. This realizes (5) with actual strain moduli possessing all the elastic symmetries. The reference stress term is essential to this example. Taking only $D^{xxxx}=D^{yyyy}=\eta>0$ and all other viscosity components zero gives $H=\operatorname{diag}(\eta n_x^2,\eta n_y^2,0)$. This satisfies local passivity and (10). The two positive polarizations can dissipate, while the negative one oscillates. The elastic part has strict wave hyperbolicity and the viscous evolution has bounded linearized modes. The wave-speed calculation controls the tangent of this nonlinear material.
* **A loaded grained block with passive dissipation.** The preceding nonlinear energy also gives an explicit supported linearization under vertical gravity. In a finite box $0\le Y\le H_0$, replace the coefficient $3$ of $\sum_iG_{ii}$ by $h(Y)=3+\rho\gamma Y$, and fix placement on its boundary. This choice specifies a material with inhomogeneous reference stress. At $F_0=I$, $P_0=h(Y)g$ has exactly the required divergence. Keep the same constant $C,D$. Write $\epsilon_i=g_{ii}$. Since the cross derivatives from the constant moduli cancel in the divergence, each component obeys the scalar equation
  $$
    \rho\ddot v^i=\sum_A\partial_A[(h(Y)+\epsilon_i b_{iA})\partial_A v^i]
                   +\mathbf1_{i=x,y}\,\eta\,\partial_i^2\dot v^i
        \qquad(\text{no sum on }i).
  $$
  All $h+\epsilon_i b_{iA}\ge1$, and the three elastic speeds remain separated at each point. Integrating against $\dot v^i$ now gives a positive Lyapunov functional, the integral of $\sum_i[\rho|\dot v^i|^2+\sum_A(h+\epsilon_i b_{iA})|\partial_A v^i|^2]/2$. For this functional the energy rate is $-\eta\int[(\partial_x\dot v^x)^2+(\partial_y\dot v^y)^2]$. The fixed boundary controls displacements and the cumulative heat is bounded by the initial value of this functional. Thus ordinary static ellipticity, strict elastic wave speeds, local passivity and linear Lyapunov stability coexist in a specified loaded block. The signed virtual-work stiffness still fails (11).
* **Why no local algebraic iff for a resting nonlinear block exists.** The first model with the same $C,D$ has a stable supported solution, an unbalanced free fall if all supports are removed, and horizontal translation drift if the boundaries leave a rigid translation free. Even with specified supports, nonlinear stability can depend on orders beyond the tangent. In one constrained timelike amplitude of unit mass choose $U_\pm(q)=\pm q^4/4$ and $D=0$. Both have the same zero Hessian at rest. For the minus choice $-E=\dot q^2/2+q^4/4$ is coercive near zero. For the plus choice $\ddot q=q^3$, and every small $q(0)>0,\dot q(0)=0$ eventually leaves any fixed small neighborhood, since $\ddot q\ge q(0)^3$. Gravity in an orthogonal, supported vertical degree does not change this example. The domain, supports, equilibrium stress and nonlinear energy carry information beyond a pair $C,D$.

## 7. Discrete matter

Let $j$ label nodes with positive scalar masses $m_j$, and orient each bond $e$ from its tail to its head. Let $\mathsf B$ be the incidence map, acting componentwise, $r_e=(\mathsf B\chi)_e$. Give the bonds energies $\phi_e(r_e)$ and rate potentials $R_e(r_e,\dot r_e)$. Variation of the kinetic energy $\sum_j m_j g(\dot\chi_j,\dot\chi_j)/2$ gives
$$
 \mathsf M\ddot\chi=-\mathsf B^T(\phi_r+R_{\dot r})-
       (\nabla_{\chi_j}m_j\gamma\chi_j^y)_j+f_{\rm support},
 \qquad \mathsf M=\operatorname{diag}_j(m_jg).
 \tag{13}
$$
A bond acts with opposite force covectors at its ends. Multiplying by the nodal velocities gives $\dot E=P_{\rm support}-\sum_e \dot r_e^T(R_e)_{\dot r_e}$. At rest the stiffness is $\mathsf B^T\operatorname{diag}(K_e)\mathsf B$ with $K_e=(\phi_e)_{rr}$, and the damping matrix is assembled in the same way from $(R_e)_{\dot r\dot r}$. This proves the discrete energy test and (12) applies after imposing the supports. A finite lattice with smooth forces and invertible mass has a local ODE solution even for unstable springs; arbitrarily fast short-wave growth is a separate issue in its continuum limit.

For a central objective spring use the signed interval $s_e=g(r_e,r_e)/2$ and a function $\phi_e=U_e(s_e)$. Write $l_e=g r_e$ for its covector. At an equilibrium bond vector,
$$
 (\phi_e)_r=U'_e l_e,\qquad K_e=U''_e l_e l_e^T+U'_e g,\qquad
 R_e=\eta_e \dot s_e^2/2\ \Longrightarrow\ B_e=\eta_e l_e l_e^T .
$$
This formula remains differentiable at a null bond when $U_e$ is smooth. The $U'_e g$ term is bond prestress. Giving every unstrained central spring a positive scalar stiffness and zero prestress makes the assembled $K$ positive semidefinite. If the supported framework makes it positive definite while retaining negative mass directions, the congruence proof of §4 gives exponentially growing modes. Zero modes of an underbraced framework must be checked separately.

For a periodic Bravais lattice with one node per cell, one representative of each unoriented bond offset $R$, and Hessians $K_R,B_R$, the Fourier stiffness and damping are
$$
 Q_{\rm lat}(k)=2\sum_R[1-\cos(k\cdot R)]K_R,\qquad
 H_{\rm lat}(k)=2\sum_R[1-\cos(k\cdot R)]B_R .
$$
The factor is $|e^{ik\cdot R}-1|^2$ from the incidence matrix. In (6) replace $r^2Q,r^2H$ by these matrices and $M$ by the nodal mass form. Expanding the cosine recovers a continuum acoustic symbol to second order. For an exact working discrete example choose $U_e(s_e)=k_e s_e,\ k_e>0$, no dashpot, a connected graph with fixed boundary nodes, and balance any uniform gravity in the static placement. Opposite bonds balance in a homogeneous bulk. The exact perturbation equation after multiplication by $g^{-1}$ is the ordinary positive weighted graph wave equation for each component. Its Euclidean kinetic plus graph Dirichlet energy controls every free displacement because of the pinned nodes. The physical signed energy remains indefinite. This is the lattice counterpart of the supported continuum example and explicitly exhibits the role of the boundary forces.


## 8. Tilt of a grained medium

Take the active spatial boost in the given $(x,y,u)$ order,
$$
 \Lambda=\begin{pmatrix}1&0&0\\0&c&s\\0&s&c\end{pmatrix},
 \qquad \Lambda^T g\Lambda=g,\qquad t'=t .
$$
For a rigidly tilted homogeneous body in spatial coordinates, an incremental displacement field transforms as $v_\Lambda(X)=\Lambda v(\Lambda^{-1}X)$. A lab wave covector $n$ pulls back to $\Lambda^T n$ in the original crystal and its polarization pulls back to $\Lambda^{-1}a$. Equality of incremental virtual work gives
$$
 Q_\Lambda(n)=\Lambda^{-T}Q(\Lambda^T n)\Lambda^{-1},\qquad
 H_\Lambda(n)=\Lambda^{-T}H(\Lambda^T n)\Lambda^{-1}.
$$
Since $M^{-1}\Lambda^{-T}=\Lambda M^{-1}$, the dynamic acoustic matrix is
$$
 M^{-1}Q_\Lambda(n)=\Lambda [M^{-1}Q(\Lambda^T n)]\Lambda^{-1}.
 \tag{14}
$$
In material coordinates transported with the body the material wave covector itself stays fixed; only the polarization congruence appears. Equivalently the entire space-time characteristic determinant at $(\tau,n)$ equals the original one at $(\tau,\Lambda^T n)$, since $\det\Lambda=1$. This statement also works for the viscous pencil. The auxiliary Euclidean length of a fixed lab covector can change when pulled back. Comparing numbers for the same *unit lab direction* across different tilts can therefore produce different speeds even while (5) holds.

For every finite $\lambda$, the pullback bijects all nonzero spatial covectors, including the null ones. A compact unit sphere maps to a compact ellipsoid a positive distance from the origin, and normalization just rescales squared wave speeds by a positive factor. Similarity preserves the multiplicities and signs. Consequently **there is no finite $\lambda_{\rm crit}$ for loss of bulk hyperbolicity under the boost in the question**; the set of such angles is empty (its infimum is $+\infty$). The same covariance argument applies to an anisotropic crystal because its directors rotate *with* the material. An infinite rapidity is no group element.

If the tilt actually changes the equilibrium because the laboratory gravity and foundation stay fixed, (14) compares only the rigidly transported states. To find failure along a family of *reloaded* equilibria one needs $F_\lambda,S_\lambda$, the constitutive law and contacts, and must apply (3)–(5) at every point and in every direction. A repeated positive speed can end strictness while preserving strong hyperbolicity. A zero speed, a complex pair, or loss of a uniform eigenbasis has a different implication. Changing the time covector in a spacetime evolution problem would also be a different operation. Egan's sliding angle comes from a null constrained inertia, and his geological tilt parameter compares directions. Neither supplies a material constant for this problem. [01 supplement, lines 116–158](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html) · [03 supplement, lines 124–164](https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html)

## 9. Direct calculation checks

These are numerical spot checks of the preceding identities. The JavaScript rules in §2 were read from their source. The following output is from direct Python/NumPy arithmetic.

```text
sliding rapidity 0.549306144334, angle 26.565051177078 deg
pivot and slide max scaled force residuals 4.10e-16 7.03e-15
alpha=0.01 vertex= 0.650000 absmax=0.0000
alpha=0.20 vertex= 0.333335 absmax=0.3333
alpha=0.40 vertex= 0.000004 absmax=0.0000
alpha=0.60 vertex=-0.333329 absmax=0.0000
boost 0.0 squared speeds [1.928571 4.428571 5.428571] max difference 0.00e+00
boost 0.7 squared speeds [ 7.330471 16.582846 20.283796] max difference 0.00e+00
boost 1.5 squared speeds [35.942015 80.958819 98.965541] max difference 2.34e-13
negative-mode roots at k=10: [98.98979486  1.01020514]
tensor contraction, 125 covectors: max entry residual 0.0
```

For reproducibility the force check uses $m=2.3,L=1.7,\gamma=9.8,\omega_0=0.21$, with 21 equally spaced rapidities from 0 to 0.52. It compares $m(\ddot r_{\rm cm}+\gamma e_y)$ with the printed expressions componentwise, scaling each absolute difference by $1+|\text{printed component}|$. For the sliding case it evaluates $q'$ by $\Im q(\lambda+10^{-20}i)/10^{-20}$. The shear check uses the same data at $\lambda=12$, evaluating $|S_\mu|$ at 10,001 equally spaced cuts including both ends; the grid rounds a very small positive maximizer to zero at $\alpha=0.4$. The boost check uses the explicit grained material of §6, $n=(1,2,3)/\sqrt{14}$, and compares the sorted spectra on the two sides of (14) without renormalizing $\Lambda^Tn$. Finally the roots solve $s^2-100s+100=0$ in the passive timelike Kelvin–Voigt counterexample. A separate check assembled all 81 strain-tensor entries from the symmetry prescription and contracted them directly for every integer covector in $\{-2,-1,0,1,2\}^3$. The resulting acoustic matrix agreed entrywise with the displayed diagonal formula.
