# When does a luxagen well flare?

The homogeneous positive-norm fermion model has a finite supply of current and a confining photon coordinate. In branch Ia its bare vacuum lights up and returns **exactly** to vacuum after one photon period. A bosonic spinor can lower the energy without limit even at zero charge. A ghost fermion can have complex excitation energies even with only two matter states in the interacting block. A localized disturbance in a chain of bounded wells can excite the entire ring. For a fixed sufficiently coarse staggered lattice we also prove a localized classical singularity with a bounded cold exterior.

Egan's kinematics gives $E=m/\sqrt{1+v^2}$. Emission can pay for positive photon energy by increasing the speed of matter. Slow free matter and freely creatable light have opposite temperature signs. His solid is protected by gaps large compared with the *maximum* single-photon energy. The following is an interacting, observer-time model on a spatial circle. Egan gives the classical vertex and a free-field quantisation on a spacetime torus. [Plus, Minus](https://www.gregegan.net/ORTHOGONAL/00/PM.html) · [Thermodynamics](https://www.gregegan.net/ORTHOGONAL/05/Thermodynamics.html) · [Quantum effects in solids](https://www.gregegan.net/ORTHOGONAL/07/QM.html#QSOLIDS) · [Coupled Lagrangian](https://www.gregegan.net/ORTHOGONAL/07/QMExtra.html#CEM) · [Free Dirac quantisation](https://www.gregegan.net/ORTHOGONAL/07/QMExtra.html#CQD)

> *Attribution:* The homogeneous sector and domain theorems (§1, including the Branch II bosonic deficiency theorem and Hermite outgoing-flux construction), the Egan-unit saddle comparisons (§2), the localized lattice blowup theorem and spatial ring models (§3), and [`orthogonal/quantum_and_ignition.py`](../orthogonal/quantum_and_ignition.py) are due to GPT-6.2 Astra; the writeup and verification tests for the three-level bistable ladder in §3 were completed by Gemini 4 Carbon.

## 1. One homogeneous mode

Write $M=m_{\rm ph}>0,\ m>0,\ L=L_x,\ \hbar=1$, and use a constant spinor basis divided by $\sqrt L$. The homogeneous field momentum is $LF$, so $[A,F]=i/L$. With $n=c^\dagger c$,
$$
 A=(c+c^\dagger)/\sqrt{2ML},\qquad F=i\sqrt{M/(2L)}(c^\dagger-c),
 \qquad H_o=L(F^2+M^2 A^2)/2=M(n+1/2).
$$
Use dimensionless bilinears $T=Lj^t/e,\ X=Lj^x/e$. Completing the **temporal** square $LM^2 b^2/2+ebT$ gives $b=A_t=-eT/(LM^2)$. On the common finite-particle core the reduced operator is
$$
 H=H_o+H_m+h(c+c^\dagger)X-\kappa T^2,\qquad
 h=e/\sqrt{2ML},\quad \kappa=h^2/M=e^2/(2LM^2).
 \tag{1}
$$
We order each current first and then square the resulting operator. Normal-ordering its square again changes the interaction. We retain the photon zero point and specify matter constants below.

For Ia and Ib let $n_a,n_b\in\{0,1\}$, $D=n_a-n_b$, $S=n_a+n_b$. Antisymmetrising the two diagonal products in $\sqrt L\psi=(a,b^\dagger)^t$ gives $n_a-1/2$ and $1/2-n_b$. Their sum times $m$ gives Ia's mass, their difference gives **$T=S-1$**. The two off-diagonal products already anticommute with their reversals, giving $X=a^\dagger b^\dagger+ba$. With $|11\rangle=a^\dagger b^\dagger|00\rangle$ the sectors are

| $D$ | Basis | Fermion parity | $X$ | $T$ | $H_m$ in Ia / Ib |
|---:|---|---|---|---|---|
| 0 | $00,11$ | even | exchanges the states | $\operatorname{diag}(-1,1)$ | $0$ / $\operatorname{diag}(0,2m)$ |
| 1 | $10$ | odd | 0 | 0 | $m$ / $m$ |
| −1 | $01$ | odd | 0 | 0 | $-m$ / $m$ |

Thus $D$ generates the spinor phase symmetry and is conserved. The integrated CEM source $eT$ changes under pair creation. Positive CAR with this substitution already fails to implement the classical local charge algebra. Replacing $T$ by $D$ would change Gauss's law. Ib postulates $H_m=mS$, adding back Egan's vacuum constant $m$ for this well. In both branches there is also photon-spin parity, $(-1)^n(-T)$ on the even block.

**Operator domain and stability.** For a finite number of fermionic wells, $X,T,H_m$ are bounded matter matrices. On the domain of $n$, $\|(c+c^\dagger)u\|\le 2\|(n+1)^{1/2}u\|\le\varepsilon\|nu\|+C_\varepsilon\|u\|$. The interaction has relative bound zero. Kato–Rellich gives self-adjointness on $D(n)$, with the same graph cores as $n$, in particular essential self-adjointness on finite photon sums. The resolvent is compact by graph norm equivalence and compact inclusion of $D(n)$. Completing the **spatial** square gives
$$
 H=M(c+hX/M)^\dagger(c+hX/M)+M/2+H_m-\kappa(X^2+T^2).
 \tag{2}
$$
This proves a finite lower bound and globally unitary dynamics. For finite energy it bounds the displaced occupation, hence also $\langle n\rangle$ by $\|cu\|^2\le 2\|(c+hX/M)u\|^2+2(h/M)^2\|Xu\|^2$. There is no indefinite pumping of a single quantised photon oscillator by finite positive-CAR matter at fixed energy.

### Ia. The exact quench and its spectrum

On the even block $T^2=1$. The two $X$-eigenstates $|s\rangle=(|00\rangle+s|11\rangle)/\sqrt2,\ s=\pm1$ carry independent oscillators displaced by $s d,\ d=h/M$. Their common energy ladder is $M(n+1/2)-2\kappa$. The odd ladders are $M(n+1/2)\pm m$. The even ground doublet has $\langle n\rangle=d^2$ in **every** superposition. Its two ground states of definite current have coherent fields $\langle c\rangle=-sd$. The global ground is the bare $01$ vacuum for $2\kappa<m$, and the displaced doublet for $2\kappa>m$. All three coexist at equality. This exact crossing between conserved sectors cannot be traversed by an even vacuum quench.

Starting in $00$ or $11$ with zero photons, evolve each current component into the coherent state $|s u(t)\rangle$, where $u=d(e^{-iMt}-1)$. The coefficients in the $s$ basis are respectively $1/\sqrt2$ and $s/\sqrt2$, multiplied by the common phase $\exp[-iMt/2+i\kappa t+i d^2(Mt-\sin Mt)]$. This follows by translating $c$ in (2), evolving a coherent state freely and translating back. Consequently
$$
 \mu(t)=4d^2\sin^2(Mt/2),\qquad
 P(n=l)=e^{-\mu}\mu^l/l!,\qquad P(\text{matter flipped})=(1-e^{-2\mu})/2.
$$
Even photon numbers keep the initial matter state, odd numbers flip it. The bare initial state's spectral measure in **energy** has lines $M(l+1/2)-2\kappa$ of weights $e^{-d^2}d^{2l}/l!$, by its overlap with the displaced number states. The occupation signal has a DC component and frequency $M$, with exact revivals every $2\pi/M$. There is no escaping photon channel on this closed one-mode circle. A detector's output spectrum would require its coupling. Degenerate bare pair levels still cost $M$ to flip with *one actual photon*.

The one-mode dimensionless density parameter is $u_1=2\kappa/m=e^2/(mM^2L)=1/(L n_{\rm crit}^{1d})$. In terms of the proposed $g=e/\sqrt{mML}$, $u_1=g^2/M$. $g$ has units of square root of energy with (1)'s normalization. In photon-mass units $M=1$ the global crossing is at $|g|=1$. Every quench formula above is smooth there. The classical saddle concerns initial data at fixed coupling.

### Ib. The gap and the collective limit

The even block is the quantum Rabi Hamiltonian $H_o-\kappa+m(1+T)+h(c+c^\dagger)X$. In either photon-spin parity sector it is a scalar tridiagonal matrix indexed by $n\ge0$. Its diagonal is $M(n+1/2)-\kappa+m(1-p(-1)^n)$, $p=\pm1$, with off-diagonal $h\sqrt{n+1}$. This is an exact spectral reduction with the domain given above. In the $X$ basis the oscillator-coordinate representation has two displaced parabolas and, after a constant sign choice, off-diagonal $-m$. For imaginary time $t>0$, the diagonal heat kernels are strictly positive. The Dyson expansion in the bounded spin flip has nonnegative terms, with a strictly positive no-flip kernel and a strictly positive one-flip kernel. Hence the semigroup is positivity improving and its compact ground eigenspace is simple. The ground state has parity $+$ by continuity from $h=0$. A bare $00$ trial lies below both odd ground levels. At weak coupling the ground's $|11,1\rangle$ amplitude is $-h/(2m+M)+O(h^3)$, and a vacuum quench has flip probability $4h^2\sin^2[(2m+M)t/2]/(2m+M)^2+O(h^4)$ at fixed time. There is no finite-well ground bifurcation. [Hirokawa and Hiroshima, ground-state simplicity](https://arxiv.org/abs/1207.4020)

**Which many-well Hamiltonian?** Let $K=N_f$ identical distinguishable mode pairs share the uniform photon. Keep $K/L=\rho$ fixed, so $\kappa=k/K,\ k=e^2\rho/(2M^2)$. A fixed box and fixed charge per well instead give energies of order $-K^2$ on polarized trial states. The extensive limit needs a volume or coupling scaling. With a *single homogeneous* $A_t$ equation (1) uses $X_\Sigma=\sum X_i,\ T_\Sigma=\sum T_i$. Each $D_i$ is conserved. On $r$ even wells the two sums are collective Pauli matrices $2J_x,2J_z$. Singles contribute zero. The exact blocks have $J=r/2,r/2-1,\ldots$ down to 0 or $1/2$. In the magnetic basis $T_\Sigma=2l$, $X_\Sigma$ connects $l$ to $l+1$ with weight $\sqrt{(J-l)(J+l+1)}$. Singles contribute $m\sum D_i$ in Ia and the full Ib mass is $m(K+2l)$. This gives every finite block including permutation nonsymmetric sectors.

For finite $K$ in Ib the global ground has every well active. In a ground sector $\langle T_\Sigma\rangle\le0$ since conjugation by the product of active $X_i$ reverses its sign while preserving every term except the linear mass. Replacing a single by $00$ in a variational product changes the energy by $-m-\kappa(1-2\langle T_\Sigma\rangle)<0$. In the active $X$ basis choose $T_i$ to be minus the single-spin flip. The off-diagonal terms are negative single flips from the mass and negative double flips from the collective square. The same positive-kernel argument as for one well reaches any configuration by single flips. This proves finite-$K$ simplicity.

For Ib **the collective Gauss term removes the usual Dicke transition**. Indeed $X_\Sigma^2+T_\Sigma^2\le r(r+2)\le K(K+2)$ by the spin Casimir. The $00$ product times photon vacuum has energy $M/2-\kappa K^2$. Equation (2) gives $M/2-\kappa K(K+2)\le E_0\le M/2-\kappa K^2$, hence $E_0/K\to-k$. More strongly, on a normalized ground state,
$$
 M\|(c+hX_\Sigma/M)u\|^2+m\langle K+T_\Sigma\rangle\le2k .
$$
Since $X_\Sigma^2\le K(K+2)-T_\Sigma^2\le 2K(1+K+T_\Sigma)$, this proves $\langle n\rangle=O(1)$ and vanishing photon occupation per well for every fixed $k$. In Ia the analogous sector bound is $M/2-m(K-r)-\kappa r(r+2)$. Choosing all inactive wells in $01$ and active wells in $00$ attains the bound up to $2k$. Minimization of the resulting concave quadratic in $r/K$ gives $\lim E_0/K=\min(-m,-k)$. At $k>m$, aligned active spins in any direction in the $X,T$ plane, with the optimal coherent displacement, attain this energy density. This is degeneracy at the level of energy *density* and does not select a finite-volume symmetry-broken ground vector.

There is a second physically distinct limit. Keep independent onsite Gauss squares, one well per cell of length $1/\rho$, and couple their currents coherently to the same $A_x$. Then $-k\sum_i T_i^2=-kr$ is a constant on each occupancy sector. In Ib replacing a frozen single by $00$ in a product with the old ground state lowers its variational energy by $m+k$. Thus all wells are active in the ground sector. For an aligned product spin with mean $z=\langle T_i\rangle$ and $x^2=1-z^2$, a coherent photon with $\langle c\rangle=-(h/M)Kx$ gives the energy per well, up to the oscillator zero point divided by $K$,
$$
 f(z)=m(1+z)-k-k(1-z^2).
$$
Conversely (2) with local Gauss and $X_\Sigma^2\le K(K+2)-T_\Sigma^2$, followed by $\langle T_\Sigma^2\rangle\ge\langle T_\Sigma\rangle^2$, gives $E_0/K\ge\min f-O(1/K)$. Thus this mean-field minimization is exact in the limit. For $2k\le m$, $z=-1,x=0$. For $2k>m$, $z=-m/(2k),\ x=\pm\sqrt{1-z^2}$ and the two extremal phases have $\langle n\rangle/K=(k/M)(1-z^2)$. The product states attain the limit. Equality in the energy bound forces the displaced photon norm squared divided by $K$ to vanish and $\langle X_\Sigma^2\rangle/K^2\to1-z^2$. A parity-symmetric mixture can have zero mean field with the same photon density. In Ia with local Gauss, $X_\Sigma$ commutes with the Hamiltonian at fixed occupancy. The exact minimum with $r$ active wells is $M/2-m(K-r)-kr-\kappa r^2$, attained by aligning all their currents. Its minimum occurs at an endpoint, with energy per well tending to $\min(-m,-2k)$. The Ib bifurcation is the Dicke transition at $\rho=n_{\rm crit}^{1d}$. The choice between a square of the sum and a sum of squares is consequential even for identical wells.

### II. Bosonic spinors and the boundary at infinity

For ordinary CCR the **symmetric** products give $n_a+1/2,n_b+1/2$. Hence $T=D,\ H_m=m(S+1),\ X=a^\dagger b^\dagger+ab$ in (1). Here $X$'s pair matrix elements grow *linearly* with pair occupation. The cubic growth refers to the three field operators. At fixed $D=q$, use $r=\min(n_a,n_b),\ l=n_{\rm ph}$. The diagonal is
$$
 m(2r+|q|+1)-\kappa q^2+M(l+1/2).
$$
The hop $r\to r+1$ has coefficient $h\sqrt{(r+1)(r+|q|+1)}$ times the photon ladder element for $l\to l\pm1$. Reverse hops are transposes. The parity of $r+l$ is conserved. All four hops matter, including simultaneous creation of three quanta.

**No lower bound for $e\ne0$.** In a product of real coherent matter amplitudes $\alpha_a=\alpha_b=s$ and photon amplitude $-2hs^2/M$, $\langle H\rangle=M/2+m(2s^2+1)-2\kappa s^2-4\kappa s^4$, since $\langle D^2\rangle=2s^2$. There is an even stronger sector proof. In the normalized equal superposition of consecutive fixed-$q$ matter kets $r,r+1$, $\langle X\rangle=\sqrt{(r+1)(r+|q|+1)}$. Choose the coherent photon amplitude $-h\langle X\rangle/M$. The energy is
$$
 M/2 + m(2r+|q|+2)-\kappa q^2-\kappa(r+1)(r+|q|+1)\longrightarrow-\infty .
$$
For each fixed trial, truncating the coherent state converges in the graph norm of this polynomial on the trial, by factorial tails. This proves unboundedness on the specified core, including in the neutral sector where the Gauss term vanishes. At $e=0$ it is a sum of free oscillators.

**Deficiency theorem.** For $m,M,L>0$ and $e\ne0$, the restriction to finite occupations has indices $(\infty,\infty)$ **in each fixed charge, including $q=0$, and in each of its two parities**. Here infinity is countable Hilbert dimension. At $e=0$ the diagonal operator on the same core is essentially self-adjoint. For nonzero coupling an extension must choose a unitary identification of deficiency spaces to specify evolution.

**From pairs to a radial dilation.** Set $g=|e|/\sqrt L$ (photon reflection absorbs the sign). In the neutral block $K_0=r+1/2$, $K_+|r\rangle=(r+1)|r+1\rangle$, $K_- = K_+^*$ realize $D^+_{1/2}$ on the core. At general charge the lowest weight is $(|q|+1)/2$. Write $p=-i\partial$. In the two real matter oscillator coordinates rotate to $u_\pm=(q_1\pm q_2)/\sqrt2$. Apart from the fixed Gauss constant the operator is
$$
\tfrac12(p_x^2+M^2x^2)+\tfrac12(m-gx)(p_+^2+u_-^2)
                         +\tfrac12(m+gx)(p_-^2+u_+^2).
$$
Its second-order symbol changes signature at $gx=\pm m$. These planes are noncharacteristic in their normal direction, with coefficient $1/2$ for $p_x^2$. In particular the maximal distributional equation with $u,Hu\in L^2$ implies that $u$ and $\partial_xu$ transmit continuously in the tangential distribution sense. Indeed after localization in the tangential variables $\partial_x^2 u$ is locally square integrable in $x$ with values in $H^{-2}$ there, hence there are both traces. A jump in either would produce a delta derivative or a delta in $Hu$. The same expression applies in a charge sector by retaining its scalar Gauss term.

Fourier-transform $u_-$ so that the matter quadratic becomes $m(|p|^2+|v|^2)/2+gx(|v|^2-|p|^2)/2$ in two coordinates $v$. The charge $u_+u_-+p_+p_-$ becomes angular momentum up to orientation. A common oscillator phase-space rotation through $\pi/4$ takes the current to the dilation $(v\cdot p+p\cdot v)/2$ and preserves angular momentum. In polar coordinates keep the normalized angular harmonic of charge $q$, write $R=|v|$, and multiply the radial function by $\sqrt R$. In $L^2(dx\,dR)$ the exact operator is
$$
H_q=-\tfrac12\partial_x^2+\tfrac12M^2x^2
+\tfrac m2\left(-\partial_R^2+(q^2-1/4)/R^2+R^2\right)
-igx(R\partial_R+1/2)-\kappa q^2. \tag{II.1}
$$
Regularity at the radial origin comes from the original oscillator core. All witnesses below vanish near that origin. These coordinate changes preserve Schwartz functions and map the matter basis to radial oscillator (Laguerre) functions times the angular harmonic, up to phases. The fixed-$x$ hyperbolic generator at $|gx|>m$ is conjugate to a real multiple of the dilation (whose logarithmic radial coordinate gives full real spectrum). Freezing its spectral label misses the escape in (II.1). Nor does a Nelson estimate with $(1+N_{\rm tot})^p$ settle the domain: two neighboring kets $(r,l)=(r,r),(r+1,r+1)$ in relative phase $i$ give a commutator of size $r^{p+1/2}$ against a comparison form of size $r^p$, for every $p>0$.

**A square-integrable outgoing channel.** It suffices to construct vectors $u$ in the adjoint domain with nonzero boundary form. They need not solve a nonreal eigenvalue equation. Use $s=\sqrt R,\ y=x/s$, and set
$$
d=\sqrt{m/3},\quad Y=\sqrt{2d/g},\quad
C=\tfrac{gY}{4}(1+i\sqrt{15}),\quad b=\Im C,\quad z=s^{3/2}(y-Y).
$$
Take the phase $S=s^3 f(y)+s h(y)$ with
$$
f=-Yd/3+d(y-Y)+C(y-Y)^2/2,\qquad A=(3f-yf')/2 .
$$
Thus $S_x=s^2 f'+h'$ and $S_R=sA+(h-yh')/(2s)$. In the conjugated operator the coefficients of $s^4$ and $s^2$ from the phase and potential are respectively
$$
E=f'^2/2+m/2+gyA,\qquad
G=(f'-gy^2/2)h'+gyh/2+M^2y^2/2+mA^2/2 .
$$
At $Y$, $f'=gY^2/2$ and $E=E'=E''=0$. The last cancellation requires $C^2-(gY/2)C+2gd=0$, whose positive imaginary root gives precisely the decaying transverse Gaussian. Choose $h=h_0+h_1(y-Y)$ with
$$
h_0=-\frac{M^2Y^2+mA(Y)^2}{gY},\qquad
h_1=-\frac{gh_0/2+M^2Y+mA(Y)A'(Y)}{C-gY/2}.
$$
These impose $G(Y)=G'(Y)=0$ and $h_0$ is real. On the ray, $p_x\sim gx^2/2$, $R p_R\sim-gx^3/2$ and $\dot x\sim gx^2/2$, giving $x\sim2/[g(t_*-t)]$. A one-coordinate energy balance along this ray would have quartic term $-g^2x^4/8$. The radial motion and the changing matter current produce this balance.

For the first witness take $u=s^k e^{iS}$ with $k=-1-C/(gY)$. Multiply by smooth cutoffs equal to one at large $s$ and near $Y$, supported in $s>1,\ |y-Y|<Y/2$. Indeed the remaining order-$s$ scalar term is $-is[f''+gy(k+1)]/2$, which cancels at $Y$. With $y-Y=s^{-3/2}z$, the eikonal errors are $O(s^{-1/2}|z|^3)$ and $O(s^{-1}|z|^2)$ on the cutoff support. The remaining scalar terms are bounded by polynomials in $z$ uniformly for $s\ge1$. Squared amplitudes have the integrable transverse weight $\exp[-bz^2-2s^{-1/2}\Im(h_1)z]$. Since $\Re k=-5/4$ and $dx=s^{-1/2}dz$ on a slice, both $u$ and $H_q u$ have squared slice norms $O(s^{-3})$, integrable in $dR=2s\,ds$. Derivatives of the transverse cutoff have exponentially small tails. Integration against each Schwartz core vector now puts $u$ in the adjoint domain.

The radial probability flux on a slice is
$$
\int_{\mathbb R}\left[m\,\Im(\bar u\,\partial_Ru)+gxR|u|^2\right]dx .
$$
The derivative term tends to zero, while the dilation term tends to $gY\int e^{-bz^2}dz>0$. Green's identity on $R<R_0$, followed by $R_0\to\infty$, identifies this limit with $-2\Im\langle u,H_q^*u\rangle$ (inner product linear in its second argument). A self-adjoint closure would force zero. This alone decides nonuniqueness in the neutral sector.

**Counting the independent boundary data.** Let $P_n$ be a degree-$n$ Hermite polynomial for the weight $e^{-bz^2}$, so $TP_n=bnP_n$ for $T=-\partial_z^2/2+bz\partial_z$. In the same cutoff packet use
$$
k_n=-1-(C+2ibn)/(gY),\qquad
u_n=s^{k_n} e^{iS}[P_n(z)+s^{-1/2}Q_n(z)] .
$$
For clarity, on a polynomial $P$ the terms larger than order one after division by $s^{k_n}e^{iS}$ are exactly
$$
s(T-bn)P-i s^{1/2}D\,P',\qquad D=h_1-mY A(Y)/2.
$$
Indeed $z_x=s^{1/2}$, $z_R=-Y/(2s^{1/2})+z/(4s^2)$. In the first derivative term $-i[S_xz_x+(gxR+mS_R)z_R]P'$, the order-$s^{5/2}$ part cancels and the order-$s$ coefficient is $-i(C-gY/4)z=bz$. The remaining order-$s^{1/2}$ coefficient is $-iD$. The radial second derivative of $P$ contributes only bounded terms. Replacing $k_n$ by $k_n-1/2$ adds $igY/4$ inside the leading transport operator. As $T P_n'=b(n-1)P_n'$, taking
$$
Q_n=iD\,P_n'/(-b+igY/4)
$$
cancels the order-$s^{1/2}$ error. What remains is uniformly bounded by a polynomial in $|z|$ times the Gaussian packet envelope, so the same adjoint-domain estimate holds for every fixed $n$.

For a finite sum $\sum c_nu_n$ the limiting flux is $gY\sum |c_n|^2\int e^{-bz^2}|P_n|^2 dz$. Off-diagonal leading terms vanish by Hermite orthogonality even though the longitudinal phases depend on $n$. Thus the boundary form has infinite positive dimension. In the von Neumann decomposition it vanishes on the minimal domain and has opposite definite signs on $\ker(H_q^*\mp i)$. Complex conjugation in the occupation basis interchanges those spaces, proving both indices infinite. Finally the conserved parity reflects $x$ and applies a matter-only unitary. It sends our positive-$x$ support to negative $x$. Projecting each packet into either parity therefore halves its boundary form, with zero cross terms. This proves the parity assertion as well.

**Laguerre–Hermite cutoff check.** For any basis ket $v$, let $d_B=\inf\|v-(H+i)w\|$ over $0\le r,l\le B$, using the **full** action of $H$. The increasing trial spaces exhaust the core, hence $d_B\downarrow\|P_{\ker(H^*-i)}v\|$. In the polar basis $r$ counts radial Laguerre nodes and $l$ counts photon Hermites. Retain the exterior hops in the target parity. Writing $J$ for the inclusion and $A=HJ$, the rectangular matrix $A+iJ$ has Gramian $I+A^tA$. The inverse Gramian gives its least singular value without a dense SVD. For the neutral vacuum, $m=.5,\ M=L=1,\ e=1.4$:

| Maximum of both indices $B$ | Even trial columns | Vacuum distance $d_B$ | Least singular value |
|---:|---:|---:|---:|
| 48 | 1,201 | .25069845 | 1.30826852 |
| 96 | 4,705 | .23151454 | 1.29182125 |
| 160 | 12,961 | .21998105 | 1.28180751 |

The distances are upper bounds on one projector diagonal's square root. The singular values bound the action on its domain from below (always by at least 1). Deficiency concerns the orthogonal complement on the **range** side. The outgoing flux proves the dimension independently of a cutoff extrapolation.

Evolving the same vacuum with a reflecting hard wall on each occupation gives the following. $p_\partial$ counts the probability on the outer row or column, counting their shared corner once.

| $B$ | $P_{\rm vac}(0.5)$ | $\langle n\rangle(0.5)$ | $P_{\rm vac}(2)$ | $\langle n\rangle(2)$ | $p_\partial(2)$ |
|---:|---:|---:|---:|---:|---:|
| 6 | .825789 | .22727 | .20173 | 2.1811 | .1103 |
| 10 | .825880 | .22961 | .35258 | 2.6033 | .0596 |
| 16 | .825889 | .23011 | .33118 | 4.5863 | .0478 |
| 24 | .825889 | .23020 | .33314 | 6.1598 | .0367 |
| 32 | .825889 | .23022 | .32335 | 7.5477 | .0242 |

For any self-adjoint extension and normalized finite evolution $u_B(t)$, variation of constants bounds the norm error by $\int_0^t\|(1-P_B)HP_Bu_B(s)\|\,ds$ for the same initial ket. This follows by differentiating $e^{isH_{\rm ext}}u_B(s)$. The weights on the boundary grow with $B$, so small boundary probability alone gives no uniform error bound. The late occupation is strongly cutoff-sensitive. The theorem explains why the finite-occupation Hamiltonian alone supplies no unique reflection law.

### III. A ghost pair and an actual complex doublet

Represent the algebra with ordinary CAR matrices $a,f$, $b=f,\ b^\sharp=-f^\dagger,\ \eta=(-1)^{f^\dagger f}$, where $Y^\sharp=\eta Y^\dagger\eta$. Write $n_b=f^\dagger f$. The antisymmetrised lower-component density is $(bb^\sharp-b^\sharp b)/2=n_b-1/2$. Thus $T=D,\ H_m=m(S-1)$, and $X=a^\dagger b^\sharp+ba$. Add the constant $m$ to put the free vacuum at zero. In the ordered basis $00,\ a^\dagger b^\sharp 00$, the metric is $\mathrm{diag}(1,-1)$ and the neutral block is exactly
$$
 H=\begin{pmatrix}H_o&-h(c+c^\dagger)\\h(c+c^\dagger)&H_o+2m\end{pmatrix}.
$$
The odd ladders are both $H_o+m-\kappa$. The oscillator bound used in Ia makes the matrix closed on $D(n)^2$. Its Hilbert adjoint is the formal transposed matrix on the same domain. For example, for large pure imaginary spectral parameter both transposed perturbations times the free resolvent have norm below one, so the Neumann resolvents are mutually adjoint. This proves $H^\sharp=H$ for the closed operators, and the same factorization gives compact resolvent. It does not imply Hilbert unitarity.

**Resonant splitting theorem.** Fix $l\ge0$ and $2m=M$. At $h=0$ the isolated eigenvalue $E_l=M(l+3/2)$ has basis $|00,l+1\rangle, |11,l\rangle$ with opposite signatures. On a circle of radius $M/3$ about $E_l$, the Neumann series for the perturbed resolvent converges uniformly for small enough $|h|$ (at fixed $l$). Its Riesz projection is analytic, keeps rank two, and transports the restricted operator to the original two-space by an analytic change of basis equal to the identity at zero. Its first derivative is the compressed perturbation, with off-diagonals $-\sqrt{l+1},+\sqrt{l+1}$. Its eigenvalues are distinct, hence
$$
 E_{l,\pm}=E_l\ \pm i h\sqrt{l+1}+O_l(h^2/M).
$$
Reality of the matrix pairs the conjugates. With detuning $\delta=2m-M$, the discriminant of the two eigenvalues divided by four is $\delta^2/4-(l+1)h^2+O_l((|\delta|+|h|)^3/M)$, from the same reduction with diagonal shifts $0,\delta$. It is real. For fixed sufficiently small nonzero detuning it changes sign as the coupling increases through $|h|=|\delta|/(2\sqrt{l+1})+O_l(\delta^2/M)$. More precisely, rescaling $h=|\delta|y$ gives a simple zero in $y$ by the implicit function theorem. The off-diagonal there is nonzero, giving a defective double eigenvalue at collision. No claim of a single critical coupling for the whole infinite spectrum is needed.

For $M=L=1,\ h=.01,\ l=0$, photon cutoffs 8 and 16 give $1.500050\pm.0100001i$ at resonance, and $1.502189,1.547908$ at $\delta=.05$. A complex eigenket has zero Krein norm since $(E-\bar E)\langle u,\eta u\rangle=0$. One time direction has exponentially growing Hilbert amplitude. Its photon-bearing component grows with it. Interpreting that norm as a positive photon counting probability would require a different measurement theory.

## 2. The saddle in Egan's units

In three spatial dimensions write $n=\psi^\dagger\psi$, $j^\mu=e\psi^\dagger\gamma^\mu\psi$. For any unit real four-vector $u$, $(u_\mu\gamma^\mu)^2=1$, so $\sum_\mu(j^\mu)^2\le e^2n^2$. In homogeneous energy density, completing the spatial Proca squares and eliminating $A_t$ leaves the lower envelope $mn-e^2 n^2/(2M^2)$. It is attained using a spinor eigenvector of a unit Clifford direction, zero electric field and the minimizing spatial potential. Its maximum gives
$$
 n_{\rm crit}=\frac{m M^2}{4\pi\alpha},\quad
 \mathcal E_{\rm crit}=\frac{m^2M^2}{8\pi\alpha}=\tfrac12m n_{\rm crit},\quad
 \lambda_{\min}=\frac{2\pi}{M},\quad e^2=4\pi\alpha
$$
in $\hbar=c=\epsilon_0=1$ units. With energy masses $E_m=mc^2,\ E_M=Mc^2$, the density is $E_m E_M^2/[4\pi\alpha(\hbar c)^3]$, the energy density is $E_m n_{\rm crit}/2$, and $\lambda_{\min}=2\pi\hbar c/E_M$. A 1D charge has mass dimension one, unlike the 3D dimensionless charge. A uniform transverse area $B$ gives $e_{1d}=e_{3d}/\sqrt B$ after canonical normalization. A rest-density ratio to the barrier is always **twice** the corresponding number-density ratio. Comparing a quantum solid's density with this classical envelope does not determine its lifetime. Even an arbitrarily dense homogeneous classical pure upper spinor has a stationary-density solution.

**FCC wells.** Set $u=m/M,\ R'=R/\lambda_{\min}$. The cubic conventional cell has edge $\sqrt 2 d$ and four sites, giving $v_{\rm cell}=d^3/\sqrt2=3\sqrt3\,\lambda_{\min}^3/4$ and $n_{\rm solid}=4W/(3\sqrt3\,\lambda_{\min}^3)$. Thus
$$
 \frac{n_{\rm solid}}{n_{\rm crit}}=\frac{2\alpha W}{3\sqrt3\,\pi^2 u}.
$$
Egan's approximate (1a–d) place $u$ between $3^{7/6}\pi/(4\alpha W^{1/3}R')$ and $4W\alpha R'/(9\sqrt3\pi S^2)$. Their intersection (1e) requires $R'>3^{11/6}\pi S/(4W^{2/3}\alpha)$. The radius and safety factor restrict the *allowed parameters*, while the interior cell density at fixed $W,u$ is independent of radius. [Egan's FCC geometry](https://www.gregegan.net/ORTHOGONAL/07/QM.html#SOLIDS) · [Equations (1a–e)](https://www.gregegan.net/ORTHOGONAL/07/QM.html#QSOLIDS)

For $\alpha=1/137,\ S=4$ the window first opens at $R'=3225.47/W^{2/3},\ u=W^{1/3}/(3^{2/3}S)$. Approaching that intersection from inside the window gives ratios **$0.00236847 W^{2/3}$** and **$0.00473695 W^{2/3}$**. At $W=1$ these are factors of about **422** and **211** below the respective scales. A strictly interior example is $W=1,\ R'=4000,\ u=0.12$. Conversely the same $\alpha,S,W$ allow $u=10^{-4}$ with $R'=10^7$ under (1a–e), giving a number ratio above 2.8. Accordingly $\alpha,S$ alone give no unconditional sub-barrier verdict, even within Egan's approximate criteria.

**Atomic cores.** Use the requested *scale estimate* $n_{\rm atom}=Z/a_0^3$ with $a_0=2/(m\alpha)$, omitting a shape factor. Then
$$
 \frac{a_0}{\lambda_{\min}}=\frac1{\pi\alpha u},\qquad
 \frac{n_{\rm atom}}{n_{\rm crit}}\sim\frac{\pi}{2}Z\alpha^4u^2.
$$
Equation (2a), $u>64/(\pi\alpha)$, alone gives a lower scale $2048 Z\alpha^2/\pi\simeq0.03473Z$ at $1/137$. The two-particle gap (2b), $3m\alpha^2/16>S M$, is much stronger here. For $Z=2,S=4$ it gives $u>400405.3$ and a density ratio above **1429.8** in this convention, with rest-density ratio above **2859.5**. Taking the masses still larger only increases these ratios. The very condition that helps suppress photon emission can put a model atom far above the classical saddle density.

For large $Z$, Egan estimates a filled-shell gap giving (3), $u>3S/(Z\alpha^2)$. At this gap threshold the same density proxy is $9\pi S^2/(2Z)$, about $226.2/Z$ at $S=4$. Equation (3) alone can therefore give a subcritical proxy, e.g. $Z=1000$. If the stipulated $a_0<\lambda_{\min}/64$ is also imposed, take the **larger** of the geometric and gap lower scales, here about $34.7$ for $Z=1000$. Egan derived (2a) for a two-body wave function and (3) for large $Z$. A many-body core radius, filling profile and shape factor require atomic structure input. Neither $Z/a_0^3$ nor the classical saddle supplies a computed many-body central density. [Egan's atomic estimates (2a), (2b), (3)](https://www.gregegan.net/ORTHOGONAL/07/QM.html#ATOMS)

## 3. A localized spark on a ring

### Commuting matter

Write $\psi=(u,v)$, $a=A_x,\ F=F_{tx}$. Use $P$ for the spatial projector, $G$ for the gradient, $D_x=-G^*$ for the divergence. Here $D_x$ is a spatial operator. With $j^t=e(|u|^2-|v|^2)$, $j^x=2e\operatorname{Re}(\bar u v)$ the equations integrated are
$$
\begin{aligned}
 b&=(D_x F-Pj^t)/M^2,& \dot a&=F+Gb,& \dot F&=-M^2a-Pj^x,\\
 \dot u&=-Gv-i[mu+eP(bu+av)],&&
 \dot v=D_xu+i[mv+eP(au-bv)] .
\end{aligned}
$$
These are obtained from the constrained energy
$$
 H=\Delta\sum_j\left[\tfrac12(F^2+M^2a^2)-\tfrac1{2M^2}(D_xF-Pj^t)^2
 +m(|u|^2+|v|^2)+\operatorname{Im}(\bar uGv+\bar vD_xu)+a j^x\right]_j
$$
using the canonical field bracket and opposite signs in the spinor kinetic form. Summation by parts gives the displayed equations. Antisymmetry of the Hamiltonian bracket then conserves $H$. Global phase invariance conserves $\Delta\sum(|u|^2-|v|^2)$. The negative Gauss term and the $Gb$ term in $\dot a$ are important even for a narrow spark. [Spatial constrained equations and homogeneous blowup proof](./interacting-1d.md)

* **Galerkin.** Keep $|k|\le\Lambda=2\pi B/L<\min(m,M)$, with $G=D_x=\partial_xP$. Quadratic sources and the potential-spinor product are each projected. On an equispaced grid with $N_x>3B$, frequencies arising from two retained factors cannot alias back into the band. The eliminated $b$ is projected before its product with $\psi$. A finer collocation grid at fixed $B,L$ describes the same Fourier ODE. Changing $B$ changes the physics.
* **Local lattice.** Put $P=1,\ \Delta=L/N_x,\ G=(U-1)/\Delta,\ D_x=(1-U^{-1})/\Delta$, $Uu_j=u_{j+1}$. The opposite one-sided off-diagonal spinor differences are a centered Dirac difference with a Wilson term. Their squared symbol is $-\hat k^2=-4\sin^2(k\Delta/2)/\Delta^2$, without a zone-edge doubler. Both free squared frequencies are positive when $2/\Delta<\min(m,M)$. We use the linear onsite CEM vertex. Bounded derivatives alone would still allow imaginary-frequency UV modes if this mass inequality failed.

**A fixed Fourier band forbids an isolated point blowup with a cold exterior.** On a finite Fourier space, the sup norm restricted to *any fixed open arc* is a norm because a trigonometric polynomial vanishing on that arc vanishes identically. By compactness of the unit sphere it dominates a positive multiple of the full sup norm. Apply this to the spinor or the field separately. If the global peak diverges, the supremum on each open arc diverges too. A distant node can remain cold. There is no solution with an unbounded peak and all fields uniformly bounded on a distant open interval. In particular the ansatz $1/[t_*-t+c(x-x_0)^2]$ shrinks to a width that a fixed band cannot represent. The Fourier projector also acts instantly around the ring. Finite spectral order gives no causal cone.

**Localized blowup theorem on a fixed lattice.** Set $e=m=M=1$. Fix an even number of sites $K\ge10$, and take $\delta=1/\Delta>0$ sufficiently small. There exist finite data with a single super-barrier hot cell, a stationary cold background away from it at time zero, and a finite maximal time $t_*$. With $\tau=t_*-t$, the center has $n_c\asymp\tau^{-4}$ and $a_c\asymp\tau^{-1}$. At every other cell $n_j=O(\tau^{-2})$. At graph distance at least three $\psi_j,a_j,F_j$ stay bounded, and at distance at least four the rock stays below both saddle scales. Here $\asymp$ means two positive constant bounds on the ratio. The strict estimates persist under sufficiently small perturbations of the data. They permit a halo close to the primary singularity.

*Proof.* Write $X=2\operatorname{Re}(\bar uv),Y=2\operatorname{Im}(\bar uv),Z=|u|^2-|v|^2$ at a cell, so $X^2+Y^2+Z^2=n^2$. Near a large positive-$Y$ central spike put
$$
 R=n_c^{1/4},\quad ds=R\,dt,\quad q=R_s/R,\qquad
 A=a_c/R,\quad B=F_c/R^2,\quad C=X_c/R^3.
$$
At zero spatial coupling and $R=\infty$, the rescaled system is
$$
 A_s=B-A^2/2,\qquad B_s=-C-AB,\qquad C_s=-2-3AC/2 .
$$
Its positive-$A$ fixed point is $A_0=(8/3)^{1/4},\ B_0=A_0^2/2,\ C_0=-A_0^3/2$. The Jacobian has characteristic polynomial $(\lambda+2A_0)(\lambda^2+3A_0\lambda/2+3A_0^2/2)$, hence strictly negative real parts. There is an arbitrarily small closed ellipsoid about this point with strictly inward vector field, even under sufficiently small uniform additive error. Indeed for Jacobian $J$, $P_*=\int_0^\infty e^{sJ^t}e^{sJ}\,ds$ is positive definite and $J^tP_*+P_*J=-I$. The derivative of the quadratic distance on a small ellipsoid is $-|v|^2+O(|v|^3)$. Fix one such ellipsoid and choose constants $q_-,q_+>0$ strictly bracketing $A/2$ throughout it.

We establish an invariant region by first exit. Start with $R=R_0$ large. As exterior bounds use
$$
 \xi_j=|\psi_j|/R\le\varepsilon,\qquad U_j=|a_j|/R\le\varepsilon,\qquad
 V_j=|F_j|/R^2\le q_-\varepsilon/4,\qquad j\ne c,
$$
where $0<\varepsilon<q_-/16$. Initially put $\psi_j=(.2,0)^t,\ a_j=F_j=0$ on the cold cells. The unweighted total $Q=\sum Z_j$ is conserved. Choose $Z_c(0)=0$. This gives $|Q|\le K$. As long as the bounds hold,
$$
 |Z_c|/R^2\le |Q|/R^2+K\varepsilon^2,\quad
 X_c/n_c=C/R,\quad Y_c/n_c=1+O(R^{-2}).
$$
The last identity follows from the positive square root, which cannot change sign for large $R$. The mass and temporal potential generate phase rotations, while the spatial vertex and hopping give $\dot n_c=2a_cY_c+O(\delta n_c)$. It follows that $q=AY_c/(2n_c)+O(\delta/R)$. Thus $q_-<q<q_+$ and $R$ increases. The exact central equations in these variables are
$$
 A_s=B-qA+(Gb)_c/R^2,\quad B_s=-C-2qB-A/R^2,\quad
 C_s=-2Y_c/n_c+2\delta-3qC+O(\delta\varepsilon/R).
$$
Differentiating $X_c$ gives a hopping contribution of $2\delta[n_c-\operatorname{Re}(\bar v_{c+1}v_c+\bar u_c u_{c-1})]$. Since $Gb=GD_xF-GZ$, its scaled size at **any** site is at most $C_K[\delta^2+\delta(\varepsilon^2+|Q|/R^2)]$, using the exterior bounds and bounded $B$. Thus the three central equations are a uniformly small perturbation of the inward vector field for small enough $\delta$ and large enough $R_0$.

For exterior sites the upper derivatives satisfy
$$
 \begin{aligned}
 \xi_{j,s}&\le-(q-U_j-O(\delta/R))\xi_j+C_K\delta(1+\varepsilon/R),\\
 V_{j,s}&\le-2qV_j+U_j/R^2+\xi_j^2/R,\\
 U_{j,s}&\le-qU_j+V_j+C_K[\delta^2+\delta(\varepsilon^2+|Q|/R^2)] .
 \end{aligned}
$$
In the triangle inequality for the spin norm, only the vertex $a_j\sigma_y$ and the spatial differences contribute. A neighboring central spinor has norm $R^2$, explaining the bounded forcing in the first inequality. Fix $\varepsilon$, choose $\delta>0$ sufficiently small, then $R_0$ sufficiently large. Each upper derivative is strictly negative on its respective upper face. This closes the simultaneous first-exit argument. To realize the hot datum take $A=A_0,\ C=C_0,\ B=B_0+\eta$ for a small fixed positive $\eta$ inside the ellipsoid, and take the spinor realizing $n_c=R_0^4,\ X_c=C_0 R_0^3,\ Z_c=0,\ Y_c>0$. For example use $u_c=\sqrt{n_c/2},\ v_c=(X_c+iY_c)/\sqrt{2n_c}$. The initial central energy density divided by $R_0^4$ is $B^2/2+1+A_0C_0+O(\delta+R_0^{-2})$. At $B=B_0$ the three leading terms cancel. Choose $\delta$ small compared to $\eta$. The perturbed coefficient is positive, hence both central density and energy exceed their saddle scales.

Since $q_-<(\log R)_s<q_+$, all fields stay finite on each finite $s$ interval and the polynomial IVP continues there. As $s\to\infty$ the remaining observer time $\tau=\int_s^\infty R^{-1}ds$ lies between $1/(q_+R)$ and $1/(q_-R)$. This proves finite-time blowup, the central powers, and $n_j\le\varepsilon^2 R^2$ elsewhere.

To control the distant rock itself, a site of distance at least two only touches exterior spinors. Its **unscaled** spin norm then satisfies $\partial_s|\psi_j|\le(\varepsilon+C\delta/R)|\psi_j|+C\delta\varepsilon$, giving $|\psi_j|\le C e^{2\varepsilon s}$. Thus $|\partial_s F_j|\le\varepsilon+C e^{4\varepsilon s}/R$ there and $|F_j|\le C(1+s)$. At distance at least three, insert these bounds for the site and its neighbors into $\dot a=F+GD_xF-GZ$. Integration gives $|a_j|\le C/R_0$ because $R\ge R_0 e^{q_-s}$. The coefficients in the spinor equation are integrable in $t$ because $|b_j|\le C(1+s+e^{4\varepsilon s})$ and neighboring spinors have norm at most $C e^{2\varepsilon s}$. Gronwall and $dt=ds/R$ give $|\psi_j(t)-\psi_j(0)|+|F_j(t)|\le C/R_0$ uniformly to $t_*$. Constants here are independent of sufficiently large $R_0$. At distance at least four the energy uses only such bounded neighbors and differs by $O(1/R_0)$ from the cold value .0392. The strict inequalities leave room for perturbations at any fixed sufficiently large $R_0$. This proves the theorem. The parameter restriction is a sufficient existence result. It does not give a critical numerical mesh size.

**Fixed-regulator experiment.** Use $m=M=e=1,\ L=128,\ B_0$ as a terminal *density* threshold. Start with a periodised bump $f=\exp[-(L\sin(\pi(x-L/2)/L)/\pi)^2/(2w^2)],\ w=6$,
$$
 u=.2(1-f)+\sqrt{2}f,\quad v=\sqrt{2}e^{2\pi i/3}f,\quad a=2f,\quad F=f.
$$
Project all initial fields for Galerkin evolution. The cold density and energy density approach .04 and .0392, below 1 and $1/2$ respectively. On the $\Delta=4$ lattice the initial central energy density is 2.339. Adaptive DOP853 with a terminal peak-density root gives the following snapshot sequence. $j_0$ is the originally hot cell.

| Lattice peak | Time | $n_{j_0+1}$ | $n_{j_0+2}$ | $n_{j_0+3}$ | $n$ opposite spark |
|---:|---:|---:|---:|---:|---:|
| $10^2$ | .71343 | 29.01 | 2.28 | .223 | .04000 |
| $10^4$ | 1.09275 | 356.4 | 5.30 | .228 | .04000 |
| $10^6$ | 1.20497 | 1609 | 8.63 | .230 | .04000 |
| $10^7$ | 1.22810 | 2736 | 9.85 | .231 | .04000 |

Continuing to $10^{10}$ gives $t=1.2527581,\ a_c=365.3$. The adjacent densities on the two sides are 2862 and 7407. The maximum stays on the central site. The first neighbor grows substantially but its ratio to the peak falls from .29 to .00027. Fitting $t=t_*-C n_{\rm peak}^{-1/4}$ on the $10^5,10^6$ and $10^6,10^7$ pairs gives intercepts 1.25723 and 1.25782. This supports a localized primary singularity with a driven halo. It supplies neither a continuation beyond the first singularity nor a measured smooth function $t_*(x)$ at other sites. The fixed lattice ODE has a single maximal existence time. A value $n>1$ marks a density crossing. Local energy is exchanged, so crossing is not a local escape theorem.

With $B=8,N_x=32$ Galerkin evolution instead reaches peaks $10^2,10^3,10^4$ at times .78128, 1.05197, 1.37683. By the last crossing all 32 sampled sites exceed the density saddle, including the antipode at 56.37. At the same $B,L$ with 64 collocation points, the finer sampling locates this last peak at 1.37174 and the antipodal density is 56.91. Times based on a sampled maximum need not agree exactly. With $B=14,N_x=64$, the corresponding times are .71483, .96975, 1.17730. The sampled length above density 1 increases from 18 to 22 to 96, while the antipodal density is .0496, .1510, .2312. The set above threshold spreads nonlocally and depends on which physical modes are retained. These finite-amplitude events do not establish the existence or time of a Galerkin singularity for the spark.

### Saturated matter and the light pulse

Take one fixed even fermion well per cell, $\rho=1/\Delta$, with $T=-1,+1$ on $00,11$. Choose the transverse Pauli axes so $X=\sigma_x$ and $[X,Y]=2iT$. The vector $s=(x,y,z)=(\langle X\rangle,\langle Y\rangle,\langle T\rangle)$ has length at most one. The particle-plus-antiparticle density is $\rho(1+z)$. The approximation is an independent product of site density matrices coupled to a classical Proca field. There is no matter hopping or mechanical sound degree of freedom. With many exact correlated wells the spin expectation equations need higher moments. These are pinned-well mean-field dynamics derived from (1)'s bilinears.

For a site projector $P=1$ or an orthogonal Fourier projector on the photon variables, eliminating $A_t$ **before** the product expectation gives the discrete Hamiltonian (sum the following densities with weight $\Delta$):
$$
 \frac{F_i^2+M^2a_i^2}{2}+\rho[e a_i x_i+m(1+z_i)]
 -\frac{(D_xF_i-e\rho(Pz)_i)^2+(e\rho)^2\sum_j P_{ij}^2(1-z_j^2)}{2M^2}.
 \tag{3}
$$
Here $D_xF_i$ means $(D_x F)_i$. The second term in the Gauss numerator is the exact variance since $T_j^2=1$ and different site states factorize. For $P=1$ the onsite square is literally the identity. This term would be lost by simply cutting off a commuting density at a prescribed maximum. For Ia drop $m(1+z)$. The spin variables remain site observables also for band-limited photons.

Writing $d_0=P_{ii}$ (constant on the ring), the equations are
$$
\begin{aligned}
 B_x&=ea,& B_z&=m+e[D_xF-e\rho(Pz-d_0 z)]/M^2,\\
 \dot s_i&=2(B_{x,i},0,B_{z,i})\times s_i,&
 \dot a&=F+G(D_xF-e\rho Pz)/M^2,& \dot F&=-M^2a-e\rho Px .
\end{aligned}
$$
They follow by the Pauli commutator and Hamilton's equations, using $\sum_i P_{ij}^2=P_{jj}$. For Ia set the bare $m$ in $B_z$ to zero. Equation (3) is conserved by these equations. Each spin length is conserved since $s\cdot(B\times s)=0$. The quadratic field energy controls $(1-\|D_x\|^2/M^2)\|F\|^2/2+M^2\|a\|^2/2$. All additional field terms are at most linear with bounded coefficients. Completing squares bounds the fields uniformly on a fixed finite ring at fixed energy. Local Lipschitz continuation gives global dynamics. The same field bound works for the positive-CAR finite lattice Hamiltonian by operator inequalities, because finitely many spin operators are bounded.

**Which cold background amplifies a spark?** A homogeneous diagonal state $s=(0,0,z_0),\ a=F=0$ is stationary. Set $b_0=m-e^2\rho(1-d_0)z_0/M^2$ in Ib, and $\beta=1-\hat k^2/M^2>0$ for a retained field mode. Transverse linearization yields $x''+4b_0^2 x=4b_0 e z_0 a$ and $a''+\beta M^2 a=-\beta e\rho x$. A constant longitudinal perturbation only shifts the forcing. The growth exponent obeys
$$
 (s^2+\beta M^2)(s^2+4b_0^2)+4\beta b_0e^2\rho z_0=0.
$$
For $z_0<0,\ b_0>0$, the two roots in $s^2$ are real since the discriminant is positive. Their sum is negative, so a growing mode exists precisely when $e^2\rho d_0|z_0|>mM^2$. Equality has a zero frequency. Unretained transverse spins precess freely in the linearization. For $P=1$, $d_0=1$. For $2B+1$ retained photon modes on $N_x$ sites, $d_0=(2B+1)/N_x$. With one global field $d_0=1/N_x$, consistent with the collective Gauss cancellation. A background below the classical *density* saddle can be linearly unstable as a bounded quantum-well medium. The available well density $\rho$ and the actually occupied density $\rho(1+z_0)$ are different.

**First passage in the local lattice.** Use $m=M=1,\ \Delta=4,\ N_x=48,\ z_0=-.9$, giving $n_0=.025$. Rotate only the center spin to $(.9\sin\theta,0,-.9\cos\theta)$ with $a=F=0$ everywhere. In both runs the spot initially exceeds both classical saddle scales and the background is below them. Record separately the first crossings of $a_i^2=.1$ (local photon potential energy density .05) and $\rho(1+z_i)=1/e^2$. The latter is matter excitation accompanying the light. The integration uses relative tolerance $3\cdot10^{-9}$, absolute tolerance $3\cdot10^{-11}$, and linear interpolation on a .025 time grid.

* At $e=1.5,\theta=.9\pi$, the background is linearly stable. Through $t=70$ three sites cross the light threshold and only the initial site crosses the matter threshold. Radiation leaks out without an observed chain of ignitions.
* At $e=3,\theta=.8\pi$, the background is linearly unstable. By $t=59.81$ all 48 sites have crossed the light threshold, and by $60.43$ all have crossed the matter threshold. Without the spark the uniform state is an exact stationary control. The table gives passage times before the two disturbances meet.

| Offset in cells | −11 | −9 | −7 | −5 | −3 | +3 | +5 | +7 | +9 | +11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Light | 20.76 | 16.91 | 13.06 | 9.21 | 5.34 | 12.85 | 19.52 | 26.05 | 32.58 | 39.16 |
| Matter | 20.74 | 16.89 | 13.04 | 9.20 | 5.34 | 13.18 | 19.77 | 26.32 | 32.84 | 39.42 |

Increasing the ring to 64 sites reproduces every tabulated time to .01. The two measured light speeds from offsets 3 to 11 are about $2.08$ and $1.22$ length per time. The initial transverse current is oriented, and the regulator also has oriented links. Even the upper bound $|d\omega_{\rm free}/dk|\le(2/\Delta)/\sqrt{M^2-4/\Delta^2}=.5774$ for the free lattice photon is smaller. These are threshold speeds in an amplifying medium with analytic lattice tails. Neither a sound speed nor a strict light cone is defined here. In particular this verifies a propagating transient flare in a specified conservative model, without establishing a steady traveling-wave solution, irreversible combustion, or a detonation into a linearly stable ground state.

**Band-limited photons with the same fixed wells.** At $B=8,N_x=48,L=192,\theta=.8\pi$, equation (3) has $d_0=17/48$. At $e=3$ the uniform state is now linearly stable. By $t=40$, 6 sites have crossed the light threshold and 5 the matter threshold. At $e=4$ it is unstable, and 45 sites have crossed the light threshold and 40 the matter threshold by the same time. In this run the antipode first crosses at $t=29.43$ (light) and $35.31$ (matter), yet some nearer sites have still not crossed at 40. A sharp momentum projector precludes interpreting these passages as a unique local front velocity.

### Three-level bistable wells and nucleation into linearly stable rock

A single two-level parity doublet cannot support detonation into a **linearly stable** dark ground state. Its static ground-sheet energy density $V_2(a)=\tfrac12 M^2 a^2+\Delta^{-1}\big(\tfrac12 m-\sqrt{m^2/4+e^2d^2a^2}\big)$ satisfies $\partial^2 V_2/\partial(a^2)^2>0$ for all $a^2\ge 0$. Whenever $a=0$ is a local minimum, $V_2(a)>V_2(0)$ for every $a\ne 0$, leaving no lower-energy polarized state to drive a front.

Add the next parity-even bound level. Place one normalized neutral three-level well $\psi_j=(u_j,v_j,w_j)^t$ ($\|\psi_j\|_2=1$) per staggered cell of length $\Delta$, with bare energies $(0,m,2m)$, parity-allowed transition dipoles $d$ ($0\leftrightarrow 1$) and $f$ ($1\leftrightarrow 2$), and vanishing monopole charge $j^t=0$. Because each neutral well has $T\equiv 0$, eliminating $b=A_t=D_xF/M^2$ leaves no onsite charge-variance term and gives the exact local Hamiltonian
$$
 H=\sum_j\left[\frac{\Delta}{2}\left(F_j^2+M^2a_j^2-\frac{(D_xF_j)^2}{M^2}\right)
 +m\big(|v_j|^2+2|w_j|^2\big)+ea_jJ_j\right],\qquad
 J_j=2\operatorname{Re}\big((\overline{du_j+fw_j})v_j\big).
 \tag{4}
$$
With canonical field pair $(a_j,\Delta F_j)$, Schrödinger matter bracket $i\dot\psi_j=\partial H/\partial\bar\psi_j$, and optional passive photon momentum damping $\gamma\ge 0$, the evolution equations are
$$
 \dot a=\Big(1+\frac{GD_x}{M^2}\Big)F,\qquad
 \dot F=-M^2a-\frac{e}{\Delta}J-\gamma F,\qquad
 i\frac{d}{dt}\begin{pmatrix}u_j\\v_j\\w_j\end{pmatrix}
 =\begin{pmatrix}0&eda_j&0\\eda_j&m&efa_j\\0&efa_j&2m\end{pmatrix}
 \begin{pmatrix}u_j\\v_j\\w_j\end{pmatrix}.
$$
When $2/\Delta<M$, every lattice Fourier symbol $\beta_k=1-\hat k^2/M^2\in[1-4/(\Delta^2 M^2),1]$ is strictly positive, so the kinetic form is positive definite and momentum damping satisfies $\dot H=-\gamma\Delta\sum_j[F_j^2-(D_xF_j)^2/M^2]\le 0$.

**Exact linear stability of cold rock.** Linearizing around the dark ground state $(u_j,v_j,w_j,a_j,F_j)=(1,0,0,0,0)$ decouples $w_j$ at real frequency $2m$, while $\operatorname{Re}v_k$ and $(a_k,F_k)$ obey
$$
 (s^2+\gamma s+\beta_k M^2)(s^2+m^2)=\frac{2\beta_k e^2 d^2 m}{\Delta}.
$$
At $\gamma=0$, the discriminant in $s^2$ is $(m^2-\beta_k M^2)^2+8\beta_k e^2 d^2 m/\Delta>0$ and the sum of roots is negative, so both normal-mode squared frequencies $\omega_\pm^2(k)=-s^2$ are strictly positive for **every** wavenumber $k$ if and only if
$$
 M^2-\frac{2e^2 d^2}{m\Delta}>0.
 \tag{5}
$$
Under (5) and $\gamma>0$, all four Routh–Hurwitz determinants of the quartic in $s$ are likewise strictly positive ($\gamma>0$, $\gamma\beta_k M^2>0$, $2\gamma^2\beta_k e^2 d^2 m/\Delta>0$, and $a_0>0$), making the dark state exponentially asymptotically stable in every Bloch mode except the trivial global phase of $u$.

**Adiabatic double well and sub-barrier trapping.** Minimizing (4) at static homogeneous $a$ and $F=0$ over $\|\psi\|_2=1$ defines the adiabatic potential density $V(a)=\tfrac12 M^2a^2+\lambda_{\min}(H_{\rm matter}(a))/\Delta$. Writing $\lambda_{\min}=-mt$ with $t\ge 0$ turns the secular cubic $\lambda(\lambda-m)(\lambda-2m)=e^2a^2[(d^2+f^2)\lambda-2md^2]$ into an exact rational parametrization of the ground sheet:
$$
 a^2(t)=\frac{m^2}{e^2}\frac{t(1+t)(2+t)}{2d^2+(d^2+f^2)t},\qquad
 V(a(t))=\tfrac12 M^2 a^2(t)-\frac{m}{\Delta}t.
$$
Since $da^2/dt>0$ for all $t\ge 0$, inverting near $t=0$ gives the small-field expansion
$$
 V(a)=\frac12\left(M^2-\frac{2e^2d^2}{m\Delta}\right)a^2
 -\frac{e^4d^2(f^2-2d^2)}{2m^3\Delta}a^4+O(a^6),
$$
whereas $\lambda_{\min}(a)\sim-e\sqrt{d^2+f^2}\,|a|$ at large $|a|$ so $+\tfrac12 M^2a^2$ always confines $V(a)\to+\infty$. Whenever $f>\sqrt2\,d$, virtual $1\leftrightarrow 2$ mixing makes the quartic Stark coefficient negative: inside the window $\frac{2e^2d^2}{m\Delta}<M^2<\frac{2e^2}{m\Delta\min_{t>0}R(t)}$ with $R(t)=\frac{(1+t)(2+t)}{2d^2+(d^2+f^2)t}$, the linearly stable origin $V(0)=0$ is separated by symmetric barriers $V(\pm a_{\rm bar})=V_{\rm bar}>0$ from two deeper polarized minima $V(\pm a_*)<0$. Moreover, because $\beta_k>0$ makes the kinetic energy nonnegative and Rayleigh's principle gives $\tfrac{\Delta}{2}M^2a_j^2+\langle\psi_j,H_{\rm matter}(a_j)\psi_j\rangle\ge\Delta V(a_j)$ pointwise, any trajectory starting with $|a_j(0)|<a_{\rm bar}$ everywhere and total energy $H(0)<\Delta V_{\rm bar}$ cannot reach $|a_{j_*}|=a_{\rm bar}$ at a first exit time (where all other cells still have $V(a_j)\ge 0$): **sub-barrier total energy $H(0)<\Delta V_{\rm bar}$ traps every site inside $|a_j(t)|<a_{\rm bar}$ for all $t\ge 0$**, for any $\gamma\ge 0$.

**Exact Strang splitting.** `ladder_evolution` splits $H=H_{\rm drift}+H_{\rm kick}$ into two closed-form subflows:
* *Half-step drift ($\tau=\delta t/2$):* $\dot F=-\gamma F$ and $\dot a=(1+GD_x/M^2)F$ integrate to $a(\tau)=a(0)+\tau_{\rm eff}(1+GD_x/M^2)F(0)$ and $F(\tau)=e^{-\gamma\tau}F(0)$ with $\tau_{\rm eff}=(1-e^{-\gamma\tau})/\gamma$ ($\tau$ at $\gamma=0$), while $(u_j,v_j,w_j)\mapsto(u_j,e^{-im\tau}v_j,e^{-2im\tau}w_j)$.
* *Full-step kick ($\delta t$):* $a_j$ is conserved. Put $S=\sqrt{d^2+f^2}$, bright amplitude $B_j=(du_j+fw_j)/S$, and orthogonal dark amplitude $D_j=(-fu_j+dw_j)/S$. Then $\dot D_j=0$, while $(B_j,v_j)^t$ rotates by $\exp(-i\,\delta t\,eSa_j\sigma_x)$. Because $J_j=2S\operatorname{Re}(\bar B_jv_j)=S\langle\sigma_x\rangle$ commutes with $\sigma_x$, **$J_j$ is strictly constant during the kick**, making $F_j(\delta t)=F_j(0)-\delta t\,(M^2a_j+eJ_j/\Delta)$ exact as well. Every step preserves $\|\psi_j\|_2=1$ to machine precision and is second-order symplectic at $\gamma=0$.

**Nucleation dichotomy on the staggered ring.** Set $m=e=\Delta=2.1,\ M=1,\ (d,f)=(.66,2)$ on $N_x=160$ sites ($2/\Delta=.9524<M$, maximum free lattice photon group speed $1-\sqrt{1-4/\Delta^2}=.6951$). Condition (5) holds with $V''(0)=.1288>0$; the barriers sit at $a_{\rm bar}=\pm.21170$ with $V_{\rm bar}=1.4671\times10^{-3}$ ($\Delta V_{\rm bar}=3.0810\times10^{-3}$), and the polarized minima sit at $a_*=\pm2.06686$ with $V(a_*)=-.88409$ ($\Delta V(a_*)=-1.85659$). A single-cell momentum kick $F_{j_0}=I_0$ (`ladder_spark`) on cold rock has exact initial energy $H(0)=\tfrac{\Delta}{2}(1-2/(\Delta^2 M^2))I_0^2$, and reflection symmetry about $j_0$ makes left and right passages identical. Record first crossings of $|v_j|^2+|w_j|^2=.3$ (matter) and $a_j^2=1$ (light) up to $t=240$ ($\delta t=.04$, verified against $\delta t=.02$):

* **Sub-threshold spark ($I_0=.035$):** $H(0)=7.029\times10^{-4}=.228\,\Delta V_{\rm bar}$. By the barrier bound, no cell can ever cross $a_{\rm bar}$; numerically $\max_{t,j}|a_j|=.0611$ ($\gamma=0$) and $.0419$ ($\gamma=.16$), dispersing with zero matter or light crossings anywhere on the ring.
* **Super-threshold spark ($I_0=.22$):** $H(0)=2.777\times10^{-2}=9.01\,\Delta V_{\rm bar}$. The center cell clears the barrier and nucleates symmetric ballistic fronts across the linearly stable cold chain in **both** the conservative ($\gamma=0$) and damped ($\gamma=.16$) regimes:

| Distance $|j-j_0|$ in cells | 0 | 10 | 20 | 30 | 40 | 50 | 60 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Matter ($\gamma=0$) | 5.31 | 41.66 | 76.96 | 113.05 | 149.80 | 185.69 | 222.60 |
| Light ($\gamma=0$) | 6.35 | 42.43 | 77.72 | 113.85 | 150.54 | 186.41 | 223.46 |
| Matter ($\gamma=.16$) | 7.29 | 40.80 | 74.73 | 108.67 | 142.61 | 176.55 | 210.49 |
| Light ($\gamma=.16$) | 8.37 | 41.90 | 75.83 | 109.78 | 143.72 | 177.66 | 211.60 |

At $\gamma=0$, total energy is conserved ($|\Delta H|\simeq.06$ at $\delta t=.04$) and the latent potential drop $|\Delta V(a_*)|$ stays trapped behind the front ($v_{\rm front}\simeq.58$, below the $.6951$ free group bound) as a persistent oscillatory Rabi–Proca wake. Under passive photon damping $\gamma=.16$, consecutive 10-cell transit intervals lock to $33.93\pm.01$ from offset 10 through 60 ($v_{\rm front}=.6190$), leaving a steady polarized wake $a_j\simeq1.99\approx a_*$ with excited population $.65\text{–}.96$ and radiating $\Delta H=-214.4$ into the bath by $t=240$. Unlike the two-level Bloch flare, this is genuine threshold nucleation of a self-sustaining exothermic reaction wave into linearly stable rock.

### Reproducing the profiles

[The solvers](../orthogonal/quantum_and_ignition.py) return sparse Fock matrices, Strang trajectories, or dense-output IVP solutions. [The tests](../tests/test_quantum_and_ignition.py) check current ordering, vacuum revivals, neutral boson escape, parity-resolved deficiency distances and singular values, Krein collisions, spatial energy variation, and both two-level and bistable three-level threshold passages. Here are the local chain experiments with time along the first axis of the passage observable.

~~~python
import numpy as np
from orthogonal.quantum_and_ignition import (
    Mode, Ring, bloch_spark, bloch_evolution, first_crossings,
    classical_spark, classical_evolution, ladder_spark, ladder_evolution,
)

ring = Ring.staggered(160, 2.1)
p = Mode(m=2.1, M=1., e=2.1)
t, y = ladder_evolution(ring, p, ladder_spark(ring, .22), .04, 6000,
                        sample_every=5, loss=.16)
ladder_matter = first_crossings(t, abs(y[:, 1])**2 + abs(y[:, 2])**2, .3)
ladder_light = first_crossings(t, y[:, 3].real**2, 1.)

ring = Ring.staggered(48, 4)
p = Mode(e=3)
initial = bloch_spark(ring, angle=.8*np.pi)
sol = bloch_evolution(ring, p, initial, 75, rtol=3e-9)
t = np.arange(0, 75.001, .025)
x, y, z, a, F = sol.sol(t).reshape(5, 48, -1)
light = first_crossings(t, a.T**2, .1)
matter = first_crossings(t, (1+z.T)/4, 1/p.e**2)

ring = Ring.staggered(32, 4)  # Or Ring.spectral(32, 128, 8)
initial = classical_spark(ring, width=6)
sol = classical_evolution(ring, Mode(), initial, 2, 1e4, rtol=2e-9)
u, v, a, F = sol.y[:, -1].reshape(initial.shape)
peak_density_profile = abs(u)**2 + abs(v)**2
~~~
