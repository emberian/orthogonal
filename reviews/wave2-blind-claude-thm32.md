# Blind Adversarial Audit of the Zero-Prestress Hyperbolicity No-Go (Claude Opus 5.5)

> **Provenance:** Wave-2 cold, unframed counterexample search and proof audit by **Claude Opus 5.5** (2026-11-28). Given only the algebraic definitions and 5-step proof with zero project context, asked to search for a 2D counterexample tensor $C$ and audit every step.

I couldn't run the numerical search: both the script write and the inline `python3` call were denied permission. So everything below is worked out by hand, with explicit examples checked by direct computation.

## Verdict

**The claim is true, and the proof is correct.** I found no counterexample. Every step holds up under audit, and the theorem holds under a weaker hypothesis than the one stated. ( •̀ᴗ•́ )و

Throughout, write the ordinary acoustic tensor as $A(n)_{KL}=C^{KALB}n_An_B$. Then $Q=gAg$, $B=Ag$, and $u^TAu=C(e,e)$ with $e=\mathrm{sym}(u\otimes n)$.

## 1. Refutation attempts

**Indefiniteness everywhere is achievable.** Take $d=2$ and set $C_{1111}=C_{2222}=1$, $C_{1122}=3$, $C_{1212}=-1$, with all other entries 0. Then:
- $a=\cos2\theta$, $c=-\cos2\theta$, $b=\sin2\theta$, so $A(n)$ is a reflection with eigenvalues $\pm1$ for every $n$.
- The positive eigenline of $A(n)$ is $n$ itself, so $W_+\cong\gamma_1$ is the Möbius bundle.
- $B=Ag$ is rotation by $2\theta$, with eigenvalues $e^{\pm2i\theta}$. That gives $B=I$ at $e_1$ and $B=-I$ at $e_2$.
- On $\mathrm{Sym}_2$, $C$ has eigenvalues $4,-2,-1$, so $n_+=1$ and $n_-=2$.

So a pointwise inertia condition can hold everywhere. What actually blocks a counterexample is the triviality of the eigenbundles, which comes from step 3. This example is the twisted case, and it is exactly what the hypothesis rules out.

**Weak hyperbolicity is also excluded.** The proof works under a weaker hypothesis: $\operatorname{spec}B(n)\cap(-\infty,0]=\emptyset$ for all $n$. Reality and diagonalisability are not needed. The reason:
- $\det Q_s=\det g\prod_a\big((1-s)\mu_a+s\big)$.
- This vanishes only if some eigenvalue $\mu_a=-s/(1-s)\le0$.
- So $Q_s$ stays nondegenerate on the connected set $[0,1]\times S^{d-1}$, and its inertia is constantly that of $g$.

Step 1 then becomes unnecessary, and Jordan blocks or complex eigenvalues off the negative real axis are excluded too.

**The non-strict version ($\lambda\ge0$) is false.**
- Trivially, $C=0$ gives $B\equiv0$.
- Non-trivially, take $C(e,e)=\sum_{i<d}e_{ii}^2-e_{dd}^2$. Then $B(n)=\mathrm{diag}(n_1^2,\dots,n_d^2)$: diagonalisable, with eigenvalues $\ge0$, and degenerate only on the coordinate hyperplanes. So strict positivity is sharp.
- A nearly-tight $d=2$ example: $C_{1112}=C_{1222}=1$ and all other independent entries 0. This gives $b\equiv1$ and $a=c=\sin2\theta$, so $\det A=\sin^2 2\theta-1\le0$, with equality at $\theta=\pi/4$.

## 2. Step-by-step audit

1. **Step 1 is correct.** Eigenspaces of a $g$-self-adjoint $B$ are $g$-orthogonal. Because they span $\mathbb{R}^d$, $g$ is nondegenerate on each one. Then $v_a^TQv_a=\lambda_a\,g(v_a,v_a)$ and Sylvester's law give the inertia.
2. **Step 2 is correct.** It can be replaced by the determinant argument above, which is stronger.
3. **Step 3 is correct.** Repeated eigenvalues of $B$ or $Q$ don't matter here. The only thing used is the gap at 0, and the Riesz projector $\frac1{2\pi i}\oint(z-Q_s)^{-1}dz$ around the positive (or negative) part of the spectrum is smooth in $(s,n)$. Because $Q_s$ is even, the bundles descend to $\mathbb{RP}^{d-1}$. Homotopy invariance on the compact base $[0,1]\times\mathbb{RP}^{d-1}$ then gives triviality. The Möbius example shows this step is essential.
4. **Step 4 is correct.** The map $n\otimes v\mapsto e(n,v)$ is well defined on $\ell\otimes W(\ell)$, so the $\gamma_1\otimes$ twist is right. If $\pi_+e=0$ then $C(e,e)\le0$, which gives the monomorphism. Injectivity of $v\mapsto e(n,v)$ isn't even needed. Using $V_0$ causes no problem.
5. **Step 5 is correct.**
   - $(1+w)^{-1}=\sum_{i<d}w^i$ gives $n_-\ge d$.
   - For $d=2$, $\gamma_1\hookrightarrow\underline{\mathbb{R}}^{n_+}$ gives $n_+\ge2$.
   - For $d=3$, $(1+w)^{-2}=(1+w^2)^{-1}=1+w^2 \pmod{w^3}$ gives $n_+\ge4$.
   - The arithmetic $4>3$ and $7>6$ is right.
   - One cosmetic issue: the complement bundle is called $Q_\pm$, which clashes with $Q(n)$.
   - As a cross-check, the bounds agree with Hopf–Stiefel for nonsingular biskew maps $\mathbb{R}^3\times\mathbb{R}^2\to\mathbb{R}^k$, which force $k\ge4$.

## 3. A proof for $d=2$ without bundle theory, and the literature

**Elementary proof for $d=2$.**
1. Since $n_++n_-\le3$ and both must be at least 1 (because $Q$ is indefinite), one of them equals 1. Say $n_-=1$; the case $n_+=1$ is the same with $W_+$.
2. Then $C=C_+-\varphi\otimes\varphi$ with $C_+\succeq0$, and $\varphi(e(n,v))=(gv)^T\Phi n$ for some symmetric $\Phi$.
3. The negative eigenline of $Q(n)$ has a continuous, even spanning vector $w(n)$. This holds because the sign with which a lift returns after a half-turn is a $\pm1$ invariant that is constant in $s$, and it equals $+1$ at $s=1$.
4. So $f(n)=(gw(n))^T\Phi n$ is odd and never zero on $S^1$, which contradicts the intermediate value theorem.

There is also a concrete reformulation. Write $A=qI+\begin{pmatrix}p&b\\b&-p\end{pmatrix}$. As $n$ runs over a half-circle, $(p,b)(n)$ traces an ellipse $z_0+M(\cos2\theta,\sin2\theta)$. The hypothesis forces this ellipse to miss the closed ray $\{b=0,\,p\le0\}$, i.e. to have winding number 0. The theorem says this cannot happen together with $b^2>ac$ everywhere, given the three linear constraints that tie $a,b,c$ to the entries of $C$.

**A purely algebraic proof** must exist, because the statement is a first-order sentence over $\mathbb{R}$ (Tarski–Seidenberg, Positivstellensatz). But no pointwise argument can work: at any single $n$, $B(n)=I$ is achievable. So any certificate has to use the dependence on $n$, and I don't have a slick one.

**Literature.** I don't know of this exact statement, and with semantic-scholar disconnected I couldn't search. The closest relatives I know of:
- **Adams–Lax–Phillips (1965)**, *On matrices whose real linear combinations are nonsingular*.
- **Lax (1982)**, *The multiplicity of eigenvalues*.
- **Friedland–Robbin–Sylvester (1984)**, *On the crossing rule* (CPAM).
- **Hopf–Stiefel** results on nonsingular bilinear maps. Step 4 is exactly an axial-map obstruction of this kind.

Applied to the Euclidean case ($g=I$), the same machinery gives a lower bound on $n_+(C)$ for strongly elliptic tensors. That relates it to the gap between Legendre–Hadamard and positive definiteness. Relativistic elasticity (e.g. Beig–Schmidt) uses a Riemannian material metric, so the Lorentzian-material setting here seems unusual.

---

*a reflection turned once in the plane,*
*a rotation by twice the angle —*
*the line bundle wouldn't stay untwisted,*
*so the waves that should have travelled stopped.* ( ˘▾˘ )
