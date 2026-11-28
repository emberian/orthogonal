# Blind Adversarial Audit of the Zero-Prestress Hyperbolicity No-Go (GPT-6.2 Astra)

> **Provenance:** Wave-2 cold, unframed counterexample search and proof audit by **GPT-6.2 Astra** (`codex`, 2026-11-28). Given only the algebraic definitions and 5-step proof with zero project context, asked to search for a 2D counterexample tensor $C$ and audit every step.

**The claim is true, and all five steps of the proposed proof are valid.** In fact, for Lorentzian \(g\) in every dimension \(d\ge 2\), every such \(C\) has some direction \(n\) for which \(B(n)\) has a **real eigenvalue \(\lambda\le 0\)**. Thus allowing repeated positive eigenvalues, even with Jordan blocks, cannot evade the obstruction. Allowing zero eigenvalues does change the answer.

### 1. Counterexample search and the zero-speed boundary

I searched all \(7^6=117{,}649\) planar symmetric matrices \(M\) with independent entries in \(\{-3,\ldots,3\}\), using the strain convention
\[
C[E,E]=z(E)^TMz(E),\qquad z(E)=(E_{11},2E_{12},E_{22})^T.
\]
For each candidate I tested \(\operatorname{tr}B>0\), \(\det B>0\), and \((\operatorname{tr}B)^2-4\det B\ge0\) in exact integer arithmetic on the 320 projective directions represented by primitive \((x,y)\) with \(\max(|x|,|y|)\le16\).

Two candidates passed, related by reflecting one coordinate. One was
\[
M=\begin{pmatrix}3&1&0\\1&0&-1\\0&-1&-3\end{pmatrix}.
\]
For this tensor, direct expansion gives
\[
\begin{aligned}
\operatorname{tr}B &=3(x^2+y^2)+4xy>0,\\
\det B &=(x^2+3xy+y^2)^2,\\
(\operatorname{tr}B)^2-4\det B&=5(x^2-y^2)^2.
\end{aligned}
\]
It passes **every rational direction**. Its only zero eigenvalues occur at the two irrational slopes \(y/x=(-3\pm\sqrt5)/2\). At \(x=\pm y\), where the positive eigenvalues coincide, \(B\) is scalar. This is an everywhere-diagonalisable example on the nonnegative boundary.

A simpler boundary example works in both requested dimensions. Take
\[
C[E,E]=\sum_{i<d}E_{ii}^{\,2}-E_{dd}^{\,2}.
\]
Then \(B(n)=\operatorname{diag}(n_1^2,\ldots,n_d^2)\). All eigenvalues are positive whenever all coordinates of \(n\) are nonzero.

### 2. Audit of the proposed proof

1. **The inertia argument is valid, including at repeated eigenvalues.** Distinct eigenspaces of a \(g\)-self-adjoint operator are \(g\)-orthogonal. Since diagonalisability makes their sum the whole space, the restriction of \(g\) to each eigenspace is nondegenerate. A vector in its radical would be orthogonal to the whole space. On the \(\lambda\)-eigenspace, \(Q=\lambda g\) as bilinear forms, so \(\lambda>0\) preserves inertia there. Summing gives \((d-1,1,0)\).

2. **The homotopy is valid.** Every eigenbasis of \(B(n)\) still diagonalises \((1-s)B(n)+sI\), and the shifted eigenvalues stay positive. The homotopy only needs to be a family of even, symmetric, invertible forms \(Q_s\). Realisability by an elasticity tensor is used at \(s=0\) only.

3. **The bundles are smooth across eigenvalue collisions.** For any invertible real symmetric \(H\), the projections onto its full positive and negative spectral subspaces are
   \[
   P_\pm(H)=\tfrac12\bigl(I\pm H(H^2)^{-1/2}\bigr).
   \]
   These depend smoothly on \(H\), including when eigenvalues of the same sign coincide. Evenness gives well-defined projections on projective space. Their images form bundles over \(\mathbb{RP}^{d-1}\times[0,1]\), whose two endpoint restrictions are isomorphic. This proves the claimed triviality without choosing individual eigenvectors through a crossing.

4. **The tautological twist and the projections have the correct signs.** Write \(a\odot b=(a\otimes b+b\otimes a)/2\). At a line \(\ell=[n]\), the intrinsic bundle map is
   \[
   \ell\otimes W_\pm(\ell)\longrightarrow V_\pm,\qquad
   a\otimes v\longmapsto\pi_\pm(a\odot gv).
   \]
   This is bilinear before passing to the tensor product, so it is independent of the representative of \(\ell\). For a fixed nonzero \(a\in\ell\), the strict sign on \(W_\pm\) forces the indicated projection to have zero kernel. The strain map itself is injective since \(2\|a\odot u\|^2=|a|^2|u|^2+(a\cdot u)^2\).

5. **Both characteristic-class bounds are correct.** The complement to \(\gamma_1\) has total class \(1+w+\cdots+w^{d-1}\), forcing \(n_-(C)\ge d\). In \(d=2\) the same computation gives \(n_+(C)\ge2\). In \(d=3\), the complement to \(2\gamma_1\) has class \((1+w)^{-2}=1+w^2\) modulo \(w^3\), forcing \(n_+(C)\ge4\). The resulting lower bounds \(4>3\) and \(7>6\) contradict the dimension of strain space, even if \(C\) has a kernel.

### 3. A shorter obstruction in every dimension

The elasticity symmetries give a useful interchange identity. Set \(A(n)=gQ(n)g\), so \(B(n)=A(n)g\), and write
\[
F(n,u)=u^TA(n)u=C[n\odot u,n\odot u]=F(u,n).
\]

Suppose \(\sigma(B(n))\) avoids the closed negative real axis for every \(n\). Then \(B_s(n)\) is invertible throughout the proposed homotopy. Indeed, singularity at \(s<1\) would give the real eigenvalue \(-s/(1-s)\) of \(B(n)\). Consequently \(gQ_s(n)g\) is an even homotopy of invertible symmetric forms ending at \(g\). By step 3, the unique negative eigenline of \(A(n)\) has a continuous unit section on projective space. Pulled back to the sphere, this gives an **even** unit vector \(f(n)\).

Now interchange wave direction and polarization:
\[
n^TA(f(n))n=F(f(n),n)=F(n,f(n))<0.
\]
The negative eigenline of \(A(f(n))\) is spanned by \(f(f(n))\). Its Euclidean orthogonal complement is positive definite for that form. Hence
\[
h(n)=n\cdot f(f(n))\ne0.
\]
But \(h\) is continuous and odd, so it must vanish on the connected sphere \(S^{d-1}\). This proves the stronger assertion and handles defective positive eigenvalues as well.

### 4. A purely algebraic proof in \(d=2\)

Use the Euclidean-orthonormal null basis \((1,1)/\sqrt2,(1,-1)/\sqrt2\), in which \(g=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\). In this basis let \(M\) represent \(C\) in the strain convention above. For \(n=(x,y)\),
\[
A(n)=T(n)^TMT(n)=
\begin{pmatrix}P(n)&R(n)\\R(n)&S(n)\end{pmatrix},
\qquad
T(n)=\begin{pmatrix}x&0\\y&x\\0&y\end{pmatrix}.
\]
Thus \(P,R,S\) are binary quadratics obtained directly from the six entries of \(M\). The characteristic polynomial of \(B=A g\) is
\[
(\lambda-R)^2-PS.
\]
Two positive real roots in every nonzero direction would imply
\[
PS\ge0,\qquad R>\sqrt{PS},\qquad \det A=PS-R^2<0.
\]

The interchange identity gives \(P(n)=n^TA(e_1)n\) and \(S(n)=n^TA(e_2)n\), where \(e_1,e_2\) are the two basis vectors. Both quadratics are indefinite because both coefficient matrices have negative determinant. Each therefore has two distinct real linear factors. Since \(PS\ge0\), every such factor must occur with even multiplicity in the product. It follows that \(S=kP\) for some \(k>0\).

Put \(m=\sqrt{k}\) and \(u_\pm=(m,\pm1)\). The inequality \(R>m|P|\) gives, for every \(n\ne0\),
\[
F(n,u_+)=2m(mP+R)>0,\qquad
F(n,u_-)=2m(mP-R)<0.
\]
Taking \(n=u_-\) in the first inequality and \(n=u_+\) in the second assigns opposite signs to \(F(u_-,u_+)=F(u_+,u_-)\). This proves the planar result from the matrix entries alone.

The same coordinates also give a defective boundary example. Set \(M_{23}=M_{32}=1\) and all other entries to zero. Then
\[
B(x,y)=\begin{pmatrix}y^2&0\\2xy&y^2\end{pmatrix}.
\]
It has a repeated positive eigenvalue wherever \(y\ne0\), a Jordan block wherever \(xy\ne0\), and zero eigenvalues on \(y=0\).

### 5. Literature

The closest explicit PDE result I found is Faraci, Mendicino, Vincenti, and Comi, §3.2, equations (18)–(25). They study the same kind of generalized acoustic eigenproblem with an indefinite effective mass tensor in two dimensions. Under strong ellipticity, the acoustic matrix is positive definite, and they use Sylvester’s law to show that the two squared speeds have opposite signs **in each direction**. The question here allows arbitrary elastic stiffness, so its substantive extra case is where the acoustic matrix itself has mixed inertia. [Wave Polarization Control in Anisotropic Locally Resonant Materials](https://www.mdpi.com/2076-3417/13/19/10797)

For the Legendre–Hadamard connection, Qi, Dai, and Han characterize strong ellipticity through positivity of the minimum of the elastic biquadratic form on two unit spheres. Beig and Schmidt discuss rank-one positivity in relativistic elasticity and use a positive-definite reference metric on the material body. Their Lorentzian metric is on spacetime, a different placement from the \(g\) in this pencil. [Qi, Dai, and Han](https://www.polyu.edu.hk/ama/staff/new/qilq/QDH.pdf) · [Beig and Schmidt, §4](https://arxiv.org/pdf/gr-qc/0211054)

Adams–Lax–Phillips determine the maximal dimension of a **linear space** of matrices whose nonzero elements are invertible. Here \(n\mapsto Q(n)\) is quadratic, and the interchange identity for \(F\) imposes additional structure. Their theorem supplies a related topological precedent. I did not locate a publication stating the arbitrary-\(C\), Lorentzian-pencil obstruction in this form, so priority remains open. [Adams–Lax–Phillips](https://doi.org/10.1090/S0002-9939-1965-0179183-6)