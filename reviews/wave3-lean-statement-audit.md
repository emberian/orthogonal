# Wave 3: statement-level audit of the Wave-2 Lean modules

Scope: every `theorem` in `lean/Orthogonal/{DichronautsContinuum,DiracBlowup,DiracQuantum}.lean` (60 statements, 23 of them `private`), plus what `AxiomAudit.lean` establishes, read against the `lean/` bullet of `README.md` and `HORSESHIT.md` §1. Sources audited are byte-identical to the tree that builds (3553 jobs).

Classes: **T** textbook fact in costume; **D** restated definition or one-step unfold/`ring`/`simp`; **E** computation on explicit literals; **H** conclusion sits in its hypotheses, or a hypothesis is unused/redundant; **S** content carried as a structure field and projected; **R** non-trivial statement whose proof does work.

Counts: R 13, T 15, D 23, E 8, H 1, S 0. No theorem has jointly unsatisfiable hypotheses except where that is the claim (`StokesOn … (1/2) ∧ barrierData`). No structure or `Prop` def hides a conclusion as a field: `StokesOn` holds the five ODEs as `HasDerivWithinAt` fields, `SourceFreeCEM` is a proof *target*, `barrierData` is initial data.

## DichronautsContinuum.lean

`M` is a real 3×3 matrix on Voigt strain (xx, engineering xy, yy); `g = diag(1,−1)`; `B(M,x,y) = g·Tᵀ M T` with `T` the 3×2 strain map of covector (x,y).

| theorem | line | de-named statement | class | reason |
|---|---|---|---|---|
| `strain_null_coordinates` | 42 | T(x+y,x−y)·N = N₃·T(x,y) for three literal matrices | D | entrywise `ring` |
| `null_entries` (private) | 52 | entries of TᵀLT are three explicit binary quadratics in (x,y) | D | unfold + `ring` |
| `null_pencil` (private) | 61 | for symmetric 2×2 A: tr(Ag) and 4det(Ag) in terms of NᵀAN | D | unfold + `ring` |
| `acoustic_null_invariants` | 71 | tr B = R, 4 det B = R² − P·S, with P,R,S binary quadratics in the entries of N₃ᵀMN₃ | D | polynomial identity (change of basis) |
| `common_zero` (private) | 100 | p·q ≥ 0 everywhere, p(x)=0, p′(x)≠0 ⇒ q(x)=0 | T | Fermat's interior-extremum theorem |
| `form_dx` (private) | 107 | d/dx (ax²+2bxy+cy²) = 2ax+2by | D | derivative of a polynomial |
| `proportional` (private) | 117 | two binary quadratics f,h with b>0, ac<b², f·h ≥ 0 ⇒ h = (d/b)·f | R | real-root argument, case split, does work |
| `null_obstruction` (private) | 167 | no reals a,b,c,h,d,f make R>0, P·S<R², P·S≥0 at every nonzero (x,y) | R | the core of the no-go |
| `stress_free_plane_no_go` | 204 | ∀ symmetric M ∃ (x,y)≠0: tr B ≤ 0 ∨ det B ≤ 0 ∨ tr²−4det < 0 | R | quantifies over all 6-parameter symmetric Voigt moduli |
| `acousticBWithPrestress_shift` | 234 | g·(s·g + Q) = s·1 + g·Q | D | g² = 1 |
| `plane_shift_invariants` (private) | 241 | trace and det of s·1 + B for 2×2 B | D | `ring` |
| `nonpos_prestress_plane_no_go` | 249 | same as 204 for B + s(x,y)·1 when the quadratic form s of S is ≤ 0 everywhere | R | 20-line corollary of 204; prestress enters only as a scalar shift, by definition |
| `compressive_ring_prestress` | 273 | −H·(r·k)² ≤ 0 for H ≥ 0 | D | negative times a square |
| `compressive_arch_transverse_buckling` | 279 | T<0, m>0, 1≤q≤N−1 ⇒ (4T/m)·sin²(qπ/2N) < 0 | T | sin > 0 on (0,π); no arch, chain or eigenproblem in Lean; `hN : 2 ≤ N` is redundant (mutation 1) |
| `sharpModulus_symmetric` | 293 | a literal 3×3 matrix is symmetric | E | `rfl` |
| `sharp_invariants` | 297 | for that literal: tr B = 3(x²+y²)+4xy, det B = (x²+3xy+y²)², disc = 5(x²−y²)² | E | expansion on literals |
| `sharp_zero_slopes` | 308 | y²+3y+1 = 0 ⟺ y = (−3±√5)/2 | E | quadratic formula on one polynomial |
| `sharp_rational_directions` | 318 | for that literal and rational (x,y)≠0: tr>0, det>0, disc ≥ 0 | T | x²+3xy+y² has no rational zero because √5 is irrational; one tensor |
| `sharp_integer_directions` | 347 | same with integers | D | cast of 318 |
| `grain_acoustic_from_energy` | 372 | a literal quadratic energy at a rank-one strain plus 3·|k|²·(p²+q²−v²) equals pᵀQ p | E | `ring` on literal matrix (4,3,2;3,2,1;2,1,1), literal prestress 3 |
| `prestressed_grained_solid_3d` | 382 | on the unit sphere g₃Q = diag(w₁,w₂,w₃) with 1 ≤ w₃ < w₂ < w₁ | E | Q is *defined* diagonal; three literal quadratic forms compared |
| `passive_damper_roots` | 404 | m,d,k>0: −ms²+ds−k has a complex root and all roots have Re > 0 | T | Routh–Hurwitz for a quadratic |
| `passive_damper_uv` | 426 | −ms²+ηr²s−c₀²r² has, for large r, a real root ≥ ηr²/(2m), which → ∞ | T | quadratic formula |
| `labDiscriminant_eq` | 466 | b²−4ac = 4(c_u²k_u² + a·D⊥) for the three defined coefficients | D | `sin²+cos²=1` |
| `two_frequencies` (private) | 473 | a≠0, disc>0 ⇒ two distinct real roots | T | quadratic formula |
| `transverseEnergy_pos` (private) | 495 | c_x²k_x²+c_y²k_y² > 0 | D | `positivity` |
| `compact_rotation_subcritical` | 501 | c|sin θ| < cos θ ⇒ a := cos²θ−c²sin²θ > 0 and the quadratic has two real roots at each k≠0 | T | sign of leading coefficient + positive discriminant |
| `compact_rotation_characteristic` | 522 | cos²θ = c²sin²θ ⇒ a = 0 and the quadratic is linear | H | hypothesis is `a = 0` unfolded |
| `compact_rotation_supercritical_axial` | 529 | a<0, k_x=k_y=0, k_u≠0 ⇒ disc = 4c²k_u² > 0, two real roots | T | quadratic formula |
| `growing_root` (private) | 539 | a<0, disc<0 ⇒ a complex root with Im > 0 | T | quadratic formula |
| `compact_rotation_supercritical_wedge` | 552 | a<0 and c²k_u²/(−a) < D⊥ ⇒ disc<0, no real root, a root z with Im z>0, and s·z is a root at s·k | T | hypothesis is `disc < 0` rearranged; scaling is degree-2 homogeneity; inner `0 < s` is bound to `_` and unneeded (mutation 3) |
| `pure_transverse_in_wedge` | 578 | 0/(−a) < c_x²k_x²+c_y²k_y² | D | `simp`; holds for every θ |
| `quarter_turn_disjoint_clocks` | 584 | c>1 ⇒ ¬(c²s²<C² ∧ c²C²<s²) with s=sin φ, C=cos φ | T | add the two inequalities; holds already for c ≥ 1 (mutation 2) |

## DiracBlowup.lean

Five real functions (a,v,N,J,K) on [0,L] with a′=v, v′=−M²a−eJ, N′=2(ea−k)K, J′=−2mK, K′=2mJ+2(ea−k)N. This is the closed Stokes system of `notes/interacting-1d.md` §3.4 (1+1-dimensional model, two-component spinor). No spinor appears in this file; the reduction ψ = e^{−ikx}w(t) ↦ (N,J,K) is prose. All comparison theorems fix e = m = M = 1.

| theorem | line | de-named statement | class | reason |
|---|---|---|---|---|
| `procaKernel_nonneg` | 24 | (1−cos(Mu))/M² ≥ 0 | D | cos ≤ 1 |
| `proca_duhamel` | 33 | a‴+M²a′=F on [0,t] ⇒ a(t) − hom(t) = ∫₀ᵗ G(t−s)F(s)ds | T | variation of constants; proof via FTC does work |
| `StokesOn.duhamel` | 80 | for a solution, the same identity with F = 2emK | R | derives the third-order equation from the system |
| `StokesOn.spin_invariant` | 102 | N²−J²−K² is constant along a solution | R | conserved quantity via FTC |
| `cone_of_data` (private) | 117 | with the data, N² = J²+K² | D | substitute initial values |
| `pole_deriv` (private) | 127 | d/dt C/(½−t)ⁿ = nC/(½−t)ⁿ⁺¹ | D | derivative |
| `poleForce_cont` (private) | 142 | 6C/(½−t)⁴ + C/(½−t)² is continuous on [0,t], t<½ | D | |
| `pole_duhamel` (private) | 147 | C/(½−t) satisfies the Duhamel identity with that forcing | D | instance of line 33 |
| `forcing_lt` (private) | 164 | 6C/u⁴ + C/u² < 8C/u⁴ for 0<u≤½ | D | u² < 2 |
| `field_comparison` (private) | 174 | K ≥ 4C/(½−s)⁴ on [0,t] ⇒ a(t) ≥ C/(½−t), strict for t>0 | R | kernel positivity + strict integral comparison |
| `weighted_growth` (private) | 209 | at a point where both barriers hold and N ≥ 0: N>0 and ((½−t)⁴K)′ > 0 | R | uses the cone and k+1 ≤ C |
| `stokes_barrier_persists` | 247 | solution on [0,L], L≤½, data(C), C≥5, k+1≤C ⇒ ∀t∈[0,L]: 4C ≤ (½−t)⁴K(t) ∧ N(t) ≥ 0 | R | closed-set continuity induction |
| `stokes_strict_comparison` | 292 | same hypotheses, 0<t≤L, t<½ ⇒ a(t) > C/(½−t) ∧ K(t) > 4C/(½−t)⁴ | R | strict monotonicity of the weighted K |
| `stokes_no_solution` | 322 | C≥5, k+1≤C ⇒ no differentiable (a,v,N,J,K) on the closed [0,½] solves the system with data(C) | R | at t=½ line 247 gives 4C ≤ 0 |
| `explicit_stokes_blowup` | 331 | the same with a(0)=10, v(0)=20, J(0)=−90, K(0)=320, N(0)=√(90²+320²), any k ≤ 4 | D | instance C=5 |
| `every_mode_stokes_blowup` | 340 | the same with C = max(5, k+1), any real k | D | instance |

What is quantified: an actual ODE solution object (`HasDerivWithinAt` on the closed interval, one-sided at the ends), not an inequality chain with the conclusion in the hypotheses. What is proved is **nonexistence on [0,½]**. Lean has no local-existence theorem for this system, so no solution with `barrierData` is exhibited on any interval of positive length; lines 247 and 292 are non-vacuous only by Picard–Lindelöf outside Lean (at L = 0 they are trivially inhabited). Divergence of any quantity, and t\* < ½ strictly, are not statements in Lean; the bounds allow t\* = ½.

## DiracQuantum.lean

| theorem | line | de-named statement | class | reason |
|---|---|---|---|---|
| `displaced_oscillator_completion` | 23 | H any complex inner-product space, c,c†,X,m linear maps H→H, c† formal adjoint of c, X symmetric, cX=Xc, M>0 ⇒ Re⟨u,(Mc†c+h(c+c†)X+m)u⟩ = M‖(c+(h/M)X)u‖² + Re⟨u,mu⟩ − (h²/M)‖Xu‖² | T | completing the square |
| `fermion_proca_lower_bound` | 46 | additionally Re⟨u,mu⟩ ≥ B‖u‖² and ‖Xu‖ ≤ C‖u‖ ⇒ Re⟨u,Hu⟩ ≥ (B − h²C²/M)‖u‖² | T | corollary; the fermion and photon content is entirely in the hypotheses |
| `noncommuting_quantum_counterexample` | 66 | on ℂ² there are explicit 2×2 matrices c, c†, X=σₓ and a unit u with Re⟨u,(c†c+(c+c†)X)u⟩ = −2 | E | literal matrices; the statement does not mention cX≠Xc or the bound −1 it violates |
| `wavePhase_mul` (private) | 134 | cis u · cis v = cis(u+v) | T | angle addition |
| `wavePhase_deriv` (private) | 150 | d/dt cis(kt) = ik·cis(kt) | D | |
| `weylPair_deriv` (private) | 156 | componentwise derivative of a 4-vector built from p,q | D | |
| `weyl_transverse_action` (private) | 167 | (xγˣ+yγʸ) applied to the ansatz vector is an ansatz vector with (x∓iy) factors | E | literal gamma matrices |
| `circular_dirac` (private) | 174 | ed = k−m ⇒ the explicit ψ(t) satisfies iγᵗψ′ = mψ + e(Aₓγˣ+Aᵧγʸ)ψ | R | verification of an ansatz, all parameters free |
| `circular_spinor_currents` | 216 | for the explicit ψ: Jᵗ=Jᶻ=0, Jˣ=4a²cos 2kt, Jʸ=4a²sin 2kt | E | literal gamma matrices |
| `circular_field_derivatives` (private) | 229 | derivatives of d·cos 2kt, d·sin 2kt | D | |
| `exact_periodic_dirac_proca` | 238 | k>0, e≠0, (k−m)(4k²−M²)>0 ⇒ explicit ψ, Aₓ, Aᵧ satisfy `SourceFreeCEM`, have period 2π/k, and Aₓ′²+Aᵧ′²>0 | R | check that explicit functions solve explicit ODEs |

The operators in lines 23–46 are everywhere-defined linear maps on an arbitrary inner-product space. No CCR or CAR, no Fock space, no zero-point term, and nothing identifies `c`, `X`, `matter` with the quantised k=0 Dirac–Proca Hamiltonian of `notes/orthogonal-ignition.md`; that identification is prose.

`SourceFreeCEM` is a **time-only** system: ψ : ℝ → ℂ⁴, Aₓ, Aᵧ : ℝ → ℝ, with A_t = A_z = 0 imposed and the two remaining Proca components reduced to Jᵗ = Jᶻ = 0. There are no spatial derivatives; `k` is a temporal frequency (the docstring says "wavenumber"). The equations match the homogeneous reduction written in `notes/orthogonal-resonant-torus.md` (signs, amplitude r² = 2a², frequency 2k) in a different gamma basis (Lean: off-diagonal γᵗ; note: γᵗ = σ_z⊗1). "Source-free" means no external source: Jˣ, Jʸ are nonzero and drive A. Neither `notes/orthogonal-ignition.md` nor `notes/interacting-1d.md` states this 4D system, so a comparison with Egan's coupled equations as written there is not available; the Lean system is the reduced one.

## AxiomAudit.lean

Each of the 32 `#guard_msgs` checks asserts that `#print axioms` of one named theorem prints exactly `[propext, Classical.choice, Quot.sound]`: no `sorryAx`, no added axiom, no `native_decide`. They say nothing about statement content. They cover 19 + 8 + 5 public theorems of the three Wave-2 files only; none in `Classical.lean`, `Dirac.lean`, `Dichronauts.lean`. Unguarded public theorems: `stokes_no_solution` (covered transitively through its two instances), `sharp_invariants`, `sharpModulus_symmetric`, `labDiscriminant_eq`, `acousticBWithPrestress_shift`.

## Mutation teeth

Scratch copies compiled against the warm build with `lake env lean`; unmodified control copies of all three files compile clean.

| # | theorem | mutation | result | reading |
|---|---|---|---|---|
| 1 | `compressive_arch_transverse_buckling` | delete `hN : 2 ≤ N` (re-derived by `omega` from `hq`, `hqN`) | compiles | hypothesis redundant |
| 2 | `quarter_turn_disjoint_clocks` | `1 < cu` → `1 ≤ cu` | compiles | strictness of the hypothesis is not needed |
| 3 | `compact_rotation_supercritical_wedge` | drop `0 < s` from the scaling clause | compiles | the clause is plain homogeneity |
| 4 | `stokes_no_solution` and its lemmas | `5 ≤ C` → `4 < C` | compiles | the constant 5 has slack; not vacuous |
| 5 | `stokes_no_solution` and its lemmas | delete `hk : k+1 ≤ C` | fails in `weighted_growth` (`linarith`, goal a−2k−2 ≥ 0) | hypothesis is load-bearing |
| 6a | `fermion_proca_lower_bound` | delete `hcomm`: new scratch theorem proves the hcomm-free bound false on ℂ² from the counterexample | compiles | `hcomm` is necessary, machine-checked |
| 6b | `exact_periodic_dirac_proca` | flip `+ e·J` to `− e·J` in `ProcaComponent` | fails (`ring` residual −8e a² cos 2kt) | the check is sign-sensitive |
| 6c | `exact_periodic_dirac_proca` | flip the sign of the vertex term in `SourceFreeCEM.dirac` | fails, but only by type mismatch with the unmutated helper lemma | weak tooth |

No theorem survived deletion of a hypothesis that its name presents as essential. `lake` runs with `warningAsError`, so every named hypothesis is at least syntactically or tactically consumed; mutations 1–3 show three that are logically unnecessary.

## README / HORSESHIT sentences the statements do not support

1. README: "`DiracBlowup.lean` (Volterra ODE blowup by $T = 1/2$ at $k = 0$ and $k = 1/2$)". HORSESHIT: "Volterra ODE blowup before $T = 1/2$ at $k = 0$ and $k = 1/2$".
   Corrected: "`DiracBlowup.lean` (for the five-variable real Stokes–Proca ODE system of the 1+1-dimensional model at $e = m = m_{\rm ph} = 1$: no differentiable solution exists on the closed interval $[0, 1/2]$ from one explicit data point, for every $k \le 4$, and from a $k$-dependent data family for every real $k$; local existence, the link to the spinor, and divergence of any quantity are not in Lean)". "Before" should read "no later than".

2. README: "displaced-oscillator quantum lower bound". HORSESHIT: "the quantum $k = 0$ displaced-oscillator lower bound (plus its noncommuting counterexample)".
   Corrected: "a completing-the-square lower bound for $M c^\dagger c + h(c + c^\dagger)X + H_m$ with abstract linear maps on any complex inner-product space, assuming $cX = Xc$, $X$ symmetric and bounded, $H_m$ bounded below; no CCR/CAR and no identification with the quantised $k = 0$ Hamiltonian; plus an explicit $2\times2$ matrix example with energy $-2$ where $cX \ne Xc$".

3. README: "exact 4D Weyl-basis periodic source-free `#CEM` wave". HORSESHIT: "the exact 4D Weyl-basis source-free periodic Dirac–Proca wave".
   Corrected: "a check that an explicit circularly polarised four-component spinor and transverse potential solve the spatially homogeneous (time-only) Dirac–Proca ODEs with $A_t = A_z = 0$ and no external source, with period $2\pi/k$ and $\dot A \ne 0$, for all $k > 0$, $e \ne 0$, $(k-m)(4k^2-M^2) > 0$".

4. README: "the $(u, t)$ compact rotation & disjoint-clock theorems". HORSESHIT: "the $(u, t)$ compact rotation theorem + disjoint-clock bound".
   Corrected: "for one ellipsoidal sheet, whose lab-frame dispersion quadratic is entered as a definition: two real frequencies at every $k \ne 0$ when $c_u|\sin\theta| < \cos\theta$, a linear equation at equality, and a nonreal root on the wedge $D_\perp > c_u^2 k_u^2/|A|$ when $A < 0$; and the inequality that $c^2\sin^2\varphi < \cos^2\varphi$ and $c^2\cos^2\varphi < \sin^2\varphi$ cannot both hold for $c > 1$. Theorem 2 of the notes (arbitrary grain, six-sheet pencil, $\theta_* = \arctan(1/c_*)$ as an iff) and the derivation of the quadratic from the rotated wave operator are not in Lean".

5. README: "compressive arch buckling".
   Corrected: "the sign fact $(4T/m)\sin^2(q\pi/2N) < 0$ for $T < 0$, i.e. the closed-form transverse eigenvalue is negative; the chain, its stiffness matrix and the eigenvalue formula are not in Lean".

6. README: "3D $b$-solid speeds". HORSESHIT: "3D $b$-solid wave speeds".
   Corrected: "for the single $b$-matrix $(4,3,2;3,2,1;2,1,1)$ with prestress $3I$: the acoustic form equals the energy's second variation, and its three squared speeds satisfy $1 \le \omega_3^2 < \omega_2^2 < \omega_1^2$ on the unit sphere".

7. README: "passive damper UV blowup".
   Corrected: "for the scalar characteristic quadratic $-ms^2 + ds - k$: every root has positive real part, and with $d = \eta r^2$, $k = c_0^2 r^2$ a real root $\ge \eta r^2/(2m)$ exists for large $r$".

8. README: "golden-ratio rational sharpness witness". HORSESHIT: "Astra's golden-ratio rational-direction boundary tensor". Supported as one explicit integer tensor; add "(a single tensor; determinant zero exactly at slopes $(-3 \pm \sqrt5)/2$, repeated eigenvalue allowed at $x = \pm y$)".

9. README: "32 compile-time `#guard_msgs` axiom checks in `AxiomAudit.lean`) covering `Classical.lean`, `Dirac.lean`, …".
   Corrected: "32 compile-time `#guard_msgs` checks that 32 Wave-2 theorems use only the three standard axioms (they guard `DichronautsContinuum`, `DiracBlowup`, `DiracQuantum` only, and do not check statement content)".

Supported as written: "arbitrary-anisotropy 2D zero-stress & nonpositive-prestress no-go". The quantifier is over every symmetric 3×3 Voigt modulus (major symmetry is the hypothesis, minor symmetries are built into the strain map, no definiteness or objectivity assumption), and over every prestress whose quadratic form is nonpositive. The conclusion is that at some real nonzero covector the 2×2 acoustic matrix does not have two positive real eigenvalues. HORSESHIT §1 item 2's own description of `DiracBlowup.lean` ("cannot extend as a regular solution through $T = 1/2$"; no Picard interval) is accurate, and its closing remark that `lean/` has no mutation harness stands.
