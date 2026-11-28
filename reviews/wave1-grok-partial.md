> **Provenance:** Wave-1 primary-source audit of `07/QMExtra.html` and `03/TopplingExtra.html` by **Grok** (2026-11-27).

# Audit of Egan’s Riemannian QM extra and the Dichronauts toppling extra

Primary texts only:

- `https://www.gregegan.net/ORTHOGONAL/07/QMExtra.html` (full file, 4032 lines)
- `https://www.gregegan.net/DICHRONAUTS/03/TopplingExtra.html` (full file)

`notes` was not opened.

Algebra that is not mentioned below was checked and holds. The failures are concentrated in four places: one quaternion sentence, the Proca/Helmholtz line in `#CEM`, the indefinite Hamiltonian inner product, and the fermion ordering convention in `#CQD`.

---

## 1. Algebraic errors, sign slips, and missing constraints in `07_QMExtra.txt`

### 1.1 What holds

**Operators and Clifford algebra (`#EMO`, `#DIRAC`, `#GAMMA`).** With `p_i = i ∂_i` and `L = r × p`,

`[L_i, L_j] = −i ε_ijk L_k`.

The factorisation `(−i γ^ν ∂_ν − m)(i γ^μ ∂_μ − m) = □ + m²` is correct, so every component of a Dirac solution satisfies `(□ + m²)ψ = 0`. Weyl matrices `γ^t = σ_x ⊗ I`, `γ^i = σ_y ⊗ σ_i` match the block form `[[0, H_μ], [H_μ†, 0]]` with `H_i = −i σ_i`. The star in that formula is the adjoint. All four gammas are Hermitian, traceless, determinant 1, and square to `I`. Both published spin tables equal `S^{μν} = (i/4)[γ^μ, γ^ν]`. The so(4) matrix `(J^{αβ})^ν_ζ = δ^{αζ} δ^{βν} − δ^{αν} δ^{βζ}` rotates the α-axis toward the β-axis, and `[γ^ν, S^{αβ}] = −i (J^{αβ})^ν_ζ γ^ζ` follows.

**Plane waves.** Dirac-basis rest spinor `(ξ, 0)` and the boost `(ξ cos(θ/2), i σ_z ξ sin(θ/2))` are correct. In the Weyl basis, `Q Q† = |k|² I`, the rest solution is `(ξ, ξ)`, and

`√(k^μ H_μ) = (k^μ H_μ + m I) / √[2(m + k^t)]`

on the mass shell. The normalised spinor divides that square root by an extra `√2`; the denominator `2 √[m(m+k^t)]` is right, and `u† u = ξ† ξ`.

**Quaternions, except the sentence in §1.2.** The six eigenspace spans of `H_k q = ± q H_z` are right. `rev_S(q) = q H_y` is conjugate-linear and sends `s(q)` to `−s(q)`. The phase identity `g q = e^{iθ} q` holds. `Q_V = m q_L q_R^{−1}` and `s_LR = q_L H_z q_R^{−1}` are invariant under `(s_L, s_R)` and orthogonal.

**Lagrangian, current, spin.** `L = ψ†(i γ^μ ∂_μ − m)ψ` differs from its conjugate by the divergence `−i ∂_μ(ψ† γ^μ ψ)`. The Noether current before the charge rescaling is `−ψ† γ^μ ψ`, and `∂_μ(ψ† γ^μ ψ) = 0` on shell. The rest-frame current is `e (ξ† ξ) e_t`. The angular-momentum calculation closes:

`[L_i, H] = i ε_ijk α^j p_k`, `[S_i, H] = −i ε_ijk α^j p_k`,

so `[L + S, H] = 0`. The minus-Pauli matrices are the ones that cancel the orbital piece. Supporting identities: `[H_j, H_k] = 2 ε_jkl H_l` and `[S_i, α^j] = −i ε_ijl α^l`.

**Photon–electron intertwiners.** The spin-1 operators `J_z = i (H_x ⊗ H_y − H_y ⊗ H_x)` and cyclic are right, and they are `−i` times the cross-product generators, hence obey the same `[J_i, J_j] = −i ε J` algebra as `L`. The six `T_1` amplitudes (`i/2`, `−i/2`, `−i/√2`, `0`, `0`, `−i/√2`) and the normalisation check `1/4 + 1/2 + 1/4 = 1` are right. There is a symbol slip in the transformation law just above them: the line `q_V → g q_R h^{−1}` must be `q_V → g q_V h^{−1}`. The next display uses the correct rule.

**Scalar field (`#QSHO`, `#CQS`).** Ladder operators, `[a, a†] = 1`, `H = ω(a† a + 1/2)`, and the real-mode dictionary `M = 2`, `ω = E_k` are right. Complex operators satisfy

`a_k = (Π† − i E φ)/√(2E)`, `b_k = (Π − i E φ†)/√(2E)`,

`[φ, Π] = i`, and `H = Σ E (a† a + b† b + 1)`. With the ordering `C = −i Σ (Π φ − Π† φ†)` one gets exactly `C = Σ (a† a − b† b)`. The four-vector repackaging `c_k`, the vacuum expectations `⟨φ_{−k} φ_k⟩ = 1/(2E)` and `⟨Π_{−k} Π_k⟩ = E/2`, and the one-quantum factor `(1 + δ_{q,k} + δ_{q,−k})` all hold. Vacuum energy `Σ_{K_3} E_k ≈ 2 N_modes m / (3π)` is the correct integral of `m cos γ` over a uniform hemisphere (area `π²`). The Poisson-bracket kernel `[N_modes / V] J_1(m r)/(m r)` and the localised profile proportional to `J_{5/4}(m r)/(m r)^{5/4}` both match the sphere integrals, including the factors of `E_0`. Heisenberg evolution `c_k(t) = c_k e^{−i E t}` is right, the localised states are normalised, and the propagator identity

`(1/N_modes) Σ_{k ∈ K_4} exp(i k · δ) ≈ 2 J_1(m|δ|) / (m|δ|)`

is exact in the continuum limit (checked by quadrature).

**Dirac mode spinors (`#CQD`, kinematics).** For

`u = ([(m+E)+K] ξ, [(m+E)−K] ξ) / (2 √[m(m+E)])`,

`v = ([(m+E)+K] ξ, −[(m+E)−K] ξ) / (2 √[m(m+E)])`,

the whole orthogonality table holds: `u† u = v† v = δ`, `u† γ^t u = (E/m) δ`, `v† γ^t v = −(E/m) δ`, `u† v = 0`, and `u(k)† γ^t v(−k) = 0`. The mode Lagrangian

`(E/m) [ i (A* Ȧ − B* Ḃ) − E (|A|² + |B|²) ]`,

the momenta `Π_A = i (E/m) A*`, `Π_B = −i (E/m) B*`, and both classical Hamiltonian forms `(E²/m)(|A|²+|B|²)` and `−i Σ E (Π_A A − Π_B B)` agree with the field Lagrangian. The anticommutator argument that `{a, a†} = δ` makes `N a† = a†(N+1)` is correct. The vacuum-energy integral `−4 N_modes m / (3π)` is the correct evaluation of `− Σ_{k,s} E_k` for two spins, given the scalar integral above.

### 1.2 Errors and missing constraints

**Spin reversal does not reverse `Q_V`.** After `s_LR` is defined, the text says that `rev_S` on both quaternions reverses `s_L`, `s_R`, `Q_V` and `s_LR`. Directly,

`Q_V' = m (q_L H_y)(q_R H_y)^{−1} = m q_L q_R^{−1} = Q_V`,

while `s_L`, `s_R` and `s_LR` do change sign. Leaving the energy-momentum fixed is the right physics; the sentence is wrong.

**`#CEM` prints Helmholtz, not Proca.** The Lagrangian

`¼ F_{μν} F^{μν} − ½ m_ph² A_μ A^μ − A_μ j^μ`, `j^μ = e ψ† γ^μ ψ`,

has Euler–Lagrange equation

`∂_μ F^{μν} + m_ph² A^ν + j^ν = 0`,

which expands to

`□ A^ν − ∂^ν (∂_λ A^λ) + m_ph² A^ν + j^ν = 0`.

The displayed line is `□ A^ν + m_ph² A^ν + j^ν = 0`. The missing term is `−∂^ν(∂·A)`. It vanishes in Lorenz gauge, and for `m_ph ≠ 0` with `∂·j = 0` that gauge is a consequence of Proca, but it is an extra condition. The printed operator is the inhomogeneous Helmholtz operator. The Dirac equation in the same box does match the Lagrangian. The Lorentzian comparison (`−¼ F²`, `∂_μ F^{μν} = j^ν`) is internally consistent and is not the same slip.

**The Hamiltonian is not Hermitian on `ψ† ψ`.** Because every `γ^μ` is Hermitian and they anticommute, the spatial alpha matrices `α^j = γ^t γ^j` are anti-Hermitian, and

`H = −i α^j ∂_j + m γ^t + e A_μ α^μ`

satisfies `H† ≠ H` on the positive-definite product. What is Hermitian is

`γ^t H = −i γ^j ∂_j + m I + e A_μ γ^μ`.

So `H` is self-adjoint only for the indefinite product `∫ φ† γ^t ψ`, which is the conserved charge density `j^t / e`. In the Dirac basis that density is `|upper|² − |lower|²`. The text treats “commutes with `H`” as conservation of an observable and never names this inner product. Plane-wave eigenvalues `k_t` are still real. The same indefinite product is why `∂_t ∫ ψ† ψ` need not vanish.

**`#CQD` ordering gap (the line the antisymmetriser actually changes).** Classically `Π_A A = i (E/m) |A|²` and `Π_B B = −i (E/m) |B|²`, and the two writings `b b†` and `b† b` are the same number. They are not the same after fermion antisymmetrisation.

The Hamiltonian is written with momentum on the left, `−i E [Π_A A − Π_B B]`, and the substitutions are `Π_A ∼ i √(E/m) a†`, `A ∼ √(m/E) a`, `Π_B ∼ −i √(E/m) b`, `B ∼ √(m/E) b†`. That order produces the symbols `i a† a` and `−i b b†`.

Antisymmetrising those symbols the way the A-line does, `(i/2)(a† a − a a†)`, gives

`Π_A A → i (N_a − ½)`, `Π_B B → (−i/2)(b b† − b† b) = i (N_b − ½)`.

The B-line in the text is the opposite parenthesis,

`Π_B B → (−i/2)(b† b − b b†) = −i (N_b − ½)`.

The equality as typed is arithmetically true; the reversed order is the choice. Consequences:

- As printed, `H = Σ E_k (a† a + b† b − 1)`. Both excitations cost `+E_k`, and the vacuum energy is `−Σ E_k ≈ −4 N_modes m/(3π)`. That is the usual stable Dirac Hamiltonian, and the integral is right for this operator.
- The order consistent with momentum-on-the-left (and with the A-line) gives `H = Σ E_k (a† a − b† b)`, vacuum energy 0, and negative antiparticle energies. That operator is unbounded below.

The page does not say that the B parenthesis was reversed relative to `Π B ∼ −i b b†`. Only one of the two antisymmetrisers is stable. The algebra from the parenthesis they actually wrote, through to `−4 N_modes m/(3π)`, is correct.

---

## 2. Spatially uniform 1+1D Riemannian Dirac–Proca

Reduce `#CEM` to fields of `t` only, one spatial coordinate `x`, metric `diag(1,1)`, gammas two Pauli matrices. The Lagrangian, not the printed Helmholtz line, fixes `A_t`:

`m_ph² A_t + j^t = 0`, `A_t = −e (|a|² − |b|²) / m_ph²`,

while `A = A_x` is dynamical,

`Ä + m_ph² A + 2 e Re(a* b) = 0`,

and the spinor is

`a' = −i (m + e A_t) a − i e A b`, `b' = i e A a + i (m − e A_t) b`.

The charge `Q = |a|² − |b|²` is exactly conserved, so `A_t` is a constant. The positive-definite norm `N = |a|² + |b|²` is not. There is a conserved energy

`E = ½ Ȧ² + ½ m_ph² A² + m N + 2 e A Re(a* b) + e A_t Q`.

**Finite-time blowup on an open set.** For `m ≠ 0` and `e ≠ 0` there is a blowup asymptotic (photon mass is subdominant): with `s = T − t`,

`N ∼ 6 / (m e² s^4)`, `A ∼ (2/e) / s`, `Re(a* b) ∼ −2 / (e² s^3)`.

Time of existence is finite because `∫^∞ N^{−5/4} dN` converges once `Ȧ` tracks this rate. A high-tolerance integration reaches `N = 10^8` with energy and `Q` conserved to about `10^{−8}`, and the last samples sit on this asymptotic (`A` predicted 128, measured 127.8; `Re(a* b)` predicted `−5.23×10^5`, measured `−5.21×10^5`). Several random and hand-chosen data sets blow up the same way. The printed Helmholtz equation gives the same leading blowup: `Q` is still conserved, so `A_t` is a bounded driven oscillator about the Proca value and does not change the singular balance. When `Q = 0` the two systems are identical.

**Not every solution blows up.** For `m > 0` and `m_ph > 0` the quadratic part of `E` is positive definite, and the coupling `2 e A Re(a* b)` is cubic. A neighbourhood of the vacuum is therefore global and bounded. Explicit runs at amplitude `O(0.3)` stay `O(1)` through `t = 40`. If `m = 0`, then `Re(a* b)` is constant, `A` is a forced harmonic oscillator (globally bounded), and `N` grows at most exponentially. No finite-time blowup in the massless-Dirac case.

So: the coupled `k = 0` system is not globally bounded. An open set of data becomes infinite in finite time, at the rate above. Small data stay bounded.

---

## 3. Toppling: critical angles, aspect ratios, and the Hookean question

Metric `v · w = v_x w_x + v_y w_y − v_u w_u`. Kinetic energy `½ m v·v`. Every displayed formula in `#PIVOTING`, `#SLIDING` and `#DISINTEGRATING` was rederived. They match, including the ground-force components, the elliptic-integral inversion `t(λ) = (−2i/λ'(0)) F(i λ/2 | 6g/(L λ'(0)²))` (parameter convention), the sliding `λ'` quotient, the corner-pivot prism energy, and the shear vertex `μ_max`.

### Exact critical values

**Pivoting rod.** No finite critical angle. `λ'' = (3/2)(g/L) sinh λ`, and both ground-force components grow like `e^{2|λ|}`. From any `λ(0) > 0`, even with `λ'(0) = 0`,

`λ' = √(6g/L) sinh(λ/2)`

reaches `λ = ∞` in finite time, because `∫^∞ e^{−λ/2} dλ` converges. Leaving exactly `λ = 0` takes infinite time (`∫ dλ/λ`).

**Sliding rod.** The kinetic factor `4 − 3 cosh² λ` vanishes at

`cosh λ_c = 2/√3`, `λ_c = arccosh(2/√3) = ½ ln 3 ≈ 0.549306144334055`.

(`cosh(½ ln 3) = (√3 + 1/√3)/2 = 2/√3`.) The ground force is vertical and diverges as `(λ_c − λ)^{−2}`. Since `λ' ∼ (λ_c − λ)^{−1/2}`, the rod reaches `λ_c` in finite time. Past `λ_c` the energy constraint would require `(λ')² < 0`.

**Disintegrating prism.** Corner pivot, material rectangle `[0, w] × [0, L]`. The shear (transverse contact force on the cut `s = μ L`) is quadratic in `μ`, and its vertex is the printed `μ_max`. With `α = w/L`,

`lim_{λ→∞} μ_max = (2 − 5α) / 3`.

This is zero at `α = 2/5` and equals `1/3` at `α = 1/5`. For `α > 2/5` the vertex lies below the base, so the shear on the prism is greatest at the ground. At `λ = 0` with `λ'(0) ≠ 0`,

`μ_max = −(1 − α²) λ'(0)² w / (3 α g) < 0`,

which is the text’s “actually negative”. It is zero if the prism is released from rest.

An exact threshold the text does not state, read off its own energy: the inertial factor is `L² − w²`. For `0 < α < 1` and `λ > 0`, `λ''` has the runaway sign. For `α > 1` the vertical pose is restoring in `λ`. The narrative that scraping continues until the piece is “short enough” sits between the shear-peak threshold `α = 2/5` and this inertial threshold `α = 1`.

### Anisotropic Hookean solid on `diag(1,1,−1)`

External Newtonian time, kinetic energy `½ ρ g_{ij} v^i v^j` with `g = diag(1, 1, −1)`, as on the toppling page. Linearised elasticity plus viscosity, in weak form,

`K ξ̈ = −S ξ − D ξ̇`, `K = ρ g`.

The energy `E = ½ ξ̇ K ξ̇ + ½ ξ S ξ` then satisfies `Ė = −ξ̇ D ξ̇` whenever `D` comes from a Rayleigh potential.

**Hyperbolic Cauchy problem: yes.** Hyperbolicity for every polarisation means the acoustic generalised eigenvalues are positive: `v^T S(p) v` and `v^T K v` the same sign for every wave vector `p` and every `v ≠ 0`. That forces the stiffness form to have signature `(++−)`, the same as `g`. A Hookean tensor can do this; the isotropic-with-respect-to-`g` choice `S` proportional to `K` already gives `ω² > 0` for every mode. The price is that `E` is indefinite. Positive moduli in every coordinate direction do **not** work: a displacement along `u` then has negative kinetic energy and positive strain energy, and the symbol is Laplace’s equation in `(t, x)`.

**Decaying viscous dissipation together with that hyperbolicity: no.** Decay of every amplitude needs `D` to have the same `(++−)` signature as `K`, so the friction on a negative-energy mode has the opposite coordinate sign from ordinary friction. But a Rayleigh dissipation potential has `D` positive semi-definite, hence `Ė ≤ 0`. On a negative-energy mode that inequality is anti-damping: the amplitude grows and `E → −∞`. The viscosity that damps those amplitudes has `Ė` of indefinite sign, so it is not decaying dissipation.

Ordinary positive viscosity and a positive-definite stiffness make the positive-metric polarisations decay and turn the `u`-polarisations into backward heat equations. That Cauchy problem is not hyperbolic.

So an anisotropic Hookean solid on this space can be hyperbolic, and it can have amplitude-damping viscosity, but not both if the viscosity is a positive-semidefinite dissipation form. The obstruction is the indefinite kinetic metric, which no choice of the elastic tensor removes.

---

## Files touched

This report only. No source text was edited. Numerical checks used short scripts in `/tmp`, since removed.
