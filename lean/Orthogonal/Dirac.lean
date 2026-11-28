module

public import Mathlib.Data.Matrix.Basic
public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.Analysis.InnerProductSpace.Adjoint
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Topology.Order.IntermediateValue
public import Mathlib.Tactic

/-!
# Riemannian Dirac Algebra, Coupled Dirac–Proca Blowup, and Spin-Statistics Trilemma

Formalizes the quantum and classical spinor theorems of Greg Egan's *Orthogonal*
(`07/QMExtra.html#DIRAC`, `#SPIN`, `#CEM`, `#CQD`):

1. **4×4 Weyl-Basis Riemannian Clifford Algebra `Cl(4, 0)`**:
   Explicit Hermitian matrices `γ^t, γ^x, γ^y, γ^z`, skew-Hermitian `α^j = γ^t γ^j` with
   `(α^j)² = -1`, `γ^t`-pseudo-Hermiticity of `H(k) = -∑_j k_j α^j + m γ^t`, failure of
   Hermiticity for all `k ≠ 0`, `H(k)² = (m² - ‖k‖²) • 1`, and non-diagonalizable nilpotent
   Jordan block structure (`H² = 0`, `H ≠ 0`) at the band edge `‖k‖² = m²` (`m > 0`).
2. **Zero-Wavenumber (`k = 0`) Coupled Dirac–Proca Energy Unboundedness**:
   Proof that `E_tot` is unbounded below even inside the neutral Krein-charge sector `Q = 0`.
3. **Exact `k = 0` Stokes ODE & Universal `(t_* - t)⁻⁴` Blowup Asymptotics**:
   Exact `HasDerivAt` verification that `A_x(τ) = 2/(e τ)`, `N(τ) = K(τ) = 6/(m e² τ⁴)`,
   `J(τ) = -4/(e² τ³)` (`τ = t_* - t > 0`) satisfy the leading-order Stokes–Proca balances
   `dN/dt = 2 e A_x K`, `dJ/dt = -2 m K`, `d²A_x/dt² = -e J` and cancel the `τ⁻⁴` energy pole
   `(1/2) (dA_x/dt)² + m N + e A_x J = 0`.
4. **Riemannian Dirac Spin-Statistics Trilemma (`07/QMExtra.html#CQD`)**:
   Algebraic proof that `-(i/2)(b b* - b* b) = +i(b* b - 1/2)` under `{b, b*} = 1` (opposite
   to the `-i(b* b - 1/2)` sign in `#CQD`), and Hilbert-space impossibility theorems showing
   that no nonzero positive-definite inner product representation admits Egan's antiparticle
   canonical anticommutation relation `{B̂, Π̂_B} = +i`.
-/

namespace Orthogonal.Dirac

open scoped Matrix ComplexConjugate

@[expose] public section

/-! ## 1. Explicit 4×4 Weyl-Basis Riemannian Gamma Matrices and `Cl(4, 0)` -/

/-- Spacetime coordinate labels `(t, x, y, z)` in 4D Riemannian space. -/
inductive SpacetimeIndex : Type
  | t | x | y | z
  deriving DecidableEq, Repr

/-- Spatial coordinate labels `(x, y, z)`. -/
inductive SpatialIndex : Type
  | x | y | z
  deriving DecidableEq, Repr

/-- Embed a spatial index into `SpacetimeIndex`. -/
def SpatialIndex.toSpacetime : SpatialIndex → SpacetimeIndex
  | .x => .x
  | .y => .y
  | .z => .z

theorem SpatialIndex.toSpacetime_ne_t (j : SpatialIndex) : j.toSpacetime ≠ SpacetimeIndex.t := by
  cases j <;> decide

theorem SpatialIndex.toSpacetime_injective {j l : SpatialIndex}
    (h : j.toSpacetime = l.toSpacetime) : j = l := by
  cases j <;> cases l <;> cases h <;> rfl

/-- Weyl-basis `γ^t = [[0, I₂], [I₂, 0]]` (`07/QMExtra.html#DIRAC`). -/
noncomputable def gammaT : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 1, 0;
     0, 0, 0, 1;
     1, 0, 0, 0;
     0, 1, 0, 0]

/-- Weyl-basis `γ^x = [[0, -i σ_x], [i σ_x, 0]]` (`07/QMExtra.html#DIRAC`). -/
noncomputable def gammaX : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -Complex.I;
     0, 0, -Complex.I, 0;
     0, Complex.I, 0, 0;
     Complex.I, 0, 0, 0]

/-- Weyl-basis `γ^y = [[0, -i σ_y], [i σ_y, 0]]` (`07/QMExtra.html#DIRAC`). -/
noncomputable def gammaY : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -1;
     0, 0, 1, 0;
     0, 1, 0, 0;
     -1, 0, 0, 0]

/-- Weyl-basis `γ^z = [[0, -i σ_z], [i σ_z, 0]]` (`07/QMExtra.html#DIRAC`). -/
noncomputable def gammaZ : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, -Complex.I, 0;
     0, 0, 0, Complex.I;
     Complex.I, 0, 0, 0;
     0, -Complex.I, 0, 0]

/-- Indexed family `γ^μ` for `μ ∈ {t, x, y, z}`. -/
noncomputable def gamma : SpacetimeIndex → Matrix (Fin 4) (Fin 4) ℂ
  | .t => gammaT
  | .x => gammaX
  | .y => gammaY
  | .z => gammaZ

/-- Dirac velocity/Hamiltonian matrices `α^j = γ^t γ^j` for `j ∈ {x, y, z}` (`07/QMExtra.html#SPIN`). -/
noncomputable def alpha (j : SpatialIndex) : Matrix (Fin 4) (Fin 4) ℂ :=
  gammaT * gamma j.toSpacetime

/-- Free 3+1D Riemannian Dirac Fourier Hamiltonian `H(k) = -k_x α^x - k_y α^y - k_z α^z + m γ^t`
(`07/QMExtra.html#SPIN`). -/
noncomputable def diracHamiltonian (m kx ky kz : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (-(kx : ℂ)) • alpha .x + (-(ky : ℂ)) • alpha .y + (-(kz : ℂ)) • alpha .z + (m : ℂ) • gammaT

/-- All four Riemannian gamma matrices are Hermitian: `(γ^μ)ᴴ = γ^μ`. -/
theorem gamma_conjTranspose (μ : SpacetimeIndex) : (gamma μ)ᴴ = gamma μ := by
  cases μ <;>
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [gamma, gammaT, gammaX, gammaY, gammaZ, Matrix.conjTranspose_apply]

theorem gammaT_conjTranspose : gammaTᴴ = gammaT :=
  gamma_conjTranspose .t

/-- Each Riemannian gamma matrix squares to the `4 × 4` identity: `(γ^μ)² = 1`. -/
theorem gamma_mul_self (μ : SpacetimeIndex) : gamma μ * gamma μ = 1 := by
  cases μ <;>
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [gamma, gammaT, gammaX, gammaY, gammaZ, Matrix.mul_apply, Fin.sum_univ_four]

theorem gamma_sq (μ : SpacetimeIndex) : gamma μ ^ 2 = 1 := by
  rw [sq, gamma_mul_self]

theorem gammaT_anticomm_gammaX : gammaT * gammaX + gammaX * gammaT = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaT, gammaX]

theorem gammaT_anticomm_gammaY : gammaT * gammaY + gammaY * gammaT = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaT, gammaY]

theorem gammaT_anticomm_gammaZ : gammaT * gammaZ + gammaZ * gammaT = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaT, gammaZ]

theorem gammaX_anticomm_gammaY : gammaX * gammaY + gammaY * gammaX = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaX, gammaY]

theorem gammaX_anticomm_gammaZ : gammaX * gammaZ + gammaZ * gammaX = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaX, gammaZ]

theorem gammaY_anticomm_gammaZ : gammaY * gammaZ + gammaZ * gammaY = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [gammaY, gammaZ]

/-- Distinct Riemannian gamma matrices anticommute: `γ^μ γ^ν + γ^ν γ^μ = 0` for `μ ≠ ν`. -/
theorem gamma_anticomm {μ ν : SpacetimeIndex} (hne : μ ≠ ν) :
    gamma μ * gamma ν + gamma ν * gamma μ = 0 := by
  cases μ <;> cases ν <;> (try contradiction)
  · exact gammaT_anticomm_gammaX
  · exact gammaT_anticomm_gammaY
  · exact gammaT_anticomm_gammaZ
  · rw [add_comm]; exact gammaT_anticomm_gammaX
  · exact gammaX_anticomm_gammaY
  · exact gammaX_anticomm_gammaZ
  · rw [add_comm]; exact gammaT_anticomm_gammaY
  · rw [add_comm]; exact gammaX_anticomm_gammaY
  · exact gammaY_anticomm_gammaZ
  · rw [add_comm]; exact gammaT_anticomm_gammaZ
  · rw [add_comm]; exact gammaX_anticomm_gammaZ
  · rw [add_comm]; exact gammaY_anticomm_gammaZ

theorem gamma_mul_eq_neg_mul {μ ν : SpacetimeIndex} (hne : μ ≠ ν) :
    gamma μ * gamma ν = -(gamma ν * gamma μ) :=
  eq_neg_of_add_eq_zero_left (gamma_anticomm hne)

/-- **Skew-Hermiticity of `α^j = γ^t γ^j`**: `(α^j)ᴴ = -α^j`. -/
theorem alpha_conjTranspose (j : SpatialIndex) : (alpha j)ᴴ = -alpha j := by
  unfold alpha
  rw [Matrix.conjTranspose_mul, gamma_conjTranspose, gammaT_conjTranspose]
  change gamma j.toSpacetime * gamma .t = -(gamma .t * gamma j.toSpacetime)
  exact gamma_mul_eq_neg_mul j.toSpacetime_ne_t

/-- **Negative Square of `α^j`**: `(α^j)² = -1`. -/
theorem alpha_mul_self (j : SpatialIndex) : alpha j * alpha j = -1 := by
  unfold alpha
  change gamma .t * gamma j.toSpacetime * (gamma .t * gamma j.toSpacetime) = -1
  calc
    gamma .t * gamma j.toSpacetime * (gamma .t * gamma j.toSpacetime)
        = gamma .t * (gamma j.toSpacetime * gamma .t) * gamma j.toSpacetime := by
            simp only [Matrix.mul_assoc]
    _ = gamma .t * (-(gamma .t * gamma j.toSpacetime)) * gamma j.toSpacetime := by
            rw [gamma_mul_eq_neg_mul j.toSpacetime_ne_t]
    _ = -((gamma .t * gamma .t) * (gamma j.toSpacetime * gamma j.toSpacetime)) := by
            simp only [Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_assoc]
    _ = -1 := by rw [gamma_mul_self, gamma_mul_self, mul_one]

theorem alpha_sq (j : SpatialIndex) : alpha j ^ 2 = -1 := by
  rw [sq, alpha_mul_self]

/-- Distinct `α^j` anticommute: `α^j α^l + α^l α^j = 0` for `j ≠ l`. -/
theorem alpha_anticomm {j l : SpatialIndex} (hjl : j ≠ l) :
    alpha j * alpha l + alpha l * alpha j = 0 := by
  have hst : j.toSpacetime ≠ l.toSpacetime := fun h => hjl (SpatialIndex.toSpacetime_injective h)
  unfold alpha
  change gamma .t * gamma j.toSpacetime * (gamma .t * gamma l.toSpacetime) +
      gamma .t * gamma l.toSpacetime * (gamma .t * gamma j.toSpacetime) = 0
  have h1 : gamma .t * gamma j.toSpacetime * (gamma .t * gamma l.toSpacetime) =
      -(gamma j.toSpacetime * gamma l.toSpacetime) := by
    calc
      gamma .t * gamma j.toSpacetime * (gamma .t * gamma l.toSpacetime)
          = gamma .t * (gamma j.toSpacetime * gamma .t) * gamma l.toSpacetime := by
              simp only [Matrix.mul_assoc]
      _ = gamma .t * (-(gamma .t * gamma j.toSpacetime)) * gamma l.toSpacetime := by
              rw [gamma_mul_eq_neg_mul j.toSpacetime_ne_t]
      _ = -((gamma .t * gamma .t) * (gamma j.toSpacetime * gamma l.toSpacetime)) := by
              simp only [Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_assoc]
      _ = -(gamma j.toSpacetime * gamma l.toSpacetime) := by rw [gamma_mul_self, one_mul]
  have h2 : gamma .t * gamma l.toSpacetime * (gamma .t * gamma j.toSpacetime) =
      -(gamma l.toSpacetime * gamma j.toSpacetime) := by
    calc
      gamma .t * gamma l.toSpacetime * (gamma .t * gamma j.toSpacetime)
          = gamma .t * (gamma l.toSpacetime * gamma .t) * gamma j.toSpacetime := by
              simp only [Matrix.mul_assoc]
      _ = gamma .t * (-(gamma .t * gamma l.toSpacetime)) * gamma j.toSpacetime := by
              rw [gamma_mul_eq_neg_mul l.toSpacetime_ne_t]
      _ = -((gamma .t * gamma .t) * (gamma l.toSpacetime * gamma j.toSpacetime)) := by
              simp only [Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_assoc]
      _ = -(gamma l.toSpacetime * gamma j.toSpacetime) := by rw [gamma_mul_self, one_mul]
  rw [h1, h2, ← neg_add, gamma_anticomm hst, neg_zero]

/-- Each `α^j` anticommutes with `γ^t`: `α^j γ^t + γ^t α^j = 0`. -/
theorem alpha_anticomm_gammaT (j : SpatialIndex) :
    alpha j * gammaT + gammaT * alpha j = 0 := by
  unfold alpha
  change gamma .t * gamma j.toSpacetime * gamma .t +
      gamma .t * (gamma .t * gamma j.toSpacetime) = 0
  have h1 : gamma .t * gamma j.toSpacetime * gamma .t = -gamma j.toSpacetime := by
    calc
      gamma .t * gamma j.toSpacetime * gamma .t
          = gamma .t * (gamma j.toSpacetime * gamma .t) := by rw [Matrix.mul_assoc]
      _ = gamma .t * (-(gamma .t * gamma j.toSpacetime)) := by
            rw [gamma_mul_eq_neg_mul j.toSpacetime_ne_t]
      _ = -((gamma .t * gamma .t) * gamma j.toSpacetime) := by
            simp only [Matrix.mul_neg, Matrix.mul_assoc]
      _ = -gamma j.toSpacetime := by rw [gamma_mul_self, one_mul]
  have h2 : gamma .t * (gamma .t * gamma j.toSpacetime) = gamma j.toSpacetime := by
    rw [← Matrix.mul_assoc, gamma_mul_self, one_mul]
  rw [h1, h2, neg_add_cancel]

theorem gammaT_mul_alpha_mul_gammaT (j : SpatialIndex) :
    gammaT * alpha j * gammaT = -alpha j := by
  have hant : gammaT * alpha j = -(alpha j * gammaT) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm_gammaT j)
  calc
    gammaT * alpha j * gammaT = -(alpha j * gammaT) * gammaT := by rw [hant]
    _ = -(alpha j * (gamma .t * gamma .t)) := by
          change -(alpha j * gamma .t) * gamma .t = _
          rw [Matrix.neg_mul, Matrix.mul_assoc]
    _ = -alpha j := by rw [gamma_mul_self, mul_one]

theorem diracHamiltonian_conjTranspose (m kx ky kz : ℝ) :
    (diracHamiltonian m kx ky kz)ᴴ =
      (kx : ℂ) • alpha .x + (ky : ℂ) • alpha .y + (kz : ℂ) • alpha .z + (m : ℂ) • gammaT := by
  unfold diracHamiltonian
  simp [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, alpha_conjTranspose,
    gammaT_conjTranspose]

/-- **`γ^t`-Pseudo-Hermiticity of `H(k)`** (`Krein` structure conserving `ψᴴ γ^t ψ`):
`γ^t H(k)ᴴ γ^t = H(k)` for all `m, k_x, k_y, k_z : ℝ`. -/
theorem diracHamiltonian_pseudoHermitian (m kx ky kz : ℝ) :
    gammaT * (diracHamiltonian m kx ky kz)ᴴ * gammaT = diracHamiltonian m kx ky kz := by
  rw [diracHamiltonian_conjTranspose]
  have hgt : gammaT * gammaT * gammaT = gammaT := by
    change gamma .t * gamma .t * gamma .t = gamma .t
    rw [gamma_mul_self, one_mul]
  simp only [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
    gammaT_mul_alpha_mul_gammaT, hgt, smul_neg, ← neg_smul]
  rfl

/-- **Failure of Hermiticity for Nonzero Momentum**:
`H(k)ᴴ = H(k)` holds if and only if `(k_x, k_y, k_z) = (0, 0, 0)`. -/
theorem diracHamiltonian_isHermitian_iff (m kx ky kz : ℝ) :
    (diracHamiltonian m kx ky kz)ᴴ = diracHamiltonian m kx ky kz ↔
      kx = 0 ∧ ky = 0 ∧ kz = 0 := by
  rw [diracHamiltonian_conjTranspose]
  constructor
  · intro hH
    have h00 := congr_fun (congr_fun hH 0) 0
    have h01 := congr_fun (congr_fun hH 0) 1
    simp [diracHamiltonian, alpha, SpatialIndex.toSpacetime, gamma, gammaT, gammaX, gammaY, gammaZ]
      at h00 h01
    have hkz : kz = 0 := by
      have him := congr_arg Complex.im h00
      simp at him
      linarith
    have hkx : kx = 0 := by
      have him := congr_arg Complex.im h01
      simp at him
      linarith
    have hky : ky = 0 := by
      have hre := congr_arg Complex.re h01
      simp at hre
      linarith
    exact ⟨hkx, hky, hkz⟩
  · rintro ⟨rfl, rfl, rfl⟩
    unfold diracHamiltonian
    simp

/-- **Dispersion Square of `H(k)`**:
`H(k)² = (m² - (k_x² + k_y² + k_z²)) • 1`, with real eigenvalues inside `‖k‖ ≤ |m|` and
imaginary eigenvalues outside `‖k‖ > |m|`. -/
theorem diracHamiltonian_sq (m kx ky kz : ℝ) :
    diracHamiltonian m kx ky kz ^ 2 =
      ((m ^ 2 - (kx ^ 2 + ky ^ 2 + kz ^ 2) : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  rw [sq]
  unfold diracHamiltonian
  have hxx := alpha_mul_self .x
  have hyy := alpha_mul_self .y
  have hzz := alpha_mul_self .z
  have htt : gammaT * gammaT = 1 := gamma_mul_self .t
  have hxy : alpha .y * alpha .x = -(alpha .x * alpha .y) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm (by decide : SpatialIndex.x ≠ .y))
  have hxz : alpha .z * alpha .x = -(alpha .x * alpha .z) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm (by decide : SpatialIndex.x ≠ .z))
  have hyz : alpha .z * alpha .y = -(alpha .y * alpha .z) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm (by decide : SpatialIndex.y ≠ .z))
  have hxt : gammaT * alpha .x = -(alpha .x * gammaT) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm_gammaT .x)
  have hyt : gammaT * alpha .y = -(alpha .y * gammaT) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm_gammaT .y)
  have hzt : gammaT * alpha .z = -(alpha .z * gammaT) :=
    eq_neg_of_add_eq_zero_right (alpha_anticomm_gammaT .z)
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
    hxx, hyy, hzz, htt, hxy, hxz, hyz, hxt, hyt, hzt, smul_neg]
  ext i j
  by_cases hij : i = j <;> simp [hij] <;> ring

theorem diracHamiltonian_entry_02 (m kx ky kz : ℝ) :
    diracHamiltonian m kx ky kz 0 2 = (m : ℂ) := by
  simp [diracHamiltonian, alpha, SpatialIndex.toSpacetime, gamma, gammaT, gammaX, gammaY, gammaZ]

theorem diracHamiltonian_ne_zero_of_mass_ne_zero {m : ℝ} (hm : m ≠ 0) (kx ky kz : ℝ) :
    diracHamiltonian m kx ky kz ≠ 0 := by
  intro h0
  have hent := diracHamiltonian_entry_02 m kx ky kz
  rw [h0] at hent
  simp at hent
  exact hm (Complex.ofReal_eq_zero.mp hent.symm)

/-- **Band-Edge Nilpotent Jordan Block (`‖k‖² = m²`, `m > 0`)**:
At the wavenumber sphere `k_x² + k_y² + k_z² = m²` (`m > 0`), `H(k)² = 0` while `H(k) ≠ 0`. -/
theorem diracHamiltonian_band_edge_nilpotent {m kx ky kz : ℝ} (hm : 0 < m)
    (hk : kx ^ 2 + ky ^ 2 + kz ^ 2 = m ^ 2) :
    diracHamiltonian m kx ky kz ^ 2 = 0 ∧ diracHamiltonian m kx ky kz ≠ 0 := by
  refine ⟨?_, diracHamiltonian_ne_zero_of_mass_ne_zero (ne_of_gt hm) kx ky kz⟩
  rw [diracHamiltonian_sq, hk, sub_self, Complex.ofReal_zero, zero_smul]

/-- **Band-Edge Non-Diagonalizability Theorem**:
At `k_x² + k_y² + k_z² = m²` with `m > 0`, `H(k)` is not similar to any diagonal matrix over `ℂ`. -/
theorem diracHamiltonian_band_edge_not_diagonalizable {m kx ky kz : ℝ} (hm : 0 < m)
    (hk : kx ^ 2 + ky ^ 2 + kz ^ 2 = m ^ 2) :
    ¬ ∃ (P : (Matrix (Fin 4) (Fin 4) ℂ)ˣ) (d : Fin 4 → ℂ),
      diracHamiltonian m kx ky kz = P.val * Matrix.diagonal d * P.inv := by
  rintro ⟨P, d, hP⟩
  obtain ⟨hsq0, hne0⟩ := diracHamiltonian_band_edge_nilpotent hm hk
  have hPsq : diracHamiltonian m kx ky kz ^ 2 =
      P.val * Matrix.diagonal (fun i => d i * d i) * P.inv := by
    rw [sq, hP]
    calc
      P.val * Matrix.diagonal d * P.inv * (P.val * Matrix.diagonal d * P.inv)
          = P.val * Matrix.diagonal d * (P.inv * P.val) * Matrix.diagonal d * P.inv := by
              simp only [Matrix.mul_assoc]
      _ = P.val * (Matrix.diagonal d * Matrix.diagonal d) * P.inv := by
            rw [P.inv_val]; simp [Matrix.mul_assoc]
      _ = P.val * Matrix.diagonal (fun i => d i * d i) * P.inv := by
            rw [Matrix.diagonal_mul_diagonal]
  rw [hsq0] at hPsq
  have hdiag0 : Matrix.diagonal (fun i => d i * d i) = 0 := by
    calc
      Matrix.diagonal (fun i => d i * d i)
          = (P.inv * P.val) * Matrix.diagonal (fun i => d i * d i) * (P.inv * P.val) := by
              rw [P.inv_val, one_mul, mul_one]
      _ = P.inv * (P.val * Matrix.diagonal (fun i => d i * d i) * P.inv) * P.val := by
            simp only [Matrix.mul_assoc]
      _ = 0 := by rw [← hPsq, mul_zero, zero_mul]
  have hd : d = 0 := by
    funext i
    have hii := congr_fun (congr_fun hdiag0 i) i
    simp [Matrix.diagonal] at hii
    exact hii
  simp [hd] at hP
  exact hne0 hP

/-! ## 2. Zero-Wavenumber (`k = 0`) Coupled Dirac–Proca Unboundedness Theorem -/

/-- Neutral-sector Krein charge `Q(ψ₁, ψ₂) = ‖ψ₁‖² - ‖ψ₂‖²` for spatially uniform 1+1D Dirac spinors. -/
noncomputable def kreinCharge (ψ₁ ψ₂ : ℂ) : ℝ :=
  ‖ψ₁‖ ^ 2 - ‖ψ₂‖ ^ 2

/-- Conserved total energy `E_tot(ψ₁, ψ₂, A_x, dA_x)` of the `k = 0` coupled Riemannian
Dirac–Proca system in the `Q = 0` (`A_t = 0`) sector (`07/QMExtra.html#CEM`). -/
noncomputable def diracProcaK0Energy (m mph e : ℝ) (ψ₁ ψ₂ : ℂ) (Ax dAx : ℝ) : ℝ :=
  (1 / 2 : ℝ) * dAx ^ 2 + (1 / 2 : ℝ) * mph ^ 2 * Ax ^ 2 +
    m * (‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2) + e * Ax * (2 * (conj ψ₁ * ψ₂).re)

/-- **Zero-Wavenumber Coupled Dirac–Proca Unboundedness Theorem**:
For any `m > 0`, `m_ph > 0`, and `e ≠ 0`, even restricted to the neutral Krein-charge sector
`Q(ψ₁, ψ₂) = 0`, the conserved `k = 0` energy `E_tot` is unbounded below. -/
theorem diracProcaK0Energy_unbounded_below {m mph e : ℝ}
    (hm : 0 < m) (hmph : 0 < mph) (he : e ≠ 0) (B : ℝ) :
    ∃ (ψ₁ ψ₂ : ℂ) (Ax dAx : ℝ),
      kreinCharge ψ₁ ψ₂ = 0 ∧ diracProcaK0Energy m mph e ψ₁ ψ₂ Ax dAx < B := by
  have hmph2 : 0 < mph ^ 2 := sq_pos_of_pos hmph
  have he2 : 0 < e ^ 2 := sq_pos_of_ne_zero he
  set a : ℝ := 2 * e ^ 2 / mph ^ 2
  have ha_pos : 0 < a := div_pos (by linarith) hmph2
  have ha0 : a ≠ 0 := ne_of_gt ha_pos
  set r : ℝ := 1 + (2 * m + |B| + 1) / a
  have hnum_pos : 0 < 2 * m + |B| + 1 := by positivity
  have hr_gt_one : 1 < r := by
    have hdiv : 0 < (2 * m + |B| + 1) / a := div_pos hnum_pos ha_pos
    linarith
  refine ⟨(r : ℂ), (r : ℂ), -(2 * e / mph ^ 2) * r ^ 2, 0, ?_, ?_⟩
  · unfold kreinCharge
    ring
  · have hnorm : ‖(r : ℂ)‖ ^ 2 = r ^ 2 := by
      rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
    have hre : (conj (r : ℂ) * (r : ℂ)).re = r ^ 2 := by
      simp [sq]
    have hval : diracProcaK0Energy m mph e (r : ℂ) (r : ℂ) (-(2 * e / mph ^ 2) * r ^ 2) 0 =
        r ^ 2 * (2 * m - a * r ^ 2) := by
      unfold diracProcaK0Energy
      rw [hnorm, hre]
      have hmph0 : mph ≠ 0 := ne_of_gt hmph
      change (1 / 2 : ℝ) * 0 ^ 2 + (1 / 2 : ℝ) * mph ^ 2 * (-(2 * e / mph ^ 2) * r ^ 2) ^ 2 +
          m * (r ^ 2 + r ^ 2) + e * (-(2 * e / mph ^ 2) * r ^ 2) * (2 * r ^ 2) =
          r ^ 2 * (2 * m - (2 * e ^ 2 / mph ^ 2) * r ^ 2)
      field_simp [hmph0]
      ring
    rw [hval]
    have har : a * r = a + (2 * m + |B| + 1) := by
      change a * (1 + (2 * m + |B| + 1) / a) = _
      field_simp [ha0]
    have hr_lt_sq : r < r ^ 2 := by nlinarith [hr_gt_one]
    have har2 : 2 * m + |B| + 1 < a * r ^ 2 := by nlinarith [ha_pos, har, hr_lt_sq]
    have hfac_neg : 2 * m - a * r ^ 2 < -(|B| + 1) := by linarith
    have hr2_gt_one : 1 < r ^ 2 := by nlinarith [hr_gt_one]
    have hneg_fac : 2 * m - a * r ^ 2 < 0 := by linarith [hfac_neg, abs_nonneg B]
    have hprod : r ^ 2 * (2 * m - a * r ^ 2) < 1 * (2 * m - a * r ^ 2) :=
      mul_lt_mul_of_neg_right hr2_gt_one hneg_fac
    have habsB : -|B| ≤ B := neg_abs_le B
    linarith

/-- Pointwise Cauchy–Schwarz bound `(2 Re(conj ψ₁ · ψ₂))² ≤ (‖ψ₁‖² + ‖ψ₂‖²)²` between spatial
Dirac current `J` and spinor norm density `N`. -/
theorem diracCurrent_sq_le_norm_sq_sum (ψ₁ ψ₂ : ℂ) :
    (2 * (conj ψ₁ * ψ₂).re) ^ 2 ≤ (‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2) ^ 2 := by
  have h1 : ‖ψ₁‖ ^ 2 = ψ₁.re ^ 2 + ψ₁.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    ring
  have h2 : ‖ψ₂‖ ^ 2 = ψ₂.re ^ 2 + ψ₂.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    ring
  have hre : (conj ψ₁ * ψ₂).re = ψ₁.re * ψ₂.re + ψ₁.im * ψ₂.im := by
    simp
  rw [h1, h2, hre]
  have hdiff : 0 ≤ ((ψ₁.re - ψ₂.re) ^ 2 + (ψ₁.im - ψ₂.im) ^ 2) *
      ((ψ₁.re + ψ₂.re) ^ 2 + (ψ₁.im + ψ₂.im) ^ 2) := by positivity
  nlinarith [hdiff]

/-- Completing the square in `A_x` bounds `diracProcaK0Energy` below by the effective radial
envelope `m N - (e² / (2 m_ph²)) N²` where `N = ‖ψ₁‖² + ‖ψ₂‖²`. -/
theorem diracProcaK0Energy_ge_envelope {m mph e : ℝ} (hmph : 0 < mph)
    (ψ₁ ψ₂ : ℂ) (Ax dAx : ℝ) :
    m * (‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2) - e ^ 2 / (2 * mph ^ 2) * (‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2) ^ 2 ≤
      diracProcaK0Energy m mph e ψ₁ ψ₂ Ax dAx := by
  unfold diracProcaK0Energy
  set N : ℝ := ‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2
  set J : ℝ := 2 * (conj ψ₁ * ψ₂).re
  have hJN : J ^ 2 ≤ N ^ 2 := diracCurrent_sq_le_norm_sq_sum ψ₁ ψ₂
  have hmph0 : mph ≠ 0 := ne_of_gt hmph
  have hmph2 : 0 < 2 * mph ^ 2 := by positivity
  have hsq_Ax : 0 ≤ (1 / 2 : ℝ) * mph ^ 2 * (Ax + e * J / mph ^ 2) ^ 2 := by positivity
  have hid : (1 / 2 : ℝ) * mph ^ 2 * Ax ^ 2 + e * Ax * J =
      (1 / 2 : ℝ) * mph ^ 2 * (Ax + e * J / mph ^ 2) ^ 2 - e ^ 2 / (2 * mph ^ 2) * J ^ 2 := by
    field_simp [hmph0]
    ring
  have hdAx : 0 ≤ (1 / 2 : ℝ) * dAx ^ 2 := by positivity
  have he2_nonneg : 0 ≤ e ^ 2 / (2 * mph ^ 2) := div_nonneg (sq_nonneg e) (le_of_lt hmph2)
  have hJ_le : e ^ 2 / (2 * mph ^ 2) * J ^ 2 ≤ e ^ 2 / (2 * mph ^ 2) * N ^ 2 :=
    mul_le_mul_of_nonneg_left hJN he2_nonneg
  linarith

/-- **Saddle-Barrier Lower Bound at `N_crit = m m_ph² / e²`**:
On the sphere `‖ψ₁‖² + ‖ψ₂‖² = m m_ph² / e²`, `diracProcaK0Energy ≥ m² m_ph² / (2 e²)`. -/
theorem diracProcaK0Energy_saddle_barrier {m mph e : ℝ}
    (hmph : 0 < mph) (he : e ≠ 0) (ψ₁ ψ₂ : ℂ) (Ax dAx : ℝ)
    (hN : ‖ψ₁‖ ^ 2 + ‖ψ₂‖ ^ 2 = m * mph ^ 2 / e ^ 2) :
    m ^ 2 * mph ^ 2 / (2 * e ^ 2) ≤ diracProcaK0Energy m mph e ψ₁ ψ₂ Ax dAx := by
  have henv := diracProcaK0Energy_ge_envelope (m := m) (e := e) hmph ψ₁ ψ₂ Ax dAx
  rw [hN] at henv
  have hmph0 : mph ≠ 0 := ne_of_gt hmph
  have heq : m * (m * mph ^ 2 / e ^ 2) - e ^ 2 / (2 * mph ^ 2) * (m * mph ^ 2 / e ^ 2) ^ 2 =
      m ^ 2 * mph ^ 2 / (2 * e ^ 2) := by
    field_simp [hmph0, he]
    ring
  linarith

/-- **Global Small-Data Trapping Below the `k = 0` Saddle Barrier**:
Along any continuous trajectory `(ψ₁(t), ψ₂(t), A_x(t), dA_x(t))` on `ℝ` with conserved energy
`E(t) ≤ E₀ < m² m_ph² / (2 e²)` and initial spinor norm `N(0) < m m_ph² / e²`, the spinor norm
remains strictly trapped below `m m_ph² / e²` for ALL `t : ℝ`. -/
theorem diracProcaK0_small_data_trapped {m mph e E0 : ℝ}
    (hmph : 0 < mph) (he : e ≠ 0)
    (hE0 : E0 < m ^ 2 * mph ^ 2 / (2 * e ^ 2))
    {ψ₁ ψ₂ : ℝ → ℂ} {Ax dAx : ℝ → ℝ}
    (hcontN : Continuous (fun s => ‖ψ₁ s‖ ^ 2 + ‖ψ₂ s‖ ^ 2))
    (hN0 : ‖ψ₁ 0‖ ^ 2 + ‖ψ₂ 0‖ ^ 2 < m * mph ^ 2 / e ^ 2)
    (hE : ∀ s, diracProcaK0Energy m mph e (ψ₁ s) (ψ₂ s) (Ax s) (dAx s) ≤ E0)
    (t : ℝ) :
    ‖ψ₁ t‖ ^ 2 + ‖ψ₂ t‖ ^ 2 < m * mph ^ 2 / e ^ 2 := by
  by_contra hlt
  have hnot : m * mph ^ 2 / e ^ 2 ≤ ‖ψ₁ t‖ ^ 2 + ‖ψ₂ t‖ ^ 2 := le_of_not_gt hlt
  set Ncrit : ℝ := m * mph ^ 2 / e ^ 2
  set N : ℝ → ℝ := fun s => ‖ψ₁ s‖ ^ 2 + ‖ψ₂ s‖ ^ 2
  rcases le_total 0 t with ht0 | ht_neg
  · have hmem : Ncrit ∈ N '' Set.Icc 0 t :=
      intermediate_value_Icc ht0 hcontN.continuousOn ⟨le_of_lt hN0, hnot⟩
    rcases hmem with ⟨s, _, hsN⟩
    have hbar := diracProcaK0Energy_saddle_barrier (m := m) hmph he (ψ₁ s) (ψ₂ s) (Ax s) (dAx s) hsN
    linarith [hE s]
  · have hmem : Ncrit ∈ N '' Set.Icc t 0 :=
      intermediate_value_Icc' ht_neg hcontN.continuousOn ⟨le_of_lt hN0, hnot⟩
    rcases hmem with ⟨s, _, hsN⟩
    have hbar := diracProcaK0Energy_saddle_barrier (m := m) hmph he (ψ₁ s) (ψ₂ s) (Ax s) (dAx s) hsN
    linarith [hE s]

/-! ## 3. Exact `k = 0` Stokes ODE & Universal `(t_* - t)⁻⁴` Blowup Asymptotics -/

/-- Leading blowup vector potential `A_x(τ) = 2 / (e τ)` for `τ = t_* - t > 0`. -/
noncomputable def blowupAx (e τ : ℝ) : ℝ :=
  2 / (e * τ)

/-- Leading blowup time derivative `dA_x/dt = 2 / (e τ²)` for `τ = t_* - t > 0`. -/
noncomputable def blowupDAx (e τ : ℝ) : ℝ :=
  2 / (e * τ ^ 2)

/-- Leading blowup spinor norm density `N(τ) = 6 / (m e² τ⁴)`. -/
noncomputable def blowupN (m e τ : ℝ) : ℝ :=
  6 / (m * e ^ 2 * τ ^ 4)

/-- Leading blowup chiral coherence `K(τ) = 6 / (m e² τ⁴)`. -/
noncomputable def blowupK (m e τ : ℝ) : ℝ :=
  6 / (m * e ^ 2 * τ ^ 4)

/-- Leading blowup Dirac spatial current `J(τ) = -4 / (e² τ³)`. -/
noncomputable def blowupJ (e τ : ℝ) : ℝ :=
  -4 / (e ^ 2 * τ ^ 3)

theorem hasDerivAt_const_div_const_mul_pow_tau {c d : ℝ} {n : ℕ} (hd : d ≠ 0)
    {tStar t : ℝ} (ht : t < tStar) :
    HasDerivAt (fun s : ℝ => c / (d * (tStar - s) ^ n))
      (c * ((n : ℝ) * (tStar - t) ^ (n - 1)) / (d * ((tStar - t) ^ n) ^ 2)) t := by
  have htau_pos : 0 < tStar - t := sub_pos.mpr ht
  have htau0 : tStar - t ≠ 0 := ne_of_gt htau_pos
  have htau := (hasDerivAt_const t tStar).sub (hasDerivAt_id t)
  have hpow := htau.pow n
  have hden := hpow.const_mul d
  have hden0 : d * (tStar - t) ^ n ≠ 0 := mul_ne_zero hd (pow_ne_zero n htau0)
  have hinv := hden.inv hden0
  have hdiv := hinv.const_mul c
  convert hdiv using 1
  · funext s
    dsimp
    rw [div_eq_mul_inv]
  · dsimp
    field_simp [hd, htau0]
    ring

/-- `d/dt A_x(t_* - t) = dA_x(t_* - t)` for `t < t_*` (`e ≠ 0`). -/
theorem hasDerivAt_blowupAx {e tStar t : ℝ} (he : e ≠ 0) (ht : t < tStar) :
    HasDerivAt (fun s => blowupAx e (tStar - s)) (blowupDAx e (tStar - t)) t := by
  have htau0 : tStar - t ≠ 0 := ne_of_gt (sub_pos.mpr ht)
  have h1 := hasDerivAt_const_div_const_mul_pow_tau (c := 2) (d := e) (n := 1) he ht
  unfold blowupAx blowupDAx
  convert h1 using 1
  · funext s
    rw [pow_one]
  · simp only [Nat.cast_one, Nat.reduceSub, pow_zero, pow_one]
    field_simp [he, htau0]

/-- Leading Proca acceleration balance `d²A_x/dt² = -e J` for `t < t_*` (`e ≠ 0`). -/
theorem hasDerivAt_blowupDAx_eq_neg_e_J {e tStar t : ℝ} (he : e ≠ 0) (ht : t < tStar) :
    HasDerivAt (fun s => blowupDAx e (tStar - s)) (-e * blowupJ e (tStar - t)) t := by
  have htau0 : tStar - t ≠ 0 := ne_of_gt (sub_pos.mpr ht)
  have h2 := hasDerivAt_const_div_const_mul_pow_tau (c := 2) (d := e) (n := 2) he ht
  unfold blowupDAx blowupJ
  convert h2 using 1
  simp only [Nat.cast_ofNat, Nat.reduceSub, pow_one]
  field_simp [he, htau0]
  ring

/-- Leading Stokes norm balance `dN/dt = 2 e A_x K` for `t < t_*` (`m > 0`, `e ≠ 0`). -/
theorem hasDerivAt_blowupN_balance {m e tStar t : ℝ}
    (hm : 0 < m) (he : e ≠ 0) (ht : t < tStar) :
    HasDerivAt (fun s => blowupN m e (tStar - s))
      (2 * e * blowupAx e (tStar - t) * blowupK m e (tStar - t)) t := by
  have hm0 : m ≠ 0 := ne_of_gt hm
  have hme0 : m * e ^ 2 ≠ 0 := mul_ne_zero hm0 (pow_ne_zero 2 he)
  have htau0 : tStar - t ≠ 0 := ne_of_gt (sub_pos.mpr ht)
  have h4 := hasDerivAt_const_div_const_mul_pow_tau (c := 6) (d := m * e ^ 2) (n := 4) hme0 ht
  unfold blowupN blowupAx blowupK
  convert h4 using 1
  simp only [Nat.cast_ofNat, Nat.reduceSub]
  field_simp [hm0, he, htau0]
  ring

/-- Exact Stokes current balance `dJ/dt = -2 m K` for `t < t_*` (`m > 0`, `e ≠ 0`). -/
theorem hasDerivAt_blowupJ_balance {m e tStar t : ℝ}
    (hm : 0 < m) (he : e ≠ 0) (ht : t < tStar) :
    HasDerivAt (fun s => blowupJ e (tStar - s))
      (-2 * m * blowupK m e (tStar - t)) t := by
  have hm0 : m ≠ 0 := ne_of_gt hm
  have he20 : e ^ 2 ≠ 0 := pow_ne_zero 2 he
  have htau0 : tStar - t ≠ 0 := ne_of_gt (sub_pos.mpr ht)
  have h3 := hasDerivAt_const_div_const_mul_pow_tau (c := -4) (d := e ^ 2) (n := 3) he20 ht
  unfold blowupJ blowupK
  convert h3 using 1
  simp only [Nat.cast_ofNat, Nat.reduceSub]
  field_simp [hm0, he, htau0]
  ring

/-- **Exact `τ⁻⁴` Energy Pole Cancellation**:
For any `m > 0`, `e ≠ 0`, and `τ > 0`, the `O(τ⁻⁴)` electric, Dirac mass, and interaction terms
cancel identically: `(1/2) (dA_x)² + m N + e A_x J = 2/(e² τ⁴) + 6/(e² τ⁴) - 8/(e² τ⁴) = 0`,
allowing finite-energy solutions to blow up as `(t_* - t)⁻⁴`. -/
theorem blowup_leading_energy_pole_cancellation {m e τ : ℝ}
    (hm : 0 < m) (he : e ≠ 0) (hτ : 0 < τ) :
    (1 / 2 : ℝ) * blowupDAx e τ ^ 2 + m * blowupN m e τ +
      e * blowupAx e τ * blowupJ e τ = 0 := by
  have hm0 : m ≠ 0 := ne_of_gt hm
  have hτ0 : τ ≠ 0 := ne_of_gt hτ
  unfold blowupDAx blowupN blowupAx blowupJ
  field_simp [hm0, he, hτ0]
  ring

/-! ## 4. Riemannian Dirac Spin-Statistics Trilemma (`07/QMExtra.html#CQD`) -/

/-- **Algebraic Antisymmetrization Sign Theorem (`07/QMExtra.html#CQD`, line 3958)**:
In any `ℂ`-algebra `A`, if `b` and `bStar` satisfy the Fermi anticommutator
`b * bStar + bStar * b = 1`, then `-(i/2) (b * bStar - bStar * b) = +i (bStar * b - (1/2) • 1)`
(opposite in sign to `-i (bStar * b - 1/2)`). -/
theorem fermionic_antisymmetrized_product {A : Type*} [Ring A] [Algebra ℂ A]
    {b bStar : A} (hcar : b * bStar + bStar * b = 1) :
    (-(Complex.I / 2)) • (b * bStar - bStar * b) =
      Complex.I • (bStar * b - (1 / 2 : ℂ) • (1 : A)) := by
  have hb : b * bStar = 1 - bStar * b := eq_sub_of_add_eq hcar
  have hdiff : b * bStar - bStar * b = (1 : A) - (2 : ℂ) • (bStar * b) := by
    rw [hb, sub_sub]
    congr 1
    rw [show (2 : ℂ) = 1 + 1 by norm_num, add_smul, one_smul]
  rw [hdiff, smul_sub, smul_smul, smul_sub, smul_smul]
  have hc1 : -(Complex.I / 2) * 2 = -Complex.I := by ring
  have hc2 : -(Complex.I / 2) = -(Complex.I * (1 / 2 : ℂ)) := by ring
  rw [hc1, hc2, neg_smul, neg_smul, sub_neg_eq_add, add_comm, ← sub_eq_add_neg]

/-- Star-ring specialization of `fermionic_antisymmetrized_product`. -/
theorem fermionic_antisymmetrized_product_star {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A]
    {b : A} (hcar : b * star b + star b * b = 1) :
    (-(Complex.I / 2)) • (b * star b - star b * b) =
      Complex.I • (star b * b - (1 / 2 : ℂ) • (1 : A)) :=
  fermionic_antisymmetrized_product hcar

/-- In any nontrivial `ℂ` *-algebra, for a nilpotent fermion mode (`b² = 0`, `{b, b*} = 1`),
the antisymmetrized canonical product is strictly distinct from Egan's `-i(b* b - 1/2)`. -/
theorem fermionic_antisymmetrized_ne_egan_sign {A : Type*} [Ring A] [StarRing A]
    [Algebra ℂ A] [Nontrivial A] {b : A}
    (hcar : b * star b + star b * b = 1) (hnil : b * b = 0) :
    (-(Complex.I / 2)) • (b * star b - star b * b) ≠
      (-Complex.I) • (star b * b - (1 / 2 : ℂ) • (1 : A)) := by
  intro heq
  rw [fermionic_antisymmetrized_product_star hcar] at heq
  set X : A := star b * b - (1 / 2 : ℂ) • (1 : A)
  have h2X : (2 * Complex.I) • X = 0 := by
    have hsub : Complex.I • X - (-Complex.I) • X = 0 := sub_eq_zero.mpr heq
    rw [← sub_smul] at hsub
    convert hsub using 2
    ring
  have hX0 : X = 0 := by
    have h2I : (2 * Complex.I : ℂ) ≠ 0 := mul_ne_zero two_ne_zero Complex.I_ne_zero
    calc
      X = ((2 * Complex.I)⁻¹ * (2 * Complex.I)) • X := by rw [inv_mul_cancel₀ h2I, one_smul]
      _ = (2 * Complex.I)⁻¹ • ((2 * Complex.I) • X) := by rw [mul_smul]
      _ = 0 := by rw [h2X, smul_zero]
  have hN : star b * b = (1 / 2 : ℂ) • (1 : A) := sub_eq_zero.mp hX0
  have hproj : (star b * b) * (star b * b) = star b * b := by
    have hb : b * star b = 1 - star b * b := eq_sub_of_add_eq hcar
    calc
      (star b * b) * (star b * b) = star b * (b * star b) * b := by simp only [mul_assoc]
      _ = star b * (1 - star b * b) * b := by rw [hb]
      _ = star b * b - star b * star b * (b * b) := by
            rw [mul_sub, mul_one, sub_mul]
            simp only [mul_assoc]
      _ = star b * b := by rw [hnil, mul_zero, sub_zero]
  rw [hN] at hproj
  have hquarter : ((1 / 2 : ℂ) • (1 : A)) * ((1 / 2 : ℂ) • (1 : A)) = (1 / 4 : ℂ) • (1 : A) := by
    rw [Algebra.smul_def, Algebra.smul_def]
    simp only [mul_one, ← map_mul]
    congr 1
    norm_num
  rw [hquarter] at hproj
  have hzero1 : (1 : A) = 0 := by
    have hdiff : ((1 / 4 : ℂ) - (1 / 2 : ℂ)) • (1 : A) = 0 := by
      rw [sub_smul, hproj, sub_self]
    calc
      (1 : A) = ((-4 : ℂ) * ((1 / 4 : ℂ) - (1 / 2 : ℂ))) • (1 : A) := by norm_num
      _ = (-4 : ℂ) • (((1 / 4 : ℂ) - (1 / 2 : ℂ)) • (1 : A)) := by rw [mul_smul]
      _ = 0 := by rw [hdiff, smul_zero]
  exact one_ne_zero hzero1

/-- Operator anticommutator `{X, Y} = X ∘ Y + Y ∘ X` on a `ℂ`-vector space. -/
def opAnticommutator {H : Type*} [AddCommGroup H] [Module ℂ H]
    (X Y : H →ₗ[ℂ] H) : H →ₗ[ℂ] H :=
  X.comp Y + Y.comp X

/-- Egan's rescaled antiparticle field mode `B̂ = √(m/E) b*` (`07/QMExtra.html#CQD`). -/
noncomputable def eganAntiparticleB {H : Type*} [AddCommGroup H] [Module ℂ H]
    (m E : ℝ) (bStar : H →ₗ[ℂ] H) : H →ₗ[ℂ] H :=
  ((Real.sqrt (m / E) : ℝ) : ℂ) • bStar

/-- Egan's rescaled antiparticle conjugate momentum `Π̂_B = -i √(E/m) b` (`07/QMExtra.html#CQD`). -/
noncomputable def eganAntiparticlePiB {H : Type*} [AddCommGroup H] [Module ℂ H]
    (m E : ℝ) (b : H →ₗ[ℂ] H) : H →ₗ[ℂ] H :=
  (-Complex.I * ((Real.sqrt (E / m) : ℝ) : ℂ)) • b

/-- Exact anticommutator relation `{B̂, Π̂_B} = -i {b, b*}` for `m > 0, E > 0`. -/
theorem eganAntiparticle_anticommutator {H : Type*} [AddCommGroup H] [Module ℂ H]
    {m E : ℝ} (hm : 0 < m) (hE : 0 < E) (b bStar : H →ₗ[ℂ] H) :
    opAnticommutator (eganAntiparticleB m E bStar) (eganAntiparticlePiB m E b) =
      (-Complex.I) • opAnticommutator b bStar := by
  have hprod : Real.sqrt (m / E) * Real.sqrt (E / m) = 1 := by
    rw [← Real.sqrt_mul (by positivity)]
    have hm0 : m ≠ 0 := ne_of_gt hm
    have hE0 : E ≠ 0 := ne_of_gt hE
    have h1 : m / E * (E / m) = 1 := by field_simp [hm0, hE0]
    rw [h1, Real.sqrt_one]
  have hc : ((Real.sqrt (m / E) : ℝ) : ℂ) * (-Complex.I * ((Real.sqrt (E / m) : ℝ) : ℂ)) =
      -Complex.I := by
    calc
      ((Real.sqrt (m / E) : ℝ) : ℂ) * (-Complex.I * ((Real.sqrt (E / m) : ℝ) : ℂ))
          = -Complex.I * (((Real.sqrt (m / E) * Real.sqrt (E / m) : ℝ) : ℂ)) := by
              push_cast; ring
      _ = -Complex.I := by rw [hprod]; simp
  unfold opAnticommutator eganAntiparticleB eganAntiparticlePiB
  ext v
  simp only [LinearMap.add_apply, LinearMap.comp_apply, LinearMap.smul_apply,
    LinearMap.map_smul, smul_smul]
  have hc' : (-Complex.I * ((Real.sqrt (E / m) : ℝ) : ℂ)) * ((Real.sqrt (m / E) : ℝ) : ℂ) =
      -Complex.I := by rw [mul_comm, hc]
  rw [hc, hc', ← smul_add, add_comm (bStar (b v)) (b (bStar v))]

/-- Positive-definiteness of `b* b` and `b b*` for any adjoint pair on a complex inner product space. -/
theorem adjoint_number_expectations_nonneg {H : Type*} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] {b bStar : H →ₗ[ℂ] H}
    (hadj : ∀ u w : H, @inner ℂ H _ (b u) w = @inner ℂ H _ u (bStar w)) (v : H) :
    (@inner ℂ H _ v (bStar (b v))).re = ‖b v‖ ^ 2 ∧
      (@inner ℂ H _ v (b (bStar v))).re = ‖bStar v‖ ^ 2 ∧
      0 ≤ (@inner ℂ H _ v (bStar (b v))).re ∧
      0 ≤ (@inner ℂ H _ v (b (bStar v))).re := by
  have h1 : @inner ℂ H _ v (bStar (b v)) = @inner ℂ H _ (b v) (b v) := (hadj v (b v)).symm
  have h2 : @inner ℂ H _ v (b (bStar v)) = @inner ℂ H _ (bStar v) (bStar v) := by
    calc
      @inner ℂ H _ v (b (bStar v)) = conj (@inner ℂ H _ (b (bStar v)) v) :=
        (inner_conj_symm _ _).symm
      _ = conj (@inner ℂ H _ (bStar v) (bStar v)) := by rw [hadj (bStar v) v]
      _ = @inner ℂ H _ (bStar v) (bStar v) := inner_conj_symm _ _
  have hre1 : (@inner ℂ H _ v (bStar (b v))).re = ‖b v‖ ^ 2 := by
    rw [h1, inner_self_eq_norm_sq_to_K]
    simp [sq]
  have hre2 : (@inner ℂ H _ v (b (bStar v))).re = ‖bStar v‖ ^ 2 := by
    rw [h2, inner_self_eq_norm_sq_to_K]
    simp [sq]
  exact ⟨hre1, hre2, by rw [hre1]; positivity, by rw [hre2]; positivity⟩

/-- **Strong Hilbert-Space Antiparticle CAR Dilemma**:
On any nonzero positive-definite complex inner product space `H`, NO adjoint operator pair
`(b, b*)` (whatever its own statistics) can satisfy Egan's antiparticle canonical
anticommutator `{B̂, Π̂_B} = +i • id` (`m > 0, E > 0`), because `{B̂, Π̂_B} = +i • id` forces
`{b, b*} = -id`, violating `0 ≤ ‖b v‖² + ‖b* v‖² = -‖v‖² < 0`. -/
theorem no_positive_norm_antiparticle_car {H : Type*} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [Nontrivial H] {m E : ℝ} (hm : 0 < m) (hE : 0 < E)
    (b bStar : H →ₗ[ℂ] H)
    (hadj : ∀ u w : H, @inner ℂ H _ (b u) w = @inner ℂ H _ u (bStar w)) :
    opAnticommutator (eganAntiparticleB m E bStar) (eganAntiparticlePiB m E b) ≠
      Complex.I • LinearMap.id := by
  intro hB
  rw [eganAntiparticle_anticommutator hm hE b bStar] at hB
  obtain ⟨v, hv⟩ := exists_ne (0 : H)
  have hv_app := LinearMap.congr_fun hB v
  simp only [opAnticommutator, LinearMap.smul_apply, LinearMap.add_apply,
    LinearMap.comp_apply, LinearMap.id_apply] at hv_app
  have hsum_v : b (bStar v) + bStar (b v) = -v := by
    calc
      b (bStar v) + bStar (b v)
          = (Complex.I * (-Complex.I)) • (b (bStar v) + bStar (b v)) := by simp
      _ = Complex.I • ((-Complex.I) • (b (bStar v) + bStar (b v))) := by rw [mul_smul]
      _ = Complex.I • (Complex.I • v) := by rw [hv_app]
      _ = (Complex.I * Complex.I) • v := by rw [smul_smul]
      _ = -v := by simp
  obtain ⟨hre1, hre2, _, _⟩ := adjoint_number_expectations_nonneg hadj v
  have hre_v : (@inner ℂ H _ v v).re = ‖v‖ ^ 2 := by
    rw [inner_self_eq_norm_sq_to_K]
    simp [sq]
  have hinner := congr_arg (fun w => (@inner ℂ H _ v w).re) hsum_v
  rw [inner_add_right, Complex.add_re, hre2, hre1, inner_neg_right, Complex.neg_re,
    hre_v] at hinner
  have hv_pos : 0 < ‖v‖ ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hv)
  have hnonneg : 0 ≤ ‖bStar v‖ ^ 2 + ‖b v‖ ^ 2 := by positivity
  linarith

/-- Operator commutator `[X, Y] = X Y - Y X` on any `ℂ`-vector space. -/
def opCommutator {V : Type*} [AddCommGroup V] [Module ℂ V]
    (X Y : V →ₗ[ℂ] V) : V →ₗ[ℂ] V :=
  X.comp Y - Y.comp X

/-- Canonical Riemannian Dirac antiparticle mode Hamiltonian `Ĥ_B = E (b b*) + c₀ • id`
(`07/QMExtra.html#CQD`), allowing an arbitrary c-number ordering constant `c₀ : ℂ` (e.g.
`c₀ = -E/2` under uniform graded antisymmetrization, giving `-E b* b` under `{b, b*} = 1`,
or `c₀ = 0` before ordering shifts). Notice `[Ĥ_B, b*]` is independent of `c₀`. -/
def diracAntiparticleHamiltonian {V : Type*} [AddCommGroup V] [Module ℂ V]
    (E : ℝ) (c0 : ℂ) (b bStar : V →ₗ[ℂ] V) : V →ₗ[ℂ] V :=
  (E : ℂ) • (b.comp bStar) + c0 • LinearMap.id

/-- **Riemannian Dirac Spin-Statistics Trilemma (`07/QMExtra.html#CQD`)**:
For `E > 0` and any vacuum shift `c₀ : ℂ`, NO inner-product representation `(H, b, b*)` can
simultaneously satisfy all three of:
1. **Pauli exclusion**: `b* ∘ b* = 0` with `b* ≠ 0` (nontrivial nilpotent creation operator),
2. **Positive-definite Hilbert space**: `⟨b u, w⟩ = ⟨u, b* w⟩` in a positive-definite inner product,
3. **Positive antiparticle excitation energy / Dirac Heisenberg evolution**:
   `[Ĥ_B, b*] = +E • b*` for the canonical Riemannian Dirac mode Hamiltonian
   `Ĥ_B = E (b b*) + c₀ • id`.

Every single horn is indispensable:
- Dropping (3) holds on `ℂ²` with standard Fermi CAR `{b, b*} = +1` (`[Ĥ_B, b*] = -E b*`).
- Dropping (2) holds on Krein `ℂ²` with ghost CAR `{b, b*} = -1` (`[Ĥ_B, b*] = +E b*`).
- Dropping (1) holds on bosonic `ℓ²(ℕ)` with `[b, b*] = +1` (`Ĥ_B = E(b* b + 1) + c₀`, `[Ĥ_B, b*] = +E b*`). -/
theorem riemannian_spin_statistics_trilemma {H : Type*} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] {E : ℝ} (hE : 0 < E) (c0 : ℂ) :
    ¬ ∃ (b bStar : H →ₗ[ℂ] H),
      (bStar.comp bStar = 0 ∧ bStar ≠ 0) ∧
      (∀ u w : H, @inner ℂ H _ (b u) w = @inner ℂ H _ u (bStar w)) ∧
      opCommutator (diracAntiparticleHamiltonian E c0 b bStar) bStar = (E : ℂ) • bStar := by
  rintro ⟨b, bStar, ⟨hb2, hb_ne⟩, hadj, hcomm⟩
  have hex : ∃ v : H, bStar v ≠ 0 := by
    by_contra hall
    apply hb_ne
    ext v
    by_contra hv
    exact hall ⟨v, hv⟩
  obtain ⟨v, hv⟩ := hex
  have hbb0 : bStar (bStar v) = 0 := by
    have h0 := LinearMap.congr_fun hb2 v
    simpa [LinearMap.comp_apply] using h0
  have hv_comm := LinearMap.congr_fun hcomm v
  simp only [opCommutator, diracAntiparticleHamiltonian, LinearMap.sub_apply,
    LinearMap.add_apply, LinearMap.comp_apply, LinearMap.smul_apply, LinearMap.id_apply,
    map_add, map_smul, hbb0, map_zero, smul_zero, zero_add] at hv_comm
  have hE_ne : (E : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hE)
  have hsum0 : (E : ℂ) • (bStar (b (bStar v)) + bStar v) = 0 := by
    rw [smul_add, ← hv_comm]
    abel
  have hxy : bStar (b (bStar v)) + bStar v = 0 :=
    (smul_eq_zero.mp hsum0).resolve_left hE_ne
  set w : H := bStar v
  have hneg_w : bStar (b w) = -w := eq_neg_of_add_eq_zero_left hxy
  obtain ⟨hre1, _, _, _⟩ := adjoint_number_expectations_nonneg hadj w
  have hre_w : (@inner ℂ H _ w w).re = ‖w‖ ^ 2 := by
    rw [inner_self_eq_norm_sq_to_K]
    simp [sq]
  have hinner := congr_arg (fun u => (@inner ℂ H _ w u).re) hneg_w
  rw [hre1, inner_neg_right, Complex.neg_re, hre_w] at hinner
  have hw_pos : 0 < ‖w‖ ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hv)
  have hnonneg : 0 ≤ ‖b w‖ ^ 2 := by positivity
  linarith

/-- Specialization of `riemannian_spin_statistics_trilemma` to bounded Hilbert-space operators
satisfying standard Fermi CAR `{b, b†} = id` and `b†² = 0` on any nontrivial Hilbert space. -/
theorem hilbert_space_spin_statistics_trilemma {H : Type*} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] [Nontrivial H]
    {E : ℝ} (hE : 0 < E) (c0 : ℂ) (b : H →L[ℂ] H) :
    ¬ ((opAnticommutator b.toLinearMap b.adjoint.toLinearMap = LinearMap.id ∧
        b.adjoint.toLinearMap.comp b.adjoint.toLinearMap = 0) ∧
       opCommutator (diracAntiparticleHamiltonian E c0 b.toLinearMap b.adjoint.toLinearMap)
         b.adjoint.toLinearMap = (E : ℂ) • b.adjoint.toLinearMap) := by
  rintro ⟨⟨hcar, hb2⟩, hcomm⟩
  have hb_ne : b.adjoint.toLinearMap ≠ 0 := by
    intro hzero
    obtain ⟨v, hv⟩ := exists_ne (0 : H)
    have hv_car := LinearMap.congr_fun hcar v
    simp [opAnticommutator, hzero] at hv_car
    exact hv hv_car.symm
  refine riemannian_spin_statistics_trilemma hE c0
    ⟨b.toLinearMap, b.adjoint.toLinearMap, ⟨hb2, hb_ne⟩, ?_, hcomm⟩
  intro u w
  exact (ContinuousLinearMap.adjoint_inner_right b u w).symm

/-- **Non-vacuity Witness 1 (Horns 1 + 3 hold without Horn 2)**:
On `ℂ × ℂ` without the positive-definite adjoint constraint, ghost CAR `{b, b*} = -id`
(`b(z₁, z₂) = (-z₂, 0)`, `b*(z₁, z₂) = (0, z₁)`) satisfies Pauli nilpotency `b*² = 0`, `b* ≠ 0`
AND positive antiparticle excitation energy `[Ĥ_B, b*] = +E • b*`! -/
theorem spin_statistics_witness_krein_ghost {E : ℝ} (c0 : ℂ) :
    ∃ (b bStar : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ)),
      (bStar.comp bStar = 0 ∧ bStar ≠ 0) ∧
      opCommutator (diracAntiparticleHamiltonian E c0 b bStar) bStar = (E : ℂ) • bStar := by
  let b : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ) :=
    { toFun := fun z => (-z.2, 0)
      map_add' := fun x y => Prod.ext (by simp; ring) (by simp)
      map_smul' := fun r x => Prod.ext (by simp) (by simp) }
  let bStar : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ) :=
    { toFun := fun z => (0, z.1)
      map_add' := fun x y => Prod.ext (by simp) (by simp)
      map_smul' := fun r x => Prod.ext (by simp) (by simp) }
  refine ⟨b, bStar, ⟨?_, ?_⟩, ?_⟩
  · exact LinearMap.ext fun z => Prod.ext (by simp [bStar]) (by simp [bStar])
  · intro h0
    have h1 := LinearMap.congr_fun h0 (1, 0)
    simp [bStar] at h1
  · exact LinearMap.ext fun z => Prod.ext
      (by simp [opCommutator, diracAntiparticleHamiltonian, b, bStar])
      (by simp [opCommutator, diracAntiparticleHamiltonian, b, bStar])

/-- **Non-vacuity Witness 2 (Horns 1 + 2 hold on Euclidean `ℂ²` when Horn 3 flips sign to `-E`)**:
Standard positive-norm Fermi operators `b(z₁, z₂) = (z₂, 0)`, `b*(z₁, z₂) = (0, z₁)` satisfy
`b*² = 0`, `b* ≠ 0`, `{b, b*} = +id`, and `[Ĥ_B, b*] = -E • b*`. -/
theorem spin_statistics_witness_negative_energy {E : ℝ} (c0 : ℂ) :
    ∃ (b bStar : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ)),
      (bStar.comp bStar = 0 ∧ bStar ≠ 0) ∧
      opAnticommutator b bStar = LinearMap.id ∧
      opCommutator (diracAntiparticleHamiltonian E c0 b bStar) bStar = -(E : ℂ) • bStar := by
  let b : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ) :=
    { toFun := fun z => (z.2, 0)
      map_add' := fun x y => Prod.ext (by simp) (by simp)
      map_smul' := fun r x => Prod.ext (by simp) (by simp) }
  let bStar : (ℂ × ℂ) →ₗ[ℂ] (ℂ × ℂ) :=
    { toFun := fun z => (0, z.1)
      map_add' := fun x y => Prod.ext (by simp) (by simp)
      map_smul' := fun r x => Prod.ext (by simp) (by simp) }
  refine ⟨b, bStar, ⟨?_, ?_⟩, ?_, ?_⟩
  · exact LinearMap.ext fun z => Prod.ext (by simp [bStar]) (by simp [bStar])
  · intro h0
    have h1 := LinearMap.congr_fun h0 (1, 0)
    simp [bStar] at h1
  · exact LinearMap.ext fun z => Prod.ext
      (by simp [opAnticommutator, b, bStar])
      (by simp [opAnticommutator, b, bStar])
  · exact LinearMap.ext fun z => Prod.ext
      (by simp [opCommutator, diracAntiparticleHamiltonian, b, bStar])
      (by simp [opCommutator, diracAntiparticleHamiltonian, b, bStar])

end

end Orthogonal.Dirac
