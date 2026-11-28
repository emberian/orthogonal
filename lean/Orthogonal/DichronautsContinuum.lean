module

public import Mathlib.Analysis.Calculus.LocalExtr.Basic
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.NumberTheory.Real.Irrational
public import Mathlib.Algebra.QuadraticDiscriminant
public import Mathlib.Analysis.Complex.Polynomial.Basic
public import Mathlib.Tactic

/-! # Acoustic pencils in indefinite signature

The planar symbol uses engineering shear strain. The null coordinates below are
unnormalized, so the trace and determinant acquire factors of two and four.
-/

@[expose] public noncomputable section

namespace Orthogonal.Dichronauts
open Matrix Filter
open scoped Matrix Topology

abbrev PlaneMatrix := Matrix (Fin 2) (Fin 2) ℝ
abbrev Modulus := Matrix (Fin 3) (Fin 3) ℝ

def planeMetric : PlaneMatrix := !![1, 0; 0, -1]

/-- Columns of the strain map for a covariant polarization. -/
def strainMap (x y : ℝ) : Matrix (Fin 3) (Fin 2) ℝ := !![x, 0; y, x; 0, y]

def acousticQ (M : Modulus) (x y : ℝ) : PlaneMatrix :=
  (strainMap x y * planeMetric)ᵀ * M * (strainMap x y * planeMetric)

def acousticB (M : Modulus) (x y : ℝ) : PlaneMatrix := planeMetric * acousticQ M x y

def nullBasis : PlaneMatrix := !![1, 1; 1, -1]
def nullStrainBasis : Modulus := !![1, 1, 1; 2, 0, -2; 1, -1, 1]

/-- Changing both the covector and polarization induces the indicated change
of basis on the three strain coordinates. -/
theorem strain_null_coordinates (x y : ℝ) :
    strainMap (x + y) (x - y) * nullBasis = nullStrainBasis * strainMap x y := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [strainMap, nullBasis, nullStrainBasis, Matrix.mul_apply, Fin.sum_univ_three,
      Fin.sum_univ_two] <;> ring

def form (a b c x y : ℝ) := a*x^2 + 2*b*x*y + c*y^2
def mixed (b h d x y : ℝ) := b*x^2 + h*x*y + d*y^2

private theorem null_entries (L : Modulus) (hL : L.IsSymm) (x y : ℝ) :
    let A := (strainMap x y)ᵀ * L * strainMap x y
    A 0 0 = form (L 0 0) (L 0 1) (L 1 1) x y ∧
    A 0 1 = mixed (L 0 1) (L 0 2 + L 1 1) (L 1 2) x y ∧
    A 1 1 = form (L 1 1) (L 1 2) (L 2 2) x y := by
  simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three]
  simp [strainMap, form, mixed, hL.apply 0 1, hL.apply 1 2]
  exact ⟨by ring, by ring, by ring⟩

private theorem null_pencil (A : PlaneMatrix) (hA : A.IsSymm) :
    let N := nullBasisᵀ * A * nullBasis
    (A * planeMetric).trace = N 0 1 ∧
    4*(A * planeMetric).det = (N 0 1)^2 - N 0 0*N 1 1 := by
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.det_fin_two, Matrix.mul_apply,
    Matrix.transpose_apply, Fin.sum_univ_two]
  simp [nullBasis, planeMetric, hA.apply 0 1]
  constructor <;> ring

/-- The coefficients of the physical characteristic polynomial in null coordinates. -/
theorem acoustic_null_invariants (M : Modulus) (hM : M.IsSymm) (x y : ℝ) :
    let L := nullStrainBasisᵀ * M * nullStrainBasis
    let P := form (L 0 0) (L 0 1) (L 1 1) x y
    let R := mixed (L 0 1) (L 0 2 + L 1 1) (L 1 2) x y
    let S := form (L 1 1) (L 1 2) (L 2 2) x y
    let B := acousticB M (x+y) (x-y)
    B.trace = R ∧ 4 * B.det = R^2 - P*S := by
  let T := strainMap (x+y) (x-y)
  let A := Tᵀ * M * T
  let L := nullStrainBasisᵀ * M * nullStrainBasis
  have hA : A.IsSymm := by simp [A, Matrix.IsSymm, Matrix.transpose_mul, hM.eq, Matrix.mul_assoc]
  have hL : L.IsSymm := by simp [L, Matrix.IsSymm, Matrix.transpose_mul, hM.eq, Matrix.mul_assoc]
  have coords : (strainMap x y)ᵀ * L * strainMap x y = nullBasisᵀ * A * nullBasis := calc
    _ = (nullStrainBasis * strainMap x y)ᵀ * M * (nullStrainBasis * strainMap x y) := by
      simp [L, Matrix.transpose_mul, Matrix.mul_assoc]
    _ = _ := by rw [← strain_null_coordinates]; simp [T, A, Matrix.transpose_mul, Matrix.mul_assoc]
  have cancel : planeMetric * planeMetricᵀ = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> norm_num [planeMetric, Matrix.mul_apply, Fin.sum_univ_two]
  have pencil : acousticB M (x+y) (x-y) = A * planeMetric := by
    simp only [acousticB, acousticQ, Matrix.transpose_mul, A, T, ← Matrix.mul_assoc,
      cancel, Matrix.one_mul]
  obtain ⟨hp, hr, hs⟩ := null_entries L hL x y
  rw [coords] at hp hr hs
  dsimp only
  rw [pencil]
  simpa only [hp, hr, hs] using null_pencil A hA

/-- A simple zero of one factor of a nonnegative product must also kill the other. -/
private theorem common_zero {p q : ℝ → ℝ} {x v w : ℝ}
    (hp : HasDerivAt p v x) (hq : HasDerivAt q w x) (h : ∀ t, 0 ≤ p t * q t)
    (hz : p x = 0) (hv : v ≠ 0) : q x = 0 := by
  have hmin : IsLocalMin (fun t => p t * q t) x :=
    Filter.Eventually.of_forall (fun t => by simpa [hz] using h t)
  simpa [hz, hv] using hmin.hasDerivAt_eq_zero (hp.mul hq)

private theorem form_dx (a b c x y : ℝ) :
    HasDerivAt (fun t => form a b c t y) (2*a*x + 2*b*y) x := by
  unfold form
  convert (((((hasDerivAt_id x).pow 2).const_mul a).add
    (((hasDerivAt_id x).const_mul (2*b)).mul_const y)).add_const (c*y^2)) using 1
  · funext t; dsimp
  · dsimp; ring

/-- Two indefinite binary quadratics whose product is nonnegative share their
two real zero lines. The positive mixed coefficients fix the proportionality. -/
private theorem proportional {a b c d f : ℝ} (hb : 0 < b)
    (hind : a*c < b^2)
    (h : ∀ x y, 0 ≤ form a b c x y * form c d f x y) :
    ∀ x y, form c d f x y = (d/b) * form a b c x y := by
  by_cases ha : a = 0
  · subst a
    have swap (i j k x y : ℝ) : form i j k x y = form k j i y x := by unfold form; ring
    have hc := common_zero (form_dx c b 0 0 1) (form_dx f d c 0 1)
      (fun t => by simpa only [← swap 0 b c 1 t, ← swap c d f 1 t] using h 1 t)
      (by simp [form]) (by linarith)
    simp [form] at hc
    subst c
    have hf := common_zero (form_dx 0 b 0 0 1) (form_dx 0 d f 0 1)
      (fun t => h t 1) (by simp [form]) (by linarith)
    simp [form] at hf
    subst f
    intro x y
    unfold form
    field_simp
    ring
  · let s := Real.sqrt (b^2-a*c)
    have hs : 0 < s := Real.sqrt_pos.2 (by linarith)
    have hs2 : s^2 = b^2-a*c := Real.sq_sqrt (by linarith)
    have root (u : ℝ) (hu : u^2 = b^2-a*c) (hn : u ≠ 0) :
        (2*(a*d-c*b))*((u-b)/a) + (a*f-c^2) = 0 := by
      let x := (u-b)/a
      have hx : a*x = u-b := by dsimp [x]; field_simp
      have hp : form a b c x 1 = 0 := by
        apply mul_left_cancel₀ ha
        simp only [mul_zero, form, mul_one, one_pow]
        linear_combination (a*x + u+b)*hx + hu
      have hq := common_zero (form_dx a b c x 1) (form_dx c d f x 1)
        (fun t => h t 1) hp (by intro he; apply hn; linarith)
      change 2*(a*d-c*b)*x + (a*f-c^2) = 0
      unfold form at hp hq
      linear_combination a*hq - c*hp
    have hp := root s hs2 hs.ne'
    have hn := root (-s) (by nlinarith) (neg_ne_zero.mpr hs.ne')
    have hab : a*d-c*b = 0 := by
      field_simp [ha] at hp hn
      apply (mul_eq_zero.mp (_ : (a*d-c*b)*s = 0)).resolve_right hs.ne'
      linarith only [hp, hn]
    rw [hab] at hp
    have hac : a*f=c^2 := by linarith
    intro x y
    unfold form
    field_simp [hb.ne']
    apply mul_left_cancel₀ ha
    linear_combination -(a*x^2 + c*y^2)*hab + b*y^2*(hac)

private theorem null_obstruction (a b c h d f : ℝ)
    (good : ∀ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) →
      0 < mixed b h d x y ∧
      form a b c x y * form c d f x y < (mixed b h d x y)^2 ∧
      0 ≤ form a b c x y * form c d f x y) : False := by
  have h₁ := good 1 0 (by norm_num)
  have h₂ := good 0 1 (by norm_num)
  simp [form, mixed] at h₁ h₂
  have prod_nonneg (x y : ℝ) : 0 ≤ form a b c x y * form c d f x y := by
    by_cases hn : x ≠ 0 ∨ y ≠ 0
    · exact (good x y hn).2.2
    · push Not at hn
      simp [hn.1, hn.2, form]
  have prop := proportional h₁.1 h₁.2.1 prod_nonneg
  let m := Real.sqrt (d/b)
  have hm : 0 < m := Real.sqrt_pos.2 (div_pos h₂.1 h₁.1)
  have hm2 : m^2 = d/b := Real.sq_sqrt (div_pos h₂.1 h₁.1).le
  have bounds (x y : ℝ) (hn : x ≠ 0 ∨ y ≠ 0) :
      -(mixed b h d x y) < m * form a b c x y ∧
      m * form a b c x y < mixed b h d x y := by
    obtain ⟨hr, hlt, _⟩ := good x y hn
    rw [prop, ← hm2] at hlt
    have : (m * form a b c x y)^2 < (mixed b h d x y)^2 := by nlinarith only [hlt]
    exact abs_lt.mp ((sq_lt_sq.mp this).trans_eq (abs_of_pos hr))
  have opposite (x y : ℝ) (hn : x ≠ 0 ∨ y ≠ 0) :
      0 < m^2 * form a b c x y + 2*m*mixed b h d x y + form c d f x y ∧
      m^2 * form a b c x y - 2*m*mixed b h d x y + form c d f x y < 0 := by
    obtain ⟨hl, hu⟩ := bounds x y hn
    rw [prop, ← hm2]
    constructor <;> nlinarith only [mul_pos hm (sub_pos.mpr hl), mul_pos hm (sub_pos.mpr hu)]
  have plus := (opposite m (-1) (Or.inl hm.ne')).1
  have minus := (opposite m 1 (Or.inl hm.ne')).2
  unfold form mixed at plus minus
  linarith only [plus, minus]

/-- Arbitrary symmetric stress-free moduli fail the positive-real spectrum
test at some real, nonzero covector in the original diagonal-metric coordinates. -/
theorem stress_free_plane_no_go (M : Modulus) (hM : M.IsSymm) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧
      let B := acousticB M x y
      B.trace ≤ 0 ∨ B.det ≤ 0 ∨ B.trace^2 - 4*B.det < 0 := by
  by_contra! hall
  let L := nullStrainBasisᵀ * M * nullStrainBasis
  apply null_obstruction (L 0 0) (L 0 1) (L 1 1) (L 0 2 + L 1 1) (L 1 2) (L 2 2)
  intro x y hn
  have hn' : x+y ≠ 0 ∨ x-y ≠ 0 := by contrapose! hn; constructor <;> linarith [hn.1, hn.2]
  have hgood := hall (x+y) (x-y) hn'
  dsimp only at hgood
  push Not at hgood
  obtain ⟨ht, hdet⟩ := acoustic_null_invariants M hM x y
  change _ = mixed (L 0 1) (L 0 2 + L 1 1) (L 1 2) x y at ht
  change 4 * _ = (mixed (L 0 1) (L 0 2 + L 1 1) (L 1 2) x y)^2 -
    form (L 0 0) (L 0 1) (L 1 1) x y * form (L 1 1) (L 1 2) (L 2 2) x y at hdet
  rw [ht] at hgood
  exact ⟨hgood.1, by linarith [hgood.2.1], by linarith [hgood.2.2]⟩

/-! ## Nonpositive prestress and transverse arch modes -/

def prestressForm (S : PlaneMatrix) (x y : ℝ) : ℝ :=
  x * (S 0 0 * x + S 0 1 * y) + y * (S 1 0 * x + S 1 1 * y)

def acousticQWithPrestress (M : Modulus) (S : PlaneMatrix) (x y : ℝ) : PlaneMatrix :=
  prestressForm S x y • planeMetric + acousticQ M x y

def acousticBWithPrestress (M : Modulus) (S : PlaneMatrix) (x y : ℝ) : PlaneMatrix :=
  planeMetric * acousticQWithPrestress M S x y

theorem acousticBWithPrestress_shift (M : Modulus) (S : PlaneMatrix) (x y : ℝ) :
    acousticBWithPrestress M S x y = prestressForm S x y • 1 + acousticB M x y := by
  have hg : planeMetric * planeMetric = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> norm_num [planeMetric, Matrix.mul_apply, Fin.sum_univ_two]
  simp [acousticBWithPrestress, acousticQWithPrestress, acousticB, mul_add, hg]

private theorem plane_shift_invariants (B : PlaneMatrix) (s : ℝ) :
    (s • (1 : PlaneMatrix) + B).trace = 2*s + B.trace ∧
    (s • (1 : PlaneMatrix) + B).det = s*(s + B.trace) + B.det := by
  simp [Matrix.trace, Fin.sum_univ_two, Matrix.det_fin_two]
  constructor <;> ring

/-- The bad covector for the stress-free modulus also fails after any
nonpositive scalar shift. Only the quadratic part of the prestress enters. -/
theorem nonpos_prestress_plane_no_go (M : Modulus) (hM : M.IsSymm) (S : PlaneMatrix)
    (hS : ∀ x y, prestressForm S x y ≤ 0) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧
      let B := acousticBWithPrestress M S x y
      B.trace ≤ 0 ∨ B.det ≤ 0 ∨ B.trace^2 - 4*B.det < 0 := by
  obtain ⟨x, y, hn, h⟩ := stress_free_plane_no_go M hM
  refine ⟨x, y, hn, ?_⟩
  dsimp only at h ⊢
  rw [acousticBWithPrestress_shift]
  let B := acousticB M x y
  let s := prestressForm S x y
  obtain ⟨ht, hd⟩ := plane_shift_invariants B s
  rw [ht, hd]
  have hs : s ≤ 0 := hS x y
  change B.trace ≤ 0 ∨ B.det ≤ 0 ∨ B.trace^2 - 4*B.det < 0 at h
  rcases h with h | h | h
  · exact Or.inl (by linarith)
  · by_cases ht' : 2*s + B.trace ≤ 0
    · exact Or.inl ht'
    · have hsum : 0 ≤ s + B.trace := by linarith
      exact Or.inr (Or.inl (add_nonpos (mul_nonpos_of_nonpos_of_nonneg hs hsum) h))
  · exact Or.inr (Or.inr (by linarith only [h]))

/-- Ring thrust in the tangent direction has a negative-square quadratic form. -/
theorem compressive_ring_prestress (H : ℝ) (hH : 0 ≤ H) (r : Fin 2 → ℝ) (x y : ℝ) :
    prestressForm ((-H) • Matrix.vecMulVec r r) x y ≤ 0 := by
  calc
    _ = -H * (r 0*x + r 1*y)^2 := by simp [prestressForm, Matrix.vecMulVec]; ring
    _ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hH) (sq_nonneg _)

theorem compressive_arch_transverse_buckling {T m : ℝ} (hT : T < 0) (hm : 0 < m)
    {N q : ℕ} (hN : 2 ≤ N) (hq : 1 ≤ q) (hqN : q ≤ N - 1) :
    (4*T/m) * Real.sin (q * Real.pi / (2*N))^2 < 0 := by
  have hq' : 0 < (q : ℝ) := by exact_mod_cast hq
  have hqN' : (q : ℝ) < N := by exact_mod_cast (show q < N by omega)
  have hp := Real.pi_pos
  have hs : 0 < Real.sin (q * Real.pi / (2*N)) := by
    apply Real.sin_pos_of_pos_of_lt_pi (by positivity)
    apply (div_lt_iff₀ (by positivity)).2
    nlinarith [mul_lt_mul_of_pos_right hqN' hp, mul_pos hq' hp]
  exact mul_neg_of_neg_of_pos (div_neg_of_neg_of_pos (by linarith) hm) (sq_pos_of_pos hs)

def sharpModulus : Modulus := !![3, 1, 0; 1, 0, -1; 0, -1, -3]

theorem sharpModulus_symmetric : sharpModulus.IsSymm := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

theorem sharp_invariants (x y : ℝ) :
    let B := acousticB sharpModulus x y
    B.trace = 3*(x^2+y^2)+4*x*y ∧ B.det = (x^2+3*x*y+y^2)^2 ∧
      B.trace^2-4*B.det = 5*(x^2-y^2)^2 := by
  simp only [acousticB, acousticQ, Matrix.trace, Matrix.diag_apply,
    Matrix.det_fin_two, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three, Fin.sum_univ_two]
  simp [planeMetric, strainMap, sharpModulus]
  exact ⟨by ring, by ring, by ring⟩

/-- In the slope chart (1,y) the two real failures are exactly the quadratic
irrational directions. The remaining projective direction (0,1) has determinant one. -/
theorem sharp_zero_slopes (y : ℝ) :
    (acousticB sharpModulus 1 y).det = 0 ↔
      y = (-3 + Real.sqrt 5)/2 ∨ y = (-3 - Real.sqrt 5)/2 := by
  rw [(sharp_invariants 1 y).2.1, sq_eq_zero_iff]
  have hΔ : discrim (1:ℝ) 3 1 = Real.sqrt 5 * Real.sqrt 5 := by
    rw [Real.mul_self_sqrt (by norm_num : (0:ℝ) ≤ 5)]
    norm_num [discrim]
  simpa [sq, add_comm, add_left_comm, add_assoc] using
    quadratic_eq_zero_iff (one_ne_zero : (1:ℝ) ≠ 0) hΔ y

theorem sharp_rational_directions (x y : ℚ) (hn : x ≠ 0 ∨ y ≠ 0) :
    let B := acousticB sharpModulus x y
    0 < B.trace ∧ 0 < B.det ∧ 0 ≤ B.trace^2 - 4*B.det := by
  dsimp only
  obtain ⟨ht, hd, hΔ⟩ := sharp_invariants (x : ℝ) (y : ℝ)
  rw [hΔ, ht, hd]
  have hnorm : 0 < (x:ℝ)^2 + (y:ℝ)^2 := by
    rcases hn with hx | hy
    · have hx' : (x:ℝ) ≠ 0 := by exact_mod_cast hx
      positivity
    · have hy' : (y:ℝ) ≠ 0 := by exact_mod_cast hy
      positivity
  refine ⟨by nlinarith [sq_nonneg ((x:ℝ)+y)], sq_pos_of_ne_zero ?_, by positivity⟩
  intro he
  have hy : y ≠ 0 := by
    rintro rfl
    push_cast at he hnorm
    nlinarith
  let q := (2*x+3*y)/y
  have hq : (q:ℝ)^2 = 5 := by
    change (((2*x+3*y)/y : ℚ):ℝ)^2 = 5
    push_cast
    field_simp [show (y:ℝ) ≠ 0 by exact_mod_cast hy]
    linarith only [he]
  have hirr : Irrational (Real.sqrt 5) := by norm_num
  apply hirr
  refine ⟨|q|, ?_⟩
  rw [Rat.cast_abs, ← Real.sqrt_sq_eq_abs, hq]

theorem sharp_integer_directions (x y : ℤ) (hn : x ≠ 0 ∨ y ≠ 0) :
    let B := acousticB sharpModulus x y
    0 < B.trace ∧ 0 < B.det ∧ 0 ≤ B.trace^2 - 4*B.det := by
  simpa using sharp_rational_directions (x:ℚ) (y:ℚ) (by exact_mod_cast hn)

/-! ## The prestressed three-dimensional solid -/

def grainMatrix : Modulus := !![4, 3, 2; 3, 2, 1; 2, 1, 1]

/-- Modulus on the three normal strains and three engineering shear strains.
For each pair, the normal cross term cancels the mixed term from shear. -/
def grainEnergy (xx yy uu xy xu yu : ℝ) : ℝ :=
  grainMatrix 0 0 * xx^2 + grainMatrix 1 1 * yy^2 + grainMatrix 2 2 * uu^2 +
  grainMatrix 0 1 * (xy^2 - 2*xx*yy) + grainMatrix 0 2 * (xu^2 - 2*xx*uu) +
  grainMatrix 1 2 * (yu^2 - 2*yy*uu)

def grainDiagonal (x y u : ℝ) : Fin 3 → ℝ := grainMatrix *ᵥ ![x^2, y^2, u^2]

def spaceMetric : Modulus := diagonal ![1, 1, -1]

def grainQ (x y u : ℝ) : Modulus :=
  (3*(x^2+y^2+u^2)) • spaceMetric + diagonal (grainDiagonal x y u)

/-- The acoustic form evaluated on an arbitrary displacement polarization.
Lowering the polarization's third index supplies the minus sign in its strain. -/
theorem grain_acoustic_from_energy (x y u p q v : ℝ) :
    grainEnergy (x*p) (y*q) (-u*v) (x*q+y*p) (u*p-x*v) (u*q-y*v) +
      3*(x^2+y^2+u^2)*(p^2+q^2-v^2) =
      ![p,q,v] ⬝ᵥ (grainQ x y u *ᵥ ![p,q,v]) := by
  simp [grainEnergy, grainQ, spaceMetric, grainDiagonal, grainMatrix, mulVec, dotProduct,
    Fin.sum_univ_three, Matrix.diagonal_apply]
  ring

/-- A diagonalization in the coordinate frame together with the ordering of
all three squared speeds on the unit sphere. -/
theorem prestressed_grained_solid_3d (x y u : ℝ) (hn : x^2+y^2+u^2 = 1) :
    let d := grainDiagonal x y u
    let w₁ := 3 + d 0
    let w₂ := 3 + d 1
    let w₃ := 3 - d 2
    spaceMetric * grainQ x y u = diagonal ![w₁, w₂, w₃] ∧
      1 ≤ w₃ ∧ w₃ < w₂ ∧ w₂ < w₁ := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [grainQ, spaceMetric, hn, Matrix.mul_apply, Matrix.diagonal_apply]
    ring
  · simp [grainDiagonal, grainMatrix, mulVec, dotProduct, Fin.sum_univ_three]
    constructor
    · nlinarith [sq_nonneg y, sq_nonneg u]
    constructor <;> nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg u]

/-! ## Passive damping of a negative-energy polarization -/

/-- The quadratic has a root, and every root lies in the open right half-plane.
This includes the repeated-root and underdamped regimes. -/
theorem passive_damper_roots {m d k : ℝ} (hm : 0 < m) (hd : 0 < d) (hk : 0 < k) :
    (∃ s : ℂ, -(m:ℂ)*s^2 + d*s - k = 0) ∧
    ∀ s : ℂ, -(m:ℂ)*s^2 + d*s - k = 0 → 0 < s.re := by
  constructor
  · obtain ⟨s, hs⟩ := exists_quadratic_eq_zero (a := -(m:ℂ)) (b := (d:ℂ)) (c := -(k:ℂ))
        (by exact_mod_cast neg_ne_zero.mpr hm.ne') (IsAlgClosed.isSquare _)
    exact ⟨s, by linear_combination hs⟩
  · intro s hs
    have hr := congrArg Complex.re hs
    have hi := congrArg Complex.im hs
    simp [sq, Complex.mul_re, Complex.mul_im] at hr hi
    by_cases hz : s.im = 0
    · rw [hz] at hr
      by_contra! hn
      nlinarith [mul_nonneg hm.le (sq_nonneg s.re), mul_nonpos_of_nonneg_of_nonpos hd.le hn]
    · have prod : s.im * (d-2*m*s.re) = 0 := by linarith only [hi]
      have := (mul_eq_zero.mp prod).resolve_left hz
      by_contra! hn
      nlinarith [mul_nonpos_of_nonneg_of_nonpos hm.le hn]

/-- The fast real root exists at all sufficiently large frequencies and tends
to infinity at least quadratically. -/
theorem passive_damper_uv {m η c₀ : ℝ} (hm : 0 < m) (hη : 0 < η) :
    ∃ s : ℝ → ℝ, (∀ᶠ r in atTop, -m*(s r)^2 + η*r^2*s r - c₀^2*r^2 = 0 ∧
      η/(2*m)*r^2 ≤ s r) ∧ Tendsto s atTop atTop := by
  let Δ (r : ℝ) := (η*r^2)^2 - 4*m*c₀^2*r^2
  let s (r : ℝ) := (η*r^2 + Real.sqrt (Δ r))/(2*m)
  have hpow : Tendsto (fun r : ℝ => r^2) atTop atTop := tendsto_pow_atTop (by decide)
  have hlower (r : ℝ) : η/(2*m)*r^2 ≤ s r := by
    dsimp [s]
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (le_add_of_nonneg_right (Real.sqrt_nonneg _)) (by positivity)
  refine ⟨s, ?_, tendsto_atTop_mono hlower (hpow.const_mul_atTop (by positivity))⟩
  filter_upwards [hpow.eventually_ge_atTop (4*m*c₀^2/η^2)] with r hr
  have hΔ : 0 ≤ Δ r := by
    have h := (div_le_iff₀ (sq_pos_of_pos hη)).mp hr
    dsimp [Δ]
    nlinarith only [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg r)]
  refine ⟨?_, hlower r⟩
  dsimp [s]
  field_simp [hm.ne']
  have h := Real.sq_sqrt hΔ
  dsimp [Δ] at *
  linear_combination -h

/-! ## Compact rotations of an ellipsoidal acoustic sheet -/

def labA (θ cu : ℝ) := Real.cos θ ^ 2 - cu^2 * Real.sin θ ^ 2
def labB (θ cu ku : ℝ) := -2 * (1 + cu^2) * Real.sin θ * Real.cos θ * ku
def transverseEnergy (cx cy kx ky : ℝ) := cx^2*kx^2 + cy^2*ky^2
def labC (θ cx cy cu kx ky ku : ℝ) :=
  (Real.sin θ ^ 2 - cu^2 * Real.cos θ ^ 2)*ku^2 - transverseEnergy cx cy kx ky

/-- The same real-coefficient dispersion polynomial evaluated at real or complex frequency. -/
def labDispersionQuad {K : Type*} [CommRing K] [Algebra ℝ K] (θ cx cy cu kx ky ku : ℝ)
    (ω : K) : K :=
  algebraMap ℝ K (labA θ cu) * ω^2 + algebraMap ℝ K (labB θ cu ku) * ω +
    algebraMap ℝ K (labC θ cx cy cu kx ky ku)

def labDiscriminant (θ cx cy cu kx ky ku : ℝ) :=
  discrim (labA θ cu) (labB θ cu ku) (labC θ cx cy cu kx ky ku)

theorem labDiscriminant_eq (θ cx cy cu kx ky ku : ℝ) :
    labDiscriminant θ cx cy cu kx ky ku =
      4 * (cu^2 * ku^2 + labA θ cu * transverseEnergy cx cy kx ky) := by
  unfold labDiscriminant discrim labA labB labC
  linear_combination 4 * cu^2 * ku^2 * (Real.sin θ ^ 2 + Real.cos θ ^ 2 + 1) *
    Real.sin_sq_add_cos_sq θ

private theorem two_frequencies {θ cx cy cu kx ky ku : ℝ} (ha : labA θ cu ≠ 0)
    (hd : 0 < labDiscriminant θ cx cy cu kx ky ku) :
    ∃ ω₁ ω₂ : ℝ, ω₁ < ω₂ ∧ labDispersionQuad θ cx cy cu kx ky ku ω₁ = 0 ∧
      labDispersionQuad θ cx cy cu kx ky ku ω₂ = 0 := by
  let d := labDiscriminant θ cx cy cu kx ky ku
  let a := labA θ cu
  let b := labB θ cu ku
  let p := (-b + Real.sqrt d) / (2*a)
  let q := (-b - Real.sqrt d) / (2*a)
  have roots (w : ℝ) : labDispersionQuad θ cx cy cu kx ky ku w = 0 ↔ w = p ∨ w = q := by
    simpa [labDispersionQuad, sq, p, q, a, b] using
      quadratic_eq_zero_iff ha (Real.mul_self_sqrt hd.le).symm w
  have hne : p ≠ q := by
    intro he
    have he' := (div_left_inj' (show 2*a ≠ 0 from mul_ne_zero two_ne_zero ha)).mp he
    linarith [Real.sqrt_pos.2 hd]
  have hp := (roots p).2 (Or.inl rfl)
  have hq := (roots q).2 (Or.inr rfl)
  rcases lt_or_gt_of_ne hne with h | h
  · exact ⟨p, q, h, hp, hq⟩
  · exact ⟨q, p, h, hq, hp⟩

private theorem transverseEnergy_pos {cx cy kx ky : ℝ} (hx : 0 < cx) (hy : 0 < cy)
    (hn : kx ≠ 0 ∨ ky ≠ 0) : 0 < transverseEnergy cx cy kx ky := by
  unfold transverseEnergy
  rcases hn with h | h <;> positivity

/-- A subcritical clock has two distinct real frequencies on each nonzero spatial mode. -/
theorem compact_rotation_subcritical {θ cx cy cu : ℝ} (hx : 0 < cx) (hy : 0 < cy)
    (hu : 0 < cu) (hclock : cu * |Real.sin θ| < Real.cos θ) :
    0 < labA θ cu ∧ ∀ kx ky ku : ℝ, (kx ≠ 0 ∨ ky ≠ 0 ∨ ku ≠ 0) →
      0 < labDiscriminant θ cx cy cu kx ky ku ∧
      ∃ ω₁ ω₂ : ℝ, ω₁ < ω₂ ∧ labDispersionQuad θ cx cy cu kx ky ku ω₁ = 0 ∧
        labDispersionQuad θ cx cy cu kx ky ku ω₂ = 0 := by
  have ha : 0 < labA θ cu := by
    have h := mul_self_lt_mul_self (mul_nonneg hu.le (abs_nonneg _)) hclock
    simpa [labA, sub_pos, ← sq, mul_pow] using h
  refine ⟨ha, ?_⟩
  intro kx ky ku hn
  have hd : 0 < labDiscriminant θ cx cy cu kx ky ku := by
    rw [labDiscriminant_eq]
    by_cases ht : kx ≠ 0 ∨ ky ≠ 0
    · have := transverseEnergy_pos hx hy ht
      positivity
    · have hku : ku ≠ 0 := by tauto
      unfold transverseEnergy
      positivity
  exact ⟨hd, two_frequencies ha.ne' hd⟩

theorem compact_rotation_characteristic {θ cu : ℝ}
    (hw : Real.cos θ ^ 2 = cu^2 * Real.sin θ ^ 2) :
    labA θ cu = 0 ∧ ∀ cx cy kx ky ku ω : ℝ,
      labDispersionQuad θ cx cy cu kx ky ku ω = labB θ cu ku * ω + labC θ cx cy cu kx ky ku := by
  have ha : labA θ cu = 0 := sub_eq_zero.mpr hw
  exact ⟨ha, by simp [labDispersionQuad, ha]⟩

theorem compact_rotation_supercritical_axial {θ cx cy cu ku : ℝ} (ha : labA θ cu < 0)
    (hu : 0 < cu) (hk : ku ≠ 0) :
    labDiscriminant θ cx cy cu 0 0 ku = 4*cu^2*ku^2 ∧ 0 < labDiscriminant θ cx cy cu 0 0 ku ∧
    ∃ ω₁ ω₂ : ℝ, ω₁ < ω₂ ∧ labDispersionQuad θ cx cy cu 0 0 ku ω₁ = 0 ∧
      labDispersionQuad θ cx cy cu 0 0 ku ω₂ = 0 := by
  have he : labDiscriminant θ cx cy cu 0 0 ku = 4*cu^2*ku^2 := by
    simp [labDiscriminant_eq, transverseEnergy, mul_assoc]
  have hd : 0 < labDiscriminant θ cx cy cu 0 0 ku := by rw [he]; positivity
  exact ⟨he, hd, two_frequencies ha.ne hd⟩

private theorem growing_root {a b c : ℝ} (ha : a < 0) (hd : discrim a b c < 0) :
    ∃ z : ℂ, 0 < z.im ∧ (a:ℂ)*z^2 + b*z + c = 0 := by
  let v := Real.sqrt (-discrim a b c)
  have hv : 0 < v := Real.sqrt_pos.2 (neg_pos.mpr hd)
  have hv2 : v^2 = -discrim a b c := Real.sq_sqrt (neg_nonneg.mpr hd.le)
  refine ⟨⟨-b/(2*a), -v/(2*a)⟩, div_pos_of_neg_of_neg (neg_lt_zero.mpr hv) (by linarith), ?_⟩
  apply Complex.ext <;> simp [sq, Complex.mul_re, Complex.mul_im] <;> field_simp [ha.ne]
  · unfold discrim at hv2
    linear_combination -hv2
  · ring

/-- An unstable ray has no real frequency and has a complex branch whose imaginary
part grows linearly, without bound, under positive spatial frequency scaling. -/
theorem compact_rotation_supercritical_wedge {θ cx cy cu kx ky ku : ℝ} (ha : labA θ cu < 0)
    (hw : cu^2*ku^2 / (-labA θ cu) < transverseEnergy cx cy kx ky) :
    labDiscriminant θ cx cy cu kx ky ku < 0 ∧
    (∀ ω : ℝ, labDispersionQuad θ cx cy cu kx ky ku ω ≠ 0) ∧
    ∃ z : ℂ, labDispersionQuad θ cx cy cu kx ky ku z = 0 ∧ 0 < z.im ∧
      (∀ s : ℝ, 0 < s → labDispersionQuad θ cx cy cu (s*kx) (s*ky) (s*ku) ((s:ℂ)*z) = 0 ∧
        ((s:ℂ)*z).im = s*z.im) ∧ Tendsto (fun s : ℝ => ((s:ℂ)*z).im) atTop atTop := by
  have hd : labDiscriminant θ cx cy cu kx ky ku < 0 := by
    rw [labDiscriminant_eq]
    linarith only [(div_lt_iff₀ (neg_pos.mpr ha)).mp hw]
  obtain ⟨z, hz, hr⟩ := growing_root ha hd
  refine ⟨hd, ?_, z, hr, hz, ?_, ?_⟩
  · intro ω
    simpa [labDispersionQuad, sq] using quadratic_ne_zero_of_discrim_ne_sq
      (a := labA θ cu) (b := labB θ cu ku) (c := labC θ cx cy cu kx ky ku)
      (fun v he => (not_le_of_gt hd) ((sq_nonneg v).trans he.ge)) ω
  · intro s _
    refine ⟨?_, by simp⟩
    change labDispersionQuad θ cx cy cu kx ky ku z = 0 at hr
    calc
      _ = (s:ℂ)^2 * labDispersionQuad θ cx cy cu kx ky ku z := by
        simp [labDispersionQuad, labB, labC, transverseEnergy]
        ring
      _ = 0 := by rw [hr, mul_zero]
  · simpa using (tendsto_id.atTop_mul_const hz : Tendsto (fun s : ℝ => s*z.im) atTop atTop)

theorem pure_transverse_in_wedge {θ cx cy cu kx ky : ℝ} (hx : 0 < cx) (hy : 0 < cy)
    (hn : kx ≠ 0 ∨ ky ≠ 0) :
    cu^2*(0:ℝ)^2 / (-labA θ cu) < transverseEnergy cx cy kx ky := by
  simpa using transverseEnergy_pos hx hy hn

/-- At quarter-turn separation the two strict clock conditions are incompatible. -/
theorem quarter_turn_disjoint_clocks {cu : ℝ} (hc : 1 < cu) (φ : ℝ) :
    ¬ (cu^2 * Real.sin φ ^ 2 < Real.cos φ ^ 2 ∧
       cu^2 * Real.cos φ ^ 2 < Real.sin φ ^ 2) := by
  rintro ⟨h₁, h₂⟩
  have h : 1 < cu^2 := by nlinarith
  nlinarith only [h₁, h₂, mul_nonneg (sub_nonneg.mpr h.le) (sq_nonneg (Real.sin φ)),
    mul_nonneg (sub_nonneg.mpr h.le) (sq_nonneg (Real.cos φ))]


end Orthogonal.Dichronauts

end
