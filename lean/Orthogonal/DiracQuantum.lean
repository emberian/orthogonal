module

public import Orthogonal.Dirac
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.Calculus.Deriv.Prod

/-! # The homogeneous quantum energy and a periodic classical Dirac–Proca wave -/

@[expose] public noncomputable section
namespace Orthogonal.Dirac
open scoped InnerProductSpace ComplexConjugate Matrix

section Quantum
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

def coupledQuantumHamiltonian (M h : ℝ) (c cStar X matter : H →ₗ[ℂ] H) : H →ₗ[ℂ] H :=
  (M:ℂ) • cStar.comp c + (h:ℂ) • ((c + cStar).comp X) + matter

/-- On the photon–matter tensor product the annihilator commutes with the matter current.
This moves the annihilator through the current in the first cross term of the square. -/
theorem displaced_oscillator_completion {M : ℝ} (hM : 0 < M) (h : ℝ)
    (c cStar X matter : H →ₗ[ℂ] H)
    (hadj : ∀ u w, ⟪c u, w⟫_ℂ = ⟪u, cStar w⟫_ℂ)
    (hX : ∀ u w, ⟪X u, w⟫_ℂ = ⟪u, X w⟫_ℂ)
    (hcomm : c.comp X = X.comp c) (u : H) :
    (⟪u, coupledQuantumHamiltonian M h c cStar X matter u⟫_ℂ).re =
      M * ‖(c + ((h/M:ℝ):ℂ) • X) u‖^2 + (⟪u, matter u⟫_ℂ).re - h^2/M * ‖X u‖^2 := by
  have cross : ⟪u, c (X u)⟫_ℂ = ⟪X u, c u⟫_ℂ := by
    rw [show c (X u) = X (c u) from LinearMap.congr_fun hcomm u, hX]
  simp only [coupledQuantumHamiltonian, LinearMap.add_apply, LinearMap.smul_apply,
    LinearMap.comp_apply, inner_add_right, inner_smul_right, ← hadj, cross, Complex.add_re,
    Complex.re_ofReal_mul,
    norm_add_sq (𝕜 := ℂ), norm_smul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  have hsym : (⟪X u, c u⟫_ℂ).re = (⟪c u, X u⟫_ℂ).re := by
    rw [← inner_conj_symm (X u) (c u), Complex.conj_re]
  have hcu : (⟪c u, c u⟫_ℂ).re = ‖c u‖ ^ 2 := by
    rw [inner_self_eq_norm_sq_to_K]
    simp [sq]
  rw [hsym, hcu]
  simp only [RCLike.re_to_complex, Complex.re_ofReal_mul]
  field_simp [hM.ne']
  ring

theorem fermion_proca_lower_bound {M h B_low C_X : ℝ} (hM : 0 < M)
    (c cStar X matter : H →ₗ[ℂ] H)
    (hadj : ∀ u w, ⟪c u, w⟫_ℂ = ⟪u, cStar w⟫_ℂ)
    (hX : ∀ u w, ⟪X u, w⟫_ℂ = ⟪u, X w⟫_ℂ)
    (hcomm : c.comp X = X.comp c)
    (hmatter : ∀ u, B_low * ‖u‖^2 ≤ (⟪u, matter u⟫_ℂ).re)
    (hbound : ∀ u, ‖X u‖ ≤ C_X * ‖u‖) (u : H) :
    (B_low - h^2*C_X^2/M) * ‖u‖^2 ≤ (⟪u, coupledQuantumHamiltonian M h c cStar X matter u⟫_ℂ).re := by
  rw [displaced_oscillator_completion hM h c cStar X matter hadj hX hcomm]
  have hsq := mul_self_le_mul_self (norm_nonneg _) (hbound u)
  have hcost := mul_le_mul_of_nonneg_left hsq (div_nonneg (sq_nonneg h) hM.le)
  have hpos := mul_nonneg hM.le (sq_nonneg ‖(c + ((h/M:ℝ):ℂ) • X) u‖)
  field_simp [hM.ne'] at hcost ⊢
  nlinarith only [mul_le_mul_of_nonneg_left (hmatter u) hM.le,
    mul_nonneg hM.le hpos, hcost]

end Quantum

/-- Without photon–current commutation the proposed bound fails already at
M = h = C_X = 1 with zero matter energy on a two-dimensional Hilbert space. -/
theorem noncommuting_quantum_counterexample :
    let H := EuclideanSpace ℂ (Fin 2)
    ∃ (c cStar X : H →ₗ[ℂ] H) (u : H),
      (∀ v w, ⟪c v, w⟫_ℂ = ⟪v, cStar w⟫_ℂ) ∧ (∀ v w, ⟪X v, w⟫_ℂ = ⟪v, X w⟫_ℂ) ∧
      (∀ v, ‖X v‖ = ‖v‖) ∧ ‖u‖ = 1 ∧ (⟪u, coupledQuantumHamiltonian 1 1 c cStar X 0 u⟫_ℂ).re = -2 := by
  let c : EuclideanSpace ℂ (Fin 2) →ₗ[ℂ] EuclideanSpace ℂ (Fin 2) :=
    { toFun := fun v => !₂[-2*v 1, 0]
      map_add' := by intro v w; ext i; fin_cases i <;> simp [mul_add]
      map_smul' := by intro a v; ext i; fin_cases i <;> simp [mul_left_comm] }
  let cStar : EuclideanSpace ℂ (Fin 2) →ₗ[ℂ] EuclideanSpace ℂ (Fin 2) :=
    { toFun := fun v => !₂[0, -2*v 0]
      map_add' := by intro v w; ext i; fin_cases i <;> simp [mul_add]
      map_smul' := by intro a v; ext i; fin_cases i <;> simp [mul_left_comm] }
  let X : EuclideanSpace ℂ (Fin 2) →ₗ[ℂ] EuclideanSpace ℂ (Fin 2) :=
    { toFun := fun v => !₂[v 1, v 0]
      map_add' := by intro v w; ext i; fin_cases i <;> simp
      map_smul' := by intro a v; ext i; fin_cases i <;> simp }
  refine ⟨c, cStar, X, !₂[1, 0], ?_, ?_, ?_, ?_, ?_⟩
  · intro v w
    norm_num [c, cStar, PiLp.inner_apply, Fin.sum_univ_two, RCLike.inner_apply]
    rw [show (starRingEnd ℂ) (2:ℂ) = 2 from map_ofNat _ _]
    ring
  · intro v w
    simp [X, PiLp.inner_apply, Fin.sum_univ_two, add_comm]
  · intro v
    simp [X, EuclideanSpace.norm_eq, Fin.sum_univ_two, add_comm]
  · simp [EuclideanSpace.norm_eq, Fin.sum_univ_two]
  · norm_num [coupledQuantumHamiltonian, X, c, cStar, PiLp.inner_apply, Fin.sum_univ_two,
      RCLike.inner_apply]

/-! ## A source-free circularly polarized wave

In the diagonal-time basis the active components are the first and fourth.
The positive time eigenspinor maps to (1,0,1,0)/√2. The negative one maps to
(0,-i,0,i)/√2, fixing the spatial gamma convention as well as the time convention.
The parameter a below includes the factor 1/√2.
-/

abbrev Spinor := Fin 4 → ℂ

def weylPair (p q : ℂ) : Spinor := ![p, -Complex.I*q, p, Complex.I*q]

def wavePhase (u : ℝ) : ℂ := (Real.cos u : ℂ) + (Real.sin u : ℂ)*Complex.I

def circularSpinor (a k t : ℝ) : Spinor :=
  weylPair (a * wavePhase (-(k*t))) (a * wavePhase (k*t))

def circularAx (d k t : ℝ) := d * Real.cos (2*(k*t))
def circularAy (d k t : ℝ) := d * Real.sin (2*(k*t))

def spinorCurrent (μ : SpacetimeIndex) (ψ : Spinor) : ℂ :=
  (fun j => conj (ψ j)) ⬝ᵥ (gamma μ *ᵥ ψ)

/-- A homogeneous Proca component with its full complex spinor current. -/
def ProcaComponent (M e : ℝ) (A : ℝ → ℝ) (J : ℝ → ℂ) : Prop :=
  ∀ t, ∃ v acc : ℝ, HasDerivAt A v t ∧ HasDerivAt (deriv A) acc t ∧
    (acc : ℂ) + (M^2 * A t : ℝ) + e * J t = 0

/-- The spatially homogeneous CEM equations in the sector with A_t = A_z = 0. -/
structure SourceFreeCEM (m M e : ℝ) (ψ : ℝ → Spinor) (Ax Ay : ℝ → ℝ) : Prop where
  dirac : ∀ t, ∃ v, HasDerivAt ψ v t ∧
    Complex.I • (gamma .t *ᵥ v) =
      (m:ℂ) • ψ t + (e:ℂ) • ((((Ax t : ℂ) • gamma .x + (Ay t : ℂ) • gamma .y)) *ᵥ ψ t)
  procaX : ProcaComponent M e Ax (fun t => spinorCurrent .x (ψ t))
  procaY : ProcaComponent M e Ay (fun t => spinorCurrent .y (ψ t))
  charge : ∀ t, spinorCurrent .t (ψ t) = 0
  longitudinal : ∀ t, spinorCurrent .z (ψ t) = 0

private theorem wavePhase_mul (u v : ℝ) : wavePhase u * wavePhase v = wavePhase (u+v) := by
  unfold wavePhase
  rw [Real.cos_add, Real.sin_add]
  calc
    ((Real.cos u : ℂ) + (Real.sin u : ℂ) * Complex.I) *
        ((Real.cos v : ℂ) + (Real.sin v : ℂ) * Complex.I)
        = ((Real.cos u : ℂ) * (Real.cos v : ℂ) +
            (Real.sin u : ℂ) * (Real.sin v : ℂ) * (Complex.I * Complex.I)) +
          ((Real.sin u : ℂ) * (Real.cos v : ℂ) +
            (Real.cos u : ℂ) * (Real.sin v : ℂ)) * Complex.I := by ring
    _ = ((Real.cos u * Real.cos v - Real.sin u * Real.sin v : ℝ) : ℂ) +
          ((Real.sin u * Real.cos v + Real.cos u * Real.sin v : ℝ) : ℂ) * Complex.I := by
      rw [Complex.I_mul_I]
      push_cast
      ring

private theorem wavePhase_deriv (k t : ℝ) :
    HasDerivAt (fun s : ℝ => wavePhase (k*s)) (Complex.I*k*wavePhase (k*t)) t := by
  have h := (hasDerivAt_id t).const_mul k
  apply (h.cos.ofReal_comp.add (h.sin.ofReal_comp.mul_const Complex.I)).congr_deriv
  apply Complex.ext <;> simp [wavePhase, Complex.mul_re, Complex.mul_im] <;> ring

private theorem weylPair_deriv {p q : ℝ → ℂ} {p' q' : ℂ} {t : ℝ}
    (hp : HasDerivAt p p' t) (hq : HasDerivAt q q' t) :
    HasDerivAt (fun s => weylPair (p s) (q s)) (weylPair p' q') t := by
  apply hasDerivAt_pi.2
  intro j
  fin_cases j
  · exact hp
  · exact hq.const_mul _
  · exact hp
  · exact hq.const_mul _

private theorem weyl_transverse_action (x y p q : ℂ) :
    (x • gamma .x + y • gamma .y) *ᵥ weylPair p q =
    weylPair ((x-y*Complex.I)*q) ((x+y*Complex.I)*p) := by
  funext j
  fin_cases j <;> simp [weylPair, gamma, gammaX, gammaY, Matrix.mulVec, dotProduct,
    Fin.sum_univ_four] <;> apply Complex.ext <;> simp [Complex.mul_re, Complex.mul_im] <;> ring

private theorem circular_dirac {k m e d a : ℝ} (hd : e*d = k-m) (t : ℝ) :
    ∃ v, HasDerivAt (circularSpinor a k) v t ∧
      Complex.I • (gamma .t *ᵥ v) = (m:ℂ) • circularSpinor a k t +
      (e:ℂ) • (((circularAx d k t : ℂ) • gamma .x + (circularAy d k t : ℂ) • gamma .y) *ᵥ
        circularSpinor a k t) := by
  have dp := (wavePhase_deriv (-k) t).const_mul (a:ℂ)
  have dq := (wavePhase_deriv k t).const_mul (a:ℂ)
  have hv : HasDerivAt (circularSpinor a k)
      (weylPair ((a:ℂ) * (Complex.I * ((-k : ℝ) : ℂ) * wavePhase (-k*t)))
                ((a:ℂ) * (Complex.I * (k : ℂ) * wavePhase (k*t)))) t :=
    (weylPair_deriv dp dq).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun s => by simp only [circularSpinor, neg_mul])
  refine ⟨_, hv, ?_⟩
  · let u := k*t
    have shift (v : ℝ) : wavePhase (2*v) * wavePhase (-v) = wavePhase v := by
      rw [wavePhase_mul, show 2*v + -v = v by ring]
    have fm : (circularAx d k t : ℂ) - circularAy d k t * Complex.I =
        d * wavePhase (2*(-u)) := by
      simp only [u, circularAx, circularAy, wavePhase, mul_neg, Real.cos_neg, Real.sin_neg,
        Complex.ofReal_neg, Complex.ofReal_mul]
      ring
    have fp : (circularAx d k t : ℂ) + circularAy d k t * Complex.I =
        d * wavePhase (2*u) := by
      simp only [u, circularAx, circularAy, wavePhase, Complex.ofReal_mul]
      ring
    have mix (v : ℝ) : ((d:ℂ)*wavePhase (2*v)) * (a*wavePhase (-v)) =
        (d:ℂ)*(a*wavePhase v) := by
      calc
        _ = ((d:ℂ)*a)*(wavePhase (2*v)*wavePhase (-v)) := by ring
        _ = _ := by rw [shift]; ring
    have hm := mix (-u)
    rw [neg_neg] at hm
    unfold circularSpinor
    rw [weyl_transverse_action, fm, fp, hm, mix u]
    have hdc : (e:ℂ)*d = k-m := by exact_mod_cast hd
    have hk : (k:ℂ) = m + e*d := by linear_combination -hdc
    funext j
    fin_cases j <;> simp [weylPair, gamma, gammaT,
      neg_mul, Complex.ofReal_neg, ← show k*t = u from rfl] <;> rw [hk] <;>
      apply Complex.ext <;> simp [Complex.mul_re, Complex.mul_im] <;> ring

/-- All four currents evaluated using the repository's Weyl gamma matrices. -/
theorem circular_spinor_currents (a k t : ℝ) :
    let ψ := circularSpinor a k t
    spinorCurrent .t ψ = 0 ∧ spinorCurrent .z ψ = 0 ∧
    spinorCurrent .x ψ = ((4*a^2 * Real.cos (2*(k*t)) : ℝ) : ℂ) ∧
    spinorCurrent .y ψ = ((4*a^2 * Real.sin (2*(k*t)) : ℝ) : ℂ) := by
  have hdouble : 2*(k*t) = k*t + k*t := two_mul _
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩ <;> apply Complex.ext <;>
    simp [-Complex.ofReal_cos, -Complex.ofReal_sin, sq, spinorCurrent, circularSpinor,
      weylPair, wavePhase, gamma, gammaT, gammaX, gammaY, gammaZ, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Complex.mul_re, Complex.mul_im, hdouble, Real.cos_add, Real.sin_add] <;>
    ring

private theorem circular_field_derivatives (d k t : ℝ) :
    HasDerivAt (circularAx d k) (-2*k * circularAy d k t) t ∧
    HasDerivAt (circularAy d k) (2*k * circularAx d k t) t := by
  have h := ((hasDerivAt_id t).const_mul k).const_mul 2
  exact ⟨(h.cos.const_mul d).congr_deriv (by dsimp [circularAy]; ring),
    (h.sin.const_mul d).congr_deriv (by dsimp [circularAx]; ring)⟩

/-- For every admissible wavenumber and coupling the explicit circular field and spinor
solve the source-free equations, share a positive period, and have nonzero field strength. -/
theorem exact_periodic_dirac_proca {k m M e : ℝ} (hk : 0 < k) (he : e ≠ 0)
    (hamp : 0 < (k-m)*(4*k^2-M^2)) :
    let d := (k-m)/e
    let a := Real.sqrt ((k-m)*(4*k^2-M^2)/(4*e^2))
    let ψ := circularSpinor a k
    let Ax := circularAx d k
    let Ay := circularAy d k
    let P := 2*Real.pi/k
    SourceFreeCEM m M e ψ Ax Ay ∧
      (0 < P ∧ Function.Periodic ψ P ∧ Function.Periodic Ax P ∧ Function.Periodic Ay P) ∧
      ∀ t, 0 < (deriv Ax t)^2 + (deriv Ay t)^2 := by
  set d := (k-m)/e
  set a := Real.sqrt ((k-m)*(4*k^2-M^2)/(4*e^2))
  dsimp only
  have hd : e*d = k-m := by dsimp [d]; field_simp
  have ha : 4*e*a^2 = d*(4*k^2-M^2) := by
    dsimp [a, d]
    rw [Real.sq_sqrt (by positivity)]
    field_simp
  have dx : deriv (circularAx d k) = fun t => -2*k * circularAy d k t :=
    funext fun t => (circular_field_derivatives d k t).1.deriv
  have dy : deriv (circularAy d k) = fun t => 2*k * circularAx d k t :=
    funext fun t => (circular_field_derivatives d k t).2.deriv
  refine ⟨⟨circular_dirac hd, ?_, ?_, fun t => (circular_spinor_currents a k t).1,
    fun t => (circular_spinor_currents a k t).2.1⟩, ?_, ?_⟩
  · intro t
    obtain ⟨hx, hy⟩ := circular_field_derivatives d k t
    refine ⟨_, _, hx, dx ▸ hy.const_mul (-2*k), ?_⟩
    dsimp only
    rw [(circular_spinor_currents a k t).2.2.1]
    norm_cast
    dsimp [circularAx]
    linear_combination Real.cos (2*(k*t)) * ha
  · intro t
    obtain ⟨hx, hy⟩ := circular_field_derivatives d k t
    refine ⟨_, _, hy, dy ▸ hx.const_mul (2*k), ?_⟩
    dsimp only
    rw [(circular_spinor_currents a k t).2.2.2]
    norm_cast
    dsimp [circularAy]
    linear_combination Real.sin (2*(k*t)) * ha
  · have period (t : ℝ) : k*(t+2*Real.pi/k) = k*t + 2*Real.pi := by field_simp
    have twice (t : ℝ) : 2*(k*t + 2*Real.pi) = 2*(k*t) + 2*Real.pi + 2*Real.pi := by ring
    have wp_pos (u : ℝ) : wavePhase (u + 2*Real.pi) = wavePhase u := by
      simp only [wavePhase, Real.cos_add_two_pi, Real.sin_add_two_pi]
    have wp_neg (u : ℝ) : wavePhase (-(u + 2*Real.pi)) = wavePhase (-u) := by
      simp only [wavePhase, Real.cos_neg, Real.sin_neg, Real.cos_add_two_pi, Real.sin_add_two_pi]
    refine ⟨by positivity, ?_, ?_, ?_⟩ <;> intro t
    · simp only [circularSpinor, period, wp_pos, wp_neg]
    · simp only [circularAx, period, twice, Real.cos_add_two_pi]
    · simp only [circularAy, period, twice, Real.sin_add_two_pi]
  · intro t
    rw [dx, dy]
    have hdm : k-m ≠ 0 := left_ne_zero_of_mul hamp.ne'
    have hd' : d ≠ 0 := div_ne_zero hdm he
    calc
      0 < (2*k*d)^2 := by positivity
      _ = _ := by
        dsimp [circularAx, circularAy]
        linear_combination -(2*k*d)^2 * Real.sin_sq_add_cos_sq (2*(k*t))

end Orthogonal.Dirac
end
