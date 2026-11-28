module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Topology.Order.Basic
public import Mathlib.Tactic

/-!
# Dichronauts (`(+,+,-,-)`) Toppling Dynamics, Prism Threshold, and Ultrahyperbolic Elasticity

Formalizes the rigid-body toppling theorems of Greg Egan's *Dichronauts* (`03/TopplingExtra.html`)
and the continuum ultrahyperbolic elasticity obstruction in `(+,+,-)` spatial signature:

1. **Pivoting Rod (`#PIVOTING`)**: Conservation of `U(λ) + K(ω) = (1/2) L m g cosh λ - (1/6) L² m ω²`
   along solutions of `d²λ/dt² = (3 g / (2 L)) sinh λ`.
2. **Frictionless Sliding Rod Finite-Angle Blowup (`#SLIDING`)**: Negative kinetic energy at `λ = 0`
   (`4 - 3 cosh² 0 = 1 > 0`), unique positive critical hyperbolic angle `λ_c = log √3` where
   `cosh λ_c = 2/√3`, `tanh λ_c = 1/2 < 1` (strictly inside the `45°` null cone `|tanh λ| = 1`),
   `4 - 3 cosh² λ_c = 0`, and divergence `ω²(λ) → +∞` as `λ → λ_c⁻`.
3. **Disintegrating Prism Aspect-Ratio Threshold (`#DISINTEGRATING`)**: When timelike width exceeds
   height (`w > L > 0`), rotational kinetic energy `(1/6)(w² - L²) m ω² ≥ 0` flips sign to
   nonnegative, giving an explicit global upper bound `λ ≤ Λ_max(E₀)` (preventing `+45°` null-cone
   runaway). Furthermore:
   * For unconstrained single-corner rotation `λ ∈ ℝ`, `dU/dλ = (1/2) m g (L sinh λ + w cosh λ) > 0`
     everywhere (`|tanh λ| < 1 < w/L`), so `U` is strictly increasing with no unconstrained minimum.
   * With impenetrable horizontal ground `y ≥ 0` (two-corner support `U_ground(λ) = (1/2) m g (L cosh λ + w |sinh λ|)`),
     `λ = 0` is the strict global minimum and both `λ` and `ω` are globally trapped in a compact set.
4. **Ultrahyperbolic Isotropic Elasticity No-Go Theorem**: For every nonzero Lamé pair
   `(λ_L, μ_L) ≠ (0, 0)`, there exists a spatial wavevector `(k_x, k_y, k_u)` where either the
   shear symbol `μ_L (k_x² + k_y² - k_u²) < 0` or the compressional symbol
   `(λ_L + 2 μ_L)(k_x² + k_y² - k_u²) < 0`, causing unbounded UV instability along `s • k` as `s → ∞`.
-/

namespace Orthogonal.Dichronauts

@[expose] public section

/-! ## 1. Pivoting Rod (`03/TopplingExtra.html#PIVOTING`) -/

/-- Gravitational potential energy `U(λ) = (1/2) L m g cosh λ` of a thin rod of length `L` and
mass `m` pivoted at one end in `(+,+,-)` gravity `g` (`03/TopplingExtra.html#PIVOTING`). -/
noncomputable def pivotingPotential (L m g lam : ℝ) : ℝ :=
  (1 / 2 : ℝ) * L * m * g * Real.cosh lam

/-- Rotational kinetic energy `K(ω) = -(1/6) L² m ω²` of the pivoted rod (`#PIVOTING`). -/
noncomputable def pivotingKinetic (L m omega : ℝ) : ℝ :=
  -(1 / 6 : ℝ) * L ^ 2 * m * omega ^ 2

/-- Total mechanical energy `E(λ, ω) = U(λ) + K(ω)` of the pivoted rod (`#PIVOTING`). -/
noncomputable def pivotingEnergy (L m g lam omega : ℝ) : ℝ :=
  pivotingPotential L m g lam + pivotingKinetic L m omega

/-- **Pivoting Rod Energy Conservation (`#PIVOTING`)**:
Along any trajectory `(λ(t), ω(t))` satisfying `dλ/dt = ω` and `dω/dt = (3 g / (2 L)) sinh λ`
(`L ≠ 0`), `d/dt (U(λ(t)) + K(ω(t))) = 0`. -/
theorem pivotingEnergy_hasDerivAt_zero {L m g : ℝ} (hL : L ≠ 0)
    {lam omega : ℝ → ℝ} {t : ℝ}
    (hlam : HasDerivAt lam (omega t) t)
    (homega : HasDerivAt omega ((3 * g / (2 * L)) * Real.sinh (lam t)) t) :
    HasDerivAt (fun s => pivotingEnergy L m g (lam s) (omega s)) 0 t := by
  have hcosh := (Real.hasDerivAt_cosh (lam t)).comp t hlam
  have hU := hcosh.const_mul ((1 / 2 : ℝ) * L * m * g)
  have hw2 := homega.mul homega
  have hK := hw2.const_mul (-(1 / 6 : ℝ) * L ^ 2 * m)
  have htot := hU.add hK
  convert htot using 1
  · funext s
    dsimp [pivotingEnergy, pivotingPotential, pivotingKinetic]
    ring
  · have : 2 * L ≠ 0 := mul_ne_zero two_ne_zero hL
    field_simp
    ring

/-- Global constancy of `pivotingEnergy` on `ℝ` for everywhere-differentiable trajectories. -/
theorem pivotingEnergy_conserved {L m g : ℝ} (hL : L ≠ 0)
    {lam omega : ℝ → ℝ}
    (hlam : ∀ t, HasDerivAt lam (omega t) t)
    (homega : ∀ t, HasDerivAt omega ((3 * g / (2 * L)) * Real.sinh (lam t)) t)
    (t : ℝ) :
    pivotingEnergy L m g (lam t) (omega t) = pivotingEnergy L m g (lam 0) (omega 0) := by
  let E : ℝ → ℝ := fun s => pivotingEnergy L m g (lam s) (omega s)
  have hdiff : Differentiable ℝ E := fun s =>
    (pivotingEnergy_hasDerivAt_zero hL (hlam s) (homega s)).differentiableAt
  have hderiv : ∀ s, deriv E s = 0 := fun s =>
    (pivotingEnergy_hasDerivAt_zero hL (hlam s) (homega s)).deriv
  exact is_const_of_deriv_eq_zero hdiff hderiv t 0

/-! ## 2. Frictionless Sliding Rod Finite-Angle Blowup (`03/TopplingExtra.html#SLIDING`) -/

/-- Effective rotational inertia factor `4 - 3 cosh² λ` of the frictionless sliding rod (`#SLIDING`). -/
noncomputable def slidingInertiaFactor (lam : ℝ) : ℝ :=
  4 - 3 * Real.cosh lam ^ 2

/-- Kinetic energy `K_slide(λ, ω) = -(1/24) L² m ω² (4 - 3 cosh² λ)` of the sliding rod (`#SLIDING`). -/
noncomputable def slidingKinetic (L m lam omega : ℝ) : ℝ :=
  -(1 / 24 : ℝ) * L ^ 2 * m * omega ^ 2 * slidingInertiaFactor lam

/-- Total energy `E_slide(λ, ω) = U(λ) + K_slide(λ, ω)` of the frictionless sliding rod (`#SLIDING`). -/
noncomputable def slidingEnergy (L m g lam omega : ℝ) : ℝ :=
  pivotingPotential L m g lam + slidingKinetic L m lam omega

/-- Exact critical hyperbolic tilt angle `λ_c = log √3 = arccosh(2/√3) ≈ 0.549306` (`#SLIDING`). -/
noncomputable def slidingCriticalAngle : ℝ :=
  Real.log (Real.sqrt 3)

/-- Angular velocity squared `ω²(λ)` along an energy-conserving sliding trajectory starting at
`(λ = 0, ω = ω₀)` (`03/TopplingExtra.html#SLIDING`). -/
noncomputable def slidingOmegaSq (L g omega0 lam : ℝ) : ℝ :=
  (12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2) / (L * slidingInertiaFactor lam)

/-- At `λ = 0`, `4 - 3 cosh² 0 = 1 > 0`. -/
theorem slidingInertiaFactor_zero : slidingInertiaFactor 0 = 1 := by
  unfold slidingInertiaFactor
  rw [Real.cosh_zero]
  norm_num

/-- At `λ = 0`, `K_slide(0, ω) < 0` for all `L > 0, m > 0, ω ≠ 0`. -/
theorem slidingKinetic_zero_neg {L m omega : ℝ} (hL : 0 < L) (hm : 0 < m) (hw : omega ≠ 0) :
    slidingKinetic L m 0 omega < 0 := by
  unfold slidingKinetic
  rw [slidingInertiaFactor_zero]
  have hL2 : 0 < L ^ 2 := sq_pos_of_pos hL
  have hw2 : 0 < omega ^ 2 := sq_pos_of_ne_zero hw
  have hprod : 0 < L ^ 2 * m * omega ^ 2 := mul_pos (mul_pos hL2 hm) hw2
  linarith

/-- Rational factorization `4 - 3 cosh² λ = (3 e^{2λ} - 1)(3 - e^{2λ}) / (4 e^{2λ})`. -/
theorem slidingInertiaFactor_eq_exp (lam : ℝ) :
    slidingInertiaFactor lam =
      (3 * Real.exp lam ^ 2 - 1) * (3 - Real.exp lam ^ 2) / (4 * Real.exp lam ^ 2) := by
  unfold slidingInertiaFactor
  rw [Real.cosh_eq, Real.exp_neg]
  have hexp : Real.exp lam ≠ 0 := Real.exp_ne_zero lam
  field_simp [hexp]
  ring

theorem slidingCriticalAngle_pos : 0 < slidingCriticalAngle := by
  unfold slidingCriticalAngle
  apply Real.log_pos
  rw [← Real.sqrt_one]
  exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)

theorem exp_slidingCriticalAngle : Real.exp slidingCriticalAngle = Real.sqrt 3 :=
  Real.exp_log (Real.sqrt_pos.mpr (by norm_num))

theorem cosh_slidingCriticalAngle : Real.cosh slidingCriticalAngle = 2 / Real.sqrt 3 := by
  rw [Real.cosh_eq, Real.exp_neg, exp_slidingCriticalAngle]
  have hs0 : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  field_simp [hs0]
  linarith [hsq]

theorem sinh_slidingCriticalAngle : Real.sinh slidingCriticalAngle = 1 / Real.sqrt 3 := by
  rw [Real.sinh_eq, Real.exp_neg, exp_slidingCriticalAngle]
  have hs0 : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  field_simp [hs0]
  linarith [hsq]

/-- At `λ_c`, `tanh λ_c = 1/2` (`arctan(1/2) ≈ 26.565°`), strictly inside the `45°` null cone
`|tanh λ| = 1`. -/
theorem tanh_slidingCriticalAngle : Real.tanh slidingCriticalAngle = 1 / 2 := by
  rw [Real.tanh_eq_sinh_div_cosh, sinh_slidingCriticalAngle, cosh_slidingCriticalAngle]
  have hs0 : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  field_simp [hs0]

theorem abs_tanh_slidingCriticalAngle_lt_one : |Real.tanh slidingCriticalAngle| < 1 := by
  rw [tanh_slidingCriticalAngle]
  norm_num

theorem slidingInertiaFactor_critical_eq_zero :
    slidingInertiaFactor slidingCriticalAngle = 0 := by
  rw [slidingInertiaFactor_eq_exp, exp_slidingCriticalAngle, Real.sq_sqrt (by norm_num)]
  norm_num

/-- Rotational inertia factor `4 - 3 cosh² λ` is strictly positive for all `|λ| < λ_c`. -/
theorem slidingInertiaFactor_pos_of_abs_lt {lam : ℝ} (hlam : |lam| < slidingCriticalAngle) :
    0 < slidingInertiaFactor lam := by
  rw [abs_lt] at hlam
  have hexp_lt : Real.exp lam < Real.sqrt 3 := by
    rw [← exp_slidingCriticalAngle]
    exact Real.exp_lt_exp.mpr hlam.2
  have hexp_gt : (Real.sqrt 3)⁻¹ < Real.exp lam := by
    rw [← exp_slidingCriticalAngle, ← Real.exp_neg]
    exact Real.exp_lt_exp.mpr hlam.1
  have hexp_pos : 0 < Real.exp lam := Real.exp_pos lam
  have hs_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hsq_lt : Real.exp lam ^ 2 < 3 := by nlinarith [hexp_pos, hs_pos, hexp_lt, hsq3]
  have hprod_gt : 1 < Real.exp lam * Real.sqrt 3 := (inv_lt_iff_one_lt_mul₀ hs_pos).mp hexp_gt
  have h3sq_gt : 1 < 3 * Real.exp lam ^ 2 := by
    have hmul : 1 < (Real.exp lam * Real.sqrt 3) ^ 2 := by nlinarith [hprod_gt]
    calc
      (1 : ℝ) < (Real.exp lam * Real.sqrt 3) ^ 2 := hmul
      _ = Real.sqrt 3 ^ 2 * Real.exp lam ^ 2 := by ring
      _ = 3 * Real.exp lam ^ 2 := by rw [hsq3]
  rw [slidingInertiaFactor_eq_exp]
  apply div_pos
  · exact mul_pos (by linarith) (by linarith)
  · positivity

/-- **Existence and Uniqueness of the Finite Critical Sliding Angle `λ_c > 0` (`#SLIDING`)**:
`λ_c = log √3` is the unique `λ > 0` where `4 - 3 cosh² λ = 0`. -/
theorem existsUnique_pos_slidingInertiaFactor_zero :
    ∃! lam : ℝ, 0 < lam ∧ slidingInertiaFactor lam = 0 := by
  refine ⟨slidingCriticalAngle, ⟨slidingCriticalAngle_pos, slidingInertiaFactor_critical_eq_zero⟩, ?_⟩
  rintro lam ⟨hpos, hzero⟩
  rw [slidingInertiaFactor_eq_exp] at hzero
  have hexp_gt_one : 1 < Real.exp lam := Real.one_lt_exp_iff.mpr hpos
  have hden0 : 4 * Real.exp lam ^ 2 ≠ 0 := by positivity
  have hnum0 : (3 * Real.exp lam ^ 2 - 1) * (3 - Real.exp lam ^ 2) = 0 :=
    (div_eq_zero_iff.mp hzero).resolve_right hden0
  have hfac1 : 0 < 3 * Real.exp lam ^ 2 - 1 := by nlinarith [hexp_gt_one]
  have hsq_eq : Real.exp lam ^ 2 = 3 := by
    rcases mul_eq_zero.mp hnum0 with h1 | h2
    · linarith
    · linarith
  have hs_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hexp_eq : Real.exp lam = Real.sqrt 3 := by
    nlinarith [hexp_gt_one, hs_pos, hsq_eq, hsq3]
  rw [← exp_slidingCriticalAngle] at hexp_eq
  exact Real.exp_injective hexp_eq

/-- Energy conservation `E_slide(λ, ω) = E_slide(0, ω₀)` solves to `ω² = slidingOmegaSq`
for all `|λ| < λ_c` (`03/TopplingExtra.html#SLIDING`). -/
theorem slidingEnergy_eq_iff_omega_sq {L m g omega omega0 lam : ℝ}
    (hL : 0 < L) (hm : 0 < m) (hlam : |lam| < slidingCriticalAngle) :
    slidingEnergy L m g lam omega = slidingEnergy L m g 0 omega0 ↔
      omega ^ 2 = slidingOmegaSq L g omega0 lam := by
  have hI_pos : 0 < slidingInertiaFactor lam := slidingInertiaFactor_pos_of_abs_lt hlam
  have hI0 : slidingInertiaFactor lam ≠ 0 := ne_of_gt hI_pos
  have hL0 : L ≠ 0 := ne_of_gt hL
  have hm0 : m ≠ 0 := ne_of_gt hm
  unfold slidingEnergy pivotingPotential slidingKinetic slidingOmegaSq
  rw [Real.cosh_zero, slidingInertiaFactor_zero]
  constructor
  · intro hE
    apply (eq_div_iff (mul_ne_zero hL0 hI0)).mpr
    have hlin : L ^ 2 * m * (omega ^ 2 * slidingInertiaFactor lam) =
        L * m * (12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2) := by linarith
    have hcancel : L * m ≠ 0 := mul_ne_zero hL0 hm0
    have hlin2 : (L * m) * (omega ^ 2 * (L * slidingInertiaFactor lam)) =
        (L * m) * (12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2) := by linarith
    exact mul_left_cancel₀ hcancel hlin2
  · intro hw
    have hmul : omega ^ 2 * (L * slidingInertiaFactor lam) =
        12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2 :=
      (eq_div_iff (mul_ne_zero hL0 hI0)).mp hw
    have hm_mul := congr_arg (fun z => (-(1 / 24 : ℝ) * L * m) * z) hmul
    linarith

/-- **Frictionless Sliding Rod Finite-Angle Blowup Theorem (`#SLIDING`)**:
For any `L > 0`, `g > 0`, and initial angular velocity `ω₀ : ℝ` (including `ω₀ = 0`),
`ω²(λ) → +∞` as `λ → λ_c⁻` strictly before reaching the `45°` null cone. -/
theorem tendsto_slidingOmegaSq_atTop {L g : ℝ} (hL : 0 < L) (hg : 0 < g) (omega0 : ℝ) :
    Filter.Tendsto (slidingOmegaSq L g omega0)
      (nhdsWithin slidingCriticalAngle (Set.Iio slidingCriticalAngle)) Filter.atTop := by
  rw [Filter.tendsto_atTop]
  intro B
  set B' : ℝ := max B 1
  have hB'_pos : 0 < B' := lt_of_lt_of_le zero_lt_one (le_max_right B 1)
  have hB_le : B ≤ B' := le_max_left B 1
  have hsqrt3_lt_2 : Real.sqrt 3 < 2 := by
    rw [show (2 : ℝ) = Real.sqrt 4 by norm_num]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have hs3_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hcosh_gt_1 : 1 < Real.cosh slidingCriticalAngle := by
    rw [cosh_slidingCriticalAngle]
    exact (one_lt_div hs3_pos).mpr hsqrt3_lt_2
  set c0 : ℝ := 12 * g * (Real.cosh slidingCriticalAngle - 1) + L * omega0 ^ 2
  have hc0_pos : 0 < c0 := by
    have hw2 : 0 ≤ L * omega0 ^ 2 := by positivity
    have hterm1 : 0 < 12 * g * (Real.cosh slidingCriticalAngle - 1) :=
      mul_pos (by positivity) (sub_pos.mpr hcosh_gt_1)
    linarith
  have hcont_num : Continuous (fun lam : ℝ => 12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2) :=
    ((continuous_const.mul (Real.continuous_cosh.sub continuous_const)).add continuous_const)
  have hcont_den : Continuous (fun lam : ℝ => L * slidingInertiaFactor lam) := by
    unfold slidingInertiaFactor
    exact continuous_const.mul (continuous_const.sub (continuous_const.mul (Real.continuous_cosh.pow 2)))
  have hU1 : {lam : ℝ | c0 / 2 < 12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2} ∈
      nhds slidingCriticalAngle :=
    (isOpen_lt continuous_const hcont_num).mem_nhds (by change c0 / 2 < c0; linarith)
  have hU2 : {lam : ℝ | -slidingCriticalAngle < lam} ∈ nhds slidingCriticalAngle :=
    (isOpen_lt continuous_const continuous_id).mem_nhds
      (by change -slidingCriticalAngle < slidingCriticalAngle; linarith [slidingCriticalAngle_pos])
  have hU3 : {lam : ℝ | L * slidingInertiaFactor lam < (c0 / 2) / B'} ∈
      nhds slidingCriticalAngle := by
    refine (isOpen_lt hcont_den continuous_const).mem_nhds ?_
    change L * slidingInertiaFactor slidingCriticalAngle < (c0 / 2) / B'
    rw [slidingInertiaFactor_critical_eq_zero, mul_zero]
    exact div_pos (by linarith) hB'_pos
  have hmem : ({lam : ℝ | c0 / 2 < 12 * g * (Real.cosh lam - 1) + L * omega0 ^ 2} ∩
      ({lam : ℝ | -slidingCriticalAngle < lam} ∩
       {lam : ℝ | L * slidingInertiaFactor lam < (c0 / 2) / B'})) ∩
      Set.Iio slidingCriticalAngle ∈
      nhdsWithin slidingCriticalAngle (Set.Iio slidingCriticalAngle) :=
    Filter.inter_mem
      (nhdsWithin_le_nhds (Filter.inter_mem hU1 (Filter.inter_mem hU2 hU3)))
      self_mem_nhdsWithin
  filter_upwards [hmem] with lam hlam
  rcases hlam with ⟨⟨hnum, hgt, hden_small⟩, hlt⟩
  change slidingCriticalAngle > lam at hlt
  have habs : |lam| < slidingCriticalAngle := abs_lt.mpr ⟨hgt, hlt⟩
  have hden_pos : 0 < L * slidingInertiaFactor lam :=
    mul_pos hL (slidingInertiaFactor_pos_of_abs_lt habs)
  have hB'_mul : B' * (L * slidingInertiaFactor lam) < c0 / 2 := by
    rw [mul_comm]
    exact (lt_div_iff₀ hB'_pos).mp hden_small
  have hlt_omega : B' < slidingOmegaSq L g omega0 lam := by
    unfold slidingOmegaSq
    exact (lt_div_iff₀ hden_pos).mpr (lt_trans hB'_mul hnum)
  exact le_of_lt (lt_of_le_of_lt hB_le hlt_omega)

/-! ## 3. Disintegrating Prism Aspect-Ratio Threshold (`03/TopplingExtra.html#DISINTEGRATING`) -/

/-- Potential energy `U_prism(λ) = (1/2) m g (L cosh λ + w sinh λ)` of a rectangular prism of
height `L` and timelike width `w` pivoted at its bottom corner `(0, 0)` (`#DISINTEGRATING`). -/
noncomputable def prismPotential (L w m g lam : ℝ) : ℝ :=
  (1 / 2 : ℝ) * m * g * (L * Real.cosh lam + w * Real.sinh lam)

/-- Rotational kinetic energy `K_prism(ω) = -(1/6)(L² - w²) m ω²` (`#DISINTEGRATING`). -/
noncomputable def prismKinetic (L w m omega : ℝ) : ℝ :=
  -(1 / 6 : ℝ) * (L ^ 2 - w ^ 2) * m * omega ^ 2

/-- Total mechanical energy `E_prism(λ, ω) = U_prism(λ) + K_prism(ω)` (`#DISINTEGRATING`). -/
noncomputable def prismEnergy (L w m g lam omega : ℝ) : ℝ :=
  prismPotential L w m g lam + prismKinetic L w m omega

/-- Ground-supported potential energy `U_ground(λ) = (1/2) m g (L cosh λ + w |sinh λ|)` on
impenetrable horizontal ground `y ≥ 0` (pivoting on `(0, 0)` for `λ ≥ 0` and `(w, 0)` for `λ ≤ 0`). -/
noncomputable def groundSupportedPrismPotential (L w m g lam : ℝ) : ℝ :=
  (1 / 2 : ℝ) * m * g * (L * Real.cosh lam + w * |Real.sinh lam|)

/-- Total mechanical energy on impenetrable ground `y ≥ 0`. -/
noncomputable def groundSupportedPrismEnergy (L w m g lam omega : ℝ) : ℝ :=
  groundSupportedPrismPotential L w m g lam + prismKinetic L w m omega

/-- Explicit upper bound `Λ_max(L, w, m, g, E₀)` for a wide prism (`w > L > 0`). -/
noncomputable def widePrismLambdaBound (L w m g E0 : ℝ) : ℝ :=
  max 0 (Real.log ((w - L + 4 * E0 / (m * g)) / (w + L)))

/-- When `w > L > 0` (`m ≥ 0`), the prism's rotational kinetic energy `+(1/6)(w² - L²) m ω²`
is nonnegative (`#DISINTEGRATING`). -/
theorem prismKinetic_nonneg {L w m : ℝ} (hL : 0 ≤ L) (hLw : L ≤ w) (hm : 0 ≤ m) (omega : ℝ) :
    0 ≤ prismKinetic L w m omega := by
  unfold prismKinetic
  have hsq : L ^ 2 ≤ w ^ 2 := by nlinarith
  have hdiff : 0 ≤ w ^ 2 - L ^ 2 := sub_nonneg.mpr hsq
  have heq : -(1 / 6 : ℝ) * (L ^ 2 - w ^ 2) * m * omega ^ 2 =
      (1 / 6 : ℝ) * (w ^ 2 - L ^ 2) * m * omega ^ 2 := by ring
  rw [heq]
  positivity

theorem prismKinetic_pos {L w m omega : ℝ} (hL : 0 ≤ L) (hLw : L < w) (hm : 0 < m) (hw : omega ≠ 0) :
    0 < prismKinetic L w m omega := by
  unfold prismKinetic
  have hdiff : 0 < w ^ 2 - L ^ 2 := by nlinarith
  have hw2 : 0 < omega ^ 2 := sq_pos_of_ne_zero hw
  have heq : -(1 / 6 : ℝ) * (L ^ 2 - w ^ 2) * m * omega ^ 2 =
      (1 / 6 : ℝ) * (w ^ 2 - L ^ 2) * m * omega ^ 2 := by ring
  rw [heq]
  positivity

theorem hasDerivAt_prismPotential (L w m g lam : ℝ) :
    HasDerivAt (prismPotential L w m g)
      ((1 / 2 : ℝ) * m * g * (L * Real.sinh lam + w * Real.cosh lam)) lam := by
  unfold prismPotential
  have hinner : HasDerivAt (fun x => L * Real.cosh x + w * Real.sinh x)
      (L * Real.sinh lam + w * Real.cosh lam) lam :=
    ((Real.hasDerivAt_cosh lam).const_mul L).add ((Real.hasDerivAt_sinh lam).const_mul w)
  exact hinner.const_mul ((1 / 2 : ℝ) * m * g)

/-- For `0 < L ≤ w`, `d/dλ U_prism(λ) > 0` for ALL `λ : ℝ` (since `|tanh λ| < 1 ≤ w/L`);
hence unconstrained single-corner potential `U_prism` is strictly increasing on `ℝ` and has
no critical point on `ℝ`. -/
theorem prismPotential_deriv_pos {L w m g : ℝ}
    (hL : 0 < L) (hLw : L ≤ w) (hm : 0 < m) (hg : 0 < g) (lam : ℝ) :
    0 < deriv (prismPotential L w m g) lam := by
  rw [(hasDerivAt_prismPotential L w m g lam).deriv]
  have hcosh_pos : 0 < Real.cosh lam := Real.cosh_pos lam
  have hsq : Real.cosh lam ^ 2 - Real.sinh lam ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq lam
  have hsinh_gt : -Real.cosh lam < Real.sinh lam := by nlinarith [hcosh_pos, hsq]
  have hlin : 0 < L * Real.sinh lam + w * Real.cosh lam := by
    nlinarith [hL, hLw, hcosh_pos, hsinh_gt]
  exact mul_pos (by positivity) hlin

theorem prismPotential_strictMono {L w m g : ℝ}
    (hL : 0 < L) (hLw : L ≤ w) (hm : 0 < m) (hg : 0 < g) :
    StrictMono (prismPotential L w m g) :=
  strictMono_of_deriv_pos (prismPotential_deriv_pos hL hLw hm hg)

theorem prismPotential_no_critical_point {L w m g : ℝ}
    (hL : 0 < L) (hLw : L ≤ w) (hm : 0 < m) (hg : 0 < g) :
    ¬ ∃ lam : ℝ, deriv (prismPotential L w m g) lam = 0 := by
  rintro ⟨lam, h0⟩
  exact ne_of_gt (prismPotential_deriv_pos hL hLw hm hg lam) h0

/-- **Wide-Prism Global Upper Bound (`w > L > 0`, `#DISINTEGRATING`)**:
When `w > L > 0` (`m > 0, g > 0`), positive kinetic energy prevents `+45°` null-cone runaway:
every `(λ, ω)` with `E_prism(λ, ω) ≤ E₀` satisfies `λ ≤ widePrismLambdaBound L w m g E₀`. -/
theorem wide_prism_lambda_upper_bound {L w m g E0 lam omega : ℝ}
    (hL : 0 < L) (hLw : L < w) (hm : 0 < m) (hg : 0 < g)
    (hE : prismEnergy L w m g lam omega ≤ E0) :
    lam ≤ widePrismLambdaBound L w m g E0 := by
  unfold widePrismLambdaBound
  by_cases hlam0 : lam ≤ 0
  · exact le_trans hlam0 (le_max_left _ _)
  · have hlam_pos : 0 < lam := lt_of_not_ge hlam0
    apply le_trans _ (le_max_right 0 _)
    have hK : 0 ≤ prismKinetic L w m omega :=
      prismKinetic_nonneg (le_of_lt hL) (le_of_lt hLw) (le_of_lt hm) omega
    have hU : prismPotential L w m g lam ≤ E0 := by
      unfold prismEnergy at hE
      linarith
    have hmg_pos : 0 < m * g := mul_pos hm hg
    have hcomb : L * Real.cosh lam + w * Real.sinh lam ≤ 2 * E0 / (m * g) := by
      unfold prismPotential at hU
      exact (le_div_iff₀ hmg_pos).mpr (by linarith)
    set u : ℝ := Real.exp lam
    have hu_gt_1 : 1 < u := Real.one_lt_exp_iff.mpr hlam_pos
    have hu_pos : 0 < u := lt_trans zero_lt_one hu_gt_1
    have hu_inv_le_1 : u⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (le_of_lt hu_gt_1)
    have hexpand : L * Real.cosh lam + w * Real.sinh lam =
        ((w + L) * u - (w - L) * u⁻¹) / 2 := by
      change L * Real.cosh lam + w * Real.sinh lam =
          ((w + L) * Real.exp lam - (w - L) * (Real.exp lam)⁻¹) / 2
      rw [Real.cosh_eq, Real.sinh_eq, Real.exp_neg]
      ring
    have hlower : ((w + L) * u - (w - L)) / 2 ≤ L * Real.cosh lam + w * Real.sinh lam := by
      rw [hexpand]
      have hwL : 0 < w - L := sub_pos.mpr hLw
      nlinarith [hwL, hu_inv_le_1]
    have hbound_u : u ≤ (w - L + 4 * E0 / (m * g)) / (w + L) := by
      have hwL_sum : 0 < w + L := by linarith
      apply (le_div_iff₀ hwL_sum).mpr
      have h2 : (w + L) * u - (w - L) ≤ 4 * E0 / (m * g) := by
        have hstep : ((w + L) * u - (w - L)) / 2 ≤ 2 * E0 / (m * g) := le_trans hlower hcomb
        calc
          (w + L) * u - (w - L) ≤ 2 * (2 * E0 / (m * g)) := by linarith [hstep]
          _ = 4 * E0 / (m * g) := by ring
      linarith
    have hlog := Real.log_le_log hu_pos hbound_u
    rwa [Real.log_exp] at hlog

/-- On impenetrable horizontal ground `y ≥ 0`, `λ = 0` is the strict global minimum of
`groundSupportedPrismPotential` for every `L > 0, w > 0, m > 0, g > 0`. -/
theorem groundSupportedPrismPotential_strict_min {L w m g lam : ℝ}
    (hL : 0 < L) (hw : 0 < w) (hm : 0 < m) (hg : 0 < g) (hlam : lam ≠ 0) :
    groundSupportedPrismPotential L w m g 0 < groundSupportedPrismPotential L w m g lam := by
  unfold groundSupportedPrismPotential
  rw [Real.cosh_zero, Real.sinh_zero, abs_zero, mul_zero, add_zero]
  have hcosh_ge : 1 ≤ Real.cosh lam := Real.one_le_cosh lam
  have hsinh_ne : Real.sinh lam ≠ 0 := by
    intro hs0
    rw [Real.sinh_eq] at hs0
    have hexp_eq : Real.exp lam = Real.exp (-lam) := by linarith
    have hlam_eq : lam = -lam := Real.exp_injective hexp_eq
    exact hlam (by linarith)
  have habs_pos : 0 < |Real.sinh lam| := abs_pos.mpr hsinh_ne
  have hinner : L * 1 < L * Real.cosh lam + w * |Real.sinh lam| := by
    nlinarith [hL, hw, hcosh_ge, habs_pos]
  exact mul_lt_mul_of_pos_left hinner (by positivity)

/-- **Two-Sided Compact Phase-Space Trapping on Impenetrable Ground (`w > L > 0`)**:
For a wide prism (`w > L > 0`, `m > 0, g > 0`) supported by horizontal ground `y ≥ 0`,
conservation of energy `groundSupportedPrismEnergy ≤ E₀` traps BOTH `+λ` and `-λ` in the
compact symmetric interval `[-Λ_max, +Λ_max]` and bounds `ω²`. -/
theorem wide_prism_ground_supported_compact_bounds {L w m g E0 lam omega : ℝ}
    (hL : 0 < L) (hLw : L < w) (hm : 0 < m) (hg : 0 < g)
    (hE : groundSupportedPrismEnergy L w m g lam omega ≤ E0) :
    |lam| ≤ widePrismLambdaBound L w m g E0 ∧
      omega ^ 2 ≤ 6 * (E0 - (1 / 2 : ℝ) * m * g * L) / ((w ^ 2 - L ^ 2) * m) := by
  refine ⟨?_, ?_⟩
  · have hsymm : prismEnergy L w m g |lam| omega =
        groundSupportedPrismEnergy L w m g lam omega := by
      unfold prismEnergy groundSupportedPrismEnergy prismPotential groundSupportedPrismPotential
      congr 3
      rw [Real.cosh_abs]
      congr 2
      rcases le_or_gt 0 lam with h0 | hneg
      · rw [abs_of_nonneg h0, abs_of_nonneg (Real.sinh_nonneg_iff.mpr h0)]
      · rw [abs_of_neg hneg, Real.sinh_neg,
          abs_of_neg (Real.sinh_neg_iff.mpr hneg)]
    exact wide_prism_lambda_upper_bound hL hLw hm hg (by linarith)
  · have hU_ge : (1 / 2 : ℝ) * m * g * L ≤ groundSupportedPrismPotential L w m g lam := by
      unfold groundSupportedPrismPotential
      have hcosh : 1 ≤ Real.cosh lam := Real.one_le_cosh lam
      have habs : 0 ≤ |Real.sinh lam| := abs_nonneg _
      have hw : 0 < w := lt_trans hL hLw
      have h1 : L ≤ L * Real.cosh lam + w * |Real.sinh lam| := by nlinarith
      exact le_trans (by ring_nf; rfl) (mul_le_mul_of_nonneg_left h1 (by positivity))
    have hK_le : prismKinetic L w m omega ≤ E0 - (1 / 2 : ℝ) * m * g * L := by
      unfold groundSupportedPrismEnergy at hE
      linarith
    have hdenom_pos : 0 < (w ^ 2 - L ^ 2) * m := mul_pos (by nlinarith) hm
    apply (le_div_iff₀ hdenom_pos).mpr
    unfold prismKinetic at hK_le
    linarith

/-! ## 4. Ultrahyperbolic Isotropic Elasticity No-Go Theorem -/

/-- `(+,+,-)` spatial quadratic form `k_x² + k_y² - k_u²` on wavevectors/displacements in *Dichronauts* space. -/
def dichronautsMetricSq (kx ky ku : ℝ) : ℝ :=
  kx ^ 2 + ky ^ 2 - ku ^ 2

/-- Twice the `SO(2, 1)`-isotropic Hookean strain energy density
`2 W_iso(ε) = λ_L (ε_xx + ε_yy - ε_uu)² + 2 μ_L (ε_xx² + ε_yy² + ε_uu² + 2 ε_xy² - 2 ε_xu² - 2 ε_yu²)`
evaluated on a plane-wave strain `ε_ij = ((g a)_i k_j + (g a)_j k_i) / 2` with `g = diag(1, 1, -1)`. -/
def isotropicPlaneWaveQuadraticForm (lamL muL kx ky ku ax ay au : ℝ) : ℝ :=
  let exx := ax * kx
  let eyy := ay * ky
  let euu := -au * ku
  let exy2 := ax * ky + ay * kx
  let exu2 := ax * ku - au * kx
  let eyu2 := ay * ku - au * ky
  lamL * (exx + eyy - euu) ^ 2 +
    muL * (2 * exx ^ 2 + 2 * eyy ^ 2 + 2 * euu ^ 2 + exy2 ^ 2 - exu2 ^ 2 - eyu2 ^ 2)

/-- Principal symbol `μ_L (k_x² + k_y² - k_u²)` of `SO(2, 1)`-isotropic shear waves. -/
def shearSymbol (muL kx ky ku : ℝ) : ℝ :=
  muL * dichronautsMetricSq kx ky ku

/-- Principal symbol `(λ_L + 2 μ_L)(k_x² + k_y² - k_u²)` of `SO(2, 1)`-isotropic compressional waves. -/
def compressionalSymbol (lamL muL kx ky ku : ℝ) : ℝ :=
  (lamL + 2 * muL) * dichronautsMetricSq kx ky ku

/-- **Acoustic Decomposition of `SO(2, 1)`-Isotropic Hookean Strain Energy**:
`isotropicPlaneWaveQuadraticForm` decomposes identically into the shear acoustic form
`shearSymbol * g(a, a)` plus the longitudinal divergence form `(λ_L + μ_L)(k · a)²`. -/
theorem isotropicPlaneWaveQuadraticForm_eq (lamL muL kx ky ku ax ay au : ℝ) :
    isotropicPlaneWaveQuadraticForm lamL muL kx ky ku ax ay au =
      shearSymbol muL kx ky ku * dichronautsMetricSq ax ay au +
        (lamL + muL) * (ax * kx + ay * ky + au * ku) ^ 2 := by
  unfold isotropicPlaneWaveQuadraticForm shearSymbol dichronautsMetricSq
  ring

/-- On any transverse polarization (`a_x k_x + a_y k_y + a_u k_u = 0`), the Hookean acoustic
quadratic form equals `shearSymbol(k) * g(a, a)`. -/
theorem isotropicPlaneWave_transverse_symbol {lamL muL kx ky ku ax ay au : ℝ}
    (htrans : ax * kx + ay * ky + au * ku = 0) :
    isotropicPlaneWaveQuadraticForm lamL muL kx ky ku ax ay au =
      shearSymbol muL kx ky ku * dichronautsMetricSq ax ay au := by
  rw [isotropicPlaneWaveQuadraticForm_eq, htrans]
  ring

/-- On the longitudinal polarization `(a_x, a_y, a_u) = g⁻¹ k = (k_x, k_y, -k_u)`, the Hookean
acoustic quadratic form equals `compressionalSymbol(k) * g(a, a)`. -/
theorem isotropicPlaneWave_longitudinal_symbol (lamL muL kx ky ku : ℝ) :
    isotropicPlaneWaveQuadraticForm lamL muL kx ky ku kx ky (-ku) =
      compressionalSymbol lamL muL kx ky ku * dichronautsMetricSq kx ky (-ku) := by
  rw [isotropicPlaneWaveQuadraticForm_eq]
  unfold compressionalSymbol shearSymbol dichronautsMetricSq
  ring

theorem shearSymbol_scale (muL s kx ky ku : ℝ) :
    shearSymbol muL (s * kx) (s * ky) (s * ku) = s ^ 2 * shearSymbol muL kx ky ku := by
  unfold shearSymbol dichronautsMetricSq
  ring

theorem compressionalSymbol_scale (lamL muL s kx ky ku : ℝ) :
    compressionalSymbol lamL muL (s * kx) (s * ky) (s * ku) =
      s ^ 2 * compressionalSymbol lamL muL kx ky ku := by
  unfold compressionalSymbol dichronautsMetricSq
  ring

/-- **Ultrahyperbolic Isotropic Elasticity No-Go Theorem**:
For any nonzero Lamé pair `(λ_L, μ_L) ≠ (0, 0)`, there exists a spatial wavevector
`(k_x, k_y, k_u) ∈ ℝ³` where either the shear symbol or the compressional symbol is strictly
negative (`ω² < 0`). -/
theorem ultrahyperbolic_isotropic_elasticity_nogo {lamL muL : ℝ}
    (hne : (lamL, muL) ≠ (0, 0)) :
    ∃ kx ky ku : ℝ,
      shearSymbol muL kx ky ku < 0 ∨ compressionalSymbol lamL muL kx ky ku < 0 := by
  by_cases hmu : muL = 0
  · have hlam : lamL ≠ 0 := by
      intro hl0
      exact hne (Prod.ext hl0 hmu)
    rcases lt_or_gt_of_ne hlam with hneg | hpos
    · refine ⟨1, 0, 0, Or.inr ?_⟩
      unfold compressionalSymbol dichronautsMetricSq
      rw [hmu]
      linarith
    · refine ⟨0, 0, 1, Or.inr ?_⟩
      unfold compressionalSymbol dichronautsMetricSq
      rw [hmu]
      linarith
  · rcases lt_or_gt_of_ne hmu with hneg | hpos
    · refine ⟨1, 0, 0, Or.inl ?_⟩
      unfold shearSymbol dichronautsMetricSq
      linarith
    · refine ⟨0, 0, 1, Or.inl ?_⟩
      unfold shearSymbol dichronautsMetricSq
      linarith

theorem tendsto_sq_mul_neg_atBot {c : ℝ} (hc : c < 0) :
    Filter.Tendsto (fun s : ℝ => s ^ 2 * c) Filter.atTop Filter.atBot := by
  rw [Filter.tendsto_atBot]
  intro b
  set R : ℝ := max 1 ((|b| + 1) / (-c))
  filter_upwards [Filter.eventually_ge_atTop R] with s hs
  have hs1 : 1 ≤ s := le_trans (le_max_left _ _) hs
  have hs_le_sq : s ≤ s ^ 2 := by nlinarith [hs1]
  have hR2 : (|b| + 1) / (-c) ≤ s := le_trans (le_max_right _ _) hs
  have hneg_c : 0 < -c := neg_pos.mpr hc
  have hmul1 : |b| + 1 ≤ s * (-c) := (div_le_iff₀ hneg_c).mp hR2
  have hmul2 : s * (-c) ≤ s ^ 2 * (-c) := mul_le_mul_of_nonneg_right hs_le_sq (le_of_lt hneg_c)
  have hb_abs : -|b| ≤ b := neg_abs_le b
  linarith

/-- **Unbounded UV Hadamard Instability of `SO(2, 1)`-Isotropic Elasticity**:
For any `(λ_L, μ_L) ≠ (0, 0)` and mass density `ρ > 0`, there exists a spatial direction
`(k_x, k_y, k_u)` along which either `shearSymbol / ρ → -∞` or `compressionalSymbol / ρ → -∞`
at `s • (k_x, k_y, k_u)` as `s → +∞`, yielding arbitrarily fast exponential growth `e^{γ(s) t}`. -/
theorem ultrahyperbolic_uv_instability {lamL muL ρ : ℝ}
    (hne : (lamL, muL) ≠ (0, 0)) (hρ : 0 < ρ) :
    ∃ kx ky ku : ℝ,
      Filter.Tendsto (fun s : ℝ => shearSymbol muL (s * kx) (s * ky) (s * ku) / ρ)
        Filter.atTop Filter.atBot ∨
      Filter.Tendsto (fun s : ℝ => compressionalSymbol lamL muL (s * kx) (s * ky) (s * ku) / ρ)
        Filter.atTop Filter.atBot := by
  obtain ⟨kx, ky, ku, hsym⟩ := ultrahyperbolic_isotropic_elasticity_nogo hne
  refine ⟨kx, ky, ku, ?_⟩
  rcases hsym with hshear | hcomp
  · left
    have hc_neg : shearSymbol muL kx ky ku / ρ < 0 := div_neg_of_neg_of_pos hshear hρ
    have hfun : (fun s : ℝ => shearSymbol muL (s * kx) (s * ky) (s * ku) / ρ) =
        fun s : ℝ => s ^ 2 * (shearSymbol muL kx ky ku / ρ) := by
      funext s
      rw [shearSymbol_scale, mul_div_assoc]
    rw [hfun]
    exact tendsto_sq_mul_neg_atBot hc_neg
  · right
    have hc_neg : compressionalSymbol lamL muL kx ky ku / ρ < 0 := div_neg_of_neg_of_pos hcomp hρ
    have hfun : (fun s : ℝ => compressionalSymbol lamL muL (s * kx) (s * ky) (s * ku) / ρ) =
        fun s : ℝ => s ^ 2 * (compressionalSymbol lamL muL kx ky ku / ρ) := by
      funext s
      rw [compressionalSymbol_scale, mul_div_assoc]
    rw [hfun]
    exact tendsto_sq_mul_neg_atBot hc_neg

end

end Orthogonal.Dichronauts
