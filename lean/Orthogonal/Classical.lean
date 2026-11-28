module

public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Tactic

/-!
# Classical Riemannian Relativistic Mechanics and Thermodynamics

Formalizes the classical kinematics, Hamiltonian Legendre transform, and free-particle
energy bounds of Greg Egan's *Orthogonal* (`(+,+,+,+)` Riemannian metric signature):

* `02/Motion.html#EM`: Speed-dependent energy `E(m, v) = m / √(1 + v²)` and spatial momentum
  `p(m, v) = m v / √(1 + v²)`, satisfying the dual-Pythagorean identity `E² + p² = m²`.
* `02/Motion.html#EM` & `05/Thermodynamics.html`: Two-sided free-particle energy bound
  `0 < E(m, v) ≤ m` for `m > 0` (and `0 < ∑ᵢ E(mᵢ, vᵢ) ≤ ∑ᵢ mᵢ` for ideal many-body gases),
  together with negative `dΩ/dE` above `m / √2`, refuting claims that free Riemannian
  thermodynamic energy is unbounded below.
* `02/MotionExtra.html#HL` (eqs. 6–20): The **Hamiltonian Momentum Sign Theorem**: for
  `H(p_H) = √(m² - p_H²)` on `|p_H| < m`, `dH/dp_H = -p_H / √(m² - p_H²)`, so Hamilton's
  velocity equation `dx/dt = ∂H/∂p_H = v` holds if and only if `p_H = -p(m, v)`, whereas
  the naive identification `p_H = +p(m, v)` gives `dx/dt = -v`.
-/

namespace Orthogonal.Classical

@[expose] public section

/-- Riemannian relativistic total energy `E(m, v) = m / √(1 + v²)` (`02/Motion.html#EM`). -/
noncomputable def riemannianEnergy (m v : ℝ) : ℝ :=
  m / Real.sqrt (1 + v ^ 2)

/-- Riemannian relativistic spatial momentum `p(m, v) = m v / √(1 + v²)` (`02/Motion.html#EM`). -/
noncomputable def riemannianMomentum (m v : ℝ) : ℝ :=
  m * v / Real.sqrt (1 + v ^ 2)

/-- Riemannian free-particle Lagrangian `L(m, v) = -m √(1 + v²)` from `S = -m ∫ ds`
(`02/MotionExtra.html#HL`, eqs. 16–20). -/
noncomputable def riemannianLagrangian (m v : ℝ) : ℝ :=
  -m * Real.sqrt (1 + v ^ 2)

/-- Riemannian free-particle Hamiltonian `H(m, p_H) = √(m² - p_H²)` on `|p_H| < m`
(`02/MotionExtra.html#HL`, eqs. 6–15). -/
noncomputable def freeHamiltonian (m pH : ℝ) : ℝ :=
  Real.sqrt (m ^ 2 - pH ^ 2)

/-- 3D Riemannian single-particle density-of-states factor `E √(m² - E²)`
(`05/ThermodynamicsExtra.html#IG`). -/
noncomputable def densityOfStatesFactor (m E : ℝ) : ℝ :=
  E * Real.sqrt (m ^ 2 - E ^ 2)

theorem sqrt_one_add_sq_pos (v : ℝ) : 0 < Real.sqrt (1 + v ^ 2) :=
  Real.sqrt_pos.mpr (by positivity)

theorem one_le_sqrt_one_add_sq (v : ℝ) : 1 ≤ Real.sqrt (1 + v ^ 2) := by
  calc
    (1 : ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
    _ ≤ Real.sqrt (1 + v ^ 2) := Real.sqrt_le_sqrt (by nlinarith)

/-- **Dual-Pythagorean Energy–Momentum Identity** (`02/Motion.html#EM`):
`E(m, v)² + p(m, v)² = m²` for all `m, v : ℝ`. -/
theorem energy_momentum_sq_sum (m v : ℝ) :
    riemannianEnergy m v ^ 2 + riemannianMomentum m v ^ 2 = m ^ 2 := by
  unfold riemannianEnergy riemannianMomentum
  have hsq : Real.sqrt (1 + v ^ 2) ^ 2 = 1 + v ^ 2 := Real.sq_sqrt (by positivity)
  have h1v : (1 : ℝ) + v ^ 2 ≠ 0 := by positivity
  calc
    (m / Real.sqrt (1 + v ^ 2)) ^ 2 + (m * v / Real.sqrt (1 + v ^ 2)) ^ 2
        = (m ^ 2 + (m * v) ^ 2) / Real.sqrt (1 + v ^ 2) ^ 2 := by
            rw [div_pow, div_pow, add_div]
    _ = m ^ 2 * (1 + v ^ 2) / (1 + v ^ 2) := by rw [hsq]; ring
    _ = m ^ 2 := mul_div_cancel_right₀ (m ^ 2) h1v

/-- Free Riemannian energy is strictly positive for `m > 0`. -/
theorem energy_pos {m : ℝ} (hm : 0 < m) (v : ℝ) : 0 < riemannianEnergy m v :=
  div_pos hm (sqrt_one_add_sq_pos v)

/-- Free Riemannian energy never exceeds rest mass `m` (`m ≥ 0`), decreasing as speed increases. -/
theorem energy_le_mass {m : ℝ} (hm : 0 ≤ m) (v : ℝ) : riemannianEnergy m v ≤ m :=
  div_le_self hm (one_le_sqrt_one_add_sq v)

/-- **Two-Sided Free Energy Bound** (`02/Motion.html#EM`, `05/Thermodynamics.html`):
For `m > 0` and every velocity `v : ℝ`, `0 < E(m, v) ≤ m`. In particular, free relativistic
energy in *Orthogonal* is strictly bounded below by `0` and above by `m`. -/
theorem energy_two_sided_bound {m : ℝ} (hm : 0 < m) (v : ℝ) :
    0 < riemannianEnergy m v ∧ riemannianEnergy m v ≤ m :=
  ⟨energy_pos hm v, energy_le_mass (le_of_lt hm) v⟩

/-- Many-body ideal gas total energy is bounded in `(0, ∑ᵢ mᵢ]` for any nonempty finite family
of massive particles (`05/Thermodynamics.html`). -/
theorem ideal_gas_total_energy_bounded {ι : Type*} {s : Finset ι} (hs : s.Nonempty)
    {m v : ι → ℝ} (hm : ∀ i ∈ s, 0 < m i) :
    0 < (∑ i ∈ s, riemannianEnergy (m i) (v i)) ∧
      (∑ i ∈ s, riemannianEnergy (m i) (v i)) ≤ ∑ i ∈ s, m i := by
  refine ⟨Finset.sum_pos (fun i hi => energy_pos (hm i hi) (v i)) hs, ?_⟩
  exact Finset.sum_le_sum (fun i hi => energy_le_mass (le_of_lt (hm i hi)) (v i))

/-- Spatial momentum is strictly bounded in magnitude by rest mass `|p(m, v)| < m` for `m > 0`. -/
theorem abs_momentum_lt_mass {m : ℝ} (hm : 0 < m) (v : ℝ) :
    |riemannianMomentum m v| < m := by
  have hE : 0 < riemannianEnergy m v ^ 2 := sq_pos_of_pos (energy_pos hm v)
  have hsum := energy_momentum_sq_sum m v
  have hp2 : riemannianMomentum m v ^ 2 < m ^ 2 := by linarith
  rw [abs_lt]
  constructor <;> nlinarith [hm, hp2]

theorem abs_neg_momentum_lt_mass {m : ℝ} (hm : 0 < m) (v : ℝ) :
    |-riemannianMomentum m v| < m := by
  rw [abs_neg]
  exact abs_momentum_lt_mass hm v

/-- Derivative of `H(p_H) = √(m² - p_H²)` on the momentum ball `|p_H| < m`
(`02/MotionExtra.html#HL`, eqs. 6–15). -/
theorem hasDerivAt_freeHamiltonian {m pH : ℝ} (hp : |pH| < m) :
    HasDerivAt (freeHamiltonian m) (-pH / Real.sqrt (m ^ 2 - pH ^ 2)) pH := by
  have hsub : 0 < m ^ 2 - pH ^ 2 := by
    rw [abs_lt] at hp
    nlinarith [hp.1, hp.2]
  have hinner := (hasDerivAt_const pH (m ^ 2)).sub (hasDerivAt_pow 2 pH)
  have hsqrt := hinner.sqrt (ne_of_gt hsub)
  unfold freeHamiltonian
  convert hsqrt using 1
  dsimp
  simp only [pow_one, zero_sub]
  have hs0 : Real.sqrt (m ^ 2 - pH ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hsub)
  field_simp [hs0]

theorem deriv_freeHamiltonian {m pH : ℝ} (hp : |pH| < m) :
    deriv (freeHamiltonian m) pH = -pH / Real.sqrt (m ^ 2 - pH ^ 2) :=
  (hasDerivAt_freeHamiltonian hp).deriv

theorem freeHamiltonian_at_momentum {m : ℝ} (hm : 0 < m) (v : ℝ) :
    freeHamiltonian m (riemannianMomentum m v) = riemannianEnergy m v := by
  unfold freeHamiltonian
  have hE : 0 ≤ riemannianEnergy m v := le_of_lt (energy_pos hm v)
  have hdiff : m ^ 2 - riemannianMomentum m v ^ 2 = riemannianEnergy m v ^ 2 := by
    linarith [energy_momentum_sq_sum m v]
  rw [hdiff, Real.sqrt_sq hE]

theorem freeHamiltonian_at_neg_momentum {m : ℝ} (hm : 0 < m) (v : ℝ) :
    freeHamiltonian m (-riemannianMomentum m v) = riemannianEnergy m v := by
  unfold freeHamiltonian
  rw [neg_sq]
  exact freeHamiltonian_at_momentum hm v

/-- **Hamiltonian Momentum Sign Theorem** (`02/MotionExtra.html#HL`, eqs. 6–20):
For `|p_H| < m`, Hamilton's velocity equation `∂H/∂p_H = v` holds if and only if the
canonical momentum equals the *negated* spatial momentum `p_H = -p(m, v)`. -/
theorem hamilton_velocity_eq_iff {m pH v : ℝ} (hp : |pH| < m) :
    deriv (freeHamiltonian m) pH = v ↔ pH = -riemannianMomentum m v := by
  have hm : 0 < m := lt_of_le_of_lt (abs_nonneg pH) hp
  have hm0 : m ≠ 0 := ne_of_gt hm
  rw [deriv_freeHamiltonian hp]
  constructor
  · intro hv
    set s := Real.sqrt (m ^ 2 - pH ^ 2)
    have hsub : 0 < m ^ 2 - pH ^ 2 := by
      rw [abs_lt] at hp
      nlinarith [hp.1, hp.2]
    have hs_pos : 0 < s := Real.sqrt_pos.mpr hsub
    have hs0 : s ≠ 0 := ne_of_gt hs_pos
    have hs_sq : s ^ 2 = m ^ 2 - pH ^ 2 := Real.sq_sqrt (le_of_lt hsub)
    have hpH : pH = -(v * s) := by
      have hmul : -pH = v * s := (div_eq_iff hs0).mp hv
      linarith
    set r := Real.sqrt (1 + v ^ 2)
    have hr_pos : 0 < r := sqrt_one_add_sq_pos v
    have hr0 : r ≠ 0 := ne_of_gt hr_pos
    have hr_sq : r ^ 2 = 1 + v ^ 2 := Real.sq_sqrt (by positivity)
    have hsr_sq : (s * r) ^ 2 = m ^ 2 := by
      calc
        (s * r) ^ 2 = s ^ 2 * r ^ 2 := by ring
        _ = (m ^ 2 - pH ^ 2) * (1 + v ^ 2) := by rw [hs_sq, hr_sq]
        _ = m ^ 2 - pH ^ 2 + v ^ 2 * s ^ 2 := by rw [← hs_sq]; ring
        _ = m ^ 2 := by rw [hpH]; ring
    have hsr_eq : s * r = m := by
      nlinarith [mul_pos hs_pos hr_pos, hm, hsr_sq]
    have hs_eq : s = m / r := eq_div_of_mul_eq hr0 hsr_eq
    unfold riemannianMomentum
    change pH = -(m * v / r)
    rw [hpH, hs_eq]
    ring
  · intro hpH
    rw [hpH]
    change -(-riemannianMomentum m v) / freeHamiltonian m (-riemannianMomentum m v) = v
    rw [neg_neg, freeHamiltonian_at_neg_momentum hm v]
    unfold riemannianMomentum riemannianEnergy
    have hr0 : Real.sqrt (1 + v ^ 2) ≠ 0 := ne_of_gt (sqrt_one_add_sq_pos v)
    field_simp [hm0, hr0]

/-- Substituting the naive spatial momentum `p_H = +p(m, v)` into `∂H/∂p_H` yields `-v`
(`02/MotionExtra.html#HL`, eq. 7). -/
theorem deriv_freeHamiltonian_naive_momentum {m : ℝ} (hm : 0 < m) (v : ℝ) :
    deriv (freeHamiltonian m) (riemannianMomentum m v) = -v := by
  rw [deriv_freeHamiltonian (abs_momentum_lt_mass hm v)]
  change -riemannianMomentum m v / freeHamiltonian m (riemannianMomentum m v) = -v
  rw [freeHamiltonian_at_momentum hm v]
  unfold riemannianMomentum riemannianEnergy
  have hm0 : m ≠ 0 := ne_of_gt hm
  have hr0 : Real.sqrt (1 + v ^ 2) ≠ 0 := ne_of_gt (sqrt_one_add_sq_pos v)
  field_simp [hm0, hr0]

/-- Legendre derivative of `L(m, v) = -m √(1 + v²)` gives `∂L/∂v = -p(m, v)` and
`p_H v - L(m, v) = E(m, v)` (`02/MotionExtra.html#HL`, eqs. 16–20). -/
theorem hasDerivAt_riemannianLagrangian (m v : ℝ) :
    HasDerivAt (riemannianLagrangian m) (-riemannianMomentum m v) v := by
  have hinner := (hasDerivAt_const v (1 : ℝ)).add (hasDerivAt_pow 2 v)
  have hsqrt : HasDerivAt (fun y : ℝ => Real.sqrt (1 + y ^ 2))
      ((0 + (2 : ℝ) * v ^ (2 - 1)) / (2 * Real.sqrt (1 + v ^ 2))) v :=
    hinner.sqrt (by change (1 : ℝ) + v ^ 2 ≠ 0; positivity)
  have hL := hsqrt.const_mul (-m)
  unfold riemannianLagrangian riemannianMomentum
  convert hL using 1
  simp only [Nat.reduceSub, pow_one, zero_add]
  have hr0 : Real.sqrt (1 + v ^ 2) ≠ 0 := ne_of_gt (sqrt_one_add_sq_pos v)
  field_simp [hr0]

theorem legendre_transform_riemannianLagrangian (m v : ℝ) :
    (-riemannianMomentum m v) * v - riemannianLagrangian m v = riemannianEnergy m v := by
  unfold riemannianMomentum riemannianLagrangian riemannianEnergy
  have hr0 : Real.sqrt (1 + v ^ 2) ≠ 0 := ne_of_gt (sqrt_one_add_sq_pos v)
  have hsq : Real.sqrt (1 + v ^ 2) ^ 2 = 1 + v ^ 2 := Real.sq_sqrt (by positivity)
  field_simp [hr0]
  rw [hsq]
  ring

/-- Derivative of the 3D single-particle density-of-states weight `E √(m² - E²)` is negative
for `m / √2 < E < m`, producing negative microcanonical temperature despite bounded energy
(`05/ThermodynamicsExtra.html#IG`). -/
theorem hasDerivAt_densityOfStatesFactor {m E : ℝ} (hE : |E| < m) :
    HasDerivAt (densityOfStatesFactor m)
      ((m ^ 2 - 2 * E ^ 2) / Real.sqrt (m ^ 2 - E ^ 2)) E := by
  have hsub : 0 < m ^ 2 - E ^ 2 := by
    rw [abs_lt] at hE
    nlinarith [hE.1, hE.2]
  have hid : HasDerivAt (fun x : ℝ => x) 1 E := hasDerivAt_id E
  have hsqrt : HasDerivAt (freeHamiltonian m) (-E / Real.sqrt (m ^ 2 - E ^ 2)) E :=
    hasDerivAt_freeHamiltonian hE
  have hprod := hid.mul hsqrt
  unfold densityOfStatesFactor
  change HasDerivAt (fun x => x * freeHamiltonian m x) _ E
  convert hprod using 1
  unfold freeHamiltonian
  have hs0 : Real.sqrt (m ^ 2 - E ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hsub)
  have hsq : Real.sqrt (m ^ 2 - E ^ 2) * Real.sqrt (m ^ 2 - E ^ 2) = m ^ 2 - E ^ 2 :=
    Real.mul_self_sqrt (le_of_lt hsub)
  field_simp [hs0]
  nlinarith [hsq]

theorem densityOfStatesFactor_deriv_neg {m E : ℝ} (hm : 0 < m)
    (hlow : m / Real.sqrt 2 < E) (hhigh : E < m) :
    deriv (densityOfStatesFactor m) E < 0 := by
  have hposE : 0 < E := lt_trans (div_pos hm (Real.sqrt_pos.mpr (by norm_num))) hlow
  have habs : |E| < m := by
    rw [abs_of_pos hposE]
    exact hhigh
  rw [(hasDerivAt_densityOfStatesFactor habs).deriv]
  have hsub : 0 < m ^ 2 - E ^ 2 := by nlinarith [hposE, hhigh]
  have hsqrt2_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hm_lt : m < E * Real.sqrt 2 := (div_lt_iff₀ hsqrt2_pos).mp hlow
  have hnum : m ^ 2 - 2 * E ^ 2 < 0 := by
    have hsq2 : (E * Real.sqrt 2) ^ 2 = 2 * E ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by norm_num)]
      ring
    nlinarith [hm, hm_lt, hsq2]
  exact div_neg_of_neg_of_pos hnum (Real.sqrt_pos.mpr hsub)

end

end Orthogonal.Classical
