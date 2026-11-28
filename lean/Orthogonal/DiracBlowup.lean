module

public import Orthogonal.Dirac
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! # Finite-time obstruction for the full one-mode Stokes–Proca equations

All differential equations use derivatives within the time interval, including
one-sided derivatives at its endpoints. The oscillator acceleration is fixed
by the spatial current. The closed comparison set uses the rescaled quantity
`(1/2 - t)^4 K(t)`, which stays continuous even at the barrier's pole.
-/

@[expose] public noncomputable section

namespace Orthogonal.Dirac
open Set Filter MeasureTheory
open scoped Topology Interval

def procaKernel (M u : ℝ) : ℝ := (1 - Real.cos (M*u))/M^2

theorem procaKernel_nonneg (M u : ℝ) : 0 ≤ procaKernel M u :=
  div_nonneg (sub_nonneg.2 (Real.cos_le_one _)) (sq_nonneg _)

def procaHom (M a₀ v₀ w₀ t : ℝ) : ℝ :=
  a₀ + v₀*(Real.sin (M*t)/M) + w₀*procaKernel M t

/-- Green's identity for the third-order oscillator on a closed interval.
The antiderivative in the integration variable is the homogeneous propagator
from the instantaneous jet at that variable to the fixed observation time. -/
theorem proca_duhamel {M t : ℝ} (hM : M ≠ 0) (ht : 0 ≤ t)
    {a v w F : ℝ → ℝ}
    (ha : ∀ x ∈ Icc 0 t, HasDerivWithinAt a (v x) (Icc 0 t) x)
    (hv : ∀ x ∈ Icc 0 t, HasDerivWithinAt v (w x) (Icc 0 t) x)
    (hw : ∀ x ∈ Icc 0 t, HasDerivWithinAt w (F x - M^2*v x) (Icc 0 t) x)
    (hF : ContinuousOn F (Icc 0 t)) :
    a t - procaHom M (a 0) (v 0) (w 0) t =
      ∫ s in 0..t, procaKernel M (t-s) * F s := by
  let H (s : ℝ) := procaHom M (a s) (v s) (w s) (t-s)
  have dH (s : ℝ) (hs : s ∈ Icc 0 t) :
      HasDerivWithinAt H (procaKernel M (t-s)*F s) (Icc 0 t) s := by
    have dp := ((hasDerivAt_const s t).sub (hasDerivAt_id s)).const_mul M
    have ds := dp.sin.div_const M
    have dc := ((hasDerivAt_const s 1).sub dp.cos).div_const (M^2)
    convert (((ha s hs).add ((hv s hs).mul ds.hasDerivWithinAt)).add
      ((hw s hs).mul dc.hasDerivWithinAt)) using 1
    · rfl
    · dsimp [procaKernel]
      field_simp [hM]
      ring
  have hi : ContinuousOn (fun s => procaKernel M (t-s)*F s) (Icc 0 t) := by
    unfold procaKernel
    fun_prop
  have eqn := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht
    (fun s hs => (dH s hs).continuousWithinAt)
    (fun s hs => (dH s (Ioo_subset_Icc_self hs)).hasDerivAt (Icc_mem_nhds hs.1 hs.2))
    (hi.intervalIntegrable_of_Icc ht)
  simpa [H, procaHom, procaKernel] using eqn.symm

/-- State of one Fourier mode in the sector of zero conserved longitudinal
spin. The same real currents describe the spatially varying spinor at nonzero k. -/
structure StokesState where
  a : ℝ → ℝ
  v : ℝ → ℝ
  N : ℝ → ℝ
  J : ℝ → ℝ
  K : ℝ → ℝ

def StokesState.acc (z : StokesState) (e M t : ℝ) := -M^2*z.a t - e*z.J t

structure StokesOn (z : StokesState) (e m M k L : ℝ) : Prop where
  da : ∀ t ∈ Icc 0 L, HasDerivWithinAt z.a (z.v t) (Icc 0 L) t
  dv : ∀ t ∈ Icc 0 L, HasDerivWithinAt z.v (z.acc e M t) (Icc 0 L) t
  dN : ∀ t ∈ Icc 0 L, HasDerivWithinAt z.N (2*(e*z.a t-k)*z.K t) (Icc 0 L) t
  dJ : ∀ t ∈ Icc 0 L, HasDerivWithinAt z.J (-2*m*z.K t) (Icc 0 L) t
  dK : ∀ t ∈ Icc 0 L, HasDerivWithinAt z.K (2*m*z.J t+2*(e*z.a t-k)*z.N t) (Icc 0 L) t

theorem StokesOn.duhamel {z : StokesState} {e m M k L t : ℝ} (sol : StokesOn z e m M k L)
    (hM : M ≠ 0) (ht : t ∈ Icc 0 L) :
    z.a t - procaHom M (z.a 0) (z.v 0) (z.acc e M 0) t =
      ∫ s in 0..t, procaKernel M (t-s) * (2*e*m*z.K s) := by
  have sub : Icc 0 t ⊆ Icc 0 L := Icc_subset_Icc_right ht.2
  apply proca_duhamel hM ht.1
    (fun s hs => (sol.da s (sub hs)).mono sub) (fun s hs => (sol.dv s (sub hs)).mono sub)
  · intro s hs
    convert (((sol.da s (sub hs)).const_mul (-M^2)).sub
      ((sol.dJ s (sub hs)).const_mul e)).mono sub using 1
    · rfl
    · ring
  · exact continuousOn_const.mul (fun s hs => ((sol.dK s (sub hs)).mono sub).continuousWithinAt)

/-- Data parametrized by the coefficient C of the comparison pole, with
D = 4C. At C = 5 these give a = 10, v = 20, J = -90 and K = 320. -/
def barrierData (z : StokesState) (C : ℝ) : Prop :=
  z.a 0 = 2*C ∧ z.v 0 = 4*C ∧ z.J 0 = -18*C ∧ z.K 0 = 64*C ∧
  z.N 0 = Real.sqrt ((-18*C)^2 + (64*C)^2)

/-- The Stokes equations preserve the quadratic spin invariant throughout
the interval. Its initial value fixes the cone used in the comparison. -/
theorem StokesOn.spin_invariant {z : StokesState} {e m M k L t : ℝ}
    (sol : StokesOn z e m M k L) (ht : t ∈ Icc 0 L) :
    z.N t^2 - z.J t^2 - z.K t^2 = z.N 0^2 - z.J 0^2 - z.K 0^2 := by
  let f (s : ℝ) := z.N s^2 - z.J s^2 - z.K s^2
  have sub : Icc 0 t ⊆ Icc 0 L := Icc_subset_Icc_right ht.2
  have df (s : ℝ) (hs : s ∈ Icc 0 t) : HasDerivWithinAt f 0 (Icc 0 t) s :=
    (((((sol.dN s (sub hs)).pow 2).sub ((sol.dJ s (sub hs)).pow 2)).sub
      ((sol.dK s (sub hs)).pow 2)).mono sub).congr_deriv (by ring)
  have hi := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le (f' := fun _ => (0:ℝ)) ht.1
    (fun s hs => (df s hs).continuousWithinAt)
    (fun s hs => (df s (Ioo_subset_Icc_self hs)).hasDerivAt (Icc_mem_nhds hs.1 hs.2))
    intervalIntegrable_const
  rw [intervalIntegral.integral_zero] at hi
  exact sub_eq_zero.mp hi.symm

private theorem cone_of_data {z : StokesState} {k C L t : ℝ}
    (sol : StokesOn z 1 1 1 k L) (data : barrierData z C) (ht : t ∈ Icc 0 L) :
    z.N t^2 = z.J t^2 + z.K t^2 := by
  obtain ⟨_, _, hJ, hK, hN⟩ := data
  have h := sol.spin_invariant ht
  rw [hN, hJ, hK, Real.sq_sqrt (by positivity)] at h
  linarith

private def pole (C : ℝ) (n : ℕ) (t : ℝ) := C / (1/2-t)^n

private theorem pole_deriv (C : ℝ) (n : ℕ) {t : ℝ} (ht : t < 1/2) :
    HasDerivAt (pole C n) (pole (C*n) (n+1) t) t := by
  have hτ := (sub_pos.2 ht).ne'
  unfold pole
  have h := hasDerivAt_const_div_const_mul_pow_tau (c := C) (d := 1) (n := n) one_ne_zero ht
  simp only [one_mul] at h
  convert h using 1
  cases n with
  | zero => simp
  | succ n =>
    simp only [Nat.add_one_sub_one, pow_succ, Nat.cast_add, Nat.cast_one]
    field_simp [hτ]

private def poleForce (C t : ℝ) := pole (6*C) 4 t + pole C 2 t

private theorem poleForce_cont (C : ℝ) {t : ℝ} (hT : t < 1/2) :
    ContinuousOn (poleForce C) (Icc 0 t) := fun _ hs =>
  ((pole_deriv (6*C) 4 (hs.2.trans_lt hT)).add
    (pole_deriv C 2 (hs.2.trans_lt hT))).continuousAt.continuousWithinAt

private theorem pole_duhamel {C t : ℝ} (ht : 0 ≤ t) (hT : t < 1/2) :
    pole C 1 t - procaHom 1 (2*C) (4*C) (16*C) t =
      ∫ s in 0..t, procaKernel 1 (t-s) * poleForce C s := by
  have sub (x : ℝ) (hx : x ∈ Icc 0 t) : x < 1/2 := hx.2.trans_lt hT
  have h := proca_duhamel (M := 1) (a := pole C 1) (v := pole C 2) (w := pole (2*C) 3)
    (F := poleForce C) one_ne_zero ht
    (fun x hx => by simpa using (pole_deriv C 1 (sub x hx)).hasDerivWithinAt)
    (fun x hx => by simpa [mul_comm] using (pole_deriv C 2 (sub x hx)).hasDerivWithinAt)
    (fun x hx => by
      convert (pole_deriv (2*C) 3 (sub x hx)).hasDerivWithinAt using 1
      simp [poleForce, pole]
      ring)
    (poleForce_cont C hT)
  convert h using 1
  norm_num [pole, procaHom]
  ring

private theorem forcing_lt {C s : ℝ} (hC : 0 < C) (hs : 0 ≤ s) (hT : s < 1/2) :
    poleForce C s < 2 * pole (4*C) 4 s := by
  have hτ := sub_pos.mpr hT
  have hτ2 : (1/2-s)^2 < 2 := by nlinarith [mul_nonneg hs hτ.le]
  let u : ℝ := 1/2-s
  change 6*C/u^4 + C/u^2 < 2*(4*C/u^4)
  have hu : 0 < u := hτ
  field_simp
  linarith only [show u^2 < 2 from hτ2]

private theorem field_comparison {z : StokesState} {C k L t : ℝ}
    (sol : StokesOn z 1 1 1 k L) (data : barrierData z C) (hC : 0 < C)
    (ht : t ∈ Icc 0 L) (hT : t < 1/2)
    (hK : ∀ s ∈ Icc 0 t, pole (4*C) 4 s ≤ z.K s) :
    pole C 1 t ≤ z.a t ∧ (0 < t → pole C 1 t < z.a t) := by
  obtain ⟨ha, hv, hj, _, _⟩ := data
  have hw : z.acc 1 1 0 = 16*C := by simp [StokesState.acc, ha, hj]; ring
  rcases ht.1.eq_or_lt with hzero | hpos
  · subst t
    simp [pole, ha]
    ring_nf
    simp
  have actual := sol.duhamel one_ne_zero ht
  rw [ha, hv, hw] at actual
  have barrier := pole_duhamel (C := C) ht.1 hT
  have force (s : ℝ) (hs : s ∈ Icc 0 t) : poleForce C s < (2*1*1*z.K s) :=
    (forcing_lt hC hs.1 (hs.2.trans_lt hT)).trans_le (by linarith [hK s hs])
  have hcK : ContinuousOn z.K (Icc 0 t) := fun s hs =>
    ((sol.dK s ⟨hs.1, hs.2.trans ht.2⟩).mono (Icc_subset_Icc_right ht.2)).continuousWithinAt
  have hcF := poleForce_cont C hT
  have hk (s : ℝ) : 0 ≤ procaKernel 1 (t-s) := procaKernel_nonneg ..
  have hk0 : 0 < procaKernel 1 (t-0) := by
    simpa [procaKernel] using sub_pos.mpr (show Real.cos t < 1 by
      simpa using Real.cos_lt_cos_of_nonneg_of_le_pi (le_refl 0) (by linarith [Real.two_le_pi] : t ≤ Real.pi) hpos)
  have hi := intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt hpos
    (f := fun s => procaKernel 1 (t-s)*poleForce C s)
    (g := fun s => procaKernel 1 (t-s)*(2*1*1*z.K s))
    (by unfold procaKernel; fun_prop) (by unfold procaKernel; fun_prop)
    (fun s hs => mul_le_mul_of_nonneg_left (force s ⟨hs.1.le, hs.2⟩).le (hk s))
    ⟨0, ⟨le_rfl, ht.1⟩, mul_lt_mul_of_pos_left (force 0 ⟨le_rfl, ht.1⟩) hk0⟩
  rw [← actual, ← barrier] at hi
  exact ⟨by linarith, fun _ => by linarith⟩

private def weightedK (z : StokesState) (t : ℝ) := (1/2-t)^4*z.K t

private theorem weighted_growth {z : StokesState} {k L C t : ℝ}
    (sol : StokesOn z 1 1 1 k L) (data : barrierData z C) (ht : t ∈ Icc 0 L) (hT : t < 1/2)
    (hC : 5 ≤ C) (hk : k+1 ≤ C) (ha : pole C 1 t ≤ z.a t)
    (hK : 4*C ≤ weightedK z t) (hN : 0 ≤ z.N t) :
    0 < z.N t ∧ ∃ w > 0, HasDerivWithinAt (weightedK z) w (Icc 0 L) t := by
  let τ : ℝ := 1/2-t
  have hτ : 0 < τ := sub_pos.mpr hT
  have hτmax : τ ≤ 1/2 := by dsimp [τ]; linarith [ht.1]
  change 4*C ≤ τ^4*z.K t at hK
  have hKpos : 0 < z.K t := by
    by_contra! hn
    linarith [mul_nonpos_of_nonneg_of_nonpos (pow_nonneg hτ.le 4) hn]
  have cone := cone_of_data sol data ht
  have hNK : z.K t ≤ z.N t := le_of_sq_le_sq (by nlinarith [sq_nonneg (z.J t)]) hN
  have hNJ : -z.N t ≤ z.J t := (abs_le_of_sq_le_sq' (by nlinarith [sq_nonneg (z.K t)]) hN).1
  have hτa : C ≤ z.a t * τ := (div_le_iff₀ hτ).mp (by simpa [pole, τ] using ha)
  have ha0 : 0 ≤ z.a t := by
    by_contra! hn
    linarith [mul_neg_of_neg_of_pos hn hτ]
  have haC : 2*C ≤ z.a t := by nlinarith [mul_nonneg ha0 (sub_nonneg.mpr hτmax)]
  let K' := 2*z.J t + 2*(z.a t-k)*z.N t
  have hK' : z.a t*z.K t ≤ K' := by
    dsimp [K']
    nlinarith only [hNJ, mul_nonneg ha0 (sub_nonneg.mpr hNK),
      mul_nonneg (show 0 ≤ z.a t-2*k-2 by linarith) hN]
  have hg : 0 < τ*K' - 4*z.K t := by
    nlinarith only [mul_nonneg hτ.le (sub_nonneg.mpr hK'),
      mul_nonneg (sub_nonneg.mpr hτa) hKpos.le,
      mul_pos (show 0 < C-4 by linarith) hKpos]
  refine ⟨hKpos.trans_le hNK, τ^3*(τ*K'-4*z.K t), mul_pos (pow_pos hτ 3) hg, ?_⟩
  have dτ := (hasDerivAt_const t (1/2 : ℝ)).sub (hasDerivAt_id t)
  convert ((dτ.pow 4).hasDerivWithinAt.mul (sol.dK t ht)) using 1
  · rfl
  · dsimp [τ, K']
    ring

/-- Closed-interval Volterra comparison, valid up to any regular endpoint.
At L = 1/2 the endpoint bound on the rescaled coherence is impossible. -/
theorem stokes_barrier_persists {z : StokesState} {k C L : ℝ}
    (sol : StokesOn z 1 1 1 k L) (data : barrierData z C)
    (hC : 5 ≤ C) (hk : k+1 ≤ C) (hL : L ≤ 1/2) :
    ∀ t ∈ Icc 0 L, 4*C ≤ (1/2-t)^4*z.K t ∧ 0 ≤ z.N t := by
  let S := {t | 4*C ≤ weightedK z t ∧ 0 ≤ z.N t}
  have cW : ContinuousOn (weightedK z) (Icc 0 L) := by
    have cK : ContinuousOn z.K (Icc 0 L) := fun t ht => (sol.dK t ht).continuousWithinAt
    unfold weightedK
    fun_prop
  have cN : ContinuousOn z.N (Icc 0 L) := fun t ht => (sol.dN t ht).continuousWithinAt
  have hclosed : IsClosed (S ∩ Icc 0 L) := by
    have h₁ := isClosed_Icc.isClosed_le (continuousOn_const (c := 4*C)) cW
    have h₂ := isClosed_Icc.isClosed_le (continuousOn_const (c := (0:ℝ))) cN
    convert h₁.inter h₂ using 1
    ext x
    change (_ ∧ _) ↔ (_ ∧ _) ∧ (_ ∧ _)
    dsimp [S]
    tauto
  have h₀ : 0 ∈ S := by
    obtain ⟨_, _, _, hK, hN⟩ := data
    change 4*C ≤ (1/2-0)^4*z.K 0 ∧ 0 ≤ z.N 0
    rw [hK, hN]
    exact ⟨by norm_num; linarith, Real.sqrt_nonneg _⟩
  have full := hclosed.Icc_subset_of_forall_mem_nhdsGT_of_Icc_subset h₀ (by
    intro t ht history
    have hT := ht.2.trans_le hL
    have ht' : t ∈ Icc 0 L := ⟨ht.1, ht.2.le⟩
    have hK (s : ℝ) (hs : s ∈ Icc 0 t) : pole (4*C) 4 s ≤ z.K s :=
      (div_le_iff₀ (pow_pos (sub_pos.mpr (hs.2.trans_lt hT)) 4)).2
        (by simpa [weightedK, mul_comm] using (history hs).1)
    have ha := (field_comparison sol data (by linarith) ht' hT hK).1
    obtain ⟨hN, w, hw, dw⟩ := weighted_growth sol data ht' hT hC hk ha
      (history ⟨ht.1, le_rfl⟩).1 (history ⟨ht.1, le_rfl⟩).2
    have nb : Icc 0 L ∈ 𝓝[>] t :=
      mem_of_superset (Ioo_mem_nhdsGT ht.2) (fun x hx => ⟨ht.1.trans hx.1.le, hx.2.le⟩)
    have slope := (hasDerivWithinAt_iff_tendsto_slope' (lt_irrefl t)).mp
      (dw.mono_of_mem_nhdsWithin nb)
    have pos := ((cN t ht').mono_of_mem_nhdsWithin nb).eventually (Ioi_mem_nhds hN)
    filter_upwards [slope.eventually (Ioi_mem_nhds hw), pos, self_mem_nhdsWithin] with x hx hn htx
    exact ⟨(history ⟨ht.1, le_rfl⟩).1.trans ((slope_pos_iff_of_le (le_of_lt htx)).mp hx).le,
      le_of_lt hn⟩)
  exact fun t ht => full ht

/-- Both barriers are strict after time zero on any interval of existence
before the comparison pole. -/
theorem stokes_strict_comparison {z : StokesState} {k C L : ℝ}
    (sol : StokesOn z 1 1 1 k L) (data : barrierData z C)
    (hC : 5 ≤ C) (hk : k+1 ≤ C) (hL : L ≤ 1/2)
    {t : ℝ} (ht : t ∈ Ioc 0 L) (hT : t < 1/2) :
    C/(1/2-t) < z.a t ∧ (4*C)/(1/2-t)^4 < z.K t := by
  have history := stokes_barrier_persists sol data hC hk hL
  have bounds (s : ℝ) (hs : s ∈ Icc 0 t) := field_comparison sol data (by linarith)
    (show s ∈ Icc 0 L from ⟨hs.1, hs.2.trans ht.2⟩) (hs.2.trans_lt hT)
    (fun u hu => (div_le_iff₀ (pow_pos (sub_pos.mpr ((hu.2.trans hs.2).trans_lt hT)) 4)).2
      (by simpa [mul_comm] using (history u ⟨hu.1, (hu.2.trans hs.2).trans ht.2⟩).1))
  have sub : Icc 0 t ⊆ Icc 0 L := Icc_subset_Icc_right ht.2
  have mono : StrictMonoOn (weightedK z) (Icc 0 t) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc ..)
    · have cK : ContinuousOn z.K (Icc 0 t) := fun x hx =>
        ((sol.dK x (sub hx)).mono sub).continuousWithinAt
      unfold weightedK
      fun_prop
    · rw [interior_Icc]
      intro x hx
      have hx' := Ioo_subset_Icc_self hx
      obtain ⟨_, w, hw, dw⟩ := weighted_growth sol data (sub hx') (hx.2.trans hT) hC hk (bounds x hx').1
        (history x (sub hx')).1 (history x (sub hx')).2
      rwa [((dw.mono sub).hasDerivAt (Icc_mem_nhds hx.1 hx.2)).deriv]
  have hW := mono (left_mem_Icc.mpr ht.1.le) (right_mem_Icc.mpr ht.1.le) ht.1
  have hK₀ := data.2.2.2.1
  simp [weightedK, hK₀] at hW
  refine ⟨by simpa [pole] using (bounds t ⟨ht.1.le, le_rfl⟩).2 ht.1, ?_⟩
  apply (div_lt_iff₀ (pow_pos (sub_pos.mpr hT) 4)).2
  linarith only [hW]

theorem stokes_no_solution {k C : ℝ} (hC : 5 ≤ C) (hk : k+1 ≤ C) :
    ¬ ∃ z : StokesState, StokesOn z 1 1 1 k (1/2) ∧ barrierData z C := by
  rintro ⟨z, sol, data⟩
  have impossible := (stokes_barrier_persists sol data hC hk le_rfl (1/2) (by constructor <;> norm_num)).1
  norm_num at impossible
  linarith

/-- The stated finite data work for both k = 0 and k = 1/2, and in fact for
every k ≤ 4. -/
theorem explicit_stokes_blowup {k : ℝ} (hk : k ≤ 4) :
    ¬ ∃ z : StokesState, StokesOn z 1 1 1 k (1/2) ∧
      z.a 0 = 10 ∧ z.v 0 = 20 ∧ z.J 0 = -90 ∧ z.K 0 = 320 ∧
      z.N 0 = Real.sqrt (90^2 + 320^2) := by
  rintro ⟨z, sol, data⟩
  apply stokes_no_solution (k := k) (C := 5) le_rfl (by linarith)
  exact ⟨z, sol, by norm_num [barrierData] at data ⊢; exact data⟩

/-- For an arbitrary spatial mode, increasing C gives finite singular data. -/
theorem every_mode_stokes_blowup (k : ℝ) :
    ¬ ∃ z : StokesState, StokesOn z 1 1 1 k (1/2) ∧ barrierData z (max 5 (k+1)) :=
  stokes_no_solution (le_max_left ..) (le_max_right ..)

end Orthogonal.Dirac

end
