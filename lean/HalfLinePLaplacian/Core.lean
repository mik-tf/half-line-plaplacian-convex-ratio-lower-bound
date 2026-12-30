import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.Convex.Function
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

namespace HalfLinePLaplacian

open MeasureTheory intervalIntegral Set

theorem right_flank_required
    (L a : ℝ) (hL : 0 < L) (ha0 : 0 ≤ a) (_haL : a ≤ L)
    (F : ℝ → ℝ) (hFcont : ContinuousOn F (Icc 0 L))
    (hFneg : (∫ x in (0 : ℝ)..L, F x) < 0)
    (hxFnonneg : 0 ≤ ∫ x in (0 : ℝ)..L, x * F x)
    (hsingle : ∀ x ∈ Icc (0 : ℝ) L, (x - a) * F x ≤ 0) :
    False := by
  have hFint : IntervalIntegrable F volume 0 L :=
    (hFcont.mono (by rw [uIcc_of_le hL.le])).intervalIntegrable
  have hxFcont : ContinuousOn (fun x => x * F x) (Icc 0 L) := continuousOn_id.mul hFcont
  have hxFint : IntervalIntegrable (fun x => x * F x) volume 0 L :=
    (hxFcont.mono (by rw [uIcc_of_le hL.le])).intervalIntegrable
  have hdiff_nonneg : ∀ x ∈ Icc (0 : ℝ) L, 0 ≤ a * F x - x * F x := by
    intro x hx
    have hx' := hsingle x hx
    nlinarith
  have hint_diff : 0 ≤ ∫ x in (0 : ℝ)..L, (a * F x - x * F x) := by
    apply intervalIntegral.integral_nonneg hL.le
    intro x hx
    exact hdiff_nonneg x hx
  have hsub :
      (∫ x in (0 : ℝ)..L, (a * F x - x * F x)) =
        a * (∫ x in (0 : ℝ)..L, F x) - (∫ x in (0 : ℝ)..L, x * F x) := by
    rw [intervalIntegral.integral_sub (hFint.const_mul a) hxFint,
      intervalIntegral.integral_const_mul]
  rw [hsub] at hint_diff
  rcases eq_or_lt_of_le ha0 with rfl | ha_pos
  · have hzero : (∫ x in (0 : ℝ)..L, (-x * F x)) = 0 := by
      have hneg_le : (∫ x in (0 : ℝ)..L, x * F x) ≤ 0 := by linarith
      have h0 : (∫ x in (0 : ℝ)..L, x * F x) = 0 := le_antisymm hneg_le hxFnonneg
      rw [show (fun x => -x * F x) = (fun x => -(x * F x)) by ext x; ring]
      rw [intervalIntegral.integral_neg, h0, neg_zero]
    have hneg_cont : ContinuousOn (fun x => -x * F x) (Icc 0 L) :=
      (continuousOn_id.neg).mul hFcont
    have hneg_nonneg : ∀ x ∈ Icc (0 : ℝ) L, 0 ≤ -x * F x := by
      intro x hx
      have hx' := hsingle x hx
      linarith
    have hall_zero : ∀ x ∈ Icc (0 : ℝ) L, -x * F x = 0 := by
      intro x hx
      by_contra hne
      have hpos : 0 < -x * F x := lt_of_le_of_ne (hneg_nonneg x hx) (Ne.symm hne)
      have hint_pos : 0 < ∫ t in (0 : ℝ)..L, (-t * F t) :=
        intervalIntegral.integral_pos hL hneg_cont (fun t ht => hneg_nonneg t ⟨ht.1.le, ht.2⟩) ⟨x, hx, hpos⟩
      linarith
    have hF_Ioc : ∀ x ∈ Set.Ioc (0 : ℝ) L, F x = 0 := by
      intro x hx
      have hz := hall_zero x ⟨hx.1.le, hx.2⟩
      exact (mul_eq_zero.mp hz).resolve_left (neg_ne_zero.mpr hx.1.ne')
    have hF_int_zero : (∫ x in (0 : ℝ)..L, F x) = 0 := by
      rw [intervalIntegral.integral_of_le hL.le]
      exact MeasureTheory.setIntegral_eq_zero_of_forall_eq_zero hF_Ioc
    linarith
  · have hmul_neg : a * (∫ x in (0 : ℝ)..L, F x) < 0 := mul_neg_of_pos_of_neg ha_pos hFneg
    linarith

theorem secant_strict
    (L a b : ℝ) (hL : 0 < L) (ha0 : 0 ≤ a) (hab : a < b) (hbL : b < L)
    (V F : ℝ → ℝ)
    (hVcont : ContinuousOn V (Icc 0 L))
    (hFcont : ContinuousOn F (Icc 0 L))
    (hV0 : V 0 = 0)
    (hVmono : MonotoneOn V (Icc 0 L))
    (hVconv : ConvexOn ℝ (Icc 0 L) V)
    (hFneg : (∫ x in (0 : ℝ)..L, F x) < 0)
    (hxFnonneg : 0 ≤ ∫ x in (0 : ℝ)..L, x * F x)
    (hFleft : ∀ x ∈ Ioo (0 : ℝ) a, 0 ≤ F x)
    (hFmid : ∀ x ∈ Ioo a b, F x < 0)
    (hFright : ∀ x ∈ Icc b L, 0 ≤ F x) :
    let s := (V b - V a) / (b - a)
    let d := V a - s * a
    0 ≤ s ∧ d ≤ 0 ∧
      (∀ x ∈ Icc (0 : ℝ) L, 0 ≤ (V x - (s * x + d)) * F x) ∧
      0 ≤ (∫ x in (0 : ℝ)..L, V x * F x) ∧
      ((∃ x₀ ∈ Icc (0 : ℝ) L, V x₀ ≠ s * x₀ + d ∧ F x₀ ≠ 0) →
        0 < ∫ x in (0 : ℝ)..L, V x * F x) := by
  intro s d
  have hba : 0 < b - a := sub_pos.mpr hab
  have ha_mem : a ∈ Icc (0 : ℝ) L := ⟨ha0, (hab.trans hbL).le⟩
  have hb_mem : b ∈ Icc (0 : ℝ) L := ⟨(ha0.trans hab.le), hbL.le⟩
  have hs_nonneg : 0 ≤ s := by
    apply div_nonneg
    · exact sub_nonneg.mpr (hVmono ha_mem hb_mem hab.le)
    · exact hba.le
  have h_mid_le : ∀ x ∈ Icc a b, V x ≤ s * x + d := by
    intro x hx
    have h1 : (b - x) / (b - a) + (x - a) / (b - a) = 1 := by field_simp; ring
    have ht0 : 0 ≤ (b - x) / (b - a) := div_nonneg (sub_nonneg.mpr hx.2) hba.le
    have ht1 : 0 ≤ (x - a) / (b - a) := div_nonneg (sub_nonneg.mpr hx.1) hba.le
    have hx_eq : ((b - x) / (b - a)) • a + ((x - a) / (b - a)) • b = x := by
      simp only [smul_eq_mul]; field_simp; ring
    have hconv := hVconv.2 ha_mem hb_mem ht0 ht1 h1
    rw [hx_eq] at hconv
    have hrhs : ((b - x) / (b - a)) • V a + ((x - a) / (b - a)) • V b = s * x + d := by
      simp only [smul_eq_mul, s, d]; field_simp; ring
    linarith
  have h_left_ge : ∀ x ∈ Icc (0 : ℝ) a, s * x + d ≤ V x := by
    intro x hx
    by_cases hxa : x = a
    · subst hxa; simp only [d]; ring_nf; linarith
    · have hxa_lt : x < a := lt_of_le_of_ne hx.2 hxa
      have hx_mem : x ∈ Icc (0 : ℝ) L := ⟨hx.1, (hx.2.trans (hab.trans hbL).le)⟩
      have hbx : 0 < b - x := sub_pos.mpr (hxa_lt.trans hab)
      have h1 : (b - a) / (b - x) + (a - x) / (b - x) = 1 := by field_simp; ring
      have ht0 : 0 ≤ (b - a) / (b - x) := div_nonneg hba.le hbx.le
      have ht1 : 0 ≤ (a - x) / (b - x) := div_nonneg (sub_nonneg.mpr hx.2) hbx.le
      have ha_eq : ((b - a) / (b - x)) • x + ((a - x) / (b - x)) • b = a := by
        simp only [smul_eq_mul]; field_simp; ring
      have hconv := hVconv.2 hx_mem hb_mem ht0 ht1 h1
      rw [ha_eq] at hconv
      simp only [smul_eq_mul] at hconv
      have hmul : (b - x) * V a ≤ (b - a) * V x + (a - x) * V b := by
        have := mul_le_mul_of_nonneg_left hconv hbx.le
        field_simp at this
        linarith
      have halg : (b - a) * (V x - (s * x + d)) = (b - a) * V x + (a - x) * V b - (b - x) * V a := by
        simp only [s, d]; field_simp; ring
      nlinarith
  have h_right_ge : ∀ x ∈ Icc b L, s * x + d ≤ V x := by
    intro x hx
    by_cases hxb : b = x
    · subst hxb; simp only [s, d]; field_simp; ring_nf; linarith
    · have hbx_lt : b < x := lt_of_le_of_ne hx.1 hxb
      have hx_mem : x ∈ Icc (0 : ℝ) L := ⟨(ha0.trans (hab.le.trans hx.1)), hx.2⟩
      have hxa : 0 < x - a := sub_pos.mpr (hab.trans hbx_lt)
      have h1 : (x - b) / (x - a) + (b - a) / (x - a) = 1 := by field_simp; ring
      have ht0 : 0 ≤ (x - b) / (x - a) := div_nonneg (sub_nonneg.mpr hx.1) hxa.le
      have ht1 : 0 ≤ (b - a) / (x - a) := div_nonneg hba.le hxa.le
      have hb_eq : ((x - b) / (x - a)) • a + ((b - a) / (x - a)) • x = b := by
        simp only [smul_eq_mul]; field_simp; ring
      have hconv := hVconv.2 ha_mem hx_mem ht0 ht1 h1
      rw [hb_eq] at hconv
      simp only [smul_eq_mul] at hconv
      have hmul : (x - a) * V b ≤ (x - b) * V a + (b - a) * V x := by
        have := mul_le_mul_of_nonneg_left hconv hxa.le
        field_simp at this
        linarith
      have halg : (b - a) * (V x - (s * x + d)) = (x - b) * V a + (b - a) * V x - (x - a) * V b := by
        simp only [s, d]; field_simp; ring
      nlinarith
  have hd_nonpos : d ≤ 0 := by
    have h0 := h_left_ge 0 ⟨le_rfl, ha0⟩
    rw [hV0, mul_zero, zero_add] at h0
    exact h0
  have hpointwise : ∀ x ∈ Icc (0 : ℝ) L, 0 ≤ (V x - (s * x + d)) * F x := by
    intro x hx
    rcases eq_or_lt_of_le hx.1 with rfl | hx_pos
    · rcases eq_or_lt_of_le ha0 with rfl | ha_pos
      · have hd0 : d = 0 := by simp [d, hV0]
        simp [hV0, hd0]
      · have hF0 : 0 ≤ F 0 := by
          have hmem : (0 : ℝ) ∈ Icc (0 : ℝ) L := ⟨le_rfl, hL.le⟩
          have hcont0 : ContinuousWithinAt F (Ioo (0 : ℝ) a) 0 :=
            (hFcont 0 hmem).mono (fun y hy => ⟨hy.1.le, hy.2.le.trans (hab.trans hbL).le⟩)
          have hne : Filter.NeBot (nhdsWithin (0 : ℝ) (Ioo 0 a)) := by
            rw [← mem_closure_iff_nhdsWithin_neBot, closure_Ioo ha_pos.ne]
            exact ⟨le_rfl, ha_pos.le⟩
          exact ge_of_tendsto hcont0 (eventually_nhdsWithin_of_forall fun y hy => hFleft y hy)
        exact mul_nonneg (sub_nonneg.mpr (h_left_ge 0 ⟨le_rfl, ha0⟩)) hF0
    · rcases lt_trichotomy x a with hxa | rfl | hax
      · exact mul_nonneg (sub_nonneg.mpr (h_left_ge x ⟨hx.1, hxa.le⟩)) (hFleft x ⟨hx_pos, hxa⟩)
      · have hVa : V x - (s * x + d) = 0 := by simp [d]
        rw [hVa, zero_mul]
      · rcases lt_trichotomy x b with hxb | rfl | hbx
        · have h1 : V x - (s * x + d) ≤ 0 := sub_nonpos.mpr (h_mid_le x ⟨hax.le, hxb.le⟩)
          have h2 : F x ≤ 0 := (hFmid x ⟨hax, hxb⟩).le
          exact mul_nonneg_of_nonpos_of_nonpos h1 h2
        · have hVb : V x - (s * x + d) = 0 := by
            simp only [s, d]; field_simp [hba.ne']; ring
          rw [hVb, zero_mul]
        · exact mul_nonneg (sub_nonneg.mpr (h_right_ge x ⟨hbx.le, hx.2⟩)) (hFright x ⟨hbx.le, hx.2⟩)
  have hFint : IntervalIntegrable F volume 0 L :=
    (hFcont.mono (by rw [uIcc_of_le hL.le])).intervalIntegrable
  have hxFint : IntervalIntegrable (fun x => x * F x) volume 0 L :=
    ((continuousOn_id.mul hFcont).mono (by rw [uIcc_of_le hL.le])).intervalIntegrable
  have hres_cont : ContinuousOn (fun x => (V x - (s * x + d)) * F x) (Icc 0 L) :=
    (hVcont.sub ((continuousOn_const.mul continuousOn_id).add continuousOn_const)).mul hFcont
  have hres_int : IntervalIntegrable (fun x => (V x - (s * x + d)) * F x) volume 0 L :=
    (hres_cont.mono (by rw [uIcc_of_le hL.le])).intervalIntegrable
  have hres_nonneg : 0 ≤ ∫ x in (0 : ℝ)..L, (V x - (s * x + d)) * F x :=
    intervalIntegral.integral_nonneg hL.le (fun x hx => hpointwise x hx)
  have hdecomp :
      (∫ x in (0 : ℝ)..L, V x * F x) =
        (∫ x in (0 : ℝ)..L, (V x - (s * x + d)) * F x) +
          s * (∫ x in (0 : ℝ)..L, x * F x) + d * (∫ x in (0 : ℝ)..L, F x) := by
    have heq : (fun x => V x * F x) =
        fun x => (V x - (s * x + d)) * F x + (s * (x * F x) + d * F x) := by
      ext x; ring
    rw [heq]
    rw [intervalIntegral.integral_add hres_int ((hxFint.const_mul s).add (hFint.const_mul d)),
      intervalIntegral.integral_add (hxFint.const_mul s) (hFint.const_mul d),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    ring
  have hsd_nonneg : 0 ≤ s * (∫ x in (0 : ℝ)..L, x * F x) + d * (∫ x in (0 : ℝ)..L, F x) := by
    have h1 : 0 ≤ s * (∫ x in (0 : ℝ)..L, x * F x) := mul_nonneg hs_nonneg hxFnonneg
    have h2 : 0 ≤ d * (∫ x in (0 : ℝ)..L, F x) := mul_nonneg_of_nonpos_of_nonpos hd_nonpos hFneg.le
    linarith
  have hVF_nonneg : 0 ≤ ∫ x in (0 : ℝ)..L, V x * F x := by
    rw [hdecomp]; linarith
  refine ⟨hs_nonneg, hd_nonpos, hpointwise, hVF_nonneg, ?_⟩
  rintro ⟨x₀, hx₀, hVne, hFne⟩
  have hprod_pos : 0 < (V x₀ - (s * x₀ + d)) * F x₀ :=
    lt_of_le_of_ne (hpointwise x₀ hx₀) (Ne.symm (mul_ne_zero (sub_ne_zero.mpr hVne) hFne))
  have hint_pos : 0 < ∫ x in (0 : ℝ)..L, (V x - (s * x + d)) * F x :=
    intervalIntegral.integral_pos hL hres_cont (fun x hx => hpointwise x ⟨hx.1.le, hx.2⟩) ⟨x₀, hx₀, hprod_pos⟩
  rw [hdecomp]
  linarith

theorem wall_contradiction
    (p L c lam1 lam2 s1 s2 IxF : ℝ)
    (hp : 1 < p) (hL : 0 < L) (hc : 0 ≤ c) (_hlam1 : 0 < lam1) (_hlam2 : 0 < lam2)
    (hid : (p - 1) * L * (|s2| ^ p / lam2 - |s1| ^ p / lam1) = -(p + 1) * c * IxF)
    (hIxF : 0 ≤ IxF)
    (hexcess : |s1| ^ p / lam1 < |s2| ^ p / lam2) :
    False := by
  have hp1 : 0 < p - 1 := sub_pos.mpr hp
  have hp2 : 0 < p + 1 := by linarith
  have hlhs : 0 < (p - 1) * L * (|s2| ^ p / lam2 - |s1| ^ p / lam1) :=
    mul_pos (mul_pos hp1 hL) (sub_pos.mpr hexcess)
  have hrhs : -(p + 1) * c * IxF ≤ 0 := by
    have h1 : 0 ≤ (p + 1) * c * IxF := mul_nonneg (mul_nonneg hp2.le hc) hIxF
    linarith
  linarith

end HalfLinePLaplacian
