import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.Convex.Function
import Mathlib.Analysis.SpecialFunctions.Pow.Real

namespace HalfLinePLaplacian

open MeasureTheory intervalIntegral Set

/-- A positive right flank of `F = |u_2|^p / lambda_2 - |u_1|^p / lambda_1` is mandatory
on `[0, L]` whenever `∫_0^L F < 0` and `∫_0^L x F ≥ 0`: a single-crossing sign pattern
`(x - a) * F x ≤ 0` on `[0, L]` with `a ∈ [0, L]` is impossible (including `a = 0`). -/
theorem right_flank_required
    (L a : ℝ) (hL : 0 < L) (ha0 : 0 ≤ a) (haL : a ≤ L)
    (F : ℝ → ℝ) (hFcont : ContinuousOn F (Icc 0 L))
    (hFneg : (∫ x in (0 : ℝ)..L, F x) < 0)
    (hxFnonneg : 0 ≤ ∫ x in (0 : ℝ)..L, x * F x)
    (hsingle : ∀ x ∈ Icc (0 : ℝ) L, (x - a) * F x ≤ 0) :
    False := by
  sorry

/-- On `[0, L]`, for continuous nondecreasing convex `V` with `V 0 = 0` and continuous `F`
with `∫_0^L F < 0`, `∫_0^L x F ≥ 0`, crossings `0 ≤ a < b < L`, `F ≥ 0` on `(0, a) ∪ [b, L]`
and `F < 0` on `(a, b)`, the secant `L_sec(x) = s * x + d` through `(a, V a)` and `(b, V b)`
has `s ≥ 0`, `d ≤ 0`, pointwise alignment `(V x - (s * x + d)) * F x ≥ 0`, and
`∫_0^L V F ≥ 0`, strictly `> 0` whenever `V` differs from `L_sec` at a point where `F ≠ 0`. -/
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
    (let s := (V b - V a) / (b - a)
    let d := V a - s * a
    0 ≤ s ∧ d ≤ 0 ∧
      (∀ x ∈ Icc (0 : ℝ) L, 0 ≤ (V x - (s * x + d)) * F x) ∧
      0 ≤ (∫ x in (0 : ℝ)..L, V x * F x) ∧
      ((∃ x₀ ∈ Icc (0 : ℝ) L, V x₀ ≠ s * x₀ + d ∧ F x₀ ≠ 0) →
        0 < ∫ x in (0 : ℝ)..L, V x * F x)) := by
  sorry

/-- Scaled Dirichlet-truncation wall contradiction: combining
`(p - 1) * L * (|s₂|^p / λ₂ - |s₁|^p / λ₁) = -(p + 1) * c * I_xF`
with `1 < p`, `0 < L`, `0 ≤ c`, `0 ≤ I_xF`, and strict endpoint excess
`|s₁|^p / λ₁ < |s₂|^p / λ₂` yields a contradiction. -/
theorem wall_contradiction
    (p L c lam1 lam2 s1 s2 IxF : ℝ)
    (hp : 1 < p) (hL : 0 < L) (hc : 0 ≤ c) (hlam1 : 0 < lam1) (hlam2 : 0 < lam2)
    (hid : (p - 1) * L * (|s2| ^ p / lam2 - |s1| ^ p / lam1) = -(p + 1) * c * IxF)
    (hIxF : 0 ≤ IxF)
    (hexcess : |s1| ^ p / lam1 < |s2| ^ p / lam2) :
    False := by
  sorry

end HalfLinePLaplacian
