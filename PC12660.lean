import Mathlib.Analysis.Real.Sqrt
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Scalar estimates for the conformal spin counterexample.
In the curvature and norm calculations X and Y denote squared coordinates.
Differential geometric identities and the reduction to these estimates
are proved in the accompanying text. -/

open MeasureTheory Set

namespace HorizonSpin

theorem spatialBlock (Eij hij trE : ℝ) :
    let Bij := -Eij + trE / 2 * hij
    let trB := -trE + 3 * (trE / 2)
    Eij + Bij - trB * hij = 0 := by
  dsimp
  ring

theorem density (f K w : ℝ) (hf : 0 < f) :
    (2 * (K - 1) / f ^ 2 + (-2 / f) ^ 2 -
    (2 / f ^ 2 + 2 * w / f ^ 6)) / 2 = K / f ^ 2 - w / f ^ 6 := by
  field_simp
  ring

theorem curvatureNumerator (s a X Y : ℝ) :
    let F := a * X + Y
    let Q := a ^ 2 * X + Y
    let H := s + F
    H ^ 2 + H * (a + 1 - 3 * F) - 2 * (Q - F ^ 2) =
      s ^ 2 + s * (a + 1 - F) + (a - 1) * (Y - a * X) := by
  dsimp
  ring

theorem curvatureBound {s a X Y : ℝ} (hs : 0 < s) (hs' : s ≤ 1)
    (ha : a = 1 + s / 4) (hx : 0 ≤ X) (hy : 0 ≤ Y) (hp : X + Y ≤ 1) :
    11 / 16 * s ≤ s ^ 2 + s * (a + 1 - (a * X + Y)) + (a - 1) * (Y - a * X) := by
  have ha1 : 1 ≤ a := by linarith
  have ha2 : a ≤ 5 / 4 := by linarith
  have hf : a * X + Y ≤ a := by
    nlinarith [mul_le_mul_of_nonneg_left hp (show 0 ≤ a by linarith)]
  have hb : -(5 / 4) ≤ Y - a * X := by linarith
  have hc := mul_le_mul_of_nonneg_left hb (show 0 ≤ a - 1 by linarith)
  have hd := mul_le_mul_of_nonneg_left hf hs.le
  linarith [sq_nonneg s]

theorem gradientBound {s a X Y : ℝ} (hs : 0 < s) (ha : 1 ≤ a)
    (hx : 0 ≤ X) (hy : 0 ≤ Y) :
    let H := s + (a * X + Y)
    (H - 2 * a * X) ^ 2 + 4 * X * Y ≤ H ^ 2 := by
  dsimp
  have h : 0 ≤ a * s + (a - 1) * Y :=
    add_nonneg (mul_nonneg (by linarith) hs.le) (mul_nonneg (by linarith) hy)
  linarith [mul_nonneg hx h]

theorem positiveMargin {s H K w : ℝ} (hs : 0 < s) (hh : 0 < H)
    (hk : 11 / 16 * s ≤ H * K) (hw : w ≤ s / (64 * H)) : w < K := by
  have hw' := (le_div_iff₀ (by positivity : 0 < 64 * H)).mp hw
  apply lt_of_mul_lt_mul_left _ hh.le
  linarith

theorem distinctHessian {s a : ℝ} (hs : 0 < s) (ha : 1 < a) :
    -4 * a * (s + a) / s < -4 * (s + 1) / s := by
  apply (div_lt_div_iff_of_pos_right hs).mpr
  nlinarith [mul_pos (sub_pos.mpr ha) (show 0 < s + a + 1 by linarith)]

theorem weightedDivergence (x s a F : ℝ) (h : 0 < s + F) :
    -2 * x / (s + F) - 2 * x * (a - F) / (s + F) ^ 2 =
      -2 * x * (s + a) / (s + F) ^ 2 := by
  field_simp
  ring

theorem polarStrip {s z a X Y : ℝ} (hs : 0 < s) (hs' : s ≤ 1)
    (hz : 1 - s ≤ z) (hz' : z ≤ 1 - s / 2) (ha : a ≤ 5 / 4)
    (hx : 0 ≤ X) (hy : 0 ≤ Y) (hp : X + Y = 1 - z ^ 2) :
    s / 2 ≤ X + Y ∧ s + (a * X + Y) ≤ 4 * s := by
  have h1 : 0 ≤ z := by linarith
  have h2 : z ≤ 1 := by linarith
  have h3 : X + Y ≤ 2 * s := by nlinarith [sq_nonneg (z - 1)]
  constructor
  · nlinarith [mul_nonneg h1 (sub_nonneg.mpr h2)]
  · nlinarith [mul_le_mul_of_nonneg_right ha hx]

private theorem window {s a b : ℝ} (hs : 0 < s) (ha : 0 ≤ a) (hb : a ≤ b) :
    IntervalIntegrable (fun u => 1 / (s + u)) volume a b := by
  apply ContinuousOn.intervalIntegrable
  refine continuousOn_const.div (continuousOn_const.add continuousOn_id) ?_
  intro u hu
  rw [uIcc_of_le hb] at hu
  change s + u ≠ 0
  linarith [hu.1]

private theorem windowBound {s a b : ℝ} (hs : 0 < s) (ha : 0 ≤ a)
    (hb : a ≤ b) (hw : b - a ≤ s + a) :
    (∫ u in a..b, 1 / (s + u)) ≤ 1 := by
  calc
    _ ≤ ∫ _ in a..b, 1 / (s + a) := by
      refine intervalIntegral.integral_mono_on hb (window hs ha hb)
        intervalIntegrable_const ?_
      intro u hu
      exact one_div_le_one_div_of_le (by positivity) (add_le_add_right hu.1 s)
    _ = (b - a) * (1 / (s + a)) := by rw [intervalIntegral.integral_const, smul_eq_mul]
    _ ≤ 1 := by
      rw [← mul_div_assoc, mul_one]
      exact (div_le_one (by positivity)).mpr hw

theorem dyadicArea {s : ℝ} (hs : 0 < s) (n : ℕ) :
    (∫ u in (0 : ℝ)..(2 ^ n * s), 1 / (s + u)) ≤ 1 + (n : ℝ) := by
  induction n with
  | zero =>
    simpa using (windowBound hs (le_refl (0 : ℝ)) hs.le (by linarith : s - 0 ≤ s + 0))
  | succ n ih =>
    have ha : 0 ≤ 2 ^ n * s := by positivity
    have hb : 2 ^ n * s ≤ 2 ^ (n + 1) * s := by rw [pow_succ]; linarith
    have hw : 2 ^ (n + 1) * s - 2 ^ n * s ≤ s + 2 ^ n * s := by
      rw [pow_succ]
      linarith
    rw [← intervalIntegral.integral_add_adjacent_intervals
      (window hs (le_refl 0) ha) (window hs ha hb), Nat.cast_succ]
    linarith [windowBound hs ha hb hw]

theorem areaNumeral :
    4 * (∫ u in (0 : ℝ)..1, 1 / ((1 / 2 ^ 48 : ℝ) + u)) ≤ 196 := by
  have h := dyadicArea (by norm_num : (0 : ℝ) < 1 / 2 ^ 48) 48
  rw [show (2 : ℝ) ^ 48 * (1 / 2 ^ 48) = 1 by norm_num] at h
  norm_num only [Nat.cast_ofNat] at h
  linarith

theorem stripMass {s : ℝ} (hs : 0 < s) (hs' : s ≤ 1) :
    s ^ 2 / 4 ≤ ∫ z in (1 - s)..(1 - s / 2), 1 - z ^ 2 := by
  have hab : 1 - s ≤ 1 - s / 2 := by linarith
  calc
    _ = ∫ _ in (1 - s)..(1 - s / 2), s / 2 := by
      rw [intervalIntegral.integral_const, smul_eq_mul]
      ring
    _ ≤ _ := by
      refine intervalIntegral.integral_mono_on hab intervalIntegrable_const
        ((continuous_const.sub (continuous_id.pow 2)).intervalIntegrable _ _) ?_
      intro z hz
      have hn : 0 ≤ z := by linarith [hz.1]
      have hu : z ≤ 1 := by linarith [hz.2]
      nlinarith [hz.2, mul_nonneg hn (sub_nonneg.mpr hu)]

theorem spinNumeral {e s a : ℝ} (he : 0 < e) (hs : s = e ^ 2) (ha : 1 ≤ a) :
    1 / (1024 * e) ≤ e * (s + a) / 4 * ((s ^ 2 / 4) / (4 * s) ^ 3) := by
  subst s
  field_simp
  nlinarith [sq_nonneg e]

theorem separation {A J p : ℝ} (hp : 0 < p) (hA : A ≤ 196 * p)
    (hJ : p / (1024 * (1 / 2 ^ 24)) ≤ 8 * p * J) : A < 8 * p * J := by
  norm_num at hJ
  linarith

/-- Pointwise comparison with the ambient gradient before tangent projection.
The conclusion is in the scale of the physical metric. -/
theorem curvatureDominates {s a x y : ℝ} (hs : 0 < s) (hu : s ≤ 1)
    (ha : a = 1 + s / 4) (hp : x ^ 2 + y ^ 2 ≤ 1) :
    let F := a * x ^ 2 + y ^ 2
    let Q := a ^ 2 * x ^ 2 + y ^ 2
    let H := s + F
    let K := H + (a + 1 - 3 * F) - 2 * (Q - F ^ 2) / H
    let N := (H - 2 * a * x ^ 2) ^ 2 + 4 * x ^ 2 * y ^ 2
    H * (s / 64) * N / H ^ 4 < K := by
  intro F Q H K N
  have ha1 : 1 ≤ a := by linarith
  have hH : 0 < H := by
    dsimp [H, F]
    have : 0 < a := by linarith
    positivity
  have hk : H * K = H ^ 2 + H * (a + 1 - 3 * F) - 2 * (Q - F ^ 2) := by
    dsimp only [K]
    field_simp
  apply positiveMargin hs hH
  · rw [hk, curvatureNumerator s a (x ^ 2) (y ^ 2)]
    exact curvatureBound hs hu ha (sq_nonneg x) (sq_nonneg y) hp
  · have hn : N ≤ H ^ 2 := gradientBound hs ha1 (sq_nonneg x) (sq_nonneg y)
    field_simp
    exact hn

theorem zeroBoostSpin (r : ℝ) :
    Real.sqrt ((r ^ 2 + Real.sqrt ((r ^ 2) ^ 2 + 4 * (0 : ℝ) ^ 2)) / 2) = |r| := by
  rw [sq (0 : ℝ), mul_zero, mul_zero, add_zero, Real.sqrt_sq (sq_nonneg r),
      show (r ^ 2 + r ^ 2) / 2 = r ^ 2 by ring, Real.sqrt_sq_eq_abs]

#print axioms curvatureDominates
#print axioms zeroBoostSpin
#print axioms spatialBlock
#print axioms density
#print axioms curvatureNumerator
#print axioms curvatureBound
#print axioms gradientBound
#print axioms positiveMargin
#print axioms distinctHessian
#print axioms weightedDivergence
#print axioms polarStrip
#print axioms dyadicArea
#print axioms areaNumeral
#print axioms stripMass
#print axioms spinNumeral
#print axioms separation

end HorizonSpin
