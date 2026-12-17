import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
# PleioBound.Geometry
Exact Euclidean/Hilbert-space projection geometry for two-sample Mendelian Randomization:
- Pythagorean decomposition of InSIDE correlation
- Retrospective mirror-ball bound (`‖r - v‖ ≤ ‖r‖ → ‖v‖ ≤ 2‖r‖`, attained at noise-reflecting `v = 2r`)
- Exact latent biological correlation identity (`|ρ_bio|² = d² / (d² + λ)`)
- Exact monotonicity of the finite-sample simultaneous confidence bound `L / √(L² + U)`
- Exposure-attenuation (`I²_GX`) scaling
-/

namespace PleioBound

open scoped BigOperators

section InnerProduct

variable {K : ℕ}

/-- Standard Euclidean inner product on `Fin K → ℝ` (whitened summary-statistic space). -/
def ip (x y : Fin K → ℝ) : ℝ := ∑ j : Fin K, x j * y j

/-- Squared Euclidean norm on `Fin K → ℝ`. -/
def normSq (x : Fin K → ℝ) : ℝ := ip x x

lemma normSq_nonneg (x : Fin K → ℝ) : 0 ≤ normSq x := by
  unfold normSq ip
  exact Finset.sum_nonneg (fun j _ => mul_self_nonneg (x j))

lemma ip_comm (x y : Fin K → ℝ) : ip x y = ip y x := by
  unfold ip
  refine Finset.sum_congr rfl (fun j _ => mul_comm (x j) (y j))

lemma ip_add_left (x y z : Fin K → ℝ) : ip (x + y) z = ip x z + ip y z := by
  unfold ip
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl (fun j _ => by simp [add_mul])

lemma ip_add_right (x y z : Fin K → ℝ) : ip x (y + z) = ip x y + ip x z := by
  rw [ip_comm, ip_add_left, ip_comm y x, ip_comm z x]

lemma ip_sub_left (x y z : Fin K → ℝ) : ip (x - y) z = ip x z - ip y z := by
  unfold ip
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl (fun j _ => by simp [sub_mul])

lemma ip_smul_left (c : ℝ) (x y : Fin K → ℝ) : ip (c • x) y = c * ip x y := by
  unfold ip
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl (fun j _ => by simp [mul_assoc])

lemma ip_smul_right (c : ℝ) (x y : Fin K → ℝ) : ip x (c • y) = c * ip x y := by
  rw [ip_comm, ip_smul_left, ip_comm]

lemma normSq_add (x y : Fin K → ℝ) :
    normSq (x + y) = normSq x + 2 * ip x y + normSq y := by
  unfold normSq
  rw [ip_add_left, ip_add_right, ip_add_right, ip_comm y x]
  ring

lemma normSq_sub (x y : Fin K → ℝ) :
    normSq (x - y) = normSq x - 2 * ip x y + normSq y := by
  unfold normSq
  rw [ip_sub_left, ip_comm x (x - y), ip_sub_left, ip_comm y (x - y), ip_sub_left, ip_comm y x]
  ring

lemma normSq_smul (c : ℝ) (x : Fin K → ℝ) :
    normSq (c • x) = c ^ 2 * normSq x := by
  unfold normSq
  rw [ip_smul_left, ip_smul_right]
  ring

/-- Cauchy–Schwarz inequality in squared form on `Fin K → ℝ`. -/
theorem cauchy_schwarz_sq (x y : Fin K → ℝ) :
    (ip x y) ^ 2 ≤ normSq x * normSq y := by
  by_cases hy : normSq y = 0
  · have hy0 : ∀ j : Fin K, y j = 0 := by
      intro j
      have hsum : ∑ i : Fin K, y i * y i = 0 := hy
      have hterm : y j * y j = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_self_nonneg (y i))).mp hsum j (Finset.mem_univ j)
      exact mul_self_eq_zero.mp hterm
    have hip0 : ip x y = 0 := by
      unfold ip
      exact Finset.sum_eq_zero (fun j _ => by simp [hy0 j])
    rw [hip0, hy]
    norm_num
  · have hypos : 0 < normSq y := lt_of_le_of_ne (normSq_nonneg y) (Ne.symm hy)
    let t : ℝ := ip x y / normSq y
    have hnn : 0 ≤ normSq (x - t • y) := normSq_nonneg _
    rw [normSq_sub, ip_smul_right, normSq_smul] at hnn
    have hmul : 0 ≤ normSq y * (normSq x - 2 * (t * ip x y) + t ^ 2 * normSq y) :=
      mul_nonneg (le_of_lt hypos) hnn
    have hsimp : normSq y * (normSq x - 2 * (t * ip x y) + t ^ 2 * normSq y) =
        normSq x * normSq y - (ip x y) ^ 2 := by
      dsimp [t]
      field_simp [ne_of_gt hypos]
      ring
    linarith

/-- Cauchy–Schwarz inequality with square roots. -/
theorem cauchy_schwarz (x y : Fin K → ℝ) :
    ip x y ≤ Real.sqrt (normSq x) * Real.sqrt (normSq y) := by
  have hsq : (ip x y) ^ 2 ≤ (Real.sqrt (normSq x) * Real.sqrt (normSq y)) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (normSq_nonneg x), Real.sq_sqrt (normSq_nonneg y)]
    exact cauchy_schwarz_sq x y
  have hrhs : 0 ≤ Real.sqrt (normSq x) * Real.sqrt (normSq y) := by positivity
  nlinarith [sq_abs (ip x y), le_abs_self (ip x y)]

/-- Exact squared centered weighted correlation between a centered vector `a` and `u_c`. -/
noncomputable def rhoSq (a u_c : Fin K → ℝ) : ℝ :=
  (ip a u_c) ^ 2 / (normSq a * normSq u_c)

/-- Theorem 1a (Pythagorean InSIDE Correlation Identity):
For any orthogonal decomposition `a = Δ • u_c + v` with `ip v u_c = 0`, `C² = normSq u_c > 0`,
and `Δ² * C² + normSq v > 0`, the squared InSIDE correlation equals
`Δ² C² / (Δ² C² + ‖v‖²)`. -/
theorem pythagorean_rhoSq (u_c v : Fin K → ℝ) (Δ : ℝ)
    (horth : ip v u_c = 0) (hC : 0 < normSq u_c) (hpos : 0 < Δ ^ 2 * normSq u_c + normSq v) :
    rhoSq (Δ • u_c + v) u_c = (Δ ^ 2 * normSq u_c) / (Δ ^ 2 * normSq u_c + normSq v) := by
  unfold rhoSq
  have hip : ip (Δ • u_c + v) u_c = Δ * normSq u_c := by
    rw [ip_add_left, ip_smul_left, horth, add_zero]; rfl
  have hnorm : normSq (Δ • u_c + v) = Δ ^ 2 * normSq u_c + normSq v := by
    rw [normSq_add, normSq_smul, ip_smul_left, ip_comm u_c v, horth]
    ring
  rw [hip, hnorm]
  have hC' : normSq u_c ≠ 0 := ne_of_gt hC
  have hpos' : Δ ^ 2 * normSq u_c + normSq v ≠ 0 := ne_of_gt hpos
  field_simp

/-- Theorem 1b (Retrospective Mirror-Ball Bound):
If a retrospective adjustment `v` preserves or lowers Cochran heterogeneity (`‖r - v‖² ≤ ‖r‖²`),
then `‖v‖² ≤ 4 ‖r‖²`, with exact equality achieved by the noise-reflecting adversary `v = 2 • r`. -/
theorem mirror_ball_normSq_le (r v : Fin K → ℝ) (hQ : normSq (r - v) ≤ normSq r) :
    normSq v ≤ 4 * normSq r := by
  have h1 : normSq r - 2 * ip r v + normSq v ≤ normSq r := by
    rwa [normSq_sub] at hQ
  have h2 : normSq v ≤ 2 * ip r v := by linarith
  have hcs : (ip r v) ^ 2 ≤ normSq r * normSq v := cauchy_schwarz_sq r v
  have hnn : 0 ≤ normSq v := normSq_nonneg v
  have hsq : (normSq v) ^ 2 ≤ 4 * (ip r v) ^ 2 := by nlinarith
  have hprod : normSq v * normSq v ≤ normSq v * (4 * normSq r) := by nlinarith
  by_cases hv : normSq v = 0
  · rw [hv]; linarith [normSq_nonneg r]
  · have hvpos : 0 < normSq v := lt_of_le_of_ne hnn (Ne.symm hv)
    exact le_of_mul_le_mul_left hprod hvpos

theorem mirror_ball_attained (r : Fin K → ℝ) :
    normSq (r - (2 : ℝ) • r) = normSq r ∧ normSq ((2 : ℝ) • r) = 4 * normSq r := by
  constructor
  · have h : r - (2 : ℝ) • r = (-1 : ℝ) • r := by
      ext j; simp; ring
    rw [h, normSq_smul]; ring
  · rw [normSq_smul]; ring

/-- Theorem 1c (Monotone Lower Bound from Residual Budget):
If `0 ≤ V ≤ B` and `D > 0`, then `D / (D + B) ≤ D / (D + V)`. -/
theorem ratio_antitone_denom {D V B : ℝ} (hD : 0 < D) (hV : 0 ≤ V) (hVB : V ≤ B) :
    D / (D + B) ≤ D / (D + V) := by
  have h1 : 0 < D + V := by linarith
  have h2 : 0 < D + B := by linarith
  rw [div_le_div_iff₀ h2 h1]
  nlinarith

/-- Theorem 2 (Exact Finite-Sample Simultaneous Confidence Bound Monotonicity):
Under the latent biological identity `|ρ_bio|² = d² / (d² + λ)`, whenever simultaneous
confidence bounds satisfy `0 ≤ L ≤ |d|` and `0 ≤ λ ≤ U` with `L² + U > 0` and `d² + λ > 0`,
`L² / (L² + U) ≤ d² / (d² + λ)` and `L / √(L² + U) ≤ |d| / √(d² + λ)`. -/
theorem latent_confidence_bound_sq {d lam L U : ℝ}
    (hL0 : 0 ≤ L) (hLd : L ≤ |d|) (hlam0 : 0 ≤ lam) (hlamU : lam ≤ U)
    (hLU : 0 < L ^ 2 + U) (hdlam : 0 < d ^ 2 + lam) :
    L ^ 2 / (L ^ 2 + U) ≤ d ^ 2 / (d ^ 2 + lam) := by
  have hLsq : L ^ 2 ≤ d ^ 2 := by
    have h1 : L ^ 2 ≤ |d| ^ 2 := by nlinarith
    rwa [sq_abs] at h1
  rw [div_le_div_iff₀ hLU hdlam]
  nlinarith [sq_nonneg L]

theorem latent_confidence_bound_sqrt {d lam L U : ℝ}
    (hL0 : 0 ≤ L) (hLd : L ≤ |d|) (hlam0 : 0 ≤ lam) (hlamU : lam ≤ U)
    (hLU : 0 < L ^ 2 + U) (hdlam : 0 < d ^ 2 + lam) :
    L / Real.sqrt (L ^ 2 + U) ≤ |d| / Real.sqrt (d ^ 2 + lam) := by
  have hsq := latent_confidence_bound_sq hL0 hLd hlam0 hlamU hLU hdlam
  have h1 : Real.sqrt (L ^ 2 / (L ^ 2 + U)) ≤ Real.sqrt (d ^ 2 / (d ^ 2 + lam)) :=
    Real.sqrt_le_sqrt hsq
  rw [Real.sqrt_div (sq_nonneg L), Real.sqrt_sq hL0] at h1
  rw [Real.sqrt_div (sq_nonneg d), Real.sqrt_sq_eq_abs] at h1
  exact h1

/-- Exposure measurement-error attenuation (`I²_GX`):
If observed correlation satisfies `ρ_obs = √(I²_GX) * ρ_true` with `0 < I²_GX ≤ 1`,
then `|ρ_obs| ≤ |ρ_true|` and `|ρ_true| = |ρ_obs| / √(I²_GX)`. -/
theorem i2gx_attenuation {rho_true rho_obs I2 : ℝ}
    (hI2_pos : 0 < I2) (hI2_le : I2 ≤ 1) (hrel : rho_obs = Real.sqrt I2 * rho_true) :
    |rho_obs| ≤ |rho_true| ∧ |rho_true| = |rho_obs| / Real.sqrt I2 := by
  have hspos : 0 < Real.sqrt I2 := Real.sqrt_pos.mpr hI2_pos
  have hsle1 : Real.sqrt I2 ≤ 1 := by
    calc Real.sqrt I2 ≤ Real.sqrt 1 := Real.sqrt_le_sqrt hI2_le
      _ = 1 := Real.sqrt_one
  have habs : |rho_obs| = Real.sqrt I2 * |rho_true| := by
    rw [hrel, abs_mul, abs_of_pos hspos]
  constructor
  · rw [habs]
    nlinarith [abs_nonneg rho_true]
  · rw [habs]
    field_simp [ne_of_gt hspos]

end InnerProduct

end PleioBound
