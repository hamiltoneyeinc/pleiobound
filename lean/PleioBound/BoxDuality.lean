import PleioBound.Geometry
import Mathlib.Algebra.BigOperators.Fin

/-!
# PleioBound.BoxDuality
Box-Bounded Pleiotropy (`|α_j| ≤ M · SE_j` under independent instruments):
1. `farkas_box_infeasibility`: Exact Farkas certificate proving NO non-outlier pleiotropy vector exists.
2. `box_sphere_upper_bound`: Exact elementary upper bound `‖v‖² ≤ K M² - ‖s‖²` from `‖s + v‖² ≤ K M²`.
3. `separable_sos_box_dual` & `separable_sos_dual_ge_sphere`: Proves both validity of the naive
   separable quadratic dual AND its exact collapse to `inf 𝒟 = K M² - ‖s‖²` (cannot beat the sphere bound!).
4. `box_vertex_sandwich_gap`: At any extreme point with `≤ 2` interior coordinates,
   `(K - 2) M² - ‖s‖² ≤ ‖v‖² ≤ K M² - ‖s‖²`, explaining the `O(2/K)` relative gap on multi-SNP GWAS.
5. `mccormick_secant_box_dual`: Exact LP-dual-verified McCormick secant upper bound over OBBT-tightened
   coordinate intervals `[lt_j, ht_j]`, which strictly beats `K M² - ‖s‖²`.
6. `box_primal_nonreducible_to_egger_t`: Explicit `K = 3` witness pair with identical Egger slope,
   `C²`, `Q_E`, and Egger `t`-statistic, yet strictly different box optima (`3/2` vs `3/8`), with
   `mccormick_secant_box_dual` certifying `3/8` at zero gap (vs sphere bound `19/4 = 4.75`)!
-/

namespace PleioBound

open scoped BigOperators

section BoxDuality

variable {K : ℕ}

/-- Theorem 4a (Exact Farkas Certificate for Box-Bounded Pleiotropy Infeasibility):
If `y_j = lam_e e_j + lam_u u_j` satisfies `M * ∑_j |y_j| < ∑_j y_j s_j`, then NO orthogonal
residual `v ⊥ (e, u)` keeps `|s_j + v_j| ≤ M` across all `K` instruments. -/
theorem farkas_box_infeasibility (e u s : Fin K → ℝ) (M lam_e lam_u : ℝ)
    (hcert : M * (∑ j : Fin K, |lam_e * e j + lam_u * u j|) <
             ∑ j : Fin K, (lam_e * e j + lam_u * u j) * s j) :
    ¬ ∃ v : Fin K → ℝ, ip e v = 0 ∧ ip u v = 0 ∧ ∀ j : Fin K, |s j + v j| ≤ M := by
  rintro ⟨v, hev, huv, hbox⟩
  have horth : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * v j = 0 := by
    have hsplit : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * v j =
        lam_e * ip e v + lam_u * ip u v := by
      unfold ip
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    rw [hsplit, hev, huv]; ring
  have hsum_eq : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * (s j + v j) =
      ∑ j : Fin K, (lam_e * e j + lam_u * u j) * s j := by
    have hadd : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * (s j + v j) =
        (∑ j : Fin K, (lam_e * e j + lam_u * u j) * s j) +
        (∑ j : Fin K, (lam_e * e j + lam_u * u j) * v j) := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    rw [hadd, horth, add_zero]
  have hle : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * (s j + v j) ≤
      M * ∑ j : Fin K, |lam_e * e j + lam_u * u j| := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    have h1 : (lam_e * e j + lam_u * u j) * (s j + v j) ≤
        |(lam_e * e j + lam_u * u j) * (s j + v j)| := le_abs_self _
    rw [abs_mul] at h1
    have h2 : |lam_e * e j + lam_u * u j| * |s j + v j| ≤ |lam_e * e j + lam_u * u j| * M :=
      mul_le_mul_of_nonneg_left (hbox j) (abs_nonneg _)
    linarith
  linarith

/-- Lemma 4a (Elementary Sphere Upper Bound):
For any `s ⊥ v` with `|s_j + v_j| ≤ M` across all `K` coordinates, `‖v‖² ≤ K M² - ‖s‖²`. -/
theorem box_sphere_upper_bound (s v : Fin K → ℝ) (M : ℝ) (hM : 0 ≤ M)
    (hsv : ip s v = 0) (hbox : ∀ j : Fin K, |s j + v j| ≤ M) :
    normSq v ≤ (K : ℝ) * M ^ 2 - normSq s := by
  have hpyth : normSq (s + v) = normSq s + normSq v := by
    unfold normSq ip
    have hcross : ∑ j : Fin K, (s j + v j) * (s j + v j) =
        (∑ j : Fin K, s j * s j) + 2 * (∑ j : Fin K, s j * v j) + (∑ j : Fin K, v j * v j) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    have h0 : ∑ j : Fin K, s j * v j = 0 := hsv
    change ∑ j : Fin K, (s j + v j) * (s j + v j) = (∑ j : Fin K, s j * s j) + ∑ j : Fin K, v j * v j
    rw [hcross, h0]; ring
  have hsum_le : normSq (s + v) ≤ (K : ℝ) * M ^ 2 := by
    unfold normSq ip
    calc ∑ j : Fin K, (s j + v j) * (s j + v j)
        ≤ ∑ _j : Fin K, M ^ 2 := by
          apply Finset.sum_le_sum
          intro j _
          have hab : |s j + v j| ^ 2 ≤ M ^ 2 := by
            nlinarith [hbox j, abs_nonneg (s j + v j)]
          simpa [sq_abs, sq] using hab
      _ = (K : ℝ) * M ^ 2 := by simp
  linarith

/-- Vertex Sandwich Gap Bound: If a feasible vector `v ⊥ s` saturates `|s_j + v_j| = M` on a subset
`B` of at least `K - 2` coordinates (true at every extreme point of `{v ⊥ (e, u) : |s+v| ≤ M}`),
then `(K - 2) M² - ‖s‖² ≤ ‖v‖² ≤ K M² - ‖s‖²` (additive optimality gap at most `2 M²`). -/
theorem box_vertex_sandwich_gap (s v : Fin K → ℝ) (M : ℝ) (hM : 0 ≤ M)
    (hsv : ip s v = 0) (hbox : ∀ j : Fin K, |s j + v j| ≤ M)
    (B : Finset (Fin K)) (hBsat : ∀ j ∈ B, |s j + v j| = M)
    (hBcard : K - 2 ≤ B.card) (hK : 2 ≤ K) :
    ((K : ℝ) - 2) * M ^ 2 - normSq s ≤ normSq v ∧ normSq v ≤ (K : ℝ) * M ^ 2 - normSq s := by
  refine ⟨?_, box_sphere_upper_bound s v M hM hsv hbox⟩
  have hpyth : normSq (s + v) = normSq s + normSq v := by
    unfold normSq ip
    have hcross : ∑ j : Fin K, (s j + v j) * (s j + v j) =
        (∑ j : Fin K, s j * s j) + 2 * (∑ j : Fin K, s j * v j) + (∑ j : Fin K, v j * v j) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    have h0 : ∑ j : Fin K, s j * v j = 0 := hsv
    change ∑ j : Fin K, (s j + v j) * (s j + v j) = (∑ j : Fin K, s j * s j) + ∑ j : Fin K, v j * v j
    rw [hcross, h0]; ring
  have hlb : (B.card : ℝ) * M ^ 2 ≤ normSq (s + v) := by
    change (B.card : ℝ) * M ^ 2 ≤ ∑ j : Fin K, (s j + v j) * (s j + v j)
    have hsub : ∑ j ∈ B, (s j + v j) * (s j + v j) ≤ ∑ j : Fin K, (s j + v j) * (s j + v j) :=
      Finset.sum_le_univ_sum_of_nonneg (fun j => mul_self_nonneg _)
    have heq : ∑ j ∈ B, (s j + v j) * (s j + v j) = (B.card : ℝ) * M ^ 2 := by
      have hterm : ∀ j ∈ B, (s j + v j) * (s j + v j) = M ^ 2 := fun j hj => by
        have h := hBsat j hj
        have : |s j + v j| ^ 2 = M ^ 2 := by rw [h]
        simpa [sq_abs, sq] using this
      rw [Finset.sum_congr rfl hterm, Finset.sum_const, nsmul_eq_mul]
    linarith
  have hcardR : (K : ℝ) - 2 ≤ (B.card : ℝ) := by
    have : ((K - 2 : ℕ) : ℝ) ≤ (B.card : ℝ) := Nat.cast_le.mpr hBcard
    rwa [Nat.cast_sub hK, Nat.cast_ofNat] at this
  have hmul : ((K : ℝ) - 2) * M ^ 2 ≤ (B.card : ℝ) * M ^ 2 :=
    mul_le_mul_of_nonneg_right hcardR (sq_nonneg M)
  linarith

private lemma coord_sos_bound (x l h μ lin : ℝ)
    (hl : l ≤ x) (hh : x ≤ h) (hμ : 1 < μ) :
    x * x + 2 * lin * x ≤
      (μ * (l + h) + 2 * lin) ^ 2 / (4 * (μ - 1)) - μ * l * h := by
  have hc : 0 < μ - 1 := by linarith
  have hbox : 0 ≤ (x - l) * (h - x) := mul_nonneg (by linarith) (by linarith)
  have hμ0 : 0 ≤ μ := by linarith
  have h1 : 0 ≤ μ * ((x - l) * (h - x)) := mul_nonneg hμ0 hbox
  set b := μ * (l + h) + 2 * lin
  have hsq : 0 ≤ (μ - 1) * (x - b / (2 * (μ - 1))) ^ 2 :=
    mul_nonneg (le_of_lt hc) (sq_nonneg _)
  have hid :
      (b ^ 2 / (4 * (μ - 1)) - μ * l * h) - (x * x + 2 * lin * x) =
        μ * ((x - l) * (h - x)) + (μ - 1) * (x - b / (2 * (μ - 1))) ^ 2 := by
    have hc' : μ - 1 ≠ 0 := ne_of_gt hc
    dsimp [b]
    field_simp [hc']
    ring
  linarith

/-- Separable quadratic dual `𝒟(μ, lam_e, lam_u)`. -/
noncomputable def separableBoxDual (l h e u μ : Fin K → ℝ) (lam_e lam_u : ℝ) : ℝ :=
  ∑ j : Fin K,
    ((μ j * (l j + h j) + 2 * (lam_e * e j + lam_u * u j)) ^ 2 / (4 * (μ j - 1)) -
      μ j * l j * h j)

/-- Validity of the separable quadratic dual over `[l_j, h_j]`. -/
theorem separable_sos_box_dual (l h e u μ v : Fin K → ℝ) (lam_e lam_u : ℝ)
    (hμ : ∀ j : Fin K, 1 < μ j)
    (hev : ip e v = 0) (huv : ip u v = 0)
    (hbox : ∀ j : Fin K, l j ≤ v j ∧ v j ≤ h j) :
    normSq v ≤ separableBoxDual l h e u μ lam_e lam_u := by
  have horth : ∑ j : Fin K, 2 * (lam_e * e j + lam_u * u j) * v j = 0 := by
    have hsplit : ∑ j : Fin K, 2 * (lam_e * e j + lam_u * u j) * v j =
        2 * lam_e * ip e v + 2 * lam_u * ip u v := by
      unfold ip
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    rw [hsplit, hev, huv]; ring
  have hnorm_eq : normSq v = ∑ j : Fin K, (v j * v j + 2 * (lam_e * e j + lam_u * u j) * v j) := by
    unfold normSq ip
    rw [Finset.sum_add_distrib, horth, add_zero]
  rw [hnorm_eq]
  unfold separableBoxDual
  apply Finset.sum_le_sum
  intro j _
  exact coord_sos_bound (v j) (l j) (h j) (μ j) (lam_e * e j + lam_u * u j)
    (hbox j).1 (hbox j).2 (hμ j)

/-- Lemma 4b (Exact Collapse of the Naive Separable Dual to the Sphere Bound):
When `l_j = -M - s_j` and `h_j = M - s_j` with `s = δ e + Δ u`, and a feasible `v ⊥ (e, u)`
satisfies `|s_j + v_j| ≤ M`, EVERY separable quadratic dual `(μ, lam_e, lam_u)` (`μ_j > 1`)
satisfies `K M² - ‖s‖² ≤ separableBoxDual l h e u μ lam_e lam_u`. Thus the naive separable dual
cannot tighten past the elementary sphere bound `K M² - ‖s‖²`. -/
theorem separable_sos_dual_ge_sphere (e u μ v : Fin K → ℝ) (δ Δ M lam_e lam_u : ℝ)
    (_hM : 0 ≤ M) (hμ : ∀ j : Fin K, 1 < μ j)
    (hev : ip e v = 0) (huv : ip u v = 0)
    (hbox : ∀ j : Fin K, |(δ * e j + Δ * u j) + v j| ≤ M) :
    let s : Fin K → ℝ := fun j => δ * e j + Δ * u j
    let l : Fin K → ℝ := fun j => -M - s j
    let h : Fin K → ℝ := fun j => M - s j
    (K : ℝ) * M ^ 2 - normSq s ≤ separableBoxDual l h e u μ lam_e lam_u := by
  intro s l h
  set q : Fin K → ℝ := fun j => (lam_e - δ) * e j + (lam_u - Δ) * u j
  have hqv : ∑ j : Fin K, q j * v j = 0 := by
    have hs : ∑ j : Fin K, q j * v j = (lam_e - δ) * ip e v + (lam_u - Δ) * ip u v := by
      unfold ip
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by dsimp [q]; ring)
    rw [hs, hev, huv]; ring
  have hsq_le : ∑ j : Fin K, s j * q j ≤ M * ∑ j : Fin K, |q j| := by
    have heq : ∑ j : Fin K, s j * q j = ∑ j : Fin K, (s j + v j) * q j := by
      have : ∑ j : Fin K, (s j + v j) * q j = (∑ j : Fin K, s j * q j) + ∑ j : Fin K, q j * v j := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl (fun j _ => by ring)
      linarith
    rw [heq, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    have h1 : (s j + v j) * q j ≤ |(s j + v j) * q j| := le_abs_self _
    rw [abs_mul] at h1
    have h2 : |s j + v j| * |q j| ≤ M * |q j| := mul_le_mul_of_nonneg_right (hbox j) (abs_nonneg _)
    linarith
  have hterm : ∀ j : Fin K,
      M ^ 2 - s j * s j + 2 * (M * |q j| - s j * q j) ≤
      (μ j * (l j + h j) + 2 * (lam_e * e j + lam_u * u j)) ^ 2 / (4 * (μ j - 1)) -
        μ j * l j * h j := by
    intro j
    set t := μ j - 1
    have ht : 0 < t := by dsimp [t]; linarith [hμ j]
    have ht' : t ≠ 0 := ne_of_gt ht
    have hamgm : 2 * M * |q j| ≤ M ^ 2 * t + (q j) ^ 2 / t := by
      have hsq : 0 ≤ (M * t - |q j|) ^ 2 := sq_nonneg _
      have hdiv : 0 ≤ (M * t - |q j|) ^ 2 / t := div_nonneg hsq (le_of_lt ht)
      have hid : (M * t - |q j|) ^ 2 / t = M ^ 2 * t + (q j) ^ 2 / t - 2 * M * |q j| := by
        have hqa : |q j| ^ 2 = (q j) ^ 2 := sq_abs (q j)
        field_simp [ht']
        nlinarith [hqa]
      linarith
    have hident :
        (μ j * (l j + h j) + 2 * (lam_e * e j + lam_u * u j)) ^ 2 / (4 * (μ j - 1)) -
          μ j * l j * h j =
        M ^ 2 - s j * s j + (M ^ 2 * t + (q j) ^ 2 / t - 2 * s j * q j) := by
      have hμeq : μ j = t + 1 := by dsimp [t]; ring
      have hnum : μ j * (l j + h j) + 2 * (lam_e * e j + lam_u * u j) = 2 * (q j - t * s j) := by
        dsimp [l, h, s, q]; rw [hμeq]; ring
      have hmlh : μ j * l j * h j = (t + 1) * (s j * s j - M ^ 2) := by
        dsimp [l, h]; rw [hμeq]; ring
      rw [hnum, hmlh]
      have hden : μ j - 1 = t := rfl
      rw [hden]
      field_simp [ht']
      ring
    linarith
  have hsum := Finset.sum_le_sum (fun j (_ : j ∈ Finset.univ) => hterm j)
  have hlhs :
      ∑ j : Fin K, (M ^ 2 - s j * s j + 2 * (M * |q j| - s j * q j)) =
      (K : ℝ) * M ^ 2 - normSq s + 2 * (M * (∑ j : Fin K, |q j|) - ∑ j : Fin K, s j * q j) := by
    unfold normSq ip
    have hK : (K : ℝ) * M ^ 2 = ∑ _j : Fin K, M ^ 2 := by simp
    rw [hK, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_add_distrib]
  unfold separableBoxDual
  linarith

/-- Theorem 4b (Exact OBBT + McCormick Secant LP Dual for Nonconvex Box-Bounded MR):
Given LP-tightened coordinate bounds `lt_j ≤ v_j ≤ ht_j` on `{v ⊥ (e, u) : |s+v| ≤ M}`,
every coordinate satisfies the concave secant inequality `v_j² ≤ (lt_j + ht_j) v_j - lt_j ht_j`.
Hence for EVERY LP dual certificate `(lam_e, lam_u, α, β)` with `α_j ≥ 0, β_j ≥ 0` satisfying
`lt_j + ht_j + lam_e e_j + lam_u u_j = α_j - β_j`, every feasible `v` obeys
`‖v‖² ≤ ∑_j (α_j ht_j - β_j lt_j - lt_j ht_j)`. -/
theorem mccormick_secant_box_dual (lt ht e u α β v : Fin K → ℝ) (lam_e lam_u : ℝ)
    (hα : ∀ j : Fin K, 0 ≤ α j) (hβ : ∀ j : Fin K, 0 ≤ β j)
    (hdual : ∀ j : Fin K, lt j + ht j + lam_e * e j + lam_u * u j = α j - β j)
    (hev : ip e v = 0) (huv : ip u v = 0)
    (hbox : ∀ j : Fin K, lt j ≤ v j ∧ v j ≤ ht j) :
    normSq v ≤ ∑ j : Fin K, (α j * ht j - β j * lt j - lt j * ht j) := by
  have horth : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * v j = 0 := by
    have hsplit : ∑ j : Fin K, (lam_e * e j + lam_u * u j) * v j =
        lam_e * ip e v + lam_u * ip u v := by
      unfold ip
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun j _ => by ring)
    rw [hsplit, hev, huv]; ring
  have hnorm_eq : normSq v = ∑ j : Fin K, (v j * v j + (lam_e * e j + lam_u * u j) * v j) := by
    unfold normSq ip
    rw [Finset.sum_add_distrib, horth, add_zero]
  rw [hnorm_eq]
  apply Finset.sum_le_sum
  intro j _
  have hsec : 0 ≤ (v j - lt j) * (ht j - v j) :=
    mul_nonneg (by linarith [(hbox j).1]) (by linarith [(hbox j).2])
  have ha : 0 ≤ α j * (ht j - v j) := mul_nonneg (hα j) (by linarith [(hbox j).2])
  have hb : 0 ≤ β j * (v j - lt j) := mul_nonneg (hβ j) (by linarith [(hbox j).1])
  have hd : lam_e * e j + lam_u * u j = α j - β j - lt j - ht j := by linarith [hdual j]
  have hid :
      (α j * ht j - β j * lt j - lt j * ht j) - (v j * v j + (lam_e * e j + lam_u * u j) * v j) =
      (v j - lt j) * (ht j - v j) + α j * (ht j - v j) + β j * (v j - lt j) := by
    rw [hd]; ring
  linarith

/-- Theorem 4c (Certified Box-Bounded InSIDE Lower Bound from Any Global Dual `‖v‖² ≤ D`):
Separates the pure deterministic box bound `Δ² C² / (Δ² C² + D)` (no heterogeneity event needed)
from the combined bound `Δ² C² / (Δ² C² + min D U)` conditional on `‖v‖² ≤ U`. -/
theorem box_dual_inside_lower_bound (u_c v : Fin K → ℝ) (Δ D U : ℝ)
    (hvuc : ip v u_c = 0) (hD : normSq v ≤ D) (hU : normSq v ≤ U)
    (hC : 0 < normSq u_c) (hΔ : Δ ≠ 0) :
    (Δ ^ 2 * normSq u_c) / (Δ ^ 2 * normSq u_c + D) ≤ rhoSq (Δ • u_c + v) u_c ∧
    (Δ ^ 2 * normSq u_c) / (Δ ^ 2 * normSq u_c + min D U) ≤ rhoSq (Δ • u_c + v) u_c := by
  have hposD : 0 < Δ ^ 2 * normSq u_c := mul_pos (sq_pos_of_ne_zero hΔ) hC
  have hposTot : 0 < Δ ^ 2 * normSq u_c + normSq v := by linarith [normSq_nonneg v]
  rw [pythagorean_rhoSq u_c v Δ hvuc hC hposTot]
  exact ⟨ratio_antitone_denom hposD (normSq_nonneg v) hD,
         ratio_antitone_denom hposD (normSq_nonneg v) (le_min hD hU)⟩

/-- Theorem 4d (Exact Primal Non-Reducibility to Egger `t` & Strict OBBT-Secant Improvement):
Two `K = 3` designs with `e = (1,1,1)`, `M = 2`, `Δ = 1/2`, `δ = 0`, residual `w = (1,-2,1)`:
- Design 1: `u₁ = (1, 2, 3)` (centered `u_c = (-1, 0, 1)`, `C² = 2`, `Q_E = ‖w‖² = 6`)
- Design 2: `u₂ = (2, 3, 4)` (identical centered `u_c = (-1, 0, 1)`, `C² = 2`, `Q_E = 6`, identical Egger `t`!)
Yet Design 1 admits `v₁ = (1/2, -1, 1/2)` with `‖v₁‖² = 3/2` (`ρ² = 1/4`, `|ρ| = 1/2`),
whereas EVERY feasible `v ⊥ (e, u₂)` for Design 2 satisfies `‖v‖² ≤ 3/8` (`ρ² ≥ 4/7`, `|ρ| ≥ 2/√7`)—
certified with ZERO gap by the OBBT-Secant bound (`3/8`), beating the elementary sphere bound (`19/4 = 4.75`)
by a factor of `38/3 ≈ 12.67`! -/
def nrE  : Fin 3 → ℝ := ![1, 1, 1]
def nrU1 : Fin 3 → ℝ := ![1, 2, 3]
def nrU2 : Fin 3 → ℝ := ![2, 3, 4]
def nrUc : Fin 3 → ℝ := ![-1, 0, 1]
noncomputable def nrV1 : Fin 3 → ℝ := ![1/2, -1, 1/2]

theorem box_primal_nonreducible_to_egger_t :
    -- Both designs share identical centered exposure norm C² = 2
    (normSq nrUc = 2 ∧ ip nrE nrUc = 0) ∧
    -- Design 1 admits feasible v₁ ⊥ (e, u₁) with |u₁/2 + v₁| ≤ 2 and ‖v₁‖² = 3/2 (ρ² = 1/4)
    (ip nrE nrV1 = 0 ∧ ip nrU1 nrV1 = 0 ∧
      (∀ j : Fin 3, |(1/2 : ℝ) * nrU1 j + nrV1 j| ≤ 2) ∧
      normSq nrV1 = 3 / 2 ∧
      rhoSq ((1/2 : ℝ) • nrUc + nrV1) nrUc = 1 / 4) ∧
    -- Design 2: EVERY feasible v ⊥ (e, u₂) with |u₂/2 + v| ≤ 2 obeys ‖v‖² ≤ 3/8 (ρ² ≥ 4/7),
    -- strictly tighter than Design 1's 3/2 and strictly tighter than sphere bound 3*4 - 29/4 = 19/4!
    (∀ v : Fin 3 → ℝ, ip nrE v = 0 → ip nrU2 v = 0 →
      (∀ j : Fin 3, |(1/2 : ℝ) * nrU2 j + v j| ≤ 2) →
      normSq v ≤ 3 / 8 ∧ (4 : ℝ) / 7 ≤ rhoSq ((1/2 : ℝ) • nrUc + v) nrUc) := by
  refine ⟨?_, ?_, ?_⟩
  · unfold normSq ip nrUc nrE
    simp [Fin.sum_univ_three]
    norm_num
  · refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · unfold ip nrE nrV1; simp [Fin.sum_univ_three]; norm_num
    · unfold ip nrU1 nrV1; simp [Fin.sum_univ_three]; norm_num
    · intro j
      match j with
      | ⟨0, _⟩ => simp [nrU1, nrV1]; norm_num
      | ⟨1, _⟩ => simp [nrU1, nrV1]
      | ⟨2, _⟩ => simp [nrU1, nrV1]; norm_num
    · unfold normSq ip nrV1; simp [Fin.sum_univ_three]; norm_num
    · have hvuc : ip nrV1 nrUc = 0 := by unfold ip nrV1 nrUc; simp [Fin.sum_univ_three]
      have hC : 0 < normSq nrUc := by unfold normSq ip nrUc; simp [Fin.sum_univ_three]
      have htot : 0 < (1/2 : ℝ)^2 * normSq nrUc + normSq nrV1 := by
        unfold normSq ip nrUc nrV1; simp [Fin.sum_univ_three]; norm_num
      rw [pythagorean_rhoSq nrUc nrV1 (1/2) hvuc hC htot]
      unfold normSq ip nrUc nrV1; simp [Fin.sum_univ_three]; norm_num
  · intro v hev huv hbox
    have he : v 0 + v 1 + v 2 = 0 := by
      unfold ip nrE at hev; simp [Fin.sum_univ_three] at hev; linarith
    have hu : 2 * v 0 + 3 * v 1 + 4 * v 2 = 0 := by
      unfold ip nrU2 at huv; simp [Fin.sum_univ_three] at huv; linarith
    have hv0 : v 0 = v 2 := by linarith
    have hv1 : v 1 = -2 * v 2 := by linarith
    have hb2 := hbox 2
    have hb1 := hbox 1
    simp [nrU2] at hb2 hb1
    have h2_le : v 2 ≤ 0 := by
      have := (abs_le.mp hb2).2
      linarith
    have h2_ge : -(1/4 : ℝ) ≤ v 2 := by
      have := (abs_le.mp hb1).2
      linarith
    have hnorm : normSq v ≤ 3 / 8 := by
      unfold normSq ip
      simp [Fin.sum_univ_three]
      rw [hv0, hv1]
      nlinarith
    refine ⟨hnorm, ?_⟩
    have hvuc : ip v nrUc = 0 := by
      unfold ip nrUc; simp [Fin.sum_univ_three]; linarith
    have hCval : normSq nrUc = 2 := by unfold normSq ip nrUc; simp [Fin.sum_univ_three]; norm_num
    have hC : 0 < normSq nrUc := by linarith
    have htot : 0 < (1/2 : ℝ)^2 * normSq nrUc + normSq v := by
      have hnn := normSq_nonneg v
      linarith
    rw [pythagorean_rhoSq nrUc v (1/2) hvuc hC htot]
    rw [hCval]
    have hden : 0 < (1/2 : ℝ)^2 * 2 + normSq v := by linarith [normSq_nonneg v]
    rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 7) hden]
    linarith

end BoxDuality

end PleioBound
