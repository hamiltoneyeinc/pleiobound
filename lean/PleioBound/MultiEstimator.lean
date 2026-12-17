import PleioBound.Geometry
import Mathlib.Algebra.BigOperators.Fin

/-!
# PleioBound.MultiEstimator
Exact characterization of simultaneous ratio-estimate collapse on the zero-Egger-residual manifold
(`y' = b • e + θ • u`): all SNP Wald ratios collapse to a common constant `θ` if and only if
the intercept `b = 0`. Includes the explicit kernel-checked `K = 3, b = 1` counterexample where
Egger slope `= 0` and `Q_E = 0` while IVW `= 3/7` and the three Wald ratios are `(1, 1/2, 1/3)`.
-/

namespace PleioBound

section MultiEstimator

/-- Theorem 6a (Exact Iff Characterization of Common-Ratio Collapse):
For positive whitened precision `e_j > 0` and exposure `u_j > 0` (`K ≥ 1`), the zero-residual
adjusted outcome `y'_j = b * e_j + θ * u_j` has identical Wald ratios `y'_j / u_j = θ` across
all instruments if and only if the Egger intercept `b = 0`. -/
theorem common_ratio_iff_zero_intercept {K : ℕ} [Nonempty (Fin K)]
    (e u : Fin K → ℝ) (b θ : ℝ)
    (he : ∀ j, 0 < e j) (hu : ∀ j, 0 < u j) :
    (∀ j : Fin K, (b * e j + θ * u j) / u j = θ) ↔ b = 0 := by
  constructor
  · intro hall
    obtain ⟨j0⟩ := ‹Nonempty (Fin K)›
    have h0 := hall j0
    have hu0 : u j0 ≠ 0 := ne_of_gt (hu j0)
    have he0 : e j0 ≠ 0 := ne_of_gt (he j0)
    have hmul : b * e j0 + θ * u j0 = θ * u j0 := by
      rwa [div_eq_iff hu0] at h0
    have hb : b * e j0 = 0 := by linarith
    exact (mul_eq_zero.mp hb).resolve_right he0
  · intro hb j
    rw [hb, zero_mul, zero_add]
    have huj : u j ≠ 0 := ne_of_gt (hu j)
    field_simp [huj]

/-- Corollary 6a' (Convex-Hull Location Collapse):
Whenever `b = 0` on the zero-Egger-residual manifold, every weighted location estimator `est`
lying in the convex hull of the individual SNP Wald ratios (`min_j r_j ≤ est ≤ max_j r_j`)
collapses identically to `θ` (covering IVW, weighted median, and weighted mode simultaneously). -/
theorem convex_hull_location_collapse {K : ℕ} [Nonempty (Fin K)]
    (e u : Fin K → ℝ) (θ est : ℝ)
    (he : ∀ j, 0 < e j) (hu : ∀ j, 0 < u j)
    (hlo : ∃ j, (0 * e j + θ * u j) / u j ≤ est)
    (hhi : ∃ j, est ≤ (0 * e j + θ * u j) / u j) :
    est = θ := by
  have hall := (common_ratio_iff_zero_intercept e u 0 θ he hu).mpr rfl
  rcases hlo with ⟨j1, h1⟩
  rcases hhi with ⟨j2, h2⟩
  rw [hall j1] at h1
  rw [hall j2] at h2
  linarith

/-- Theorem 6b (Explicit Counterexample when `b ≠ 0`):
For `K = 3` instruments with unit SEs (`e = (1,1,1)`), `u = (1,2,3)`, intercept `b = 1`,
and zero Egger slope (`θ_E = 0`), the zero-residual vector `y' = (1,1,1)` has:
- `Q_E = 0` and Egger slope `= 0`
- IVW slope `= 3 / 7 ≠ 0`
- Individual SNP Wald ratios `(1, 1/2, 1/3)` (unweighted median `= 1/2 ≠ 0`;
  inverse-variance weights `u_j² = (1, 4, 9)` place 9/14 > 1/2 weight on SNP 3, so discrete
  weighted median `= 1/3 ≠ 0`, both strictly positive!). -/
def exE : Fin 3 → ℝ := ![1, 1, 1]
def exU : Fin 3 → ℝ := ![1, 2, 3]
def exY : Fin 3 → ℝ := ![1, 1, 1]

theorem nonzero_intercept_counterexample :
    normSq (exY - (1 : ℝ) • exE - (0 : ℝ) • exU) = 0 ∧
    ip exY exU / normSq exU = (3 : ℝ) / 7 ∧
    exY 0 / exU 0 = (1 : ℝ) ∧
    exY 1 / exU 1 = (1 : ℝ) / 2 ∧
    exY 2 / exU 2 = (1 : ℝ) / 3 ∧
    (exU 2) ^ 2 / normSq exU = (9 : ℝ) / 14 := by
  unfold normSq ip exE exU exY
  simp [Fin.sum_univ_three]
  norm_num

end MultiEstimator

end PleioBound
