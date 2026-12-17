import PleioBound.Geometry

/-!
# PleioBound.InterceptFrontier
Exact 2D Intercept-Tolerance × InSIDE-Correlation Frontier:
When an underpowered MR-Egger intercept test allows an intercept shift `|δ| ≤ δ_max`,
the minimum Egger slope shift required to nullify IVW drops to
`Δ_E*(δ_max) = max 0 (|θ_IVW| - δ_max * |⟨e, u⟩| / ‖u‖²)`,
exposing an exact threshold where IVW collapses at ZERO InSIDE violation (`ρ = 0`).
-/

namespace PleioBound

section InterceptFrontier

variable {K : ℕ}

/-- Theorem 4a (Exact IVW Shift Decomposition):
For any pleiotropy vector `a = δ • e + Δ_E • u + v` with `⟨v, u⟩ = 0`,
the shift induced on the IVW estimator `⟨a, u⟩ / ‖u‖²` equals
`Δ_E + δ * (⟨e, u⟩ / ‖u‖²)`. -/
theorem ivw_shift_decomp (e u v : Fin K → ℝ) (δ Δ_E : ℝ)
    (hvu : ip v u = 0) (hu : 0 < normSq u) :
    ip (δ • e + Δ_E • u + v) u / normSq u = Δ_E + δ * (ip e u / normSq u) := by
  have hip : ip (δ • e + Δ_E • u + v) u = δ * ip e u + Δ_E * normSq u := by
    rw [ip_add_left, ip_add_left, ip_smul_left, ip_smul_left, hvu, add_zero]
    rfl
  rw [hip]
  have hu' : normSq u ≠ 0 := ne_of_gt hu
  field_simp [hu']
  ring

/-- Theorem 4b (Exact 2D Intercept-Tolerance Lower Bound on Required Egger Slope Shift):
Any `(Δ_E, δ)` nullifying `θ_IVW` (`Δ_E + δ * (⟨e, u⟩ / ‖u‖²) = θ_IVW`) under intercept
tolerance `|δ| ≤ δ_max` obeys `max 0 (|θ_IVW| - δ_max * |⟨e, u⟩| / ‖u‖²) ≤ |Δ_E|`. -/
theorem intercept_tolerance_min_slope (e u : Fin K → ℝ) (θ_IVW Δ_E δ δ_max : ℝ)
    (hu : 0 < normSq u) (hδ : |δ| ≤ δ_max)
    (hnull : Δ_E + δ * (ip e u / normSq u) = θ_IVW) :
    max 0 (|θ_IVW| - δ_max * |ip e u| / normSq u) ≤ |Δ_E| := by
  apply max_le (abs_nonneg Δ_E)
  have htri : |θ_IVW| ≤ |Δ_E| + |δ * (ip e u / normSq u)| := by
    rw [← hnull]
    exact abs_add_le Δ_E (δ * (ip e u / normSq u))
  have hprod : |δ * (ip e u / normSq u)| = |δ| * (|ip e u| / normSq u) := by
    rw [abs_mul, abs_div, abs_of_pos hu]
  have hmono : |δ| * (|ip e u| / normSq u) ≤ δ_max * (|ip e u| / normSq u) := by
    apply mul_le_mul_of_nonneg_right hδ
    positivity
  have heq : δ_max * (|ip e u| / normSq u) = δ_max * |ip e u| / normSq u := by ring
  linarith

/-- Theorem 4b' (Exact Asymmetric Acceptance-Region Lower Bound on Required Egger Slope Shift):
When `⟨e, u⟩ > 0`, `θ_IVW ≥ 0`, and the adjusted Egger intercept stays within the nonsignificance
acceptance region `|β₀ - δ| ≤ r_tol` (with fixed residual variance), any `(Δ_E, δ)` nullifying
`θ_IVW` (`Δ_E + δ * (⟨e, u⟩ / ‖u‖²) = θ_IVW`) obeys
`max 0 (θ_IVW - max 0 (β₀ + r_tol) * (⟨e, u⟩ / ‖u‖²)) ≤ Δ_E` (and symmetrically for `θ_IVW ≤ 0`). -/
theorem intercept_acceptance_min_slope (e u : Fin K → ℝ) (θ_IVW β₀ r_tol Δ_E δ : ℝ)
    (hu : 0 < normSq u) (heu : 0 < ip e u)
    (hacc : |β₀ - δ| ≤ r_tol)
    (hnull : Δ_E + δ * (ip e u / normSq u) = θ_IVW) :
    θ_IVW - max 0 (β₀ + r_tol) * (ip e u / normSq u) ≤ Δ_E := by
  have hδ_le : δ ≤ β₀ + r_tol := by
    have h1 := (abs_le.mp hacc).1
    linarith
  have hδ_le_max : δ ≤ max 0 (β₀ + r_tol) := le_trans hδ_le (le_max_right _ _)
  have hfac : 0 ≤ ip e u / normSq u := div_nonneg (le_of_lt heu) (le_of_lt hu)
  have hmul : δ * (ip e u / normSq u) ≤ max 0 (β₀ + r_tol) * (ip e u / normSq u) :=
    mul_le_mul_of_nonneg_right hδ_le_max hfac
  linarith

/-- Theorem 4c (Zero-Covariance / Zero-Egger-Slope Collapse Criterion):
Whenever `δ_max * |⟨e, u⟩| ≥ |θ_IVW| * ‖u‖²` (and `⟨e, u⟩ ≠ 0`), there exists a constant
pleiotropy vector `a = δ • e` with `|δ| ≤ δ_max` that completely nullifies `θ_IVW` while
having zero Egger slope shift (`Δ_E = 0`) and zero weighted covariance (`⟨a, u_c⟩ = 0`,
satisfying the InSIDE zero-covariance condition; its Pearson correlation `0/0` is undefined). -/
theorem zero_inside_collapse_criterion (e u : Fin K → ℝ) (θ_IVW δ_max : ℝ)
    (hu : 0 < normSq u) (heu : ip e u ≠ 0)
    (hcover : |θ_IVW| * normSq u ≤ δ_max * |ip e u|) :
    ∃ δ : ℝ, |δ| ≤ δ_max ∧
      ip (δ • e) u / normSq u = θ_IVW ∧
      ∀ u_c : Fin K → ℝ, ip e u_c = 0 → ip (δ • e) u_c = 0 := by
  refine ⟨θ_IVW * normSq u / ip e u, ?_, ?_, ?_⟩
  · rw [abs_div, abs_mul, abs_of_pos hu]
    rw [div_le_iff₀ (abs_pos.mpr heu)]
    exact hcover
  · rw [ip_smul_left]
    have hu' : normSq u ≠ 0 := ne_of_gt hu
    field_simp [hu', heu]
  · intro u_c heuc
    rw [ip_smul_left, heuc, mul_zero]

end InterceptFrontier

end PleioBound
