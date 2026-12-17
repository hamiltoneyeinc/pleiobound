import PleioBound.Geometry

/-!
# PleioBound.NoiseIndependence
Exact noise-independent probability-constrained heterogeneity preservation law:
For biological pleiotropy `v` fixed independently of outcome GWAS noise `ε ~ N(0, I)`,
`P(ΔQ ≤ 0) = Φ(zScore η v)` where `zScore η v = ⟨v, η⟩ / ‖v‖ - ‖v‖ / 2`.
Proves:
- Sharp Cauchy–Schwarz norm budget `‖v‖ ≤ 2 * max 0 (‖η‖ - z_γ)`
- Headline Zero-Heterogeneity Contrast Theorem: when `η = 0` and `z_γ > 0` (`P(ΔQ ≤ 0) > 1/2`),
  NO nonzero noise-independent `v` exists, forcing `|ρ_bio| = 1`, whereas a retrospective
  noise-reflecting adversary enjoys budget `2‖r‖ > 0`.
-/

namespace PleioBound

section NoiseIndependence

variable {K : ℕ}

/-- Standardized Gaussian argument `z(η, v) = ⟨v, η⟩ / ‖v‖ - ‖v‖ / 2` governing
`P(ΔQ ≤ 0) = Φ(z(η, v))` under `ΔQ = ‖v‖² - 2⟨v, η⟩ - 2⟨v, ε⟩`, `ε ~ N(0, I)`. -/
noncomputable def zScore (η v : Fin K → ℝ) : ℝ :=
  ip v η / Real.sqrt (normSq v) - Real.sqrt (normSq v) / 2

/-- Theorem 3a (Sharp Upper Bound on Heterogeneity-Preservation Probability Argument):
For every nonzero `v`, `zScore η v ≤ ‖η‖ - ‖v‖ / 2`. -/
theorem zScore_le (η v : Fin K → ℝ) (hv : 0 < normSq v) :
    zScore η v ≤ Real.sqrt (normSq η) - Real.sqrt (normSq v) / 2 := by
  unfold zScore
  have hsv : 0 < Real.sqrt (normSq v) := Real.sqrt_pos.mpr hv
  have hcs : ip v η ≤ Real.sqrt (normSq v) * Real.sqrt (normSq η) := cauchy_schwarz v η
  have hdiv : ip v η / Real.sqrt (normSq v) ≤ Real.sqrt (normSq η) := by
    rw [div_le_iff₀ hsv]
    linarith
  linarith

/-- Theorem 3b (Exact Noise-Independent Residual Norm Budget `B_γ = 2(‖η‖ - z_γ)_+`):
If `v ≠ 0` preserves or reduces heterogeneity with probability `≥ 1 - γ` (`zScore η v ≥ z_γ`),
then `‖v‖ ≤ 2 * (‖η‖ - z_γ)`. -/
theorem noise_indep_norm_budget (η v : Fin K → ℝ) (z_γ : ℝ)
    (hv : 0 < normSq v) (hprob : z_γ ≤ zScore η v) :
    Real.sqrt (normSq v) ≤ 2 * (Real.sqrt (normSq η) - z_γ) := by
  have hub := zScore_le η v hv
  linarith

/-- Theorem 3c (Zero-Heterogeneity Impossibility — Sharp Contrast with Retrospective Bound):
When true biological heterogeneity is zero (`η = 0`), every nonzero noise-independent
residual vector `v` satisfies `zScore 0 v < 0` (i.e. `P(ΔQ ≤ 0) < 1/2`), so NO nonzero
vector can meet any threshold `z_γ ≥ 0` (`P(ΔQ ≤ 0) ≥ 1/2`). Hence `v = 0` is forced and
any nullification requires `|ρ_bio| = 1`. -/
theorem zero_heterogeneity_zScore_neg (v : Fin K → ℝ) (hv : 0 < normSq v) :
    zScore (0 : Fin K → ℝ) v < 0 := by
  unfold zScore
  have hip0 : ip v (0 : Fin K → ℝ) = 0 := by
    unfold ip; exact Finset.sum_eq_zero (fun j _ => by simp)
  have hsv : 0 < Real.sqrt (normSq v) := Real.sqrt_pos.mpr hv
  rw [hip0, zero_div]
  linarith

theorem zero_heterogeneity_forces_v_zero (v : Fin K → ℝ) (z_γ : ℝ)
    (hz : 0 ≤ z_γ)
    (hprob : normSq v > 0 → z_γ ≤ zScore (0 : Fin K → ℝ) v) :
    normSq v = 0 := by
  by_contra hne
  have hpos : 0 < normSq v := lt_of_le_of_ne (normSq_nonneg v) (Ne.symm hne)
  have h1 := hprob hpos
  have h2 := zero_heterogeneity_zScore_neg v hpos
  linarith

/-- Theorem 3d (Attainment along `η`):
Whenever `‖η‖ > z_γ`, choosing `v = t • η` with `t = 2(1 - z_γ / ‖η‖) > 0` attains exact
`zScore η v = z_γ` and `‖v‖ = 2(‖η‖ - z_γ)`. -/
theorem noise_indep_attained (η : Fin K → ℝ) (z_γ : ℝ)
    (hη : 0 < normSq η) (hgap : z_γ < Real.sqrt (normSq η)) :
    let t : ℝ := 2 * (1 - z_γ / Real.sqrt (normSq η))
    0 < t ∧
    Real.sqrt (normSq (t • η)) = 2 * (Real.sqrt (normSq η) - z_γ) ∧
    zScore η (t • η) = z_γ := by
  intro t
  have hsη : 0 < Real.sqrt (normSq η) := Real.sqrt_pos.mpr hη
  have htpos : 0 < t := by
    dsimp [t]
    have hlt1 : z_γ / Real.sqrt (normSq η) < 1 := (div_lt_one hsη).mpr hgap
    linarith
  have hnorm_t : Real.sqrt (normSq (t • η)) = t * Real.sqrt (normSq η) := by
    rw [normSq_smul, Real.sqrt_mul (sq_nonneg t), Real.sqrt_sq (le_of_lt htpos)]
  have htη_eq : t * Real.sqrt (normSq η) = 2 * (Real.sqrt (normSq η) - z_γ) := by
    dsimp [t]
    field_simp [ne_of_gt hsη]
  refine ⟨htpos, by rw [hnorm_t, htη_eq], ?_⟩
  unfold zScore
  rw [hnorm_t, ip_smul_left]
  have hip_self : ip η η = Real.sqrt (normSq η) * Real.sqrt (normSq η) := by
    exact (Real.mul_self_sqrt (normSq_nonneg η)).symm
  rw [hip_self, htη_eq]
  have hden : 2 * (Real.sqrt (normSq η) - z_γ) ≠ 0 := by linarith
  have hsub : Real.sqrt (normSq η) - z_γ ≠ 0 := by linarith
  have hsη' : Real.sqrt (normSq η) ≠ 0 := ne_of_gt hsη
  dsimp [t]
  field_simp [hden, hsub, hsη']
  ring

end NoiseIndependence

end PleioBound
