# Domain Community Draft — Lean Zulip / Statistical Genetics & MR Community (STAGED DRAFT ONLY)

**Subject:** PleioBound: 29 Lean 4.33.1 theorems + exact rational Farkas/OBBT-Secant duals for two-sample Mendelian randomization

Hi everyone,

Sharing a staged preprint and open-source Lean 4.33.1 + Python package (`PleioBound`) formalizing pleiotropy sensitivity bounds for two-sample Mendelian randomization (MR) and auditing 30 published GWAS benchmark pairs (cardiovascular targets + ophthalmology age-related macular degeneration):

- **Lean 4.33.1 library (29 deterministic theorems, zero `sorry`, standard axioms only, `leanchecker` exit `0`):**
  - `pythagorean_rhoSq`, `mirror_ball_normSq_le`, `mirror_ball_attained` (retrospective reflection trap `v* = 2r`)
  - `zScore_le`, `noise_indep_norm_budget`, `zero_heterogeneity_forces_v_zero`, `noise_indep_attained` (noise-independent norm budget under `P(Delta Q <= 0) = Phi(<v,eta>/||v|| - ||v||/2)`)
  - `latent_confidence_bound_sq`, `latent_confidence_bound_sqrt`, `i2gx_attenuation` (deterministic monotonicity & population reliability attenuation steps for finite-sample LCBs)
  - `ivw_shift_decomp`, `intercept_tolerance_min_slope`, `intercept_acceptance_min_slope`, `zero_inside_collapse_criterion` (asymmetric 2D intercept-acceptance frontier and zero-covariance collapse)
  - `farkas_box_infeasibility`, `box_sphere_upper_bound`, `box_vertex_sandwich_gap`, `separable_sos_box_dual`, `separable_sos_dual_ge_sphere`, `mccormick_secant_box_dual`, `box_dual_inside_lower_bound`, `box_primal_nonreducible_to_egger_t` (complete box-bounded duality theory: collapse of naive separable dual to sphere `K M^2 - ||s||^2`, `2 M^2` vertex sandwich gap, explicit 3-SNP non-reducibility proof, and OBBT-McCormick secant LP dual achieving exact `3/8` at `0%` gap vs sphere `19/4`!)
  - `common_ratio_iff_zero_intercept`, `convex_hull_location_collapse`, `nonzero_intercept_counterexample` (simultaneous collapse of all convex-hull location estimators iff `b = 0`, plus explicit `K = 3, b = 1` counterexample with unweighted median `1/2` and inverse-variance weighted median `1/3`).
- **Empirical & Monte Carlo validation (independently reproduced across 299 checks, 0 discrepancies):**
  - Reconciled 2.7M-draw finite-sample calibration (`exact LCB >= 97.48%` across 24 defined cells; `joint pivot >= 95.00%` across 27 cells; random-effects `t`-pivot stress tests restoring `97.5%–98.4%` coverage under overdispersion).
  - Across 30 real published GWAS pairs, all 4 primary unrestricted `LDL -> CAD/CHD` cohorts remain positive across `LCB_FE`, `LCB_RE`, `r_2D`, and Farkas floors (`2.19–3.94 SE`), while all 5 `HDL -> CAD/CHD` cohorts, `Calcium -> Glucose`, and univariable `HDL-C -> AMD` yield `0.000` on `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`.

Paper + Lean 4 source + `pleiobound` CLI: https://github.com/hamiltoneyeinc/pleiobound | Zenodo DOI: https://doi.org/10.5281/zenodo.25349530
