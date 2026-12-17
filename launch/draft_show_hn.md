# Show HN Draft — PleioBound (STAGED DRAFT ONLY — DO NOT AUTO-POST)

**Title:** Show HN: PleioBound – Lean 4 formalized sensitivity bounds & exact rational duals for Mendelian randomization

**Body:**
Hi HN,

I built `PleioBound`, a 29-theorem Lean 4.33.1 library + exact rational dual engine + CLI tool for horizontal pleiotropy sensitivity analysis in two-sample Mendelian randomization (MR), audited across 30 real published GWAS summary-statistic pairs (cardiovascular drug targets + ophthalmology age-related macular degeneration).

Why this matters mathematically:
1. **Sampling-noise reflection trap:** Retrospective heterogeneity-preserving bounds (`Q'_E <= Q_E`) hand an adversary a residual norm `2 ||r|| ~ 2 sqrt(K-2)` purely from outcome sampling noise. Under zero true biological heterogeneity (`eta = 0`, `d = 5`), the retrospective median plunges from `0.677` (`K=10`) to `0.246` (`K=100`). We prove the noise-independent Gaussian tail law `P(Delta Q <= 0) = Phi(<v,eta>/||v|| - ||v||/2)` forces `v = 0` (`|rho_bio| = 1` for `d != 0`).
2. **Exact finite-sample 95% LCB + random-effects stress tests:** Combining independent normal and noncentral-chi2 pivots yields pointwise 95% lower confidence bounds on latent `|rho_bio|` (reconciled over 2.7M Monte Carlo draws: exact LCB coverage `>= 97.48%` across 24 defined cells; joint pivot `>= 95.00%` across 27 cells), paired with a random-effects `t`-pivot (`LCB_RE`) to flag small-K overdispersed edge cases like `CRP -> CAD` (`K=4`, `LCB_FE = 0.353`, `LCB_RE = 0.000`).
3. **Asymmetric 2D intercept-acceptance frontier (`r_2D`):** Keeping the adjusted Egger intercept non-significant (`|b0 - delta| <= 1.96 SE0`) often allows constant pleiotropy (`Delta_E = 0`, zero instrument–pleiotropy covariance) to nullify IVW completely (e.g., `Calcium -> Glucose` `K=6`: frozen `M*_0 = 2.17 SE` collapses to `r_2D = 0.000` and `M*_tol = 0.90 SE`).
4. **Nonconvex box-bounded duality (`|alpha_j| <= M * SE_{Y,j}`):** We prove in Lean 4 both exact rational Farkas infeasibility, the exact collapse of naive separable quadratic duals (`mu_j > 1`) to the sphere bound `K M^2 - ||s||^2`, a `2 M^2` extreme-point sandwich bound explaining `O(2/K)` gaps on multi-SNP GWAS, primal non-reducibility to Egger `t` on a 3-SNP witness (`3/2` vs `3/8`), and an exact LP-dual-verified OBBT-McCormick secant bound achieving `0.0%` gap on the 3-SNP witness (`0.375` vs sphere `4.75`, 12.7x tighter).

Across 30 published GWAS pairs, all 4 primary unrestricted `LDL -> CAD/CHD` cohorts survive `LCB_FE` (`0.48–0.60`), `LCB_RE` (`0.32–0.49`), `r_2D` (`0.46–0.57`), and Farkas (`M*_0 = 2.19–3.94 SE`), whereas all 5 `HDL -> CAD/CHD` cohorts, `Calcium -> Glucose`, and univariable `HDL-C -> AMD` yield `0.000` across `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`.

Everything passes `leanchecker` (exit 0) and an independent 299-check second-implementation verifier across all 30 pairs (0 discrepancies).

Repo + Paper + CLI (MIT): https://github.com/hamiltoneyeinc/pleiobound | Zenodo DOI: https://doi.org/10.5281/zenodo.25349530
