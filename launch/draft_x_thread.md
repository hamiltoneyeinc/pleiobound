# X / Twitter Thread Draft — PleioBound (STAGED DRAFT ONLY — DO NOT AUTO-POST)

**Attach to Tweet 1:** `figures/visual_proof_card.png`
**Recommended window:** `09:00–11:00 ET` (Tuesday–Thursday)

---

**Tweet 1/6**
We built `PleioBound`: a 29-theorem Lean 4.33.1 formal library and exact rational dual engine for horizontal pleiotropy sensitivity bounds in two-sample Mendelian randomization—audited across 30 real published GWAS pairs (cardiovascular targets + ophthalmology AMD).

[Attach figures/visual_proof_card.png]

**Tweet 2/6**
Problem 1: Retrospective heterogeneity-preserving bounds (`Q'_E <= Q_E`) reflect realized sampling noise (`v* = 2r`, norm `~ 2 sqrt(K-2)`).

Even when true biological heterogeneity is ZERO (`eta = 0`, `d = 5`), the retrospective median falls from `0.677` (`K=10`) to `0.246` (`K=100`).
Under noise-independent pleiotropy, `P(Delta Q <= 0) = Phi(<v,eta>/||v|| - ||v||/2)` forces `v = 0` (`|rho_bio| = 1`)!

**Tweet 3/6**
Problem 2: We construct finite-sample pointwise 95% lower confidence bounds on latent `|rho_bio|` via exact normal + noncentral-chi2 pivots (exact LCB coverage `>= 97.48%` across all 24 defined regimes of 100k reps; joint pivot `>= 95.00%` across all 27 cells), paired with a random-effects `t`-pivot (`LCB_RE`) for overdispersed small-K studies like `CRP -> CAD` (`K=4`: `LCB_FE = 0.353` -> `LCB_RE = 0.000`).

**Tweet 4/6**
Problem 3: What if every variant must obey a non-outlier box bound `|alpha_j| <= M * SE_{Y,j}`?

In Lean 4 we prove:
• Exact rational Farkas infeasibility
• Naive separable quadratic duals (`mu_j > 1`) collapse identically to the sphere bound `K M^2 - ||s||^2`!
• Extreme points obey a `2 M^2` sandwich bound (`O(2/K)` gap on multi-SNP GWAS)
• Our OBBT-McCormick secant LP dual achieves `0.0%` gap on a 3-SNP non-reducibility witness (`0.375` vs. sphere `4.75` — 12.7x tighter!).

**Tweet 5/6**
Across 30 published GWAS pairs:
• Primary unrestricted `LDL -> CAD/CHD` (4/4): `LCB_FE 0.48–0.60`, `LCB_RE 0.32–0.49`, `r_2D 0.46–0.57`, Farkas `M*_0 = 2.19–3.94 SE`
• `HDL -> CAD/CHD` (5/5 CETP cohorts), `Calcium -> Glucose` (`K=6`), and univariable `HDL-C -> AMD` (`K=148`): `0.000` across `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`!

**Tweet 6/6**
29 Lean 4.33.1 theorems (`leanchecker` exit 0), independent 299-check second-implementation verifier across all 30 GWAS pairs (0 discrepancies), and `pleiobound` CLI (MIT).

Paper + Lean 4 proofs + CLI: https://github.com/hamiltoneyeinc/pleiobound | DOI: https://doi.org/10.5281/zenodo.25349530
