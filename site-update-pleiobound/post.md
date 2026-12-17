---
title: "PleioBound: Noise-Independent, Finite-Sample, and Box-Bounded Pleiotropy Sensitivity Bounds for Two-Sample Mendelian Randomization"
date: 2026-12-17
author: "Christopher Hamilton, O.D."
orcid: "0009-0007-5367-8615"
tags: ["mendelian-randomization", "lean4", "formal-verification", "drug-target-validation", "ophthalmology", "amd", "optimization"]
status: "staged"
---

We formalize pleiotropy sensitivity bounds for two-sample Mendelian randomization (MR) in Lean 4.33.1 (29 kernel-checked deterministic theorems, `leanchecker` exit `0`), reconcile finite-sample normal and noncentral-$\chi^2$ coverage across 2.7 million Monte Carlo replicates (plus random-effects stress tests), and audit 30 real published GWAS pairs spanning cardiovascular drug targets and ophthalmology age-related macular degeneration (AMD), independently verified across 299 checks (`0` discrepancies).

## Headline Findings

- **Noise-Independent Tail Law vs. Reflection Trap (Theorem 1):** Under fixed $d = 5$ and zero biological heterogeneity ($\eta = 0$), retrospective $r_{\mathrm{obs},E}$ drops to `0.246` ($K=100$) by reflecting outcome noise, while noise-independent $P(\Delta Q \le 0) = \Phi(\langle v, \eta \rangle / \|v\| - \|v\|/2)$ forces $v = 0$ ($|\rho_{\mathrm{bio}}| = 1$).
- **Reconciled Finite-Sample Coverage + Random-Effects Robustness (Theorem 2):** Exact LCB coverage reaches `>= 97.48%` across all 24 defined cells (`joint pivot >= 95.00%` across all 27 cells), while companion `LCB_RE` restores `97.5%–98.4%` coverage under random-effects overdispersion (eliminating the fixed-design false positive on `CRP -> CAD`, $K=4$).
- **Box-Bounded Duality & Primal Non-Reducibility (Theorem 4):** Proves exact rational Farkas infeasibility, exact collapse of naive separable quadratic duals to the sphere bound $K M^2 - \|s\|^2$, a $2 M^2$ vertex sandwich bound explaining `0.2%–6.0%` GWAS gaps, 3-SNP primal non-reducibility to Egger $t$, and an exact LP-dual-verified OBBT-McCormick secant bound achieving `0.375` (`0.0%` gap vs. sphere `4.75`, `12.67x` tighter).
- **30-Pair GWAS Audit:** All 4 primary unrestricted `LDL -> CAD/CHD` cohorts remain positive across `LCB_FE`, `LCB_RE`, `r_2D`, and Farkas floors (`2.19–3.94 SE`), while all 5 `HDL -> CAD/CHD` cohorts, `Calcium -> Glucose`, and univariable `HDL-C -> AMD` yield `0.000` on `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`.

## Downloads (Backfill URLs After Owner Approval)

- Preprint PDF: `https://doi.org/10.5281/zenodo.25349530`
- GitHub Repository & `pleiobound` CLI (MIT): `https://github.com/hamiltoneyeinc/pleiobound`
