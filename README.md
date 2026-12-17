# PleioBound

**Noise-Independent, Finite-Sample, and Box-Bounded Pleiotropy Sensitivity Bounds for Two-Sample Mendelian Randomization**

**Author:** Christopher Hamilton, O.D. (ORCID `0009-0007-5367-8615`)  
**Zenodo DOI:** [10.5281/zenodo.25349530](https://doi.org/10.5281/zenodo.25349530) | **Repository:** [https://github.com/hamiltoneyeinc/pleiobound](https://github.com/hamiltoneyeinc/pleiobound)

## Key Verified Results

1. **Noise-Independent Heterogeneity Law & Reflection Artifact (Theorem 1):** Retrospective heterogeneity-preserving sensitivity bounds ($Q'_E \le Q_E$) grant a residual-norm budget $\|v\| \le 2\|r\| \approx 2\sqrt{K-2}$ purely from outcome sampling noise, driving the median retrospective Egger bound $r_{\mathrm{obs},E}$ from `0.677` ($K=10$) down to `0.246` ($K=100$) under fixed $d=5.0$ and zero true biological heterogeneity ($\eta = 0$). Under noise-independent pleiotropy, $P(\Delta Q \le 0) = \Phi(\langle v, \eta \rangle / \|v\| - \|v\|/2)$ (verified within max error `0.0036` across 2.7M Monte Carlo draws), forcing $v = 0$ (and $|\rho_{\mathrm{bio}}| = 1$ whenever $d \neq 0$) at $\eta = 0$ and $P(\Delta Q \le 0) \ge 1/2$.
2. **Reconciled Finite-Sample Simultaneous LCB & Random-Effects Stress Tests (Theorem 2):** Combining exact independent normal ($|C\hat{\theta}_E| - \Phi^{-1}(0.9875)$) and noncentral-$\chi^2$ ($U$) pivots yields pointwise 95% lower confidence bounds on latent $|\rho_{\mathrm{bio}}|$ (exact LCB coverage `>= 97.48%` across all 24 well-defined cells of 100,000 replicates each; joint pivot coverage `>= 95.00%` across all 27 cells, matching $0.975^2 = 95.06\%$). Companion multiplicative random-effects $t$-pivot diagnostics (`LCB_RE`) restore `97.5%–98.4%` coverage under balanced random-effects overdispersion where fixed-design pivots undercover.
3. **Asymmetric 2D Intercept-Acceptance Frontier (Theorem 3):** Allowing an Egger intercept shift inside the nonsignificance interval $|\hat{\beta}_0 - \delta| \le 1.96\,\mathrm{SE}(\hat{\beta}_0)$ yields an exact lower bound $\Delta_E^*$ on required Egger slope displacement; whenever $\Delta_E^* = 0$, a constant direct effect $a = \delta e$ (zero weighted covariance $\langle a_c, u_c \rangle = 0$, zero Egger slope shift) nullifies IVW completely.
4. **Box-Bounded Pleiotropy: Farkas Infeasibility, Dual Collapse, $2 M^2$ Sandwich Gap, & OBBT-Secant Dual (Theorem 4):** Under independent instruments with per-SNP non-outlier bounds $|\alpha_j| \le M \cdot \mathrm{SE}_{Y,j}$, we prove in Lean 4: (a) exact rational Farkas infeasibility; (b) collapse of the naive separable quadratic dual ($\mu_j > 1$) to the elementary sphere bound $K M^2 - \|s\|^2$; (c) the extreme-point sandwich bound $(K-2)M^2 - \|s\|^2 \le \|v^*\|^2 \le K M^2 - \|s\|^2$ (explaining `0.2%–6.0%` gaps across multi-SNP GWAS); (d) primal non-reducibility to Egger $t$ on a 3-SNP witness pair (`3/2` vs. `3/8`); and (e) an exact LP-dual-verified OBBT-McCormick secant bound achieving `0.375` (`0.0%` gap, `12.67x` tighter than sphere `4.75`).
5. **30-Pair Real Published GWAS Benchmark Audit (Cardiovascular + Ophthalmology AMD):** All 4 primary unrestricted `LDL -> CAD/CHD` cohorts stay positive across fixed-design LCB (`0.477–0.596`), random-effects LCB (`0.319–0.490`), 2D frontier (`0.457–0.570`), and Farkas floor ($M^*_0 = 2.19$–$3.94$ SE), whereas all 5 `HDL -> CAD/CHD` cohorts, `Calcium -> Fasting Glucose`, and univariable `HDL-C -> AMD` yield `0.000` on `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`. Small-$K$ edge cases (`CRP -> CAD` $K=4$, `CAD -> CAD` $K=5$) are displayed alongside primary results.

## Repository Contents

- `paper/pleiobound_paper.pdf` & `paper/paper.typ` — 7-page publication manuscript (Typst, JSON-bound to receipts).
- `lean/` — Lean 4.33.1 + Mathlib formal library (**29 kernel-checked deterministic theorems**, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `leanchecker` exit `0`).
- `tool/pleiobound_cli.py` — Standalone CLI computing the full diagnostic quartet from harmonized GWAS CSVs.
- `scripts/run_pleiobound_audit.py` & `scripts/make_figures.py` — Deterministic 30-pair GWAS audit, exact rational Farkas / OBBT-Secant verifier, 2.7M-draw MC reconciliation, and vector figure generator.
- `verifier/independent_verify_pleiobound.py` — Independent second-implementation verifier (**299 checks across all 30 GWAS pairs, 0 discrepancies**).
- `receipts/` — Master JSON receipts, Lean axiom inventory, `leanchecker` log, and verifier transcript.
- `figures/` — Three vector PDF figures and `visual_proof_card.png` (`1280x720`).

## Quick Reproduction

```bash
# 1. Verify Lean 4.33.1 theorems and kernel axioms
cd lean && lake build && lake env lean CheckAxioms.lean && lake env leanchecker PleioBound

# 2. Run independent 299-check second-implementation verifier
python3 verifier/independent_verify_pleiobound.py

# 3. Verify staged release checksums (zero network calls)
bash launch/launch_pleiobound.sh --verify
```

## License

MIT License (`LICENSE`).
